//! Shared vector I/O for GeoLibre tools: load a `Layer` from a file path or an
//! in-memory (`memory://`) handle, and write it back to a path or memory.
//!
//! Mirrors `common.rs` (the raster equivalent) but for `wbvector::Layer`.

use std::sync::Arc;

use geo::{Coord as GeoCoord, LineString, MultiLineString, MultiPolygon, Polygon};
use rstar::{RTreeObject, AABB};
use serde_json::Value;
use wbcore::{ToolArgs, ToolError};
use wbvector::{memory_store, BBox, Coord, Geometry, Layer, VectorFormat};

/// Spatial-index entry pairing a feature index with its finite 2D AABB.
#[derive(Clone, Copy, Debug)]
pub(crate) struct IndexedFeature {
    pub(crate) index: usize,
    pub(crate) envelope: AABB<[f64; 2]>,
}

impl RTreeObject for IndexedFeature {
    type Envelope = AABB<[f64; 2]>;
    fn envelope(&self) -> Self::Envelope {
        self.envelope
    }
}

/// Converts a `geo::Rect` to an `rstar` AABB, returning `None` if any bound is
/// non-finite.
pub(crate) fn rect_to_aabb(r: geo::Rect<f64>) -> Option<AABB<[f64; 2]>> {
    let (min, max) = (r.min(), r.max());
    if min.x.is_finite() && min.y.is_finite() && max.x.is_finite() && max.y.is_finite() {
        Some(AABB::from_corners([min.x, min.y], [max.x, max.y]))
    } else {
        None
    }
}

/// Converts a `wbvector::BBox` to an `rstar` AABB, returning `None` if any
/// bound is non-finite.
pub(crate) fn bbox_to_aabb(bb: BBox) -> Option<AABB<[f64; 2]>> {
    if bb.min_x.is_finite()
        && bb.min_y.is_finite()
        && bb.max_x.is_finite()
        && bb.max_y.is_finite()
    {
        Some(AABB::from_corners([bb.min_x, bb.min_y], [bb.max_x, bb.max_y]))
    } else {
        None
    }
}

/// Even-odd ray-casting test: is `(x, y)` inside the closed ring `coords`?
/// Points exactly on an edge are treated as inside (deterministic tie-break).
pub fn ring_contains(coords: &[Coord], x: f64, y: f64) -> bool {
    let n = coords.len();
    if n < 3 {
        return false;
    }
    let mut inside = false;
    let mut j = n - 1;
    for i in 0..n {
        let (xi, yi) = (coords[i].x, coords[i].y);
        let (xj, yj) = (coords[j].x, coords[j].y);
        if ((yi > y) != (yj > y)) && (x < (xj - xi) * (y - yi) / (yj - yi) + xi) {
            inside = !inside;
        }
        j = i;
    }
    inside
}

/// Tests whether `(x, y)` falls inside a `Polygon`/`MultiPolygon` geometry.
/// Non-areal geometries always return `false`.
pub fn geometry_contains_point(geom: &Geometry, x: f64, y: f64) -> bool {
    match geom {
        Geometry::Polygon {
            exterior,
            interiors,
        } => {
            ring_contains(&exterior.0, x, y)
                && !interiors.iter().any(|r| ring_contains(&r.0, x, y))
        }
        Geometry::MultiPolygon(polys) => polys.iter().any(|(ext, hs)| {
            ring_contains(&ext.0, x, y) && !hs.iter().any(|r| ring_contains(&r.0, x, y))
        }),
        Geometry::GeometryCollection(gs) => gs.iter().any(|g| geometry_contains_point(g, x, y)),
        _ => false,
    }
}

/// Parses an optional string parameter (absent / null / empty -> None).
pub fn parse_optional_str<'a>(args: &'a ToolArgs, key: &str) -> Result<Option<&'a str>, ToolError> {
    match args.get(key) {
        None | Some(Value::Null) => Ok(None),
        Some(Value::String(s)) if s.trim().is_empty() => Ok(None),
        Some(Value::String(s)) => Ok(Some(s.as_str())),
        Some(_) => Err(ToolError::Validation(format!(
            "parameter '{key}' must be a string when provided"
        ))),
    }
}

/// Loads a vector layer from a file path (format auto-detected) or an in-memory
/// (`memory://`) handle.
pub fn load_input_layer(path: &str) -> Result<Layer, ToolError> {
    if memory_store::vector_is_memory_path(path) {
        let id = memory_store::vector_path_to_id(path)
            .ok_or_else(|| ToolError::Validation("malformed in-memory vector path".to_string()))?;
        let arc: Arc<Layer> = memory_store::get_vector_arc_by_id(id)
            .ok_or_else(|| ToolError::Validation(format!("unknown in-memory vector id '{id}'")))?;
        return Ok((*arc).clone());
    }
    wbvector::read(path)
        .map_err(|e| ToolError::Execution(format!("failed reading input vector: {e}")))
}

/// Writes `layer` to `output_path` using the format implied by its extension,
/// or stores it in memory and returns a `memory://` handle when no path is given.
pub fn write_or_store_layer(layer: Layer, output_path: Option<&str>) -> Result<String, ToolError> {
    match output_path {
        Some(path) => {
            let fmt = VectorFormat::detect(path)
                .map_err(|e| ToolError::Validation(format!("unsupported output path: {e}")))?;
            ensure_parent_dir(path)?;
            wbvector::write(&layer, path, fmt)
                .map_err(|e| ToolError::Execution(format!("failed writing output vector: {e}")))?;
            Ok(path.to_string())
        }
        None => {
            let id = memory_store::put_vector(layer);
            Ok(memory_store::make_vector_memory_path(&id))
        }
    }
}

/// Creates the parent directory of `path` if needed.
pub fn ensure_parent_dir(path: &str) -> Result<(), ToolError> {
    if let Some(parent) = std::path::Path::new(path).parent() {
        if !parent.as_os_str().is_empty() {
            std::fs::create_dir_all(parent).map_err(|e| {
                ToolError::Execution(format!("failed creating output directory: {e}"))
            })?;
        }
    }
    Ok(())
}

/// Rejects an input schema that already carries one of the field names this
/// tool appends.
///
/// `wbvector` keeps the first schema entry for a duplicated name, so the
/// appended `FieldDef` is silently ignored and attributes written by name stop
/// lining up with the schema — the output then carries wrong or missing
/// columns with no error. Failing loudly is the only safe option.
pub(crate) fn reject_field_collisions(
    layer: &wbvector::Layer,
    appended: &[&str],
) -> Result<(), wbcore::ToolError> {
    let clashes: Vec<&str> = appended
        .iter()
        .copied()
        .filter(|n| layer.schema.field_index(n).is_some())
        .collect();
    if clashes.is_empty() {
        return Ok(());
    }
    Err(wbcore::ToolError::Validation(format!(
        "the input layer already has field(s) {}; this tool appends them, and a duplicate name \
         would silently misalign the output attributes. Rename or drop them first.",
        clashes.join(", ")
    )))
}

// ── Line geometry <-> `geo` ───────────────────────────────────────────────────
//
// Shared by the vector-zonal family (`summarize_within`, `tabulate_intersection`,
// `summarize_nearby`), which all measure "how much line length falls inside this
// polygon" with `geo`'s `BooleanOps::clip`. Kept here so the three tools cannot
// drift on the conversion.

/// Converts a run of `wbvector` coordinates to a `geo` `LineString`.
pub(crate) fn coords_to_linestring(cs: &[Coord]) -> LineString {
    LineString::new(cs.iter().map(|c| GeoCoord { x: c.x, y: c.y }).collect())
}

/// Converts a `wbvector` line geometry to a `geo` `MultiLineString`.
///
/// Returns `None` for any non-line geometry, so callers can use it as the
/// line arm of a geometry-kind dispatch.
pub(crate) fn to_multilinestring(geom: &Geometry) -> Option<MultiLineString> {
    match geom {
        Geometry::LineString(cs) => Some(MultiLineString(vec![coords_to_linestring(cs)])),
        Geometry::MultiLineString(parts) => Some(MultiLineString(
            parts.iter().map(|cs| coords_to_linestring(cs)).collect(),
        )),
        _ => None,
    }
}

/// Converts a `geo` `MultiLineString` back to a `wbvector` geometry, collapsing
/// the single-part case to a plain `LineString`.
///
/// Empty parts are dropped: `BooleanOps::clip` can return degenerate pieces for
/// a line that merely touches the clip polygon, and a zero/one-vertex
/// `LineString` is not writable by every vector driver.
pub(crate) fn multilinestring_to_geometry(ml: &MultiLineString) -> Geometry {
    let mut parts: Vec<Vec<Coord>> =
        ml.0.iter()
            .map(|ls| ls.0.iter().map(|c| Coord::xy(c.x, c.y)).collect::<Vec<_>>())
            .filter(|cs| cs.len() >= 2)
            .collect();
    if parts.len() == 1 {
        Geometry::LineString(parts.pop().expect("len checked"))
    } else {
        Geometry::MultiLineString(parts)
    }
}

/// Converts a `wbvector::Geometry` into a `geo::MultiPolygon<f64>`, returning
/// `None` if the geometry contains no valid polygon rings (fewer than 3
/// vertices). Supports `Polygon`, `MultiPolygon`, and nested
/// `GeometryCollection`.
pub(crate) fn to_multipolygon(geom: &Geometry) -> Option<MultiPolygon<f64>> {
    fn ring_to_ls(coords: &[Coord]) -> Option<LineString<f64>> {
        if coords.len() < 3 {
            return None;
        }
        let mut pts: Vec<GeoCoord<f64>> = coords
            .iter()
            .map(|c| GeoCoord { x: c.x, y: c.y })
            .collect();
        if let (Some(first), Some(last)) = (pts.first().copied(), pts.last().copied()) {
            if first != last {
                pts.push(first);
            }
        }
        Some(LineString::new(pts))
    }

    fn collect(geom: &Geometry, out: &mut Vec<Polygon<f64>>) {
        match geom {
            Geometry::Polygon {
                exterior,
                interiors,
            } => {
                if let Some(ext) = ring_to_ls(&exterior.0) {
                    let holes: Vec<LineString<f64>> = interiors
                        .iter()
                        .filter_map(|r| ring_to_ls(&r.0))
                        .collect();
                    out.push(Polygon::new(ext, holes));
                }
            }
            Geometry::MultiPolygon(polys) => {
                for (ext, holes) in polys {
                    if let Some(ext) = ring_to_ls(&ext.0) {
                        let hs: Vec<LineString<f64>> =
                            holes.iter().filter_map(|r| ring_to_ls(&r.0)).collect();
                        out.push(Polygon::new(ext, hs));
                    }
                }
            }
            Geometry::GeometryCollection(gs) => {
                for g in gs {
                    collect(g, out);
                }
            }
            _ => {}
        }
    }

    let mut polys = Vec::new();
    collect(geom, &mut polys);
    if polys.is_empty() {
        None
    } else {
        Some(MultiPolygon(polys))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use wbvector::Ring;

    #[test]
    fn geometry_contains_point_respects_holes_and_multipolygons() {
        let poly = Geometry::polygon(
            vec![
                Coord::xy(0.0, 0.0),
                Coord::xy(10.0, 0.0),
                Coord::xy(10.0, 10.0),
                Coord::xy(0.0, 10.0),
            ],
            vec![vec![
                Coord::xy(3.0, 3.0),
                Coord::xy(7.0, 3.0),
                Coord::xy(7.0, 7.0),
                Coord::xy(3.0, 7.0),
            ]],
        );
        assert!(geometry_contains_point(&poly, 1.0, 1.0));
        assert!(!geometry_contains_point(&poly, 5.0, 5.0), "inside hole");
        assert!(!geometry_contains_point(&poly, 15.0, 5.0), "outside");

        let mp = Geometry::MultiPolygon(vec![
            (
                Ring::new(vec![
                    Coord::xy(0.0, 0.0),
                    Coord::xy(4.0, 0.0),
                    Coord::xy(4.0, 4.0),
                    Coord::xy(0.0, 4.0),
                ]),
                vec![Ring::new(vec![
                    Coord::xy(1.0, 1.0),
                    Coord::xy(3.0, 1.0),
                    Coord::xy(3.0, 3.0),
                    Coord::xy(1.0, 3.0),
                ])],
            ),
            (
                Ring::new(vec![
                    Coord::xy(10.0, 0.0),
                    Coord::xy(14.0, 0.0),
                    Coord::xy(14.0, 4.0),
                    Coord::xy(10.0, 4.0),
                ]),
                vec![],
            ),
        ]);
        assert!(geometry_contains_point(&mp, 0.5, 0.5));
        assert!(!geometry_contains_point(&mp, 2.0, 2.0), "first part hole");
        assert!(geometry_contains_point(&mp, 12.0, 2.0), "second part");
        assert!(!geometry_contains_point(&mp, 7.0, 2.0), "between parts");
    }
}
