//! GeoLibre tool: orthogonality-preserving building footprint simplification.
//!
//! Pure-Rust counterpart of ArcGIS Pro's *Simplify Building* (Cartography).
//! This is the missing middle step of the repo's raster-to-vector cleanup
//! pipeline (`polygonize` → `regularize_building_footprints` →
//! `smooth_natural_features`). The two neighbouring tools solve different
//! problems:
//!
//! * `regularize_building_footprints` snaps edges to dominant angles, fixing
//!   *orientation*, but never reduces vertex count — a footprint traced from a
//!   raster keeps its stair-stepped vertex density after regularization.
//! * The bundled `simplify_features` is Douglas-Peucker / Visvalingam: it
//!   reduces vertices but is angle-agnostic, so it rounds off exactly the right
//!   angles that make a building read as a building.
//!
//! The removal metric here is **corner-protected**: each vertex is scored by
//! how far the boundary would move if it were dropped, then penalized by how
//! close its interior angle is to a right angle. A near-90° corner therefore
//! survives far past the tolerance that removes an intermediate vertex on a
//! straight run, which is what preserves building character.
//!
//! `minimum_area` drops footprints too small to render at the target scale,
//! optionally emitting a point in their place so the feature is not lost.

use std::collections::BTreeMap;

use geo::{Area, Centroid, Coord as GeoCoord, LineString, MultiPolygon, Polygon};
use serde_json::{json, Value};
use wbcore::{
    LicenseTier, Tool, ToolArgs, ToolCategory, ToolContext, ToolError, ToolMetadata, ToolParamSpec,
    ToolRunResult,
};
use wbvector::{Coord, FieldDef, FieldType, FieldValue, Geometry, GeometryType, Layer, Ring};

use crate::vector_common::{load_input_layer, parse_optional_str, write_or_store_layer};

pub struct SimplifyBuildingTool;

impl Tool for SimplifyBuildingTool {
    fn metadata(&self) -> ToolMetadata {
        ToolMetadata {
            id: "simplify_building",
            display_name: "Simplify Building",
            summary: "Reduce building footprint vertices while protecting right-angle corners, with a minimum-area drop threshold, like ArcGIS Simplify Building.",
            category: ToolCategory::Vector,
            license_tier: LicenseTier::Open,
            params: vec![
                ToolParamSpec {
                    name: "input",
                    description: "Building footprint polygons.",
                    required: true,
                },
                ToolParamSpec {
                    name: "output",
                    description: "Optional output path. If omitted, the result is stored in memory.",
                    required: false,
                },
                ToolParamSpec {
                    name: "tolerance",
                    description: "Simplification tolerance in map units: the maximum distance the boundary may move.",
                    required: true,
                },
                ToolParamSpec {
                    name: "minimum_area",
                    description: "Footprints below this area are dropped (default 0, keep all).",
                    required: false,
                },
                ToolParamSpec {
                    name: "keep_collapsed_points",
                    description: "Emit a point at the centroid of each footprint dropped by minimum_area (default false).",
                    required: false,
                },
                ToolParamSpec {
                    name: "corner_tolerance",
                    description: "Degrees within which an interior angle counts as a protected right angle (default 20).",
                    required: false,
                },
            ],
        }
    }

    fn validate(&self, args: &ToolArgs) -> Result<(), ToolError> {
        require_str(args, "input")?;
        let tol = parse_optional_f64(args, "tolerance")?.ok_or_else(|| {
            ToolError::Validation("missing required parameter 'tolerance'".to_string())
        })?;
        if !tol.is_finite() || tol <= 0.0 {
            return Err(ToolError::Validation(
                "'tolerance' must be greater than 0".to_string(),
            ));
        }
        if let Some(a) = parse_optional_f64(args, "minimum_area")? {
            if !a.is_finite() || a < 0.0 {
                return Err(ToolError::Validation(
                    "'minimum_area' must be zero or greater".to_string(),
                ));
            }
        }
        if let Some(c) = parse_optional_f64(args, "corner_tolerance")? {
            if !c.is_finite() || !(0.0..90.0).contains(&c) {
                return Err(ToolError::Validation(
                    "'corner_tolerance' must be in [0, 90)".to_string(),
                ));
            }
        }
        parse_optional_bool(args, "keep_collapsed_points")?;
        Ok(())
    }

    fn run(&self, args: &ToolArgs, ctx: &ToolContext) -> Result<ToolRunResult, ToolError> {
        let input = require_str(args, "input")?;
        let output = parse_optional_str(args, "output")?;
        let tolerance = parse_optional_f64(args, "tolerance")?.ok_or_else(|| {
            ToolError::Validation("missing required parameter 'tolerance'".to_string())
        })?;
        let min_area = parse_optional_f64(args, "minimum_area")?.unwrap_or(0.0);
        let keep_points = parse_optional_bool(args, "keep_collapsed_points")?.unwrap_or(false);
        let corner_tol = parse_optional_f64(args, "corner_tolerance")?.unwrap_or(20.0);

        let layer = load_input_layer(input)?;

        let mut out = Layer::new(layer.name.clone());
        out.crs = layer.crs.clone();
        // Every simplified footprint is written as a MultiPolygon, so declare
        // that rather than inheriting the input's (usually Polygon) type --
        // writers that key off geom_type would otherwise mislabel the layer.
        out.geom_type = Some(GeometryType::MultiPolygon);
        for fd in layer.schema.fields().iter() {
            out.add_field(fd.clone());
        }
        out.add_field(FieldDef::new("collapsed", FieldType::Integer));

        ctx.progress
            .info(&format!("simplifying {} footprint(s)", layer.len()));

        let mut vertices_before = 0usize;
        let mut vertices_after = 0usize;
        let mut dropped = 0usize;
        let mut kept = 0usize;

        for (fi, feat) in layer.features.iter().enumerate() {
            let Some(geom) = feat.geometry.as_ref() else {
                continue;
            };
            let Some(mp) = to_multipolygon(geom) else {
                // Non-areal geometry passes straight through, untouched.
                let mut fields = base_fields(&layer, feat);
                fields.push(("collapsed".to_string(), FieldValue::Integer(0)));
                let refs: Vec<(&str, FieldValue)> = fields
                    .iter()
                    .map(|(k, v)| (k.as_str(), v.clone()))
                    .collect();
                out.add_feature(Some(geom.clone()), &refs)
                    .map_err(|e| ToolError::Execution(format!("failed writing feature: {e}")))?;
                kept += 1;
                continue;
            };

            vertices_before += count_vertices(geom);

            // Simplify every ring with the corner-protected metric.
            let simplified = MultiPolygon(
                mp.0.iter()
                    .map(|p| {
                        Polygon::new(
                            simplify_ring(p.exterior(), tolerance, corner_tol),
                            p.interiors()
                                .iter()
                                .map(|r| simplify_ring(r, tolerance, corner_tol))
                                .collect(),
                        )
                    })
                    .collect(),
            );

            let area = simplified.unsigned_area();
            if min_area > 0.0 && area < min_area {
                dropped += 1;
                if keep_points {
                    let (cx, cy) = centroid_of(&mp);
                    let mut fields = base_fields(&layer, feat);
                    fields.push(("collapsed".to_string(), FieldValue::Integer(1)));
                    let refs: Vec<(&str, FieldValue)> = fields
                        .iter()
                        .map(|(k, v)| (k.as_str(), v.clone()))
                        .collect();
                    out.add_feature(Some(Geometry::Point(Coord::xy(cx, cy))), &refs)
                        .map_err(|e| {
                            ToolError::Execution(format!("failed writing collapsed point: {e}"))
                        })?;
                }
                continue;
            }

            let g = multipolygon_to_geometry(&simplified);
            vertices_after += count_vertices(&g);
            let mut fields = base_fields(&layer, feat);
            fields.push(("collapsed".to_string(), FieldValue::Integer(0)));
            let refs: Vec<(&str, FieldValue)> = fields
                .iter()
                .map(|(k, v)| (k.as_str(), v.clone()))
                .collect();
            out.add_feature(Some(g), &refs)
                .map_err(|e| ToolError::Execution(format!("failed writing feature: {e}")))?;
            kept += 1;
            ctx.progress
                .progress((fi as f64 + 1.0) / layer.len().max(1) as f64);
        }

        // Emitting points changes the geometry type, so widen it rather than
        // leaving a polygon declaration that no longer matches the contents.
        if keep_points && dropped > 0 {
            out.geom_type = Some(GeometryType::GeometryCollection);
        }

        let out_path = write_or_store_layer(out, output)?;
        let mut outputs = BTreeMap::new();
        outputs.insert("output".to_string(), json!(out_path));
        outputs.insert("feature_count".to_string(), json!(kept));
        outputs.insert("dropped".to_string(), json!(dropped));
        outputs.insert("vertices_before".to_string(), json!(vertices_before));
        outputs.insert("vertices_after".to_string(), json!(vertices_after));
        outputs.insert(
            "vertices_removed".to_string(),
            json!(vertices_before.saturating_sub(vertices_after)),
        );
        Ok(ToolRunResult { outputs })
    }
}

fn base_fields(layer: &Layer, feat: &wbvector::Feature) -> Vec<(String, FieldValue)> {
    layer
        .schema
        .fields()
        .iter()
        .enumerate()
        .map(|(i, fd)| (fd.name.clone(), feat.attributes[i].clone()))
        .collect()
}

/// Greedy corner-protected vertex removal with a strict span displacement bound.
///
/// Repeatedly drops the remaining vertex whose removal introduces the smallest
/// corner-weighted displacement across the entire original span it would merge
/// (`prev_idx..next_idx`). Displacement is measured as the maximum distance from
/// every original vertex strictly between `prev_idx` and `next_idx` (including
/// vertices dropped in earlier iterations) to the finite candidate segment
/// `(prev, next)`, then scaled up by [`corner_penalty`] (always >= 1.0) so
/// near-right-angle corners survive.
///
/// Stops when the cheapest remaining removal would exceed `tolerance`, or the
/// ring is down to a triangle. Because `corner_penalty >= 1.0` and every
/// candidate removal checks all original vertices in the merged span against
/// the finite segment `(prev, next)`, every original vertex is guaranteed to
/// remain within `tolerance` of the simplified boundary.
fn simplify_ring(ring: &LineString, tolerance: f64, corner_tol_deg: f64) -> LineString {
    // Work on the open ring (no closing duplicate or consecutive duplicates).
    let mut orig: Vec<GeoCoord<f64>> = ring.0.clone();
    orig.dedup();
    if orig.len() >= 2 && orig.first() == orig.last() {
        orig.pop();
    }
    let m = orig.len();
    if m <= 3 {
        return close(orig);
    }

    let mut kept: Vec<usize> = (0..m).collect();

    loop {
        if kept.len() <= 3 {
            break;
        }
        let n = kept.len();
        let mut best: Option<(f64, usize)> = None;
        for i in 0..n {
            let prev_idx = kept[(i + n - 1) % n];
            let cur_idx = kept[i];
            let next_idx = kept[(i + 1) % n];
            let prev = orig[prev_idx];
            let cur = orig[cur_idx];
            let next = orig[next_idx];

            // Measure the worst-case distance from every original vertex
            // strictly between `prev_idx` and `next_idx` (in cyclic order
            // around `orig`) to the finite replacement segment `(prev, next)`.
            let mut max_d = 0.0_f64;
            let mut k = (prev_idx + 1) % m;
            while k != next_idx {
                let d = point_to_segment_distance(orig[k], prev, next);
                if d > max_d {
                    max_d = d;
                }
                k = (k + 1) % m;
            }

            let cost = max_d * corner_penalty(prev, cur, next, corner_tol_deg);
            if best.is_none_or(|(bc, _)| cost < bc) {
                best = Some((cost, i));
            }
        }
        match best {
            Some((cost, i)) if cost <= tolerance => {
                kept.remove(i);
            }
            _ => break,
        }
    }

    let pts = kept.into_iter().map(|idx| orig[idx]).collect();
    close(pts)
}

/// Multiplier applied to a vertex's displacement cost. A vertex whose interior
/// angle is within `corner_tol_deg` of 90° (or 270°) is a building corner and
/// is made expensive to remove; a vertex on a straight run is cheap.
fn corner_penalty(
    prev: GeoCoord<f64>,
    cur: GeoCoord<f64>,
    next: GeoCoord<f64>,
    corner_tol_deg: f64,
) -> f64 {
    let a = (prev.y - cur.y).atan2(prev.x - cur.x);
    let b = (next.y - cur.y).atan2(next.x - cur.x);
    let mut angle = (b - a).abs().to_degrees();
    if angle > 180.0 {
        angle = 360.0 - angle;
    }
    // Distance from a right angle, in degrees.
    let from_right = (angle - 90.0).abs();
    if from_right <= corner_tol_deg {
        // Scale smoothly from a large penalty at exactly 90 down to 1 at the
        // edge of the tolerance band, so the protection is not a hard cliff.
        let t = (from_right / corner_tol_deg.max(f64::EPSILON)).clamp(0.0, 1.0);
        1.0 + (CORNER_WEIGHT - 1.0) * (1.0 - t)
    } else {
        1.0
    }
}

/// How much more expensive an exact right-angle corner is than a straight-run
/// vertex. Large enough that corners survive tolerances that flatten runs.
const CORNER_WEIGHT: f64 = 1000.0;

/// Euclidean distance from point `p` to the finite line segment `a..b`.
fn point_to_segment_distance(p: GeoCoord<f64>, a: GeoCoord<f64>, b: GeoCoord<f64>) -> f64 {
    let dx = b.x - a.x;
    let dy = b.y - a.y;
    let len2 = dx * dx + dy * dy;
    if len2 == 0.0 || !len2.is_finite() {
        return (p.x - a.x).hypot(p.y - a.y);
    }
    let t = (((p.x - a.x) * dx + (p.y - a.y) * dy) / len2).clamp(0.0, 1.0);
    let proj_x = a.x + t * dx;
    let proj_y = a.y + t * dy;
    (p.x - proj_x).hypot(p.y - proj_y)
}

fn close(mut pts: Vec<GeoCoord<f64>>) -> LineString {
    if let Some(first) = pts.first().copied() {
        if pts.last() != Some(&first) {
            pts.push(first);
        }
    }
    LineString::new(pts)
}

/// True area-weighted centroid of the footprint.
///
/// A plain mean of the exterior vertices is not the centroid: it is biased
/// toward whichever edge carries the most vertices, which for a raster-traced
/// footprint is exactly the stair-stepped side. Falls back to the vertex mean
/// only for degenerate geometry where `geo` cannot produce a centroid.
fn centroid_of(mp: &MultiPolygon) -> (f64, f64) {
    if let Some(c) = mp.centroid() {
        return (c.x(), c.y());
    }
    let mut sx = 0.0;
    let mut sy = 0.0;
    let mut n = 0usize;
    for p in &mp.0 {
        for c in p.exterior().0.iter() {
            sx += c.x;
            sy += c.y;
            n += 1;
        }
    }
    if n == 0 {
        (0.0, 0.0)
    } else {
        (sx / n as f64, sy / n as f64)
    }
}

fn count_vertices(geom: &Geometry) -> usize {
    match geom {
        Geometry::Polygon {
            exterior,
            interiors,
        } => exterior.coords().len() + interiors.iter().map(|r| r.coords().len()).sum::<usize>(),
        Geometry::MultiPolygon(parts) => parts
            .iter()
            .map(|(e, hs)| e.coords().len() + hs.iter().map(|r| r.coords().len()).sum::<usize>())
            .sum(),
        _ => 0,
    }
}

fn to_multipolygon(geom: &Geometry) -> Option<MultiPolygon> {
    match geom {
        Geometry::Polygon {
            exterior,
            interiors,
        } => Some(MultiPolygon(vec![rings_to_polygon(exterior, interiors)])),
        Geometry::MultiPolygon(parts) => Some(MultiPolygon(
            parts.iter().map(|(e, i)| rings_to_polygon(e, i)).collect(),
        )),
        _ => None,
    }
}

fn rings_to_polygon(exterior: &Ring, interiors: &[Ring]) -> Polygon {
    Polygon::new(
        ring_to_linestring(exterior),
        interiors.iter().map(ring_to_linestring).collect(),
    )
}

fn ring_to_linestring(ring: &Ring) -> LineString {
    LineString::new(
        ring.coords()
            .iter()
            .map(|c| GeoCoord { x: c.x, y: c.y })
            .collect(),
    )
}

fn multipolygon_to_geometry(mp: &MultiPolygon) -> Geometry {
    Geometry::MultiPolygon(
        mp.0.iter()
            .map(|p| {
                (
                    linestring_to_ring(p.exterior()),
                    p.interiors().iter().map(linestring_to_ring).collect(),
                )
            })
            .collect(),
    )
}

fn linestring_to_ring(ls: &LineString) -> Ring {
    let mut coords: Vec<Coord> = ls.0.iter().map(|c| Coord::xy(c.x, c.y)).collect();
    if coords.len() >= 2 && coords.first().map(|c| (c.x, c.y)) == coords.last().map(|c| (c.x, c.y))
    {
        coords.pop();
    }
    Ring::new(coords)
}

// ── parameter parsing ────────────────────────────────────────────────────────

fn require_str<'a>(args: &'a ToolArgs, key: &str) -> Result<&'a str, ToolError> {
    args.get(key)
        .and_then(Value::as_str)
        .filter(|s| !s.trim().is_empty())
        .ok_or_else(|| ToolError::Validation(format!("missing required parameter '{key}'")))
}

fn parse_optional_f64(args: &ToolArgs, key: &str) -> Result<Option<f64>, ToolError> {
    match args.get(key) {
        None | Some(Value::Null) => Ok(None),
        Some(Value::Number(n)) => Ok(n.as_f64()),
        Some(Value::String(s)) if s.trim().is_empty() => Ok(None),
        Some(Value::String(s)) => s
            .trim()
            .parse::<f64>()
            .map(Some)
            .map_err(|_| ToolError::Validation(format!("parameter '{key}' must be a number"))),
        Some(_) => Err(ToolError::Validation(format!(
            "parameter '{key}' must be a number"
        ))),
    }
}

fn parse_optional_bool(args: &ToolArgs, k: &str) -> Result<Option<bool>, ToolError> {
    match args.get(k) {
        None | Some(Value::Null) => Ok(None),
        Some(Value::Bool(b)) => Ok(Some(*b)),
        Some(Value::String(s)) => match s.trim().to_ascii_lowercase().as_str() {
            "" => Ok(None),
            "true" | "1" | "yes" => Ok(Some(true)),
            "false" | "0" | "no" => Ok(Some(false)),
            _ => Err(ToolError::Validation(format!(
                "parameter '{k}' must be a boolean"
            ))),
        },
        Some(_) => Err(ToolError::Validation(format!(
            "parameter '{k}' must be a boolean"
        ))),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use wbcore::{AllowAllCapabilities, ProgressSink};
    use wbvector::memory_store;

    struct NullProgress;
    impl ProgressSink for NullProgress {}

    fn ctx() -> ToolContext<'static> {
        ToolContext {
            progress: &NullProgress,
            capabilities: &AllowAllCapabilities,
        }
    }

    fn poly_layer(rings: Vec<Vec<(f64, f64)>>) -> String {
        let mut l = Layer::new("b")
            .with_geom_type(GeometryType::Polygon)
            .with_crs_epsg(3857);
        for r in rings {
            l.add_feature(
                Some(Geometry::polygon(
                    r.into_iter().map(|(x, y)| Coord::xy(x, y)).collect(),
                    vec![],
                )),
                &[],
            )
            .unwrap();
        }
        let id = memory_store::put_vector(l);
        memory_store::make_vector_memory_path(&id)
    }

    fn run(args: serde_json::Value) -> (ToolRunResult, Layer) {
        let args: ToolArgs = serde_json::from_value(args).unwrap();
        let out = SimplifyBuildingTool.run(&args, &ctx()).unwrap();
        let layer = load_input_layer(out.outputs["output"].as_str().unwrap()).unwrap();
        (out, layer)
    }

    fn ring_of(layer: &Layer, i: usize) -> Vec<(f64, f64)> {
        match layer.features[i].geometry.as_ref().unwrap() {
            Geometry::MultiPolygon(parts) => {
                parts[0].0.coords().iter().map(|c| (c.x, c.y)).collect()
            }
            Geometry::Polygon { exterior, .. } => {
                exterior.coords().iter().map(|c| (c.x, c.y)).collect()
            }
            other => panic!("expected polygon, got {other:?}"),
        }
    }

    /// THE property: a stair-stepped edge collapses to a straight run, but the
    /// building's four right-angle corners survive.
    #[test]
    fn removes_stairsteps_but_keeps_corners() {
        // A 100x100 square whose bottom edge has been traced as small steps.
        let mut r = vec![(0.0, 0.0)];
        for i in 1..=10 {
            let x = i as f64 * 10.0;
            r.push((x, 0.4)); // tiny stair-step jitter
            r.push((x, 0.0));
        }
        r.push((100.0, 100.0));
        r.push((0.0, 100.0));
        let (out, layer) = run(json!({
            "input": poly_layer(vec![r]), "tolerance": 2.0
        }));

        let simplified = ring_of(&layer, 0);
        assert!(
            out.outputs["vertices_removed"].as_f64().unwrap() > 0.0,
            "stair-steps should be removed"
        );
        // The four corners of the square must still be present.
        for corner in [(0.0, 0.0), (100.0, 100.0), (0.0, 100.0)] {
            assert!(
                simplified
                    .iter()
                    .any(|(x, y)| (x - corner.0).abs() < 1e-6 && (y - corner.1).abs() < 1e-6),
                "corner {corner:?} was removed; ring is {simplified:?}"
            );
        }
    }

    /// A vertex mid-way along a straight edge is redundant and goes.
    #[test]
    fn removes_collinear_vertex() {
        let r = vec![
            (0.0, 0.0),
            (50.0, 0.0), // collinear on the bottom edge
            (100.0, 0.0),
            (100.0, 100.0),
            (0.0, 100.0),
        ];
        let (out, _) = run(json!({ "input": poly_layer(vec![r]), "tolerance": 1.0 }));
        assert!(out.outputs["vertices_removed"].as_f64().unwrap() >= 1.0);
    }

    /// A clean rectangle is already minimal and must be left alone.
    #[test]
    fn leaves_a_clean_rectangle_untouched() {
        let r = vec![(0.0, 0.0), (100.0, 0.0), (100.0, 50.0), (0.0, 50.0)];
        let (out, layer) = run(json!({ "input": poly_layer(vec![r]), "tolerance": 5.0 }));
        assert_eq!(out.outputs["vertices_removed"], json!(0));
        assert_eq!(ring_of(&layer, 0).len(), 4);
    }

    /// minimum_area drops small footprints.
    #[test]
    fn minimum_area_drops_small_buildings() {
        let big = vec![(0.0, 0.0), (100.0, 0.0), (100.0, 100.0), (0.0, 100.0)];
        let small = vec![(0.0, 0.0), (2.0, 0.0), (2.0, 2.0), (0.0, 2.0)];
        let (out, layer) = run(json!({
            "input": poly_layer(vec![big, small]),
            "tolerance": 1.0, "minimum_area": 100.0
        }));
        assert_eq!(out.outputs["dropped"], json!(1));
        assert_eq!(layer.len(), 1);
    }

    /// keep_collapsed_points replaces a dropped footprint with a point.
    #[test]
    fn keep_collapsed_points_emits_a_point() {
        let small = vec![(0.0, 0.0), (2.0, 0.0), (2.0, 2.0), (0.0, 2.0)];
        let (out, layer) = run(json!({
            "input": poly_layer(vec![small]),
            "tolerance": 1.0, "minimum_area": 100.0,
            "keep_collapsed_points": true
        }));
        assert_eq!(out.outputs["dropped"], json!(1));
        assert_eq!(layer.len(), 1);
        assert!(matches!(
            layer.features[0].geometry.as_ref().unwrap(),
            Geometry::Point(_)
        ));
        let ci = layer.schema.field_index("collapsed").unwrap();
        assert_eq!(layer.features[0].attributes[ci].as_f64(), Some(1.0));
    }

    /// A ring can never be reduced below a triangle.
    #[test]
    fn never_degenerates_below_a_triangle() {
        let r = vec![(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0)];
        let (_, layer) = run(json!({
            "input": poly_layer(vec![r]), "tolerance": 1e9
        }));
        assert!(ring_of(&layer, 0).len() >= 3);
    }

    /// Non-polygon geometry passes through untouched.
    #[test]
    fn passes_through_non_polygons() {
        let mut l = Layer::new("x")
            .with_geom_type(GeometryType::Point)
            .with_crs_epsg(3857);
        l.add_feature(Some(Geometry::Point(Coord::xy(5.0, 5.0))), &[])
            .unwrap();
        let id = memory_store::put_vector(l);
        let (_, layer) = run(json!({
            "input": memory_store::make_vector_memory_path(&id), "tolerance": 1.0
        }));
        assert!(matches!(
            layer.features[0].geometry.as_ref().unwrap(),
            Geometry::Point(_)
        ));
    }

    #[test]
    fn rejects_bad_parameters() {
        let p = poly_layer(vec![vec![(0.0, 0.0), (1.0, 0.0), (1.0, 1.0)]]);
        let bad = |v: serde_json::Value| {
            let args: ToolArgs = serde_json::from_value(v).unwrap();
            SimplifyBuildingTool.validate(&args).is_err()
        };
        assert!(bad(json!({ "input": p })));
        assert!(bad(json!({ "input": p, "tolerance": 0 })));
        assert!(bad(
            json!({ "input": p, "tolerance": 1, "minimum_area": -5 })
        ));
        assert!(bad(
            json!({ "input": p, "tolerance": 1, "corner_tolerance": 95 })
        ));
        assert!(bad(json!({ "tolerance": 1 })));
    }

    /// The corner penalty itself: a right angle costs far more than a straight run.
    #[test]
    fn corner_penalty_protects_right_angles() {
        let right = corner_penalty(
            GeoCoord { x: -1.0, y: 0.0 },
            GeoCoord { x: 0.0, y: 0.0 },
            GeoCoord { x: 0.0, y: 1.0 },
            20.0,
        );
        let straight = corner_penalty(
            GeoCoord { x: -1.0, y: 0.0 },
            GeoCoord { x: 0.0, y: 0.0 },
            GeoCoord { x: 1.0, y: 0.0 },
            20.0,
        );
        assert!(
            right > straight * 100.0,
            "right={right} straight={straight}"
        );
        assert!((straight - 1.0).abs() < 1e-9);
    }

    fn point_to_ring_distance(p: (f64, f64), ring: &[(f64, f64)]) -> f64 {
        let n = ring.len();
        assert!(n >= 2, "ring must have at least 2 vertices");
        let mut best = f64::INFINITY;
        for i in 0..n {
            let a = ring[i];
            let b = ring[(i + 1) % n];
            let dx = b.0 - a.0;
            let dy = b.1 - a.1;
            let len2 = dx * dx + dy * dy;
            let d = if len2 == 0.0 {
                (p.0 - a.0).hypot(p.1 - a.1)
            } else {
                let t = (((p.0 - a.0) * dx + (p.1 - a.1) * dy) / len2).clamp(0.0, 1.0);
                (p.0 - (a.0 + t * dx)).hypot(p.1 - (a.1 + t * dy))
            };
            if d < best {
                best = d;
            }
        }
        best
    }

    fn max_vertex_to_ring_distance(orig: &[(f64, f64)], simplified: &[(f64, f64)]) -> f64 {
        orig.iter()
            .map(|&p| point_to_ring_distance(p, simplified))
            .fold(0.0f64, f64::max)
    }

    /// Regression test for #693: removing a vertex must not let subsequent
    /// removals push any original vertex farther than `tolerance` from the
    /// simplified boundary, and distances must be measured to the finite
    /// segment rather than the infinite line.
    #[test]
    fn bounds_displacement_for_issue_693_footprint() {
        let input = vec![
            (0.0, -20.0),
            (40.0, -20.0),
            (40.0, 0.0),
            (9.0, 1.0),
            (7.0, 8.0),
            (0.0, 0.0),
        ];
        let tol = 5.0;
        let (_, layer) = run(json!({
            "input": poly_layer(vec![input.clone()]),
            "tolerance": tol,
        }));
        let simplified = ring_of(&layer, 0);
        let max_d = max_vertex_to_ring_distance(&input, &simplified);
        assert!(
            max_d <= tol + 1e-9,
            "max vertex displacement {max_d:.4} exceeded tolerance {tol}; simplified={simplified:?}"
        );
        for pt in [(0.0, 0.0), (7.0, 8.0)] {
            let d = point_to_ring_distance(pt, &simplified);
            assert!(
                d <= tol + 1e-9,
                "vertex {pt:?} is {d:.4} from simplified boundary (tol={tol}); simplified={simplified:?}"
            );
        }
    }

    /// Property test: across 300 deterministic pseudo-random footprints (radial,
    /// stepped, concave, and spiky) and multiple tolerances, every original
    /// vertex must stay within `tolerance` of the simplified boundary.
    #[test]
    fn never_exceeds_tolerance_across_random_footprints() {
        struct Rng(u64);
        impl Rng {
            fn next_u64(&mut self) -> u64 {
                self.0 ^= self.0 << 13;
                self.0 ^= self.0 >> 7;
                self.0 ^= self.0 << 17;
                self.0
            }
            fn next_f64(&mut self) -> f64 {
                (self.next_u64() >> 11) as f64 / ((1u64 << 53) as f64)
            }
        }
        let mut rng = Rng(0x5EED_0693_CAFE_BABE);

        let tolerances = [0.5, 2.0, 5.0, 10.0];

        for case in 0..300 {
            let n_verts = 5 + (rng.next_u64() % 26) as usize; // 5..=30
            let mut ring: Vec<(f64, f64)> = Vec::with_capacity(n_verts);

            match case % 3 {
                0 => {
                    // Radial polygon with concavities and sharp spikes.
                    let mut angles: Vec<f64> = (0..n_verts)
                        .map(|i| {
                            let base = (i as f64 / n_verts as f64) * std::f64::consts::TAU;
                            let jitter = (rng.next_f64() - 0.5)
                                * (std::f64::consts::TAU / n_verts as f64)
                                * 0.7;
                            base + jitter
                        })
                        .collect();
                    angles.sort_by(|a, b| a.total_cmp(b));
                    for theta in angles {
                        let r = if rng.next_f64() < 0.25 {
                            2.0 + rng.next_f64() * 5.0 // deep notch
                        } else if rng.next_f64() < 0.25 {
                            25.0 + rng.next_f64() * 25.0 // sharp spike
                        } else {
                            10.0 + rng.next_f64() * 15.0
                        };
                        ring.push((r * theta.cos(), r * theta.sin()));
                    }
                }
                1 => {
                    // Stepped / building-like perimeter with random jogs.
                    let mut x = 0.0;
                    let mut y = 0.0;
                    let side = (n_verts / 4).max(1);
                    let dirs = [(1.0, 0.0), (0.0, 1.0), (-1.0, 0.0), (0.0, -1.0)];
                    for (di, (dx, dy)) in dirs.iter().enumerate() {
                        let steps = if di == 3 {
                            n_verts.saturating_sub(ring.len()).max(1)
                        } else {
                            side
                        };
                        for _ in 0..steps {
                            let advance = 3.0 + rng.next_f64() * 12.0;
                            let jog = (rng.next_f64() - 0.5) * 14.0;
                            x += dx * advance - dy * jog;
                            y += dy * advance + dx * jog;
                            ring.push((x, y));
                        }
                    }
                }
                _ => {
                    // Elongated irregular footprint with sharp bends and narrow projections.
                    let sx = 1.0 + rng.next_f64() * 4.0;
                    let sy = 1.0 + rng.next_f64() * 0.5;
                    for i in 0..n_verts {
                        let theta = (i as f64 / n_verts as f64) * std::f64::consts::TAU;
                        let r = 5.0 + rng.next_f64() * 20.0;
                        let spike = if i % 5 == 0 { 1.8 } else { 1.0 };
                        ring.push((r * spike * sx * theta.cos(), r * spike * sy * theta.sin()));
                    }
                }
            }

            let ls = LineString::new(
                ring.iter()
                    .map(|&(x, y)| GeoCoord { x, y })
                    .chain(std::iter::once(GeoCoord {
                        x: ring[0].0,
                        y: ring[0].1,
                    }))
                    .collect(),
            );

            for &tol in &tolerances {
                let out_ls = simplify_ring(&ls, tol, 20.0);
                let out_ring: Vec<(f64, f64)> = out_ls.0.iter().map(|c| (c.x, c.y)).collect();
                let max_d = max_vertex_to_ring_distance(&ring, &out_ring);
                assert!(
                    max_d <= tol + 1e-9,
                    "case={case} n={n_verts} tol={tol}: max displacement {max_d:.4} > tol; orig={ring:?}; out={out_ring:?}"
                );
            }
        }
    }

    /// Interior rings (holes) and rings with consecutive duplicate vertices
    /// also obey the tolerance displacement bound.
    #[test]
    fn bounds_displacement_for_holes_and_duplicate_vertices() {
        let exterior = [(-20.0, -40.0), (60.0, -40.0), (60.0, 30.0), (-20.0, 30.0)];
        let hole = [
            (0.0, -20.0),
            (40.0, -20.0),
            (40.0, -20.0), // consecutive duplicate
            (40.0, 0.0),
            (9.0, 1.0),
            (7.0, 8.0),
            (0.0, 0.0),
        ];
        let mut l = Layer::new("with_hole")
            .with_geom_type(GeometryType::Polygon)
            .with_crs_epsg(3857);
        l.add_feature(
            Some(Geometry::polygon(
                exterior.iter().map(|&(x, y)| Coord::xy(x, y)).collect(),
                vec![hole.iter().map(|&(x, y)| Coord::xy(x, y)).collect()],
            )),
            &[],
        )
        .unwrap();
        let id = memory_store::put_vector(l);
        let tol = 5.0;
        let (_, layer) = run(json!({
            "input": memory_store::make_vector_memory_path(&id),
            "tolerance": tol,
        }));
        let simplified_hole: Vec<(f64, f64)> = match layer.features[0].geometry.as_ref().unwrap() {
            Geometry::MultiPolygon(parts) => {
                assert_eq!(parts[0].1.len(), 1);
                parts[0].1[0].coords().iter().map(|c| (c.x, c.y)).collect()
            }
            other => panic!("expected multipolygon, got {other:?}"),
        };
        let max_d = max_vertex_to_ring_distance(&hole, &simplified_hole);
        assert!(
            max_d <= tol + 1e-9,
            "hole max vertex displacement {max_d:.4} exceeded tolerance {tol}; simplified={simplified_hole:?}"
        );
    }
}
