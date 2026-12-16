//! Shared machinery for the "optimized" spatial-statistics tools
//! (`optimized_hot_spot_analysis`, `optimized_outlier_analysis`): incident
//! extraction and aggregation, automatic distance-band selection, the Getis-Ord
//! Gi\* and Anselin Local Moran's I statistics with analytic z-scores, a standard
//! normal CDF, and Benjamini-Hochberg False Discovery Rate correction.
//!
//! Weights are binary within the analysis distance band. Gi\* includes the focal
//! feature in its own neighborhood (w_ii = 1); Local Moran excludes it
//! (w_ii = 0). Everything is deterministic (the p-values come from closed-form
//! variance formulas, not permutation), so results are stable in WASM without an
//! RNG.

use std::collections::BTreeMap;

use rstar::primitives::GeomWithData;
use rstar::{RTree, AABB};
use wbcore::{ToolArgs, ToolError};
use wbvector::{Coord, Geometry, Layer, Ring};

use crate::vector_common::{
    bbox_to_aabb, geometry_contains_point, parse_optional_str, IndexedFeature,
};

const MAX_GRID_CELLS: usize = 1_000_000;

/// A working point: location plus the analysis value (incident count or field).
#[derive(Clone, Copy, Debug)]
pub struct Pt {
    pub x: f64,
    pub y: f64,
    pub val: f64,
}

/// How raw incidents are aggregated before analysis.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Aggregation {
    /// Count incidents in a regular square grid over the extent (empty cells kept as 0).
    Fishnet,
    /// Count incidents in a flat-topped hexagonal grid over the extent (empty cells kept as 0).
    Hexagon,
    /// Count incidents inside user-supplied aggregation polygons.
    Polygons,
    /// Merge coincident/near-coincident incidents into weighted points.
    Snap,
}

/// Geometry type written for aggregated incident output.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum OutputGeometry {
    /// Write grid cells or aggregation polygons.
    Polygons,
    /// Write cell/polygon centroids or snapped points.
    Points,
}

/// One aggregated spatial unit produced by [`aggregate_cells`].
#[derive(Clone, Debug)]
pub struct AggregatedCell {
    pub pt: Pt,
    pub polygon: Option<Geometry>,
    pub source_idx: Option<usize>,
}

pub fn parse_aggregation(args: &ToolArgs) -> Result<Aggregation, ToolError> {
    let has_analysis_field = parse_optional_str(args, "analysis_field")?.is_some();
    let has_agg_polys = parse_optional_str(args, "aggregation_polygons")?.is_some();
    let has_bounding_polys = parse_optional_str(args, "bounding_polygons")?.is_some();

    if has_analysis_field && has_agg_polys {
        return Err(ToolError::Validation(
            "'aggregation_polygons' cannot be used with 'analysis_field'".to_string(),
        ));
    }
    if has_analysis_field && has_bounding_polys {
        return Err(ToolError::Validation(
            "'bounding_polygons' cannot be used with 'analysis_field'".to_string(),
        ));
    }

    let mode = match parse_optional_str(args, "aggregation")?.map(str::trim) {
        None => {
            if has_agg_polys {
                Aggregation::Polygons
            } else {
                Aggregation::Fishnet
            }
        }
        Some("fishnet") => Aggregation::Fishnet,
        Some("hexagon") => Aggregation::Hexagon,
        Some("polygons") => Aggregation::Polygons,
        Some("snap") => Aggregation::Snap,
        Some(o) => {
            return Err(ToolError::Validation(format!(
                "'aggregation' must be 'fishnet', 'hexagon', 'polygons', or 'snap', got '{o}'"
            )));
        }
    };

    if mode == Aggregation::Polygons && !has_agg_polys {
        return Err(ToolError::Validation(
            "'aggregation=polygons' requires 'aggregation_polygons'".to_string(),
        ));
    }
    if has_agg_polys && mode != Aggregation::Polygons {
        return Err(ToolError::Validation(
            "'aggregation_polygons' can only be used with 'aggregation=polygons'".to_string(),
        ));
    }
    if has_bounding_polys && !matches!(mode, Aggregation::Fishnet | Aggregation::Hexagon) {
        return Err(ToolError::Validation(
            "'bounding_polygons' can only be used with 'aggregation=fishnet' or 'aggregation=hexagon'"
                .to_string(),
        ));
    }

    Ok(mode)
}

pub fn parse_output_geometry(
    args: &ToolArgs,
    mode: Aggregation,
    has_analysis_field: bool,
) -> Result<OutputGeometry, ToolError> {
    let parsed = match parse_optional_str(args, "output_geometry")?.map(str::trim) {
        None => None,
        Some("polygons") => Some(OutputGeometry::Polygons),
        Some("points") => Some(OutputGeometry::Points),
        Some(o) => {
            return Err(ToolError::Validation(format!(
                "'output_geometry' must be 'polygons' or 'points', got '{o}'"
            )));
        }
    };

    if let Some(geom) = parsed {
        if !has_analysis_field && mode == Aggregation::Snap && geom == OutputGeometry::Polygons {
            return Err(ToolError::Validation(
                "'output_geometry=polygons' is not valid with 'aggregation=snap'".to_string(),
            ));
        }
        Ok(geom)
    } else {
        Ok(match mode {
            Aggregation::Fishnet | Aggregation::Hexagon | Aggregation::Polygons => {
                OutputGeometry::Polygons
            }
            Aggregation::Snap => OutputGeometry::Points,
        })
    }
}

fn is_finite_coord(c: &Coord) -> bool {
    c.x.is_finite() && c.y.is_finite()
}

/// Shifted weighted-average accumulator for numerical stability on large
/// projected coordinates.
#[derive(Default)]
struct WeightedAcc {
    origin: Option<(f64, f64)>,
    wx: f64,
    wy: f64,
    total_w: f64,
}

impl WeightedAcc {
    fn add(&mut self, x: f64, y: f64, w: f64) {
        if !(x.is_finite() && y.is_finite() && w.is_finite() && w > 0.0) {
            return;
        }
        let (x0, y0) = *self.origin.get_or_insert((x, y));
        self.wx += w * (x - x0);
        self.wy += w * (y - y0);
        self.total_w += w;
    }

    fn finish(&self) -> Option<(f64, f64, f64)> {
        if self.total_w > 0.0 && self.total_w.is_finite() {
            let (x0, y0) = self.origin?;
            let cx = x0 + self.wx / self.total_w;
            let cy = y0 + self.wy / self.total_w;
            if cx.is_finite() && cy.is_finite() {
                return Some((cx, cy, self.total_w));
            }
        }
        None
    }
}

fn coord_mean_iter<'a>(coords: impl IntoIterator<Item = &'a Coord>) -> Option<(f64, f64)> {
    let mut acc = WeightedAcc::default();
    for c in coords {
        if is_finite_coord(c) {
            acc.add(c.x, c.y, 1.0);
        }
    }
    acc.finish().map(|(x, y, _)| (x, y))
}

fn accumulate_line_segments(acc: &mut WeightedAcc, coords: &[Coord], closed: bool) {
    if coords.len() < 2 {
        return;
    }
    let add_seg = |acc: &mut WeightedAcc, a: &Coord, b: &Coord| {
        if !(is_finite_coord(a) && is_finite_coord(b)) {
            return;
        }
        let dx = b.x - a.x;
        let dy = b.y - a.y;
        let len = dx.hypot(dy);
        if len > 0.0 && len.is_finite() {
            let mx = a.x + 0.5 * dx;
            let my = a.y + 0.5 * dy;
            acc.add(mx, my, len);
        }
    };
    for pair in coords.windows(2) {
        add_seg(acc, &pair[0], &pair[1]);
    }
    if closed {
        add_seg(acc, &coords[coords.len() - 1], &coords[0]);
    }
}

fn ring_area_centroid_indexed(
    m: usize,
    get: impl Fn(usize) -> (f64, f64),
) -> Option<(f64, f64, f64)> {
    if m < 3 {
        return None;
    }
    let (x0, y0) = get(0);
    let mut twice_area = 0.0;
    let mut cx_acc = 0.0;
    let mut cy_acc = 0.0;
    let mut scale = 0.0;
    for i in 0..m {
        let (ax, ay) = get(i);
        let (bx, by) = get((i + 1) % m);
        let (xi, yi) = (ax - x0, ay - y0);
        let (xj, yj) = (bx - x0, by - y0);
        let cross = xi * yj - xj * yi;
        twice_area += cross;
        cx_acc += (xi + xj) * cross;
        cy_acc += (yi + yj) * cross;
        scale += xi.abs() * yj.abs() + xj.abs() * yi.abs();
    }
    if !twice_area.is_finite() || twice_area.abs() <= 8.0 * f64::EPSILON * scale {
        return None;
    }
    let area = 0.5 * twice_area.abs();
    let cx = x0 + cx_acc / (3.0 * twice_area);
    let cy = y0 + cy_acc / (3.0 * twice_area);
    if area.is_finite() && area > 0.0 && cx.is_finite() && cy.is_finite() {
        Some((cx, cy, area))
    } else {
        None
    }
}

/// Area-weighted centroid and unsigned area `(cx, cy, area)` of a single ring
/// (open or closed). Translates vertices relative to the first finite vertex
/// before computing the shoelace sum to preserve precision on large projected
/// coordinates.
fn ring_area_centroid(coords: &[Coord]) -> Option<(f64, f64, f64)> {
    if coords.len() < 3 {
        return None;
    }
    if coords.iter().all(is_finite_coord) {
        ring_area_centroid_indexed(coords.len(), |i| (coords[i].x, coords[i].y))
    } else {
        let finite: Vec<(f64, f64)> = coords
            .iter()
            .filter(|c| is_finite_coord(c))
            .map(|c| (c.x, c.y))
            .collect();
        ring_area_centroid_indexed(finite.len(), |i| finite[i])
    }
}

/// Area-weighted centroid and net area `(cx, cy, net_area)` of a polygon with
/// interior holes subtracted regardless of ring winding order.
fn polygon_area_centroid(exterior: &Ring, interiors: &[Ring]) -> Option<(f64, f64, f64)> {
    let (ex, ey, ea) = ring_area_centroid(exterior.coords())?;
    let mut net_area = ea;
    let mut wx = 0.0;
    let mut wy = 0.0;
    for hole in interiors {
        if let Some((hx, hy, ha)) = ring_area_centroid(hole.coords()) {
            net_area -= ha;
            wx -= ha * (hx - ex);
            wy -= ha * (hy - ey);
        }
    }
    if !net_area.is_finite() || net_area <= 1e-12 * ea {
        return None;
    }
    let cx = ex + wx / net_area;
    let cy = ey + wy / net_area;
    if cx.is_finite() && cy.is_finite() {
        Some((cx, cy, net_area))
    } else {
        None
    }
}

fn accumulate_geometry(
    geom: &Geometry,
    areal: &mut WeightedAcc,
    linear: &mut WeightedAcc,
    puntal: &mut WeightedAcc,
) {
    match geom {
        Geometry::Point(c) => {
            if is_finite_coord(c) {
                puntal.add(c.x, c.y, 1.0);
            }
        }
        Geometry::MultiPoint(cs) => {
            for c in cs {
                if is_finite_coord(c) {
                    puntal.add(c.x, c.y, 1.0);
                }
            }
        }
        Geometry::LineString(cs) => {
            let mut seg = WeightedAcc::default();
            accumulate_line_segments(&mut seg, cs, false);
            if let Some((cx, cy, len)) = seg.finish() {
                linear.add(cx, cy, len);
            } else if let Some((cx, cy)) = coord_mean_iter(cs.iter()) {
                puntal.add(cx, cy, 1.0);
            }
        }
        Geometry::MultiLineString(ls) => {
            let mut seg = WeightedAcc::default();
            for l in ls {
                accumulate_line_segments(&mut seg, l, false);
            }
            if let Some((cx, cy, len)) = seg.finish() {
                linear.add(cx, cy, len);
            } else if let Some((cx, cy)) = coord_mean_iter(ls.iter().flat_map(|l| l.iter())) {
                puntal.add(cx, cy, 1.0);
            }
        }
        Geometry::Polygon {
            exterior,
            interiors,
        } => {
            if let Some((cx, cy, area)) = polygon_area_centroid(exterior, interiors) {
                areal.add(cx, cy, area);
            } else {
                let mut seg = WeightedAcc::default();
                accumulate_line_segments(&mut seg, exterior.coords(), true);
                if let Some((cx, cy, len)) = seg.finish() {
                    linear.add(cx, cy, len);
                } else if let Some((cx, cy)) = coord_mean_iter(exterior.coords().iter())
                    .or_else(|| coord_mean_iter(interiors.iter().flat_map(|r| r.coords().iter())))
                {
                    puntal.add(cx, cy, 1.0);
                }
            }
        }
        Geometry::MultiPolygon(parts) => {
            let mut area_acc = WeightedAcc::default();
            for (ext, holes) in parts {
                if let Some((cx, cy, area)) = polygon_area_centroid(ext, holes) {
                    area_acc.add(cx, cy, area);
                }
            }
            if let Some((cx, cy, area)) = area_acc.finish() {
                areal.add(cx, cy, area);
            } else {
                let mut seg = WeightedAcc::default();
                for (ext, _) in parts {
                    accumulate_line_segments(&mut seg, ext.coords(), true);
                }
                if let Some((cx, cy, len)) = seg.finish() {
                    linear.add(cx, cy, len);
                } else if let Some((cx, cy)) = coord_mean_iter(
                    parts.iter().flat_map(|(ext, _)| ext.coords().iter()),
                )
                .or_else(|| {
                    coord_mean_iter(
                        parts
                            .iter()
                            .flat_map(|(_, holes)| holes.iter())
                            .flat_map(|r| r.coords().iter()),
                    )
                }) {
                    puntal.add(cx, cy, 1.0);
                }
            }
        }
        Geometry::GeometryCollection(gs) => {
            for g in gs {
                accumulate_geometry(g, areal, linear, puntal);
            }
        }
    }
}

/// Geometric centroid of any geometry:
/// - `Point`: coordinates if finite.
/// - `MultiPoint`: coordinate mean of finite vertices.
/// - `LineString` / `MultiLineString`: length-weighted centroid across finite
///   segments, falling back to coordinate mean when total length is zero.
/// - `Polygon` / `MultiPolygon`: area-weighted centroid with interior holes
///   subtracted regardless of winding order, falling back to exterior edge
///   length-weighted centroid and then finite vertex mean for degenerate
///   zero-area polygons.
/// - `GeometryCollection`: OGC dimension precedence (areal, then linear, then
///   puntal/fallback).
pub fn geometry_centroid(geom: &Geometry) -> Option<(f64, f64)> {
    let mut areal = WeightedAcc::default();
    let mut linear = WeightedAcc::default();
    let mut puntal = WeightedAcc::default();
    accumulate_geometry(geom, &mut areal, &mut linear, &mut puntal);
    areal
        .finish()
        .or_else(|| linear.finish())
        .or_else(|| puntal.finish())
        .map(|(x, y, _)| (x, y))
}

/// Extracts working points along with their source feature indices in `layer`.
/// With `field`, each feature becomes a weighted point at its centroid (no
/// aggregation happens later); without it, every feature is a unit incident to
/// be aggregated.
pub fn extract_points_indexed(
    layer: &Layer,
    field: Option<&str>,
) -> Result<(Vec<(usize, Pt)>, usize), ToolError> {
    let fidx = match field {
        Some(f) => Some(
            layer
                .schema
                .field_index(f)
                .ok_or_else(|| ToolError::Validation(format!("analysis_field '{f}' not found")))?,
        ),
        None => None,
    };
    let mut pts = Vec::new();
    let mut skipped = 0usize;
    for (fi, feat) in layer.iter().enumerate() {
        let Some((x, y)) = feat.geometry.as_ref().and_then(geometry_centroid) else {
            skipped += 1;
            continue;
        };
        let val = match fidx {
            Some(i) => match feat.attributes.get(i).and_then(|v| v.as_f64()) {
                Some(v) if v.is_finite() => v,
                _ => {
                    skipped += 1;
                    continue;
                }
            },
            None => 1.0,
        };
        pts.push((fi, Pt { x, y, val }));
    }
    Ok((pts, skipped))
}

/// Extracts working points from a layer. With `field`, each feature becomes a
/// weighted point at its centroid (no aggregation happens later); without it,
/// every feature is a unit incident to be aggregated.
#[cfg(test)]
pub fn extract_points(layer: &Layer, field: Option<&str>) -> Result<(Vec<Pt>, usize), ToolError> {
    let (indexed, skipped) = extract_points_indexed(layer, field)?;
    Ok((indexed.into_iter().map(|(_, p)| p).collect(), skipped))
}

fn is_areal(geom: &Geometry) -> bool {
    match geom {
        Geometry::Polygon { .. } | Geometry::MultiPolygon(_) => true,
        Geometry::GeometryCollection(gs) => gs.iter().any(is_areal),
        _ => false,
    }
}

fn points_extent(pts: &[Pt]) -> Option<(f64, f64, f64, f64)> {
    let (mut xmin, mut ymin, mut xmax, mut ymax) = (
        f64::INFINITY,
        f64::INFINITY,
        f64::NEG_INFINITY,
        f64::NEG_INFINITY,
    );
    let mut any = false;
    for p in pts {
        if p.x.is_finite() && p.y.is_finite() {
            xmin = xmin.min(p.x);
            xmax = xmax.max(p.x);
            ymin = ymin.min(p.y);
            ymax = ymax.max(p.y);
            any = true;
        }
    }
    if any {
        Some((xmin, ymin, xmax, ymax))
    } else {
        None
    }
}

fn areal_extent(layer: &Layer) -> Option<(f64, f64, f64, f64)> {
    let (mut xmin, mut ymin, mut xmax, mut ymax) = (
        f64::INFINITY,
        f64::INFINITY,
        f64::NEG_INFINITY,
        f64::NEG_INFINITY,
    );
    let mut any = false;
    for feat in layer.iter() {
        let Some(geom) = feat.geometry.as_ref() else {
            continue;
        };
        if !is_areal(geom) {
            continue;
        }
        let Some(bb) = geom.bbox() else {
            continue;
        };
        if bb.min_x.is_finite()
            && bb.min_y.is_finite()
            && bb.max_x.is_finite()
            && bb.max_y.is_finite()
        {
            xmin = xmin.min(bb.min_x);
            ymin = ymin.min(bb.min_y);
            xmax = xmax.max(bb.max_x);
            ymax = ymax.max(bb.max_y);
            any = true;
        }
    }
    if any {
        Some((xmin, ymin, xmax, ymax))
    } else {
        None
    }
}

struct PolygonIndex<'a> {
    geoms: Vec<&'a Geometry>,
    tree: RTree<IndexedFeature>,
    extent: (f64, f64, f64, f64),
}

impl<'a> PolygonIndex<'a> {
    fn build(layer: &'a Layer, param_name: &str) -> Result<Self, ToolError> {
        let mut geoms = Vec::new();
        let mut entries = Vec::new();
        let (mut xmin, mut ymin, mut xmax, mut ymax) = (
            f64::INFINITY,
            f64::INFINITY,
            f64::NEG_INFINITY,
            f64::NEG_INFINITY,
        );
        for feat in layer.iter() {
            let Some(geom) = feat.geometry.as_ref() else {
                continue;
            };
            if !is_areal(geom) {
                continue;
            }
            let Some(bb) = geom.bbox() else {
                continue;
            };
            let (b_min_x, b_min_y, b_max_x, b_max_y) = (bb.min_x, bb.min_y, bb.max_x, bb.max_y);
            let Some(envelope) = bbox_to_aabb(bb) else {
                continue;
            };
            xmin = xmin.min(b_min_x);
            ymin = ymin.min(b_min_y);
            xmax = xmax.max(b_max_x);
            ymax = ymax.max(b_max_y);
            let index = geoms.len();
            geoms.push(geom);
            entries.push(IndexedFeature { index, envelope });
        }
        if geoms.is_empty() {
            return Err(ToolError::Execution(format!(
                "'{param_name}' contains no valid polygon features"
            )));
        }
        Ok(Self {
            geoms,
            tree: RTree::bulk_load(entries),
            extent: (xmin, ymin, xmax, ymax),
        })
    }

    fn contains(&self, x: f64, y: f64) -> bool {
        self.tree
            .locate_in_envelope_intersecting(AABB::from_point([x, y]))
            .any(|item| geometry_contains_point(self.geoms[item.index], x, y))
    }
}

/// Flat-topped axial/cube rounding from world coordinates `(x, y)` to hex `(q, r_ax)`.
fn point_to_hex(x: f64, y: f64, x0: f64, y0: f64, r: f64) -> (i64, i64) {
    let h = r * 3.0_f64.sqrt();
    let dx = x - x0;
    let dy = y - y0;
    let qf = (2.0 / 3.0) * dx / r;
    let rf = dy / h - 0.5 * qf;
    let sf = -qf - rf;

    let mut rq = qf.round();
    let mut rr = rf.round();
    let rs = sf.round();

    let q_diff = (rq - qf).abs();
    let r_diff = (rr - rf).abs();
    let s_diff = (rs - sf).abs();

    if q_diff > r_diff && q_diff > s_diff {
        rq = -rr - rs;
    } else if r_diff > s_diff {
        rr = -rq - rs;
    }
    (rq as i64, rr as i64)
}

fn hex_polygon(cx: f64, cy: f64, r: f64, h: f64) -> Geometry {
    let half_r = 0.5 * r;
    let half_h = 0.5 * h;
    Geometry::polygon(
        vec![
            Coord::xy(cx + r, cy),
            Coord::xy(cx + half_r, cy + half_h),
            Coord::xy(cx - half_r, cy + half_h),
            Coord::xy(cx - r, cy),
            Coord::xy(cx - half_r, cy - half_h),
            Coord::xy(cx + half_r, cy - half_h),
        ],
        vec![],
    )
}

/// Aggregates unit incidents into spatial cells (fishnet squares, flat-topped
/// hexagons, user-supplied polygons, or snapped points).
///
/// Returns `(cells, cells_outside_study_area)`.
pub fn aggregate_cells(
    pts: &[Pt],
    mode: Aggregation,
    cell: f64,
    bounding_polys: Option<&Layer>,
    agg_polys: Option<&Layer>,
) -> Result<(Vec<AggregatedCell>, usize), ToolError> {
    let cell = cell.max(1e-9);
    match mode {
        Aggregation::Snap => {
            let Some((xmin, ymin, _, _)) = points_extent(pts) else {
                return Ok((Vec::new(), 0));
            };
            // Merge points sharing a snap cell; weighted point at their mean.
            let mut acc: BTreeMap<(i64, i64), (f64, f64, f64, usize)> = BTreeMap::new();
            for p in pts {
                let key = (
                    ((p.x - xmin) / cell).floor() as i64,
                    ((p.y - ymin) / cell).floor() as i64,
                );
                let e = acc.entry(key).or_insert((0.0, 0.0, 0.0, 0));
                e.0 += p.x;
                e.1 += p.y;
                e.2 += p.val;
                e.3 += 1;
            }
            let cells = acc
                .values()
                .map(|&(sx, sy, sum_val, count)| {
                    let n = count as f64;
                    AggregatedCell {
                        pt: Pt {
                            x: sx / n,
                            y: sy / n,
                            val: sum_val,
                        },
                        polygon: None,
                        source_idx: None,
                    }
                })
                .collect();
            Ok((cells, 0))
        }
        Aggregation::Fishnet => {
            let bounding_index = match bounding_polys {
                Some(layer) => Some(PolygonIndex::build(layer, "bounding_polygons")?),
                None => None,
            };
            let (xmin, ymin, xmax, ymax) = match &bounding_index {
                Some(idx) => idx.extent,
                None => match points_extent(pts) {
                    Some(ext) => ext,
                    None => return Ok((Vec::new(), 0)),
                },
            };

            let cols_f = ((xmax - xmin) / cell).ceil().max(1.0);
            let rows_f = ((ymax - ymin) / cell).ceil().max(1.0);
            if !cols_f.is_finite() || !rows_f.is_finite() || cols_f * rows_f > MAX_GRID_CELLS as f64
            {
                return Err(ToolError::Validation(format!(
                    "fishnet grid exceeds maximum allowed size ({MAX_GRID_CELLS} cells); provide a larger 'cell_size'"
                )));
            }
            let cols = cols_f as usize;
            let rows = rows_f as usize;
            let total = rows.saturating_mul(cols);
            if total > MAX_GRID_CELLS {
                return Err(ToolError::Validation(format!(
                    "fishnet grid exceeds maximum allowed size ({MAX_GRID_CELLS} cells); provide a larger 'cell_size'"
                )));
            }

            let mut kept = vec![true; total];
            let mut cells_outside = 0usize;
            if let Some(ref idx) = bounding_index {
                for r in 0..rows {
                    let cy = ymin + (r as f64 + 0.5) * cell;
                    for c in 0..cols {
                        let cx = xmin + (c as f64 + 0.5) * cell;
                        if !idx.contains(cx, cy) {
                            kept[r * cols + c] = false;
                            cells_outside += 1;
                        }
                    }
                }
            }

            let mut counts = vec![0.0f64; total];
            for p in pts {
                if p.x < xmin || p.x > xmax || p.y < ymin || p.y > ymax {
                    continue;
                }
                let c = (((p.x - xmin) / cell).floor() as usize).min(cols - 1);
                let r = (((p.y - ymin) / cell).floor() as usize).min(rows - 1);
                let idx = r * cols + c;
                if kept[idx] {
                    counts[idx] += p.val;
                }
            }

            let mut out = Vec::with_capacity(total - cells_outside);
            for r in 0..rows {
                let y0 = ymin + (r as f64) * cell;
                let y1 = y0 + cell;
                let cy = ymin + (r as f64 + 0.5) * cell;
                for c in 0..cols {
                    let idx = r * cols + c;
                    if !kept[idx] {
                        continue;
                    }
                    let x0 = xmin + (c as f64) * cell;
                    let x1 = x0 + cell;
                    let cx = xmin + (c as f64 + 0.5) * cell;
                    out.push(AggregatedCell {
                        pt: Pt {
                            x: cx,
                            y: cy,
                            val: counts[idx],
                        },
                        polygon: Some(Geometry::polygon(
                            vec![
                                Coord::xy(x0, y0),
                                Coord::xy(x1, y0),
                                Coord::xy(x1, y1),
                                Coord::xy(x0, y1),
                            ],
                            vec![],
                        )),
                        source_idx: None,
                    });
                }
            }
            Ok((out, cells_outside))
        }
        Aggregation::Hexagon => {
            let bounding_index = match bounding_polys {
                Some(layer) => Some(PolygonIndex::build(layer, "bounding_polygons")?),
                None => None,
            };
            let (xmin, ymin, xmax, ymax) = match &bounding_index {
                Some(idx) => idx.extent,
                None => match points_extent(pts) {
                    Some(ext) => ext,
                    None => return Ok((Vec::new(), 0)),
                },
            };

            let h = cell;
            let r = h / 3.0_f64.sqrt();
            let width = xmax - xmin;
            let height = ymax - ymin;

            let q_span = width / (1.5 * r) + 3.0;
            let r_span = height / h + 3.0;
            if !q_span.is_finite()
                || !r_span.is_finite()
                || q_span * r_span > (MAX_GRID_CELLS as f64) * 2.0
            {
                return Err(ToolError::Validation(format!(
                    "hexagon grid exceeds maximum allowed size ({MAX_GRID_CELLS} cells); provide a larger 'cell_size'"
                )));
            }

            let q_min = ((-r) / (1.5 * r)).floor() as i64 - 1;
            let q_max = ((width + r) / (1.5 * r)).ceil() as i64 + 1;
            let half_h = 0.5 * h;

            let mut cells_map: BTreeMap<(i64, i64), f64> = BTreeMap::new();
            let mut cells_outside = 0usize;
            let mut total_candidates = 0usize;

            for q in q_min..=q_max {
                let dx = r * 1.5 * (q as f64);
                if dx + r < 0.0 || dx - r > width {
                    continue;
                }
                let q_half = 0.5 * (q as f64);
                let r_min = (-q_half - 0.5).floor() as i64 - 1;
                let r_max = (height / h - q_half + 0.5).ceil() as i64 + 1;
                for r_ax in r_min..=r_max {
                    let dy = h * (r_ax as f64 + q_half);
                    if dy + half_h < 0.0 || dy - half_h > height {
                        continue;
                    }
                    total_candidates += 1;
                    if total_candidates > MAX_GRID_CELLS {
                        return Err(ToolError::Validation(format!(
                            "hexagon grid exceeds maximum allowed size ({MAX_GRID_CELLS} cells); provide a larger 'cell_size'"
                        )));
                    }
                    let cx = xmin + dx;
                    let cy = ymin + dy;
                    if let Some(ref idx) = bounding_index {
                        if idx.contains(cx, cy) {
                            cells_map.insert((q, r_ax), 0.0);
                        } else {
                            cells_outside += 1;
                        }
                    } else {
                        cells_map.insert((q, r_ax), 0.0);
                    }
                }
            }

            for p in pts {
                let key = point_to_hex(p.x, p.y, xmin, ymin, r);
                if bounding_index.is_some() {
                    if let Some(v) = cells_map.get_mut(&key) {
                        *v += p.val;
                    }
                } else {
                    *cells_map.entry(key).or_insert(0.0) += p.val;
                }
            }

            let mut out = Vec::with_capacity(cells_map.len());
            for ((q, r_ax), val) in cells_map {
                let cx = xmin + r * 1.5 * (q as f64);
                let cy = ymin + h * (r_ax as f64 + 0.5 * (q as f64));
                out.push(AggregatedCell {
                    pt: Pt { x: cx, y: cy, val },
                    polygon: Some(hex_polygon(cx, cy, r, h)),
                    source_idx: None,
                });
            }
            Ok((out, cells_outside))
        }
        Aggregation::Polygons => {
            let Some(poly_layer) = agg_polys else {
                return Err(ToolError::Validation(
                    "'aggregation=polygons' requires 'aggregation_polygons'".to_string(),
                ));
            };
            let mut polys: Vec<(usize, &Geometry, f64, f64)> = Vec::new();
            let mut entries = Vec::new();
            for (fi, feat) in poly_layer.iter().enumerate() {
                let Some(geom) = feat.geometry.as_ref() else {
                    continue;
                };
                if !is_areal(geom) {
                    continue;
                }
                let Some(bb) = geom.bbox() else {
                    continue;
                };
                let Some(envelope) = bbox_to_aabb(bb) else {
                    continue;
                };
                let Some((cx, cy)) = geometry_centroid(geom) else {
                    continue;
                };
                let index = polys.len();
                polys.push((fi, geom, cx, cy));
                entries.push(IndexedFeature { index, envelope });
            }
            if polys.is_empty() {
                return Err(ToolError::Execution(
                    "'aggregation_polygons' contains no valid polygon features".to_string(),
                ));
            }
            let tree = RTree::bulk_load(entries);
            let mut counts = vec![0.0f64; polys.len()];
            for p in pts {
                let mut best: Option<usize> = None;
                for item in tree.locate_in_envelope_intersecting(AABB::from_point([p.x, p.y])) {
                    if best.is_some_and(|b| item.index >= b) {
                        continue;
                    }
                    if geometry_contains_point(polys[item.index].1, p.x, p.y) {
                        best = Some(item.index);
                    }
                }
                if let Some(idx) = best {
                    counts[idx] += p.val;
                }
            }
            let out = polys
                .into_iter()
                .enumerate()
                .map(|(i, (fi, geom, cx, cy))| AggregatedCell {
                    pt: Pt {
                        x: cx,
                        y: cy,
                        val: counts[i],
                    },
                    polygon: Some(geom.clone()),
                    source_idx: Some(fi),
                })
                .collect();
            Ok((out, 0))
        }
    }
}

/// Aggregates unit incidents into weighted points. `cell` is the grid/snap size.
/// Fishnet/hexagon keep every cell in the extent (zeros included); snap keeps
/// only occupied locations.
#[cfg(test)]
pub fn aggregate(pts: &[Pt], mode: Aggregation, cell: f64) -> Vec<Pt> {
    aggregate_cells(pts, mode, cell, None, None)
        .map(|(cells, _)| cells.into_iter().map(|c| c.pt).collect())
        .unwrap_or_default()
}

/// Default aggregation cell size: the extent's longer side / 30 (~900 cells).
/// Uses `bounding_polys` areal extent when supplied, falling back to `pts`.
pub fn default_cell_size_for_extent(pts: &[Pt], bounding_polys: Option<&Layer>) -> f64 {
    let ext = bounding_polys
        .and_then(areal_extent)
        .or_else(|| points_extent(pts));
    match ext {
        Some((xmin, ymin, xmax, ymax)) => ((xmax - xmin).max(ymax - ymin) / 30.0).max(1e-6),
        None => 1e-6,
    }
}

/// Default aggregation cell size: the extent's longer side / 30 (~900 cells).
pub fn default_cell_size(pts: &[Pt]) -> f64 {
    default_cell_size_for_extent(pts, None)
}

fn dist2(a: &Pt, b: &Pt) -> f64 {
    let dx = a.x - b.x;
    let dy = a.y - b.y;
    dx * dx + dy * dy
}

/// Distance guaranteeing every feature has at least one neighbor: the maximum,
/// over features, of the nearest-neighbor distance.
pub fn min_neighbor_distance(pts: &[Pt]) -> f64 {
    let n = pts.len();
    let mut maxnn = 0.0f64;
    for i in 0..n {
        let mut nn = f64::INFINITY;
        for j in 0..n {
            if i != j {
                nn = nn.min(dist2(&pts[i], &pts[j]));
            }
        }
        if nn.is_finite() {
            maxnn = maxnn.max(nn);
        }
    }
    maxnn.sqrt()
}

type IndexedPt = GeomWithData<[f64; 2], usize>;

fn build_pt_tree(pts: &[Pt]) -> RTree<IndexedPt> {
    RTree::bulk_load(
        pts.iter()
            .enumerate()
            .filter(|(_, p)| p.x.is_finite() && p.y.is_finite())
            .map(|(i, p)| IndexedPt::new([p.x, p.y], i))
            .collect(),
    )
}

/// Automatic analysis distance band. Scans candidate bands from the
/// one-neighbor-guarantee distance upward and returns the one maximizing the
/// global Getis-Ord General G z-score (peak clustering intensity), falling back
/// to the guarantee distance when no peak is finite.
pub fn auto_distance_band(pts: &[Pt]) -> f64 {
    let base = min_neighbor_distance(pts);
    if !(base.is_finite() && base > 0.0) {
        return 1.0;
    }
    let tree = build_pt_tree(pts);
    let mut best_band = base;
    let mut best_z = f64::NEG_INFINITY;
    for k in 0..8 {
        let band = base * (1.0 + 0.35 * k as f64);
        let z = global_g_z(pts, &tree, band);
        if z.is_finite() && z > best_z {
            best_z = z;
            best_band = band;
        }
    }
    best_band
}

/// Global Getis-Ord General G z-score at a distance band (used for band scan).
fn global_g_z(pts: &[Pt], tree: &RTree<IndexedPt>, band: f64) -> f64 {
    let n = pts.len();
    if n < 3 || !band.is_finite() || band < 0.0 {
        return f64::NAN;
    }
    let b2 = band * band;
    let mut wsum = 0.0f64;
    let mut num = 0.0f64;
    for (i, pi) in pts.iter().enumerate() {
        if !(pi.x.is_finite() && pi.y.is_finite()) {
            continue;
        }
        let xi = pi.val;
        for nb in tree.locate_within_distance([pi.x, pi.y], b2) {
            let j = nb.data;
            if j != i && dist2(pi, &pts[j]) <= b2 {
                wsum += 1.0;
                num += xi * pts[j].val;
            }
        }
    }
    if wsum == 0.0 {
        return f64::NAN;
    }
    let s1: f64 = pts.iter().map(|p| p.val).sum();
    let s2: f64 = pts.iter().map(|p| p.val * p.val).sum();
    let denom: f64 = pts.iter().map(|p| p.val * (s1 - p.val)).sum();
    if denom == 0.0 {
        return f64::NAN;
    }
    let g = num / denom;
    // Expectation and variance under randomization (Getis & Ord 1992).
    let nn = n as f64;
    let eg = wsum / (nn * (nn - 1.0));
    let d2 = s1 * s1 - s2; // Σ_{i≠j} xi xj denominator scale
    if d2 == 0.0 {
        return f64::NAN;
    }
    // Variance approximation via the normal form; use a simplified moment.
    let m2 = s2 / nn - (s1 / nn) * (s1 / nn);
    if m2 <= 0.0 {
        return f64::NAN;
    }
    // Standardized clustering: (G - EG) scaled by its sampling spread. Use the
    // second-moment based approximation adequate for band ranking.
    let var_g = eg * (1.0 - eg) / wsum.max(1.0);
    if var_g <= 0.0 {
        return f64::NAN;
    }
    (g - eg) / var_g.sqrt()
}

/// Local Getis-Ord Gi\* result: z-score, two-sided p-value, and neighbor count
/// (self included, so always >= 1).
#[derive(Clone, Copy, Debug)]
pub struct GiStarResult {
    pub z: f64,
    pub p: f64,
    pub n_neighbors: usize,
}

/// Getis-Ord Gi\* for every feature at `band`.
pub fn getis_gi_star(pts: &[Pt], band: f64) -> Vec<GiStarResult> {
    let n = pts.len();
    let x: Vec<f64> = pts.iter().map(|p| p.val).collect();
    let nn = n as f64;
    let xbar = x.iter().sum::<f64>() / nn;
    let s = (x.iter().map(|v| v * v).sum::<f64>() / nn - xbar * xbar)
        .max(0.0)
        .sqrt();
    let b2 = band * band;
    let mut out = Vec::with_capacity(n);
    for i in 0..n {
        // Gi* includes the focal feature (w_ii = 1).
        let mut wsum = 1.0;
        let mut wx = x[i];
        let mut n_neighbors = 1usize;
        for j in 0..n {
            if i != j && dist2(&pts[i], &pts[j]) <= b2 {
                wsum += 1.0;
                wx += x[j];
                n_neighbors += 1;
            }
        }
        if s <= 0.0 {
            out.push(GiStarResult {
                z: 0.0,
                p: 1.0,
                n_neighbors,
            });
            continue;
        }
        let denom = s * (((nn * wsum - wsum * wsum) / (nn - 1.0)).max(0.0)).sqrt();
        if denom <= 0.0 {
            out.push(GiStarResult {
                z: 0.0,
                p: 1.0,
                n_neighbors,
            });
            continue;
        }
        let z = (wx - xbar * wsum) / denom;
        out.push(GiStarResult {
            z,
            p: two_sided_p(z),
            n_neighbors,
        });
    }
    out
}

/// Local result: Moran's I_i, z-score, two-sided p, neighbor count (excluding
/// self), and the sign of (x_i - mean).
#[derive(Clone, Copy, Debug)]
pub struct LocalMoran {
    pub i: f64,
    pub z: f64,
    pub p: f64,
    pub n_neighbors: usize,
    pub high: bool,
}

/// Anselin Local Moran's I for every feature at `band` (binary weights).
pub fn local_moran(pts: &[Pt], band: f64) -> Vec<LocalMoran> {
    let n = pts.len();
    let nn = n as f64;
    let x: Vec<f64> = pts.iter().map(|p| p.val).collect();
    let mean = x.iter().sum::<f64>() / nn;
    let z: Vec<f64> = x.iter().map(|v| v - mean).collect();
    let m2 = z.iter().map(|v| v * v).sum::<f64>() / nn;
    let m4 = z.iter().map(|v| v.powi(4)).sum::<f64>() / nn;
    let b2 = if m2 > 0.0 { m4 / (m2 * m2) } else { f64::NAN };
    let band2 = band * band;
    let mut out = Vec::with_capacity(n);
    for i in 0..n {
        let mut wi = 0.0f64;
        let mut lag = 0.0f64;
        let mut n_neighbors = 0usize;
        for j in 0..n {
            if i != j && dist2(&pts[i], &pts[j]) <= band2 {
                wi += 1.0;
                lag += z[j];
                n_neighbors += 1;
            }
        }
        if m2 <= 0.0 || wi == 0.0 || !(b2.is_finite()) || n < 4 {
            out.push(LocalMoran {
                i: 0.0,
                z: 0.0,
                p: 1.0,
                n_neighbors,
                high: z[i] >= 0.0,
            });
            continue;
        }
        let ii = (z[i] / m2) * lag;
        let ei = -wi / (nn - 1.0);
        let wi2 = wi; // Σ w_ij² for binary weights
        let wikh = wi * wi - wi2; // Σ_{k≠h} w_ik w_ih
        let var = wi2 * (nn - b2) / (nn - 1.0) + wikh * (2.0 * b2 - nn) / ((nn - 1.0) * (nn - 2.0))
            - ei * ei;
        if !(var.is_finite()) || var <= 0.0 {
            out.push(LocalMoran {
                i: ii,
                z: 0.0,
                p: 1.0,
                n_neighbors,
                high: z[i] >= 0.0,
            });
            continue;
        }
        let zi = (ii - ei) / var.sqrt();
        out.push(LocalMoran {
            i: ii,
            z: zi,
            p: two_sided_p(zi),
            n_neighbors,
            high: z[i] >= 0.0,
        });
    }
    out
}

/// Standard normal CDF (Zelen & Severo rational approximation).
pub fn norm_cdf(z: f64) -> f64 {
    if !z.is_finite() {
        return if z > 0.0 { 1.0 } else { 0.0 };
    }
    let t = 1.0 / (1.0 + 0.2316419 * z.abs());
    let d = 0.398942280401433 * (-z * z / 2.0).exp();
    let p = d
        * t
        * (0.319381530
            + t * (-0.356563782 + t * (1.781477937 + t * (-1.821255978 + t * 1.330274429))));
    if z >= 0.0 {
        1.0 - p
    } else {
        p
    }
}

fn two_sided_p(z: f64) -> f64 {
    2.0 * (1.0 - norm_cdf(z.abs()))
}

/// Benjamini-Hochberg: returns, for each input p-value, whether it is significant
/// at the given FDR level `alpha`.
pub fn bh_significant(pvals: &[f64], alpha: f64) -> Vec<bool> {
    let m = pvals.len();
    if m == 0 {
        return Vec::new();
    }
    let mut order: Vec<usize> = (0..m).collect();
    order.sort_by(|&a, &b| pvals[a].total_cmp(&pvals[b]));
    // Largest rank k (1-based) with p_(k) <= (k/m)*alpha.
    let mut kmax = 0usize;
    for (rank, &idx) in order.iter().enumerate() {
        let k = rank + 1;
        if pvals[idx] <= (k as f64 / m as f64) * alpha {
            kmax = k;
        }
    }
    let crit = if kmax == 0 {
        -1.0
    } else {
        pvals[order[kmax - 1]]
    };
    pvals.iter().map(|&p| p <= crit).collect()
}

/// FDR-corrected hot/cold-spot bin in [-3, 3]: sign from z, magnitude from the
/// strictest FDR level (0.01→3, 0.05→2, 0.10→1) the feature passes.
pub fn fdr_bins(pvals: &[f64], zs: &[f64]) -> Vec<i32> {
    let sig01 = bh_significant(pvals, 0.01);
    let sig05 = bh_significant(pvals, 0.05);
    let sig10 = bh_significant(pvals, 0.10);
    (0..pvals.len())
        .map(|i| {
            let mag = if sig01[i] {
                3
            } else if sig05[i] {
                2
            } else if sig10[i] {
                1
            } else {
                0
            };
            if mag == 0 {
                0
            } else if zs[i] >= 0.0 {
                mag
            } else {
                -mag
            }
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn snap_aggregation_averages_coordinates_by_point_count_not_weight() {
        let pts = vec![
            Pt {
                x: 10.0,
                y: 20.0,
                val: 5.0,
            },
            Pt {
                x: 10.4,
                y: 20.4,
                val: 15.0,
            },
        ];
        let out = aggregate(&pts, Aggregation::Snap, 1.0);
        assert_eq!(out.len(), 1);
        assert!(
            (out[0].x - 10.2).abs() < 1e-9,
            "expected x=10.2, got {}",
            out[0].x
        );
        assert!(
            (out[0].y - 20.2).abs() < 1e-9,
            "expected y=20.2, got {}",
            out[0].y
        );
        assert!(
            (out[0].val - 20.0).abs() < 1e-9,
            "expected val=20.0, got {}",
            out[0].val
        );
    }

    /// Dense O(n^2) reference implementation of global_g_z to verify exact
    /// numerical agreement with the R-tree path.
    fn dense_global_g_z_reference(pts: &[Pt], band: f64) -> f64 {
        let n = pts.len();
        if n < 3 {
            return f64::NAN;
        }
        let b2 = band * band;
        let mut w = vec![0.0f64; n * n];
        let mut wsum = 0.0f64;
        for i in 0..n {
            for j in 0..n {
                if i != j && dist2(&pts[i], &pts[j]) <= b2 {
                    w[i * n + j] = 1.0;
                    wsum += 1.0;
                }
            }
        }
        if wsum == 0.0 {
            return f64::NAN;
        }
        let x: Vec<f64> = pts.iter().map(|p| p.val).collect();
        let mut num = 0.0;
        let mut denom = 0.0;
        for i in 0..n {
            for j in 0..n {
                if i != j {
                    denom += x[i] * x[j];
                    num += w[i * n + j] * x[i] * x[j];
                }
            }
        }
        if denom == 0.0 {
            return f64::NAN;
        }
        let g = num / denom;
        let nn = n as f64;
        let eg = wsum / (nn * (nn - 1.0));
        let s1: f64 = x.iter().sum();
        let s2: f64 = x.iter().map(|v| v * v).sum();
        let d2 = s1 * s1 - s2;
        if d2 == 0.0 {
            return f64::NAN;
        }
        let m2 = s2 / nn - (s1 / nn) * (s1 / nn);
        if m2 <= 0.0 {
            return f64::NAN;
        }
        let var_g = eg * (1.0 - eg) / wsum.max(1.0);
        if var_g <= 0.0 {
            return f64::NAN;
        }
        (g - eg) / var_g.sqrt()
    }

    #[test]
    fn global_g_z_matches_dense_reference() {
        // Grid with exact boundary ties (distances 1.0, sqrt(2), 2.0) and a hotspot corner.
        let mut pts = Vec::new();
        for iy in 0..8 {
            for ix in 0..8 {
                let val = if ix < 3 && iy < 3 {
                    50.0 + (ix + iy) as f64
                } else {
                    2.0 + ((ix * 7 + iy * 13) % 5) as f64
                };
                pts.push(Pt {
                    x: ix as f64,
                    y: iy as f64,
                    val,
                });
            }
        }
        let tree = build_pt_tree(&pts);
        for band in [0.5, 1.0, 2.0_f64.sqrt(), 2.0, 3.5, 12.0] {
            let got = global_g_z(&pts, &tree, band);
            let want = dense_global_g_z_reference(&pts, band);
            if want.is_nan() {
                assert!(got.is_nan(), "band {band}: expected NaN, got {got}");
            } else {
                assert!(
                    (got - want).abs() < 1e-11,
                    "band {band}: got {got}, want {want}"
                );
            }
        }
        // Negative/mixed values and constant values.
        let mixed = vec![
            Pt {
                x: 0.0,
                y: 0.0,
                val: -2.0,
            },
            Pt {
                x: 1.0,
                y: 0.0,
                val: 2.0,
            },
            Pt {
                x: 2.0,
                y: 0.0,
                val: 5.0,
            },
            Pt {
                x: 3.0,
                y: 0.0,
                val: -1.0,
            },
        ];
        let mixed_tree = build_pt_tree(&mixed);
        let got = global_g_z(&mixed, &mixed_tree, 1.5);
        let want = dense_global_g_z_reference(&mixed, 1.5);
        assert!((got - want).abs() < 1e-12, "got {got}, want {want}");

        let constant = vec![
            Pt {
                x: 0.0,
                y: 0.0,
                val: 3.0,
            },
            Pt {
                x: 1.0,
                y: 0.0,
                val: 3.0,
            },
            Pt {
                x: 2.0,
                y: 0.0,
                val: 3.0,
            },
        ];
        let const_tree = build_pt_tree(&constant);
        assert!(global_g_z(&constant, &const_tree, 2.0).is_nan());
    }

    fn ring_of(pts: &[(f64, f64)]) -> Ring {
        Ring::new(pts.iter().map(|&(x, y)| Coord::xy(x, y)).collect())
    }

    #[test]
    fn geometry_centroid_l_shape_polygon() {
        // 80x80 km square minus upper-right 40x40 km corner.
        // Vertex mean of the 6 vertices is (40_000, 40_000); true area centroid is (100_000/3, 100_000/3).
        let open = Geometry::Polygon {
            exterior: ring_of(&[
                (0.0, 0.0),
                (80_000.0, 0.0),
                (80_000.0, 40_000.0),
                (40_000.0, 40_000.0),
                (40_000.0, 80_000.0),
                (0.0, 80_000.0),
            ]),
            interiors: vec![],
        };
        let (cx, cy) = geometry_centroid(&open).unwrap();
        let expected = 100_000.0 / 3.0;
        assert!((cx - expected).abs() < 1e-6, "got cx={cx}, want {expected}");
        assert!((cy - expected).abs() < 1e-6, "got cy={cy}, want {expected}");

        // Closed ring with CW winding should give the identical centroid.
        let closed_cw = Geometry::Polygon {
            exterior: ring_of(&[
                (0.0, 0.0),
                (0.0, 80_000.0),
                (40_000.0, 80_000.0),
                (40_000.0, 40_000.0),
                (80_000.0, 40_000.0),
                (80_000.0, 0.0),
                (0.0, 0.0),
            ]),
            interiors: vec![],
        };
        let (cx2, cy2) = geometry_centroid(&closed_cw).unwrap();
        assert!(
            (cx2 - expected).abs() < 1e-6,
            "got cx2={cx2}, want {expected}"
        );
        assert!(
            (cy2 - expected).abs() < 1e-6,
            "got cy2={cy2}, want {expected}"
        );
    }

    #[test]
    fn geometry_centroid_polygon_with_hole_winding_independent() {
        // Exterior: 10x10 square [0, 10] x [0, 10], area 100, centroid (5, 5).
        // Off-center hole: 4x4 square [6, 10] x [6, 10], area 16, centroid (8, 8).
        // Net area = 84; centroid = ((100*5 - 16*8)/84, (100*5 - 16*8)/84) = (31/7, 31/7).
        let ext = ring_of(&[
            (0.0, 0.0),
            (10.0, 0.0),
            (10.0, 10.0),
            (0.0, 10.0),
            (0.0, 0.0),
        ]);
        let hole_cw = ring_of(&[
            (6.0, 6.0),
            (6.0, 10.0),
            (10.0, 10.0),
            (10.0, 6.0),
            (6.0, 6.0),
        ]);
        let hole_ccw = ring_of(&[
            (6.0, 6.0),
            (10.0, 6.0),
            (10.0, 10.0),
            (6.0, 10.0),
            (6.0, 6.0),
        ]);

        let expected = 31.0 / 7.0;
        for hole in [hole_cw, hole_ccw] {
            let poly = Geometry::Polygon {
                exterior: ext.clone(),
                interiors: vec![hole],
            };
            let (cx, cy) = geometry_centroid(&poly).unwrap();
            assert!(
                (cx - expected).abs() < 1e-12,
                "got cx={cx}, want {expected}"
            );
            assert!(
                (cy - expected).abs() < 1e-12,
                "got cy={cy}, want {expected}"
            );
        }
    }

    #[test]
    fn geometry_centroid_multipolygon_area_weighted() {
        // 10x10 square at [0, 10] x [0, 10] (area 100, centroid (5, 5))
        // plus 2x2 square at [20, 22] x [0, 2] (area 4, centroid (21, 1)).
        // Combined: cx = (100*5 + 4*21)/104 = 584/104, cy = (100*5 + 4*1)/104 = 504/104.
        let mp = Geometry::MultiPolygon(vec![
            (
                ring_of(&[(0.0, 0.0), (10.0, 0.0), (10.0, 10.0), (0.0, 10.0)]),
                vec![],
            ),
            (
                ring_of(&[(20.0, 0.0), (22.0, 0.0), (22.0, 2.0), (20.0, 2.0)]),
                vec![],
            ),
        ]);
        let (cx, cy) = geometry_centroid(&mp).unwrap();
        let want_x = 584.0 / 104.0;
        let want_y = 504.0 / 104.0;
        assert!((cx - want_x).abs() < 1e-12, "got cx={cx}, want {want_x}");
        assert!((cy - want_y).abs() < 1e-12, "got cy={cy}, want {want_y}");
    }

    #[test]
    fn geometry_centroid_linestring_length_weighted() {
        // Segment [0, 10] on x-axis with many dense vertices in [0, 2] and one long segment [2, 10].
        // Vertex mean would be heavily pulled left (< 2.5); true length-weighted midpoint is (5.0, 0.0).
        let line = Geometry::LineString(vec![
            Coord::xy(0.0, 0.0),
            Coord::xy(0.2, 0.0),
            Coord::xy(0.4, 0.0),
            Coord::xy(0.6, 0.0),
            Coord::xy(0.8, 0.0),
            Coord::xy(1.0, 0.0),
            Coord::xy(1.5, 0.0),
            Coord::xy(2.0, 0.0),
            Coord::xy(10.0, 0.0),
        ]);
        let (cx, cy) = geometry_centroid(&line).unwrap();
        assert!((cx - 5.0).abs() < 1e-12, "got cx={cx}, want 5.0");
        assert!(cy.abs() < 1e-12, "got cy={cy}, want 0.0");

        // Zero-length linestring falls back to coordinate mean.
        let deg = Geometry::LineString(vec![Coord::xy(3.0, 4.0), Coord::xy(3.0, 4.0)]);
        assert_eq!(geometry_centroid(&deg), Some((3.0, 4.0)));
    }

    #[test]
    fn geometry_centroid_large_projected_coordinates_precision() {
        let ox = 500_000.0;
        let oy = 7_000_000.0;
        // 1x1 m L-shape offset by UTM-scale coordinates (500_000, 7_000_000).
        // L-shape is [0, 2] x [0, 2] minus [1, 2] x [1, 2], centroid offset is (5/6, 5/6).
        let poly = Geometry::Polygon {
            exterior: ring_of(&[
                (ox, oy),
                (ox + 2.0, oy),
                (ox + 2.0, oy + 1.0),
                (ox + 1.0, oy + 1.0),
                (ox + 1.0, oy + 2.0),
                (ox, oy + 2.0),
                (ox, oy),
            ]),
            interiors: vec![],
        };
        let (cx, cy) = geometry_centroid(&poly).unwrap();
        let want_x = ox + 5.0 / 6.0;
        let want_y = oy + 5.0 / 6.0;
        assert!((cx - want_x).abs() < 1e-9, "got cx={cx}, want {want_x}");
        assert!((cy - want_y).abs() < 1e-9, "got cy={cy}, want {want_y}");
    }

    #[test]
    fn geometry_centroid_empty_degenerate_and_collection() {
        assert_eq!(geometry_centroid(&Geometry::MultiPoint(vec![])), None);
        assert_eq!(geometry_centroid(&Geometry::LineString(vec![])), None);
        assert_eq!(geometry_centroid(&Geometry::MultiLineString(vec![])), None);
        assert_eq!(
            geometry_centroid(&Geometry::Polygon {
                exterior: Ring::new(vec![]),
                interiors: vec![],
            }),
            None
        );
        assert_eq!(geometry_centroid(&Geometry::MultiPolygon(vec![])), None);
        assert_eq!(
            geometry_centroid(&Geometry::GeometryCollection(vec![])),
            None
        );
        assert_eq!(
            geometry_centroid(&Geometry::Point(Coord::xy(f64::NAN, 1.0))),
            None
        );

        // Degenerate collinear polygon falls back to exterior edge length-weighted centroid.
        let collinear = Geometry::Polygon {
            exterior: ring_of(&[(0.0, 0.0), (2.0, 0.0), (10.0, 0.0), (0.0, 0.0)]),
            interiors: vec![],
        };
        let (cx, cy) = geometry_centroid(&collinear).unwrap();
        assert!((cx - 5.0).abs() < 1e-12, "got cx={cx}, want 5.0");
        assert!(cy.abs() < 1e-12, "got cy={cy}, want 0.0");

        // GeometryCollection OGC precedence: polygon beats line and point.
        let gc_areal = Geometry::GeometryCollection(vec![
            Geometry::Point(Coord::xy(1000.0, 1000.0)),
            Geometry::LineString(vec![Coord::xy(100.0, 0.0), Coord::xy(200.0, 0.0)]),
            Geometry::Polygon {
                exterior: ring_of(&[(0.0, 0.0), (10.0, 0.0), (10.0, 10.0), (0.0, 10.0)]),
                interiors: vec![],
            },
        ]);
        let (ax, ay) = geometry_centroid(&gc_areal).unwrap();
        assert!((ax - 5.0).abs() < 1e-12 && (ay - 5.0).abs() < 1e-12);

        // GeometryCollection OGC precedence: line beats point.
        let gc_linear = Geometry::GeometryCollection(vec![
            Geometry::Point(Coord::xy(1000.0, 1000.0)),
            Geometry::LineString(vec![Coord::xy(0.0, 0.0), Coord::xy(10.0, 0.0)]),
        ]);
        let (lx, ly) = geometry_centroid(&gc_linear).unwrap();
        assert!((lx - 5.0).abs() < 1e-12 && ly.abs() < 1e-12);
    }

    #[test]
    fn geometry_centroid_sliver_is_independent_of_start_vertex() {
        let a = (0.0, 0.0);
        let b = (10_000_000.0, 10_000_000.0);
        let c = (10_000_000.0, 10_000_000.000_001);
        let from_a = Geometry::Polygon {
            exterior: ring_of(&[a, b, c, a]),
            interiors: vec![],
        };
        let from_b = Geometry::Polygon {
            exterior: ring_of(&[b, c, a, b]),
            interiors: vec![],
        };
        let (ax, ay) = geometry_centroid(&from_a).unwrap();
        let (bx, by) = geometry_centroid(&from_b).unwrap();
        let want_x = (a.0 + b.0 + c.0) / 3.0;
        let want_y = (a.1 + b.1 + c.1) / 3.0;
        assert!((ax - want_x).abs() < 1e-3, "from_a x={ax}, want {want_x}");
        assert!((ay - want_y).abs() < 1e-3, "from_a y={ay}, want {want_y}");
        assert!((bx - want_x).abs() < 1e-3, "from_b x={bx}, want {want_x}");
        assert!((by - want_y).abs() < 1e-3, "from_b y={by}, want {want_y}");
    }

    #[test]
    fn extract_points_skips_null_nan_and_empty_geometry() {
        use wbvector::{FieldDef, FieldType, FieldValue, GeometryType};

        let mut layer = Layer::new("mixed").with_geom_type(GeometryType::Point);
        layer.add_field(FieldDef::new("v", FieldType::Float));
        layer
            .add_feature(
                Some(Geometry::point(1.0, 2.0)),
                &[("v", FieldValue::Float(10.0))],
            )
            .unwrap();
        layer
            .add_feature(Some(Geometry::point(3.0, 4.0)), &[("v", FieldValue::Null)])
            .unwrap();
        layer
            .add_feature(
                Some(Geometry::point(5.0, 6.0)),
                &[("v", FieldValue::Float(f64::NAN))],
            )
            .unwrap();
        layer
            .add_feature(None, &[("v", FieldValue::Float(20.0))])
            .unwrap();
        layer
            .add_feature(
                Some(Geometry::point(7.0, 8.0)),
                &[("v", FieldValue::Float(30.0))],
            )
            .unwrap();

        let (indexed, skipped) = extract_points_indexed(&layer, Some("v")).unwrap();
        assert_eq!(skipped, 3);
        assert_eq!(indexed.len(), 2);
        assert_eq!(indexed[0].0, 0);
        assert_eq!(indexed[1].0, 4);

        let (pts, skipped2) = extract_points(&layer, Some("v")).unwrap();
        assert_eq!(skipped2, 3);
        assert_eq!(pts.len(), 2);
    }

    #[test]
    fn point_to_hex_roundtrips_centers_and_rejects_runaway_grids() {
        let h = 250.0;
        let r = h / 3.0_f64.sqrt();
        let (x0, y0) = (500_000.0, 7_000_000.0);
        for q in -3..=5 {
            for r_ax in -3..=5 {
                let cx = x0 + r * 1.5 * (q as f64);
                let cy = y0 + h * (r_ax as f64 + 0.5 * (q as f64));
                assert_eq!(point_to_hex(cx, cy, x0, y0, r), (q, r_ax));
            }
        }

        let wide = vec![
            Pt {
                x: 0.0,
                y: 0.0,
                val: 1.0,
            },
            Pt {
                x: 100_000.0,
                y: 100_000.0,
                val: 1.0,
            },
        ];
        assert!(matches!(
            aggregate_cells(&wide, Aggregation::Fishnet, 1.0, None, None),
            Err(ToolError::Validation(_))
        ));
        assert!(matches!(
            aggregate_cells(&wide, Aggregation::Hexagon, 1.0, None, None),
            Err(ToolError::Validation(_))
        ));
    }
}
