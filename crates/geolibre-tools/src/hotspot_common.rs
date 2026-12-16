//! Shared machinery for the "optimized" spatial-statistics tools
//! (`optimized_hot_spot_analysis`, `optimized_outlier_analysis`): incident
//! extraction and aggregation, automatic distance-band selection, the Getis-Ord
//! Gi\* and Anselin Local Moran's I statistics with analytic z-scores, a standard
//! normal CDF, and Benjamini-Hochberg False Discovery Rate correction.
//!
//! Weights are binary within the analysis distance band. Gi\* includes the focal
//! feature in its own neighborhood (w_ii = 1); Local Moran excludes it
//! (w_ii = 0). Everything is deterministic — the p-values come from closed-form
//! variance formulas, not permutation — so results are stable in WASM without an
//! RNG.

use std::collections::BTreeMap;

use rstar::primitives::GeomWithData;
use rstar::RTree;
use serde_json::Value;
use wbcore::{ToolArgs, ToolError};
use wbvector::{Coord, Geometry, Layer, Ring};

/// A working point: location plus the analysis value (incident count or field).
#[derive(Clone, Copy)]
pub struct Pt {
    pub x: f64,
    pub y: f64,
    pub val: f64,
}

/// How raw incidents are aggregated before analysis.
#[derive(Clone, Copy, PartialEq, Eq)]
pub enum Aggregation {
    /// Count incidents in a regular grid over the extent (empty cells kept as 0).
    Fishnet,
    /// Merge coincident/near-coincident incidents into weighted points.
    Snap,
}

pub fn parse_aggregation(args: &ToolArgs) -> Result<Aggregation, ToolError> {
    Ok(
        match args
            .get("aggregation")
            .and_then(Value::as_str)
            .map(str::trim)
        {
            None | Some("") | Some("fishnet") => Aggregation::Fishnet,
            Some("snap") => Aggregation::Snap,
            Some(o) => {
                return Err(ToolError::Validation(format!(
                    "'aggregation' must be 'fishnet' or 'snap', got '{o}'"
                )))
            }
        },
    )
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

/// Extracts working points from a layer. With `field`, each feature becomes a
/// weighted point at its centroid (no aggregation happens later); without it,
/// every feature is a unit incident to be aggregated.
pub fn extract_points(layer: &Layer, field: Option<&str>) -> Result<(Vec<Pt>, usize), ToolError> {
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
    for feat in layer.iter() {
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
        pts.push(Pt { x, y, val });
    }
    Ok((pts, skipped))
}

/// Aggregates unit incidents into weighted points. `cell` is the grid/snap size.
/// Fishnet keeps every cell in the extent (zeros included); snap keeps only
/// occupied locations.
pub fn aggregate(pts: &[Pt], mode: Aggregation, cell: f64) -> Vec<Pt> {
    if pts.is_empty() {
        return Vec::new();
    }
    let (mut xmin, mut ymin, mut xmax, mut ymax) = (
        f64::INFINITY,
        f64::INFINITY,
        f64::NEG_INFINITY,
        f64::NEG_INFINITY,
    );
    for p in pts {
        xmin = xmin.min(p.x);
        xmax = xmax.max(p.x);
        ymin = ymin.min(p.y);
        ymax = ymax.max(p.y);
    }
    let cell = cell.max(1e-9);
    match mode {
        Aggregation::Snap => {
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
            acc.values()
                .map(|&(sx, sy, sum_val, count)| {
                    let n = count as f64;
                    Pt {
                        x: sx / n,
                        y: sy / n,
                        val: sum_val,
                    }
                })
                .collect()
        }
        Aggregation::Fishnet => {
            let cols = ((((xmax - xmin) / cell).ceil()) as usize).max(1);
            let rows = ((((ymax - ymin) / cell).ceil()) as usize).max(1);
            let mut counts = vec![0.0f64; rows * cols];
            for p in pts {
                let c = ((((p.x - xmin) / cell).floor()) as usize).min(cols - 1);
                let r = ((((p.y - ymin) / cell).floor()) as usize).min(rows - 1);
                counts[r * cols + c] += p.val;
            }
            let mut out = Vec::with_capacity(rows * cols);
            for r in 0..rows {
                for c in 0..cols {
                    out.push(Pt {
                        x: xmin + (c as f64 + 0.5) * cell,
                        y: ymin + (r as f64 + 0.5) * cell,
                        val: counts[r * cols + c],
                    });
                }
            }
            out
        }
    }
}

/// Default aggregation cell size: the extent's longer side / 30 (≈900 cells).
pub fn default_cell_size(pts: &[Pt]) -> f64 {
    let (mut xmin, mut ymin, mut xmax, mut ymax) = (
        f64::INFINITY,
        f64::INFINITY,
        f64::NEG_INFINITY,
        f64::NEG_INFINITY,
    );
    for p in pts {
        xmin = xmin.min(p.x);
        xmax = xmax.max(p.x);
        ymin = ymin.min(p.y);
        ymax = ymax.max(p.y);
    }
    ((xmax - xmin).max(ymax - ymin) / 30.0).max(1e-6)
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

/// Getis-Ord Gi\* for every feature at `band`. Returns (z, two-sided p).
pub fn getis_gi_star(pts: &[Pt], band: f64) -> Vec<(f64, f64)> {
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
        for j in 0..n {
            if i != j && dist2(&pts[i], &pts[j]) <= b2 {
                wsum += 1.0;
                wx += x[j];
            }
        }
        if s <= 0.0 {
            out.push((0.0, 1.0));
            continue;
        }
        let denom = s * (((nn * wsum - wsum * wsum) / (nn - 1.0)).max(0.0)).sqrt();
        if denom <= 0.0 {
            out.push((0.0, 1.0));
            continue;
        }
        let z = (wx - xbar * wsum) / denom;
        out.push((z, two_sided_p(z)));
    }
    out
}

/// Local result: Moran's I_i, z-score, two-sided p, and the sign of (x_i - mean).
pub struct LocalMoran {
    pub i: f64,
    pub z: f64,
    pub p: f64,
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
        for j in 0..n {
            if i != j && dist2(&pts[i], &pts[j]) <= band2 {
                wi += 1.0;
                lag += z[j];
            }
        }
        if m2 <= 0.0 || wi == 0.0 || !(b2.is_finite()) || n < 4 {
            out.push(LocalMoran {
                i: 0.0,
                z: 0.0,
                p: 1.0,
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
                high: z[i] >= 0.0,
            });
            continue;
        }
        let zi = (ii - ei) / var.sqrt();
        out.push(LocalMoran {
            i: ii,
            z: zi,
            p: two_sided_p(zi),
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
            Pt { x: 10.0, y: 20.0, val: 5.0 },
            Pt { x: 10.4, y: 20.4, val: 15.0 },
        ];
        let out = aggregate(&pts, Aggregation::Snap, 1.0);
        assert_eq!(out.len(), 1);
        assert!((out[0].x - 10.2).abs() < 1e-9, "expected x=10.2, got {}", out[0].x);
        assert!((out[0].y - 20.2).abs() < 1e-9, "expected y=20.2, got {}", out[0].y);
        assert!((out[0].val - 20.0).abs() < 1e-9, "expected val=20.0, got {}", out[0].val);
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
            Pt { x: 0.0, y: 0.0, val: -2.0 },
            Pt { x: 1.0, y: 0.0, val: 2.0 },
            Pt { x: 2.0, y: 0.0, val: 5.0 },
            Pt { x: 3.0, y: 0.0, val: -1.0 },
        ];
        let mixed_tree = build_pt_tree(&mixed);
        let got = global_g_z(&mixed, &mixed_tree, 1.5);
        let want = dense_global_g_z_reference(&mixed, 1.5);
        assert!((got - want).abs() < 1e-12, "got {got}, want {want}");

        let constant = vec![
            Pt { x: 0.0, y: 0.0, val: 3.0 },
            Pt { x: 1.0, y: 0.0, val: 3.0 },
            Pt { x: 2.0, y: 0.0, val: 3.0 },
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
}
