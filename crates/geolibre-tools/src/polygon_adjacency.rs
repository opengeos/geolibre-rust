//! Shared geometric polygon adjacency helpers (R-tree segment overlap and touch detection).
//!
//! Used by both [`crate::color_polygons`] and [`crate::polygon_neighbors`] so
//! that shared borders with T-junctions (where one polygon has an extra vertex
//! along a shared boundary segment) or partial collinear overlaps are detected
//! accurately without depending on identical segment endpoint pairs.

use std::collections::{BTreeMap, BTreeSet, HashMap};

use rstar::{RTree, RTreeObject, AABB};
use wbvector::{Feature, Geometry, Ring};

/// Summary of the shared boundary between a pair of adjacent polygons.
#[derive(Clone, Copy, Debug, Default)]
pub(crate) struct NeighborStats {
    /// Total length of shared collinear boundary segments (> 0 for rook neighbors).
    pub(crate) length: f64,
    /// Count of distinct boundary touch points (vertices on edges or crossing points).
    pub(crate) node_count: usize,
}

#[derive(Clone, Copy, Debug)]
struct BoundarySeg {
    feat: usize,
    ax: f64,
    ay: f64,
    bx: f64,
    by: f64,
    len: f64,
}

impl RTreeObject for BoundarySeg {
    type Envelope = AABB<[f64; 2]>;

    fn envelope(&self) -> Self::Envelope {
        AABB::from_corners(
            [self.ax.min(self.bx), self.ay.min(self.by)],
            [self.ax.max(self.bx), self.ay.max(self.by)],
        )
    }
}

/// Computes the effective geometric tolerance.
///
/// When `snap_tolerance > 0.0`, that explicit distance is used directly.
/// When `snap_tolerance == 0.0`, a small scale-aware epsilon is derived from
/// `coord_scale` (the maximum absolute coordinate across all rings) so both
/// geographic degrees and large projected coordinates handle floating-point
/// boundary vertices cleanly.
pub(crate) fn effective_tolerance(snap_tolerance: f64, coord_scale: f64) -> f64 {
    if snap_tolerance > 0.0 {
        snap_tolerance
    } else {
        (coord_scale * 1e-10).max(1e-12)
    }
}

/// Builds an undirected adjacency list over `features`.
///
/// Two distinct polygon features are linked when their boundaries share a
/// collinear segment overlap longer than the effective tolerance (rook), or
/// additionally when their boundaries come within the effective tolerance at a
/// vertex, corner, or crossing (when `queen` is `true`).
pub(crate) fn build_polygon_adjacency_graph(
    features: &[Feature],
    queen: bool,
    snap_tolerance: f64,
) -> Vec<BTreeSet<usize>> {
    let n = features.len();
    let mut adj: Vec<BTreeSet<usize>> = vec![BTreeSet::new(); n];
    let (segments, coord_scale, _) = extract_boundary_segments(features);
    if segments.is_empty() {
        return adj;
    }

    let eff_tol = effective_tolerance(snap_tolerance, coord_scale);
    let tol_sq = eff_tol * eff_tol;
    let tree = RTree::bulk_load(segments);

    for seg in tree.iter() {
        let query_env = expanded_envelope(seg, eff_tol);
        for other in tree.locate_in_envelope_intersecting(query_env) {
            if seg.feat >= other.feat {
                continue;
            }
            if adj[seg.feat].contains(&other.feat) {
                continue;
            }
            let linked = collinear_overlap_length(seg, other, eff_tol) > eff_tol
                || (queen && segment_distance_sq(seg, other) <= tol_sq);
            if linked {
                adj[seg.feat].insert(other.feat);
                adj[other.feat].insert(seg.feat);
            }
        }
    }

    adj
}

/// Computes pairwise shared border lengths and distinct touch-point counts for
/// all neighboring polygon pairs in `features`.
///
/// Returns `(polygon_feature_count, pairs)` where each key `(a, b)` satisfies
/// `a < b`.
pub(crate) fn compute_polygon_neighbors(
    features: &[Feature],
    snap_tolerance: f64,
) -> (usize, BTreeMap<(usize, usize), NeighborStats>) {
    let (segments, coord_scale, poly_count) = extract_boundary_segments(features);
    if segments.is_empty() {
        return (poly_count, BTreeMap::new());
    }

    let eff_tol = effective_tolerance(snap_tolerance, coord_scale);
    let tol_sq = eff_tol * eff_tol;
    let merge_dist = 2.0 * eff_tol;
    let merge_dist_sq = merge_dist * merge_dist;
    let cell_size = merge_dist.max(coord_scale * 1e-12).max(1e-15);

    let tree = RTree::bulk_load(segments);
    let mut pairs: BTreeMap<(usize, usize), (f64, TouchPointSet)> = BTreeMap::new();

    for seg in tree.iter() {
        let query_env = expanded_envelope(seg, eff_tol);
        for other in tree.locate_in_envelope_intersecting(query_env) {
            if seg.feat >= other.feat {
                continue;
            }

            let overlap = collinear_overlap_length(seg, other, eff_tol);
            let mut touch_pts = [(0.0f64, 0.0f64); 5];
            let mut touch_len = 0usize;

            if point_to_segment_dist_sq(seg.ax, seg.ay, other.ax, other.ay, other.bx, other.by)
                <= tol_sq
            {
                touch_pts[touch_len] = (seg.ax, seg.ay);
                touch_len += 1;
            }
            if point_to_segment_dist_sq(seg.bx, seg.by, other.ax, other.ay, other.bx, other.by)
                <= tol_sq
            {
                touch_pts[touch_len] = (seg.bx, seg.by);
                touch_len += 1;
            }
            if point_to_segment_dist_sq(other.ax, other.ay, seg.ax, seg.ay, seg.bx, seg.by)
                <= tol_sq
            {
                touch_pts[touch_len] = (other.ax, other.ay);
                touch_len += 1;
            }
            if point_to_segment_dist_sq(other.bx, other.by, seg.ax, seg.ay, seg.bx, seg.by)
                <= tol_sq
            {
                touch_pts[touch_len] = (other.bx, other.by);
                touch_len += 1;
            }
            if let Some(pt) = segment_proper_intersection(seg, other) {
                touch_pts[touch_len] = pt;
                touch_len += 1;
            }

            if overlap > eff_tol || touch_len > 0 {
                let entry = pairs.entry((seg.feat, other.feat)).or_default();
                if overlap > eff_tol {
                    entry.0 += overlap;
                }
                for &(px, py) in &touch_pts[..touch_len] {
                    entry.1.insert(px, py, merge_dist_sq, cell_size);
                }
            }
        }
    }

    let stats = pairs
        .into_iter()
        .map(|(k, (length, nodes))| {
            (
                k,
                NeighborStats {
                    length,
                    node_count: nodes.count,
                },
            )
        })
        .collect();

    (poly_count, stats)
}

#[derive(Default)]
struct TouchPointSet {
    cells: HashMap<(i64, i64), Vec<(f64, f64)>>,
    count: usize,
}

impl TouchPointSet {
    fn insert(&mut self, x: f64, y: f64, merge_dist_sq: f64, cell_size: f64) {
        let cx = (x / cell_size).floor() as i64;
        let cy = (y / cell_size).floor() as i64;
        for dx in -1..=1 {
            for dy in -1..=1 {
                if let Some(pts) = self.cells.get(&(cx + dx, cy + dy)) {
                    for &(px, py) in pts {
                        let ex = x - px;
                        let ey = y - py;
                        if ex * ex + ey * ey <= merge_dist_sq {
                            return;
                        }
                    }
                }
            }
        }
        self.cells.entry((cx, cy)).or_default().push((x, y));
        self.count += 1;
    }
}

fn expanded_envelope(seg: &BoundarySeg, tol: f64) -> AABB<[f64; 2]> {
    AABB::from_corners(
        [seg.ax.min(seg.bx) - tol, seg.ay.min(seg.by) - tol],
        [seg.ax.max(seg.bx) + tol, seg.ay.max(seg.by) + tol],
    )
}

fn extract_boundary_segments(features: &[Feature]) -> (Vec<BoundarySeg>, f64, usize) {
    let mut segments = Vec::new();
    let mut coord_scale = 0.0f64;
    let mut poly_count = 0usize;

    for (fidx, feat) in features.iter().enumerate() {
        let Some(geom) = feat.geometry.as_ref() else {
            continue;
        };
        let mut rings = Vec::new();
        collect_polygon_rings(geom, &mut rings);
        if rings.is_empty() {
            continue;
        }
        poly_count += 1;
        for ring in rings {
            let m = ring.len();
            for i in 0..m {
                let (ax, ay) = ring[i];
                let (bx, by) = ring[(i + 1) % m];
                coord_scale = coord_scale
                    .max(ax.abs())
                    .max(ay.abs())
                    .max(bx.abs())
                    .max(by.abs());
                let len = (bx - ax).hypot(by - ay);
                segments.push(BoundarySeg {
                    feat: fidx,
                    ax,
                    ay,
                    bx,
                    by,
                    len,
                });
            }
        }
    }

    (segments, coord_scale, poly_count)
}

fn collect_polygon_rings(geom: &Geometry, out: &mut Vec<Vec<(f64, f64)>>) {
    match geom {
        Geometry::Polygon {
            exterior,
            interiors,
        } => {
            push_clean_ring(exterior, out);
            for hole in interiors {
                push_clean_ring(hole, out);
            }
        }
        Geometry::MultiPolygon(parts) => {
            for (ext, holes) in parts {
                push_clean_ring(ext, out);
                for hole in holes {
                    push_clean_ring(hole, out);
                }
            }
        }
        Geometry::GeometryCollection(parts) => {
            for part in parts {
                collect_polygon_rings(part, out);
            }
        }
        _ => {}
    }
}

fn push_clean_ring(ring: &Ring, out: &mut Vec<Vec<(f64, f64)>>) {
    let mut pts: Vec<(f64, f64)> = Vec::with_capacity(ring.len());
    for c in ring.coords() {
        if !(c.x.is_finite() && c.y.is_finite()) {
            continue;
        }
        let p = (c.x, c.y);
        if pts.last().is_none_or(|l| *l != p) {
            pts.push(p);
        }
    }
    while pts.len() >= 2 && pts[0] == *pts.last().unwrap() {
        pts.pop();
    }
    if pts.len() >= 3 {
        out.push(pts);
    }
}

/// Computes the 1-D collinear overlap length between two segments within
/// `eff_tol`.
///
/// The shorter segment is projected onto the longer segment's line. Both
/// endpoints of the shorter segment must lie within `eff_tol` perpendicular
/// distance of the longer segment's line, and the 1-D overlap along the longer
/// segment must strictly exceed `eff_tol` (so corner touches and perpendicular
/// meetings return `0.0`).
fn collinear_overlap_length(a: &BoundarySeg, b: &BoundarySeg, eff_tol: f64) -> f64 {
    if a.len <= eff_tol || b.len <= eff_tol {
        return 0.0;
    }
    let (long, short) = if a.len >= b.len { (a, b) } else { (b, a) };

    let ux = (long.bx - long.ax) / long.len;
    let uy = (long.by - long.ay) / long.len;

    let d1x = short.ax - long.ax;
    let d1y = short.ay - long.ay;
    let perp1 = (d1x * uy - d1y * ux).abs();
    if perp1 > eff_tol {
        return 0.0;
    }

    let d2x = short.bx - long.ax;
    let d2y = short.by - long.ay;
    let perp2 = (d2x * uy - d2y * ux).abs();
    if perp2 > eff_tol {
        return 0.0;
    }

    let t1 = d1x * ux + d1y * uy;
    let t2 = d2x * ux + d2y * uy;
    let lo = t1.min(t2).max(0.0);
    let hi = t1.max(t2).min(long.len);
    let overlap = hi - lo;
    if overlap > eff_tol {
        overlap
    } else {
        0.0
    }
}

fn orient(ax: f64, ay: f64, bx: f64, by: f64, cx: f64, cy: f64) -> f64 {
    (bx - ax) * (cy - ay) - (by - ay) * (cx - ax)
}

fn segment_proper_intersection(a: &BoundarySeg, b: &BoundarySeg) -> Option<(f64, f64)> {
    let o1 = orient(a.ax, a.ay, a.bx, a.by, b.ax, b.ay);
    let o2 = orient(a.ax, a.ay, a.bx, a.by, b.bx, b.by);
    let o3 = orient(b.ax, b.ay, b.bx, b.by, a.ax, a.ay);
    let o4 = orient(b.ax, b.ay, b.bx, b.by, a.bx, a.by);

    let crosses_a = (o1 > 0.0 && o2 < 0.0) || (o1 < 0.0 && o2 > 0.0);
    let crosses_b = (o3 > 0.0 && o4 < 0.0) || (o3 < 0.0 && o4 > 0.0);
    if !(crosses_a && crosses_b) {
        return None;
    }

    let dx1 = a.bx - a.ax;
    let dy1 = a.by - a.ay;
    let dx2 = b.bx - b.ax;
    let dy2 = b.by - b.ay;
    let denom = dx1 * dy2 - dy1 * dx2;
    if denom.abs() == 0.0 {
        return None;
    }
    let t = ((b.ax - a.ax) * dy2 - (b.ay - a.ay) * dx2) / denom;
    Some((a.ax + t * dx1, a.ay + t * dy1))
}

fn point_to_segment_dist_sq(px: f64, py: f64, ax: f64, ay: f64, bx: f64, by: f64) -> f64 {
    let dx = bx - ax;
    let dy = by - ay;
    let len_sq = dx * dx + dy * dy;
    if len_sq == 0.0 {
        let ex = px - ax;
        let ey = py - ay;
        return ex * ex + ey * ey;
    }
    let t = (((px - ax) * dx + (py - ay) * dy) / len_sq).clamp(0.0, 1.0);
    let proj_x = ax + t * dx;
    let proj_y = ay + t * dy;
    let ex = px - proj_x;
    let ey = py - proj_y;
    ex * ex + ey * ey
}

fn segment_distance_sq(a: &BoundarySeg, b: &BoundarySeg) -> f64 {
    if segment_proper_intersection(a, b).is_some() {
        return 0.0;
    }
    let d1 = point_to_segment_dist_sq(a.ax, a.ay, b.ax, b.ay, b.bx, b.by);
    let d2 = point_to_segment_dist_sq(a.bx, a.by, b.ax, b.ay, b.bx, b.by);
    let d3 = point_to_segment_dist_sq(b.ax, b.ay, a.ax, a.ay, a.bx, a.by);
    let d4 = point_to_segment_dist_sq(b.bx, b.by, a.ax, a.ay, a.bx, a.by);
    d1.min(d2).min(d3).min(d4)
}
