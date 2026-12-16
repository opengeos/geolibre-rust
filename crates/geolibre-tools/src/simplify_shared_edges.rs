//! GeoLibre tool: topology-safe polygon coverage simplification.
//!
//! Pure-Rust counterpart of GRASS GIS `v.generalize method=douglas` and ArcGIS
//! Pro's *Simplify Shared Edges* (Cartography). Ordinary per-feature
//! simplification (`simplify_features` without topology preservation) tears a
//! polygon *coverage* apart: each polygon is simplified on its own, so a
//! boundary shared with a neighbor is simplified twice independently and the
//! two results diverge, opening gaps and slivers. Even naive shared-arc
//! Douglas-Peucker can introduce self-intersections, crossing boundaries,
//! collapsed areas, or holes jumping across exterior rings.
//!
//! This implementation guarantees topology safety across the entire coverage:
//!
//! 1. **Canonicalize & node T-junctions**: optionally quantize coordinates onto
//!    a `snap_tolerance` grid and split edges whose interior passes through a
//!    vertex of another ring (using exact `orient2d` collinearity when
//!    `snap_tolerance == 0` so non-collinear input edges are never altered).
//! 2. **Build a deterministic planar arc-node topology**: every vertex with
//!    undirected-edge degree != 2 is a pinned *node*. Maximal degree-2 chains
//!    between nodes become *arcs* (plus closed-loop arcs for node-free islands
//!    and holes, and node-anchored self-loops for single-vertex pinch points).
//!    Rings that collapse under `snap_tolerance` remain verbatim in the output
//!    and are indexed as static barriers so enclosing exteriors cannot cross
//!    them.
//! 3. **Incremental topology-safe Douglas-Peucker per arc**: each eligible arc
//!    is simplified once with Douglas-Peucker, then simplified spans `(i, j)`
//!    are verified incrementally against an `rstar` spatial index of all
//!    current coverage segments and vertices using exact
//!    `RobustKernel::orient2d` predicates:
//!    - no intersection, overlap, or duplicate chord against any other arc or
//!      static barrier;
//!    - no other vertex (from another arc, barrier, hole, island, or another
//!      kept part of the same arc) enclosed inside the swept region between
//!      `orig[i..=j]` and chord `(orig[i], orig[j])`;
//!    - no self-intersection or collinear foldback within the arc;
//!    - every incident ring keeps at least 3 vertices, non-zero area, and its
//!      original orientation (no inverted polygons or holes).
//!    Whenever a span violates any invariant, it restores its farthest
//!    Douglas-Peucker split vertex and re-runs Douglas-Peucker on both child
//!    spans so every omitted vertex stays within `tolerance`, processing only
//!    the newly created child spans rather than rescanning the full arc.
//!
//! This module also exposes `pub(crate)` helpers reused by `simplify_features`
//! when `preserve_topology = true` (including mixed polygon+line barrier
//! handling, recursive `GeometryCollection` traversal, and Z/M preservation).

use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet};

use geo::kernels::{Kernel, RobustKernel};
use geo::{Coord as GeoCoord, Orientation};
use rstar::{RTree, RTreeObject, AABB};
use serde_json::{json, Value};
use wbcore::{
    LicenseTier, Tool, ToolArgs, ToolCategory, ToolContext, ToolError, ToolManifest, ToolMetadata,
    ToolParamSpec, ToolRunResult,
};
use wbvector::{Coord, Geometry, Layer, Ring};

use crate::vector_common::{load_input_layer, parse_optional_str, write_or_store_layer};

pub struct SimplifySharedEdgesTool;

impl Tool for SimplifySharedEdgesTool {
    fn metadata(&self) -> ToolMetadata {
        ToolMetadata {
            id: "simplify_shared_edges",
            display_name: "Simplify Shared Edges",
            summary: "Topology-safe Douglas-Peucker simplification for polygon coverages (like GRASS v.generalize method=douglas and ArcGIS Simplify Shared Edges): keeps shared boundaries coincident with no gaps, slivers, self-intersections, or collapsed rings.",
            category: ToolCategory::Vector,
            license_tier: LicenseTier::Open,
            params: vec![
                ToolParamSpec {
                    name: "input",
                    description: "Input polygon vector file path, format auto-detected (or in-memory handle).",
                    required: true,
                },
                ToolParamSpec {
                    name: "output",
                    description: "Optional output vector path (driver from its extension). If omitted, stored in memory.",
                    required: false,
                },
                ToolParamSpec {
                    name: "tolerance",
                    description: "Douglas-Peucker simplification tolerance: the maximum distance (in CRS units) a simplified arc may deviate from the original. Default 1.0.",
                    required: false,
                },
                ToolParamSpec {
                    name: "simplify_boundary",
                    description: "Also simplify arcs on the coverage's outer boundary (edges belonging to a single polygon). Default true; set false to keep the outer boundary unchanged.",
                    required: false,
                },
                ToolParamSpec {
                    name: "snap_tolerance",
                    description: "Quantize vertices onto a grid of this size (CRS units) before building the topology, so nearly-coincident shared vertices are treated as one (note: moves vertices onto the snap grid). Default 0 (use coordinates exactly).",
                    required: false,
                },
            ],
        }
    }

    fn manifest(&self) -> ToolManifest {
        let mut manifest = ToolManifest::from(self.metadata());
        manifest
            .defaults
            .insert("tolerance".to_string(), json!(1.0));
        manifest
            .defaults
            .insert("simplify_boundary".to_string(), json!(true));
        manifest
            .defaults
            .insert("snap_tolerance".to_string(), json!(0.0));
        manifest
    }

    fn validate(&self, args: &ToolArgs) -> Result<(), ToolError> {
        if args
            .get("input")
            .and_then(Value::as_str)
            .map(str::trim)
            .unwrap_or("")
            .is_empty()
        {
            return Err(ToolError::Validation(
                "missing required string parameter 'input'".to_string(),
            ));
        }
        parse_params(args)?;
        Ok(())
    }

    fn run(&self, args: &ToolArgs, ctx: &ToolContext) -> Result<ToolRunResult, ToolError> {
        let input = args
            .get("input")
            .and_then(Value::as_str)
            .filter(|s| !s.trim().is_empty())
            .ok_or_else(|| {
                ToolError::Validation("missing required parameter 'input'".to_string())
            })?;
        let output = parse_optional_str(args, "output")?;
        let prm = parse_params(args)?;

        let mut layer = load_input_layer(input)?;
        let report = simplify_polygon_coverage(
            &mut layer,
            &CoverageSimplifyOptions {
                tolerance: prm.tolerance,
                simplify_boundary: prm.simplify_boundary,
                snap_tolerance: prm.snap_tolerance,
                respect_lines_as_barriers: false,
            },
        );

        ctx.progress.info(&format!(
            "{} feature(s): {} ring(s), {} arc(s) ({} shared), {} topology refinement(s); vertices {} -> {}",
            layer.len(),
            report.ring_count,
            report.arc_count,
            report.shared_arc_count,
            report.refined_spans,
            report.vertices_before,
            report.vertices_after,
        ));

        let feature_count = layer.len();
        let out_path = write_or_store_layer(layer, output)?;

        let mut outputs = BTreeMap::new();
        outputs.insert("output".to_string(), json!(out_path));
        outputs.insert("feature_count".to_string(), json!(feature_count));
        outputs.insert("ring_count".to_string(), json!(report.ring_count));
        outputs.insert("arc_count".to_string(), json!(report.arc_count));
        outputs.insert(
            "shared_arc_count".to_string(),
            json!(report.shared_arc_count),
        );
        outputs.insert(
            "collapsed_ring_count".to_string(),
            json!(report.collapsed_ring_count),
        );
        outputs.insert(
            "refined_span_count".to_string(),
            json!(report.refined_spans),
        );
        outputs.insert("vertices_before".to_string(), json!(report.vertices_before));
        outputs.insert("vertices_after".to_string(), json!(report.vertices_after));
        Ok(ToolRunResult { outputs })
    }
}

// ── Shared crate-internal API ─────────────────────────────────────────────────

pub(crate) struct CoverageSimplifyOptions {
    pub tolerance: f64,
    pub simplify_boundary: bool,
    pub snap_tolerance: f64,
    /// When `true`, also index existing LineString/MultiLineString geometries
    /// (including nested GeometryCollections) as static barriers so simplified
    /// polygon chords cannot cross or jump over lines in mixed layers.
    pub respect_lines_as_barriers: bool,
}

pub(crate) struct CoverageSimplifyReport {
    pub ring_count: usize,
    pub arc_count: usize,
    pub shared_arc_count: usize,
    pub collapsed_ring_count: usize,
    pub vertices_before: usize,
    pub vertices_after: usize,
    pub refined_spans: usize,
}

/// Optional per-ring Z/M lookup keyed by canonical XY, storing one entry per
/// occurrence in ring traversal order so repeated XY vertices (e.g., pinch
/// points) keep distinct ordinates without allocating for 2D layers.
type ZmMap = Option<HashMap<Key, Vec<(Option<f64>, Option<f64>)>>>;

/// Optional per-vertex `(z, m)` slice aligned 1:1 with a line's vertex indices
/// so repeated XY vertices (such as measured closed LineStrings) retain exact
/// per-occurrence ordinates through simplification and rebuild.
type LineZm = Option<Vec<(Option<f64>, Option<f64>)>>;

/// Simplifies all polygon rings (Polygon, MultiPolygon, and arbitrarily nested
/// GeometryCollections) in `layer` in-place using topology-safe Douglas-Peucker.
pub(crate) fn simplify_polygon_coverage(
    layer: &mut Layer,
    opts: &CoverageSimplifyOptions,
) -> CoverageSimplifyReport {
    let mut rings: Vec<Vec<P>> = Vec::new();
    let mut origins: Vec<RingOrigin> = Vec::new();
    let mut ring_zms: Vec<ZmMap> = Vec::new();
    // Rings whose snapped representation collapsed below 3 vertices will be
    // kept verbatim at their original coordinates during rebuild; index them as
    // static barriers so enclosing exteriors cannot cross or escape them.
    let mut static_barrier_rings: Vec<Vec<P>> = Vec::new();
    let mut static_barrier_lines: Vec<Vec<P>> = Vec::new();

    for (fidx, feature) in layer.features.iter().enumerate() {
        let Some(geom) = feature.geometry.as_ref() else {
            continue;
        };
        collect_rings_rec(
            geom,
            fidx,
            &mut Vec::new(),
            opts.snap_tolerance,
            &mut rings,
            &mut origins,
            &mut ring_zms,
            &mut static_barrier_rings,
        );
        if opts.respect_lines_as_barriers {
            collect_barrier_lines_rec(geom, opts.snap_tolerance, &mut static_barrier_lines);
        }
    }

    let vertices_before: usize = rings.iter().map(Vec::len).sum();

    if rings.is_empty() || opts.tolerance <= 0.0 {
        return CoverageSimplifyReport {
            ring_count: rings.len(),
            arc_count: 0,
            shared_arc_count: 0,
            collapsed_ring_count: 0,
            vertices_before,
            vertices_after: vertices_before,
            refined_spans: 0,
        };
    }

    // Node T-junctions so non-conformal shared boundaries share exact edges,
    // interpolating Z/M from each ring's own split edge endpoints.
    node_t_junctions(&mut rings, &mut ring_zms, &origins, opts.snap_tolerance);

    // Record each ring's original signed area (2x) before simplification so we
    // can reject any arc change that flips orientation or collapses a ring.
    let orig_areas: Vec<f64> = rings.iter().map(|r| signed_area_2(r)).collect();

    // Build deterministic planar arc-node topology.
    let topo = Topology::build(&rings);

    // Current coordinates per arc (mutated incrementally as each arc commits).
    let mut current_arcs: Vec<Vec<P>> = topo.arcs.iter().map(|a| a.pts.clone()).collect();

    // Spatial indices over all current arc segments/vertices plus static
    // barriers (retained snapped-away holes and, for mixed layers, lines).
    let mut seg_entries: Vec<SegEntry> = Vec::new();
    let mut vert_entries: Vec<VertEntry> = Vec::new();
    for (aid, arc) in topo.arcs.iter().enumerate() {
        append_arc_seg_entries(aid, &arc.pts, arc.closed, &mut seg_entries);
        append_arc_vert_entries(aid, &arc.pts, &mut vert_entries);
    }
    let mut next_barrier_id = topo.arcs.len();
    for br in &static_barrier_rings {
        let bid = next_barrier_id;
        next_barrier_id += 1;
        if br.len() >= 3 {
            append_arc_seg_entries(bid, br, true, &mut seg_entries);
        } else if br.len() == 2 {
            append_arc_seg_entries(bid, br, false, &mut seg_entries);
        }
        append_arc_vert_entries(bid, br, &mut vert_entries);
    }
    for bl in &static_barrier_lines {
        let bid = next_barrier_id;
        next_barrier_id += 1;
        if bl.len() >= 2 {
            append_arc_seg_entries(bid, bl, false, &mut seg_entries);
        }
        append_arc_vert_entries(bid, bl, &mut vert_entries);
    }

    let mut seg_tree = RTree::bulk_load(seg_entries);
    let mut vert_tree = RTree::bulk_load(vert_entries);

    let mut refined_spans = 0usize;

    for (aid, arc) in topo.arcs.iter().enumerate() {
        let should_simplify = opts.simplify_boundary || arc.shared;
        if !should_simplify {
            continue;
        }
        let (simplified, refinements) = simplify_arc_topo_safe(
            aid,
            &arc.pts,
            arc.closed,
            opts.tolerance,
            &topo,
            &current_arcs,
            &orig_areas,
            &seg_tree,
            &vert_tree,
        );
        refined_spans += refinements;

        if simplified.len() != current_arcs[aid].len()
            || simplified
                .iter()
                .zip(&current_arcs[aid])
                .any(|(a, b)| key(*a) != key(*b))
        {
            update_arc_in_trees(
                aid,
                &current_arcs[aid],
                &simplified,
                arc.closed,
                &mut seg_tree,
                &mut vert_tree,
            );
            current_arcs[aid] = simplified;
        }
    }

    // Reassemble every ring from its (shared) simplified arcs, preserving each
    // ring's own Z/M ordinates on retained vertices.
    let new_rings: Vec<Vec<P>> = (0..rings.len())
        .map(|ri| topo.reassemble_ring(ri, &current_arcs))
        .collect();

    let mut by_feature: HashMap<usize, Vec<(RingSlot, Ring)>> = HashMap::new();
    let mut collapsed = 0usize;
    let mut vertices_after = 0usize;
    for (ri, origin) in origins.into_iter().enumerate() {
        let simplified = &new_rings[ri];
        let pts = if simplified.len() >= 3 {
            simplified.as_slice()
        } else {
            collapsed += 1;
            rings[ri].as_slice()
        };
        vertices_after += pts.len();
        let rebuilt = pts_to_ring(pts, ring_zms[ri].as_ref());
        by_feature
            .entry(origin.feature)
            .or_default()
            .push((origin.slot, rebuilt));
    }

    let mut simplified_features = 0usize;
    for (fidx, parts) in by_feature {
        let Some(geom) = layer.features[fidx].geometry.as_ref() else {
            continue;
        };
        if let Some(new_geom) = rebuild_geometry_rec(geom, &mut Vec::new(), &parts) {
            layer.features[fidx].geometry = Some(new_geom);
            simplified_features += 1;
        }
    }
    if simplified_features > 0 {
        layer.extent = None;
    }

    let arcs_total = topo.arcs.len();
    let shared_arcs = topo.arcs.iter().filter(|a| a.shared).count();

    CoverageSimplifyReport {
        ring_count: rings.len(),
        arc_count: arcs_total,
        shared_arc_count: shared_arcs,
        collapsed_ring_count: collapsed,
        vertices_before,
        vertices_after,
        refined_spans,
    }
}

/// Report from topology-safe line simplification.
pub(crate) struct LineSimplifyReport {
    pub refined_spans: usize,
}

/// Simplifies all LineString/MultiLineString geometries (including arbitrarily
/// nested GeometryCollections) in `layer` in-place using topology-safe
/// Douglas-Peucker: preserves shared line junctions (degree != 2 vertices and
/// endpoints), avoids self-intersections, line-to-line crossings, and crossings
/// with any polygon boundaries already present in the layer.
pub(crate) fn simplify_line_network(
    layer: &mut Layer,
    tolerance: f64,
    snap_tolerance: f64,
) -> LineSimplifyReport {
    let mut lines: Vec<Vec<P>> = Vec::new();
    let mut raw_lines: Vec<Vec<P>> = Vec::new();
    let mut origins: Vec<LineOrigin> = Vec::new();
    let mut line_zms: Vec<LineZm> = Vec::new();
    let mut raw_line_zms: Vec<LineZm> = Vec::new();
    let mut static_barrier_lines: Vec<Vec<P>> = Vec::new();
    let mut barrier_rings: Vec<Vec<P>> = Vec::new();

    for (fidx, feature) in layer.features.iter().enumerate() {
        let Some(geom) = feature.geometry.as_ref() else {
            continue;
        };
        collect_lines_rec(
            geom,
            fidx,
            &mut Vec::new(),
            snap_tolerance,
            &mut lines,
            &mut raw_lines,
            &mut origins,
            &mut line_zms,
            &mut raw_line_zms,
            &mut static_barrier_lines,
        );
        // Use exact (already-emitted) polygon coordinates as barriers so
        // previously simplified polygons and unsnapped retained holes match
        // the output verbatim.
        collect_barrier_rings_rec(geom, &mut barrier_rings);
    }

    if lines.is_empty() || tolerance <= 0.0 {
        return LineSimplifyReport { refined_spans: 0 };
    }

    // If snapping moved a line so that it now crosses or touches a polygon
    // barrier that the original unsnapped line did not, revert that line to
    // its unsnapped coordinates so snapping never introduces invalid crossings.
    if snap_tolerance > 0.0 && !barrier_rings.is_empty() {
        let mut barrier_segs: Vec<SegEntry> = Vec::new();
        for (bi, ring) in barrier_rings.iter().enumerate() {
            if ring.len() >= 3 {
                append_arc_seg_entries(bi, ring, true, &mut barrier_segs);
            } else if ring.len() == 2 {
                append_arc_seg_entries(bi, ring, false, &mut barrier_segs);
            }
        }
        let barrier_tree = RTree::bulk_load(barrier_segs);
        for lid in 0..lines.len() {
            let moved = lines[lid].len() != raw_lines[lid].len()
                || lines[lid]
                    .iter()
                    .zip(&raw_lines[lid])
                    .any(|(a, b)| key(*a) != key(*b));
            if moved
                && line_conflicts_with_tree(&lines[lid], &barrier_tree)
                && !line_conflicts_with_tree(&raw_lines[lid], &barrier_tree)
            {
                lines[lid] = raw_lines[lid].clone();
                line_zms[lid] = raw_line_zms[lid].clone();
            }
        }
    }

    // Count how many line chains touch each vertex so junction points shared
    // between two or more lines (or interior self-touch vertices) stay pinned.
    let mut vertex_degree: HashMap<Key, usize> = HashMap::new();
    for line in &lines {
        let closed = line.len() >= 3 && key(line[0]) == key(*line.last().unwrap());
        let unique_len = if closed { line.len() - 1 } else { line.len() };
        for i in 0..unique_len {
            let k = key(line[i]);
            let inc = if !closed && (i == 0 || i == unique_len - 1) {
                1
            } else {
                2
            };
            *vertex_degree.entry(k).or_default() += inc;
        }
    }
    for ring in &barrier_rings {
        for &p in ring {
            *vertex_degree.entry(key(p)).or_default() += 2;
        }
    }
    for bl in &static_barrier_lines {
        for &p in bl {
            *vertex_degree.entry(key(p)).or_default() += 2;
        }
    }

    // Build spatial indices containing all line segments/vertices AND any
    // polygon rings / collapsed lines as static barriers.
    let mut seg_entries: Vec<SegEntry> = Vec::new();
    let mut vert_entries: Vec<VertEntry> = Vec::new();
    for (lid, pts) in lines.iter().enumerate() {
        append_arc_seg_entries(lid, pts, false, &mut seg_entries);
        append_arc_vert_entries(lid, pts, &mut vert_entries);
    }
    let mut next_barrier_id = lines.len();
    for ring in &barrier_rings {
        let bid = next_barrier_id;
        next_barrier_id += 1;
        if ring.len() >= 3 {
            append_arc_seg_entries(bid, ring, true, &mut seg_entries);
        } else if ring.len() == 2 {
            append_arc_seg_entries(bid, ring, false, &mut seg_entries);
        }
        append_arc_vert_entries(bid, ring, &mut vert_entries);
    }
    for bl in &static_barrier_lines {
        let bid = next_barrier_id;
        next_barrier_id += 1;
        if bl.len() >= 2 {
            append_arc_seg_entries(bid, bl, false, &mut seg_entries);
        }
        append_arc_vert_entries(bid, bl, &mut vert_entries);
    }
    let mut seg_tree = RTree::bulk_load(seg_entries);
    let mut vert_tree = RTree::bulk_load(vert_entries);

    let mut current_lines: Vec<Vec<P>> = lines.clone();
    let mut current_indices: Vec<Vec<usize>> =
        lines.iter().map(|l| (0..l.len()).collect()).collect();
    let mut refined_spans = 0usize;

    for lid in 0..lines.len() {
        let pts = &lines[lid];
        if pts.len() < 3 {
            continue;
        }
        let is_closed_line = pts.len() >= 3 && key(pts[0]) == key(*pts.last().unwrap());
        let mut pinned = vec![false; pts.len()];
        pinned[0] = true;
        pinned[pts.len() - 1] = true;
        for (idx, &p) in pts.iter().enumerate().take(pts.len() - 1).skip(1) {
            if vertex_degree.get(&key(p)).copied().unwrap_or(0) != 2 {
                pinned[idx] = true;
            }
        }

        let (kept_indices, refinements) = simplify_polyline_topo_safe(
            lid,
            pts,
            is_closed_line,
            &pinned,
            tolerance,
            &seg_tree,
            &vert_tree,
        );
        refined_spans += refinements;
        let simplified: Vec<P> = kept_indices.iter().map(|&idx| pts[idx]).collect();

        if simplified.len() != current_lines[lid].len()
            || simplified
                .iter()
                .zip(&current_lines[lid])
                .any(|(a, b)| key(*a) != key(*b))
        {
            update_arc_in_trees(
                lid,
                &current_lines[lid],
                &simplified,
                false,
                &mut seg_tree,
                &mut vert_tree,
            );
            current_lines[lid] = simplified;
            current_indices[lid] = kept_indices;
        }
    }

    let mut by_feature: HashMap<usize, Vec<(LineSlot, Vec<Coord>)>> = HashMap::new();
    for (lid, origin) in origins.into_iter().enumerate() {
        let rebuilt =
            line_indices_to_coords(&lines[lid], &current_indices[lid], line_zms[lid].as_deref());
        by_feature
            .entry(origin.feature)
            .or_default()
            .push((origin.slot, rebuilt));
    }

    let mut simplified_features = 0usize;
    for (fidx, parts) in by_feature {
        let Some(geom) = layer.features[fidx].geometry.as_ref() else {
            continue;
        };
        if let Some(new_geom) = rebuild_line_geometry_rec(geom, &mut Vec::new(), &parts) {
            layer.features[fidx].geometry = Some(new_geom);
            simplified_features += 1;
        }
    }
    if simplified_features > 0 {
        layer.extent = None;
    }

    LineSimplifyReport { refined_spans }
}

/// Plain (non-topology-preserving) Douglas-Peucker for a single geometry,
/// preserving Z and M ordinates on every retained coordinate. Used by
/// `simplify_features` when `preserve_topology = false`.
pub(crate) fn simplify_geometry_unconstrained(geom: &Geometry, tol: f64) -> Geometry {
    if tol <= 0.0 {
        return geom.clone();
    }
    match geom {
        Geometry::Point(_) | Geometry::MultiPoint(_) => geom.clone(),
        Geometry::LineString(coords) => {
            Geometry::LineString(simplify_linestring_coords_raw(coords, tol))
        }
        Geometry::MultiLineString(lines) => Geometry::MultiLineString(
            lines
                .iter()
                .map(|c| simplify_linestring_coords_raw(c, tol))
                .collect(),
        ),
        Geometry::Polygon {
            exterior,
            interiors,
        } => Geometry::Polygon {
            exterior: simplify_ring_raw(exterior, tol),
            interiors: interiors
                .iter()
                .map(|h| simplify_ring_raw(h, tol))
                .collect(),
        },
        Geometry::MultiPolygon(parts) => Geometry::MultiPolygon(
            parts
                .iter()
                .map(|(ext, holes)| {
                    (
                        simplify_ring_raw(ext, tol),
                        holes.iter().map(|h| simplify_ring_raw(h, tol)).collect(),
                    )
                })
                .collect(),
        ),
        Geometry::GeometryCollection(items) => Geometry::GeometryCollection(
            items
                .iter()
                .map(|g| simplify_geometry_unconstrained(g, tol))
                .collect(),
        ),
    }
}

fn simplify_linestring_coords_raw(coords: &[Coord], tol: f64) -> Vec<Coord> {
    if coords.len() < 3 || coords.iter().any(|c| !c.x.is_finite() || !c.y.is_finite()) {
        return coords.to_vec();
    }
    let pts: Vec<P> = coords.iter().map(|c| canonical(c.x, c.y, 0.0)).collect();
    let keep = rdp_keep_mask(&pts, tol);
    coords
        .iter()
        .zip(&keep)
        .filter_map(|(c, &k)| k.then(|| c.clone()))
        .collect()
}

fn simplify_ring_raw(ring: &Ring, tol: f64) -> Ring {
    let (pts, zm) = ring_points_with_zm(ring, 0.0);
    if pts.len() < 4 {
        return ring.clone();
    }
    let simp = rdp_closed_raw(&pts, tol);
    if simp.len() < 3 {
        ring.clone()
    } else {
        pts_to_ring(&simp, zm.as_ref())
    }
}

// ── Parameters ────────────────────────────────────────────────────────────────

struct Params {
    tolerance: f64,
    simplify_boundary: bool,
    snap_tolerance: f64,
}

fn parse_params(args: &ToolArgs) -> Result<Params, ToolError> {
    let tolerance = parse_optional_f64(args, "tolerance")?.unwrap_or(1.0);
    if !(tolerance > 0.0 && tolerance.is_finite()) {
        return Err(ToolError::Validation(
            "parameter 'tolerance' must be a positive number".to_string(),
        ));
    }
    let simplify_boundary = parse_optional_bool(args, "simplify_boundary")?.unwrap_or(true);
    let snap_tolerance = parse_optional_f64(args, "snap_tolerance")?.unwrap_or(0.0);
    if !(snap_tolerance >= 0.0 && snap_tolerance.is_finite()) {
        return Err(ToolError::Validation(
            "parameter 'snap_tolerance' must be a non-negative number".to_string(),
        ));
    }
    Ok(Params {
        tolerance,
        simplify_boundary,
        snap_tolerance,
    })
}

pub(crate) fn parse_optional_f64(args: &ToolArgs, key: &str) -> Result<Option<f64>, ToolError> {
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

pub(crate) fn parse_optional_bool(args: &ToolArgs, key: &str) -> Result<Option<bool>, ToolError> {
    match args.get(key) {
        None | Some(Value::Null) => Ok(None),
        Some(Value::Bool(b)) => Ok(Some(*b)),
        Some(Value::String(s)) => match s.trim().to_ascii_lowercase().as_str() {
            "" => Ok(None),
            "true" | "1" | "yes" => Ok(Some(true)),
            "false" | "0" | "no" => Ok(Some(false)),
            _ => Err(ToolError::Validation(format!(
                "parameter '{key}' must be a boolean"
            ))),
        },
        Some(_) => Err(ToolError::Validation(format!(
            "parameter '{key}' must be a boolean"
        ))),
    }
}

// ── Points, canonical keys, and exact predicates ──────────────────────────────

#[derive(Clone, Copy, Debug)]
struct P {
    x: f64,
    y: f64,
}

#[inline]
fn norm_zero(v: f64) -> f64 {
    if v == 0.0 {
        0.0
    } else {
        v
    }
}

/// Bit-exact key for a canonical (already snapped and `-0.0`-normalized) vertex.
type Key = (u64, u64);

#[inline]
fn key(p: P) -> Key {
    (norm_zero(p.x).to_bits(), norm_zero(p.y).to_bits())
}

/// Canonical undirected edge key (endpoints ordered), so a shared edge hashes
/// the same regardless of which polygon's winding produced it.
#[inline]
fn edge_key(a: P, b: P) -> (Key, Key) {
    let (ka, kb) = (key(a), key(b));
    if ka <= kb {
        (ka, kb)
    } else {
        (kb, ka)
    }
}

/// Snaps a coordinate onto a grid of `snap` (no-op when `snap` is 0),
/// normalizing `-0.0` to `+0.0`.
#[inline]
fn canonical(x: f64, y: f64, snap: f64) -> P {
    if snap > 0.0 {
        P {
            x: norm_zero((x / snap).round() * snap),
            y: norm_zero((y / snap).round() * snap),
        }
    } else {
        P {
            x: norm_zero(x),
            y: norm_zero(y),
        }
    }
}

#[inline]
fn orient2d(a: P, b: P, c: P) -> Orientation {
    RobustKernel::orient2d(
        GeoCoord { x: a.x, y: a.y },
        GeoCoord { x: b.x, y: b.y },
        GeoCoord { x: c.x, y: c.y },
    )
}

#[inline]
fn on_segment_bbox(p: P, a: P, b: P) -> bool {
    p.x >= a.x.min(b.x) && p.x <= a.x.max(b.x) && p.y >= a.y.min(b.y) && p.y <= a.y.max(b.y)
}

#[inline]
fn point_on_segment(p: P, a: P, b: P) -> bool {
    on_segment_bbox(p, a, b) && orient2d(a, b, p) == Orientation::Collinear
}

/// Exact conflict test between segments `(a1, a2)` and `(b1, b2)`.
///
/// Returns `true` if the two segments cross, touch improperly, overlap
/// collinearly, or coincide as the same segment. When `allow_shared_endpoint`
/// is `true`, sharing a single endpoint is permitted provided the two segments
/// do not fold back collinearly in the same direction. Sharing BOTH endpoints
/// (coincident segments) is ALWAYS a conflict.
fn segments_conflict(a1: P, a2: P, b1: P, b2: P, allow_shared_endpoint: bool) -> bool {
    if a1.x.max(a2.x) < b1.x.min(b2.x)
        || b1.x.max(b2.x) < a1.x.min(a2.x)
        || a1.y.max(a2.y) < b1.y.min(b2.y)
        || b1.y.max(b2.y) < a1.y.min(a2.y)
    {
        return false;
    }

    let (ka1, ka2, kb1, kb2) = (key(a1), key(a2), key(b1), key(b2));

    if (ka1 == kb1 && ka2 == kb2) || (ka1 == kb2 && ka2 == kb1) {
        return true;
    }

    let shared_case = if ka1 == kb1 {
        Some((a1, a2, b2))
    } else if ka1 == kb2 {
        Some((a1, a2, b1))
    } else if ka2 == kb1 {
        Some((a2, a1, b2))
    } else if ka2 == kb2 {
        Some((a2, a1, b1))
    } else {
        None
    };

    if let Some((shared, other_a, other_b)) = shared_case {
        if !allow_shared_endpoint {
            return true;
        }
        if orient2d(shared, other_a, other_b) == Orientation::Collinear {
            let dot = (other_a.x - shared.x) * (other_b.x - shared.x)
                + (other_a.y - shared.y) * (other_b.y - shared.y);
            if dot > 0.0 {
                return true;
            }
        }
        return false;
    }

    let o1 = orient2d(a1, a2, b1);
    let o2 = orient2d(a1, a2, b2);
    let o3 = orient2d(b1, b2, a1);
    let o4 = orient2d(b1, b2, a2);

    if o1 != o2 && o3 != o4 {
        return true;
    }
    if o1 == Orientation::Collinear && on_segment_bbox(b1, a1, a2) {
        return true;
    }
    if o2 == Orientation::Collinear && on_segment_bbox(b2, a1, a2) {
        return true;
    }
    if o3 == Orientation::Collinear && on_segment_bbox(a1, b1, b2) {
        return true;
    }
    if o4 == Orientation::Collinear && on_segment_bbox(a2, b1, b2) {
        return true;
    }
    false
}

/// Exact winding number of `q` with respect to closed polygon `ring` (unclosed
/// slice; edge `(ring.last(), ring[0])` closes the loop).
fn winding_number(q: P, ring: &[P]) -> i32 {
    let n = ring.len();
    if n < 3 {
        return 0;
    }
    let mut wn = 0i32;
    for i in 0..n {
        let a = ring[i];
        let b = ring[(i + 1) % n];
        if a.y <= q.y {
            if b.y > q.y && orient2d(a, b, q) == Orientation::CounterClockwise {
                wn += 1;
            }
        } else if b.y <= q.y && orient2d(a, b, q) == Orientation::Clockwise {
            wn -= 1;
        }
    }
    wn
}

/// Returns `true` if `q` lies strictly inside or on the boundary of the swept
/// loop formed by `sub = [p_0, ..., p_k]` closed by chord `(p_k, p_0)`.
fn point_in_or_on_swept_loop(q: P, sub: &[P]) -> bool {
    let n = sub.len();
    if n < 3 {
        return false;
    }
    if point_on_segment(q, sub[0], sub[n - 1]) {
        return true;
    }
    for i in 0..(n - 1) {
        if point_on_segment(q, sub[i], sub[i + 1]) {
            return true;
        }
    }
    winding_number(q, sub) != 0
}

/// Twice the signed area of a closed ring (shoelace formula, shifted by `ring[0]`
/// for numerical stability on large projected coordinates such as UTM).
fn signed_area_2(ring: &[P]) -> f64 {
    let n = ring.len();
    if n < 3 {
        return 0.0;
    }
    let origin = ring[0];
    let mut sum = 0.0;
    for i in 0..n {
        let a = ring[i];
        let b = ring[(i + 1) % n];
        let ax = a.x - origin.x;
        let ay = a.y - origin.y;
        let bx = b.x - origin.x;
        let by = b.y - origin.y;
        sum += ax * by - bx * ay;
    }
    sum
}

// ── Spatial index entries ─────────────────────────────────────────────────────

#[derive(Clone, Copy, Debug)]
struct SegEntry {
    a: P,
    b: P,
    arc_id: usize,
    seg_idx: usize,
}

impl PartialEq for SegEntry {
    fn eq(&self, other: &Self) -> bool {
        self.arc_id == other.arc_id
            && self.seg_idx == other.seg_idx
            && key(self.a) == key(other.a)
            && key(self.b) == key(other.b)
    }
}

impl RTreeObject for SegEntry {
    type Envelope = AABB<[f64; 2]>;

    fn envelope(&self) -> Self::Envelope {
        AABB::from_corners(
            [self.a.x.min(self.b.x), self.a.y.min(self.b.y)],
            [self.a.x.max(self.b.x), self.a.y.max(self.b.y)],
        )
    }
}

#[derive(Clone, Copy, Debug)]
struct VertEntry {
    p: P,
    arc_id: usize,
    vert_idx: usize,
}

impl PartialEq for VertEntry {
    fn eq(&self, other: &Self) -> bool {
        self.arc_id == other.arc_id
            && self.vert_idx == other.vert_idx
            && key(self.p) == key(other.p)
    }
}

impl RTreeObject for VertEntry {
    type Envelope = AABB<[f64; 2]>;

    fn envelope(&self) -> Self::Envelope {
        AABB::from_point([self.p.x, self.p.y])
    }
}

fn append_arc_seg_entries(aid: usize, pts: &[P], closed: bool, out: &mut Vec<SegEntry>) {
    let seg_count = if closed {
        pts.len()
    } else {
        pts.len().saturating_sub(1)
    };
    for s in 0..seg_count {
        out.push(SegEntry {
            a: pts[s],
            b: pts[(s + 1) % pts.len()],
            arc_id: aid,
            seg_idx: s,
        });
    }
}

fn append_arc_vert_entries(aid: usize, pts: &[P], out: &mut Vec<VertEntry>) {
    for (v, &p) in pts.iter().enumerate() {
        out.push(VertEntry {
            p,
            arc_id: aid,
            vert_idx: v,
        });
    }
}

fn update_arc_in_trees(
    aid: usize,
    old_pts: &[P],
    new_pts: &[P],
    closed: bool,
    seg_tree: &mut RTree<SegEntry>,
    vert_tree: &mut RTree<VertEntry>,
) {
    let mut old_segs = Vec::with_capacity(old_pts.len());
    append_arc_seg_entries(aid, old_pts, closed, &mut old_segs);
    for s in old_segs {
        seg_tree.remove(&s);
    }
    let mut new_segs = Vec::with_capacity(new_pts.len());
    append_arc_seg_entries(aid, new_pts, closed, &mut new_segs);
    for s in new_segs {
        seg_tree.insert(s);
    }

    let mut old_verts = Vec::with_capacity(old_pts.len());
    append_arc_vert_entries(aid, old_pts, &mut old_verts);
    for v in old_verts {
        vert_tree.remove(&v);
    }
    let mut new_verts = Vec::with_capacity(new_pts.len());
    append_arc_vert_entries(aid, new_pts, &mut new_verts);
    for v in new_verts {
        vert_tree.insert(v);
    }
}

// ── T-junction noding ─────────────────────────────────────────────────────────

#[derive(Clone, Copy, Debug)]
struct NodePoint {
    p: P,
    k: Key,
}

impl RTreeObject for NodePoint {
    type Envelope = AABB<[f64; 2]>;

    fn envelope(&self) -> Self::Envelope {
        AABB::from_point([self.p.x, self.p.y])
    }
}

/// Inserts vertices of other rings that lie on the interior of an edge `(a, b)`,
/// so non-conformal T-junction boundaries share identical edges in the topology.
///
/// When `snap_tolerance == 0.0`, only **exact** collinear T-junctions
/// (`orient2d(a, b, p) == Collinear`) are split so no non-collinear input edge
/// is ever bent or altered. When `snap_tolerance > 0.0`, vertices within
/// `snap_tolerance * 0.5` of the edge interior are snapped in as T-junctions.
fn node_t_junctions(
    rings: &mut [Vec<P>],
    ring_zms: &mut [ZmMap],
    origins: &[RingOrigin],
    snap_tolerance: f64,
) {
    if rings.len() < 2 {
        return;
    }
    let mut unique: HashMap<Key, P> = HashMap::new();
    let mut poly_part_keys: HashMap<(usize, Vec<usize>, usize), HashSet<Key>> = HashMap::new();
    let fuzzy_snap = snap_tolerance > 0.0;
    for (ri, ring) in rings.iter().enumerate() {
        for &p in ring {
            unique.entry(key(p)).or_insert(p);
        }
        if fuzzy_snap {
            let part_id = (
                origins[ri].feature,
                origins[ri].slot.collection_path.clone(),
                origins[ri].slot.part,
            );
            poly_part_keys
                .entry(part_id)
                .or_default()
                .extend(ring.iter().map(|&p| key(p)));
        }
    }
    let tree = RTree::bulk_load(
        unique
            .into_iter()
            .map(|(k, p)| NodePoint { p, k })
            .collect::<Vec<_>>(),
    );

    for (ri, ring) in rings.iter_mut().enumerate() {
        let n = ring.len();
        if n < 3 {
            continue;
        }
        let own_keys: HashSet<Key> = ring.iter().map(|&p| key(p)).collect();
        let same_part_keys = fuzzy_snap
            .then(|| {
                let part_id = (
                    origins[ri].feature,
                    origins[ri].slot.collection_path.clone(),
                    origins[ri].slot.part,
                );
                poly_part_keys.get(&part_id)
            })
            .flatten();
        let mut rebuilt: Vec<P> = Vec::with_capacity(n);
        let mut changed = false;

        for i in 0..n {
            let a = ring[i];
            let b = ring[(i + 1) % n];
            rebuilt.push(a);

            let seg_len = dist(a, b);
            if seg_len <= 0.0 {
                continue;
            }
            let eps = if fuzzy_snap {
                snap_tolerance * 0.5
            } else {
                0.0
            };
            let env = AABB::from_corners(
                [a.x.min(b.x) - eps, a.y.min(b.y) - eps],
                [a.x.max(b.x) + eps, a.y.max(b.y) + eps],
            );

            let dx = b.x - a.x;
            let dy = b.y - a.y;
            let len2 = dx * dx + dy * dy;

            let mut hits: Vec<(f64, P)> = Vec::new();
            for np in tree.locate_in_envelope_intersecting(env) {
                if own_keys.contains(&np.k) {
                    continue;
                }
                if fuzzy_snap && same_part_keys.is_some_and(|s| s.contains(&np.k)) {
                    continue;
                }
                if !fuzzy_snap {
                    // Exact collinearity test: zero edge bending when snapping is off.
                    if !point_on_segment(np.p, a, b) {
                        continue;
                    }
                    let t = ((np.p.x - a.x) * dx + (np.p.y - a.y) * dy) / len2;
                    if t > 0.0 && t < 1.0 {
                        hits.push((t, np.p));
                    }
                } else {
                    let t = ((np.p.x - a.x) * dx + (np.p.y - a.y) * dy) / len2;
                    if t <= 1e-12 || t >= 1.0 - 1e-12 {
                        continue;
                    }
                    if dist(np.p, a) <= eps || dist(np.p, b) <= eps {
                        continue;
                    }
                    let proj = P {
                        x: a.x + t * dx,
                        y: a.y + t * dy,
                    };
                    if dist(np.p, proj) <= eps {
                        hits.push((t, np.p));
                    }
                }
            }

            if !hits.is_empty() {
                changed = true;
                hits.sort_by(|u, v| u.0.total_cmp(&v.0));
                let ep_zm = ring_zms[ri].as_ref().map(|map| {
                    let za = map.get(&key(a)).and_then(|v| v.first().copied());
                    let zb = map.get(&key(b)).and_then(|v| v.first().copied());
                    (za, zb)
                });
                for (t, p) in hits {
                    if rebuilt.last().is_none_or(|last| key(*last) != key(p)) {
                        rebuilt.push(p);
                        if let (Some(map), Some((Some((za, ma)), Some((zb, mb))))) =
                            (ring_zms[ri].as_mut(), ep_zm)
                        {
                            let interp_z = match (za, zb) {
                                (Some(z0), Some(z1)) => Some(z0 + t * (z1 - z0)),
                                _ => None,
                            };
                            let interp_m = match (ma, mb) {
                                (Some(m0), Some(m1)) => Some(m0 + t * (m1 - m0)),
                                _ => None,
                            };
                            if interp_z.is_some() || interp_m.is_some() {
                                map.entry(key(p)).or_default().push((interp_z, interp_m));
                            }
                        }
                    }
                }
            }
        }

        if changed {
            while rebuilt.len() >= 2 && key(rebuilt[0]) == key(*rebuilt.last().unwrap()) {
                rebuilt.pop();
            }
            *ring = rebuilt;
        }
    }
}

// ── Recursive ring & line collection ─────────────────────────────────────────

struct RingOrigin {
    feature: usize,
    slot: RingSlot,
}

#[derive(Clone, PartialEq, Eq)]
struct RingSlot {
    /// Nested GeometryCollection child indices (empty for top-level geometries).
    collection_path: Vec<usize>,
    part: usize,
    /// `None` for exterior ring, `Some(h)` for interior hole `h`.
    hole: Option<usize>,
}

/// Returns true if any segment of open `line` conflicts with any segment in `tree`.
fn line_conflicts_with_tree(line: &[P], tree: &RTree<SegEntry>) -> bool {
    for pair in line.windows(2) {
        let (a, b) = (pair[0], pair[1]);
        let env = AABB::from_corners([a.x.min(b.x), a.y.min(b.y)], [a.x.max(b.x), a.y.max(b.y)]);
        for seg in tree.locate_in_envelope_intersecting(env) {
            if segments_conflict(a, b, seg.a, seg.b, true) {
                return true;
            }
        }
    }
    false
}

/// Returns true if two closed rings touch or intersect along any segment or vertex.
fn rings_touch_or_cross(r1: &[P], r2: &[P]) -> bool {
    if r1.len() < 2 || r2.len() < 2 {
        return false;
    }
    let e1 = slice_aabb(r1);
    let e2 = slice_aabb(r2);
    if e1.upper()[0] < e2.lower()[0]
        || e2.upper()[0] < e1.lower()[0]
        || e1.upper()[1] < e2.lower()[1]
        || e2.upper()[1] < e1.lower()[1]
    {
        return false;
    }
    for i in 0..r1.len() {
        let a1 = r1[i];
        let a2 = r1[(i + 1) % r1.len()];
        for j in 0..r2.len() {
            let b1 = r2[j];
            let b2 = r2[(j + 1) % r2.len()];
            if segments_conflict(a1, a2, b1, b2, false) {
                return true;
            }
        }
    }
    false
}

/// Returns the effective snap tolerance for a polygon part: falls back to `0.0`
/// if snapping causes any hole to touch/cross its exterior ring (or another
/// hole) when the unsnapped rings were disjoint.
fn safe_polygon_part_snap(exterior: &Ring, interiors: &[Ring], snap: f64) -> f64 {
    if snap <= 0.0 || interiors.is_empty() {
        return snap;
    }
    let (ext_snap, _) = ring_points_with_zm(exterior, snap);
    if ext_snap.len() < 3 {
        return snap;
    }
    let (ext_raw, _) = ring_points_with_zm(exterior, 0.0);
    let mut holes_snap: Vec<Vec<P>> = Vec::with_capacity(interiors.len());
    let mut holes_raw: Vec<Vec<P>> = Vec::with_capacity(interiors.len());
    for h in interiors {
        let (hs, _) = ring_points_with_zm(h, snap);
        let (hr, _) = ring_points_with_zm(h, 0.0);
        if hs.len() >= 3
            && rings_touch_or_cross(&ext_snap, &hs)
            && !rings_touch_or_cross(&ext_raw, &hr)
        {
            return 0.0;
        }
        holes_snap.push(hs);
        holes_raw.push(hr);
    }
    for i in 0..holes_snap.len() {
        if holes_snap[i].len() < 3 {
            continue;
        }
        for j in (i + 1)..holes_snap.len() {
            if holes_snap[j].len() < 3 {
                continue;
            }
            if rings_touch_or_cross(&holes_snap[i], &holes_snap[j])
                && !rings_touch_or_cross(&holes_raw[i], &holes_raw[j])
            {
                return 0.0;
            }
        }
    }
    snap
}

#[allow(clippy::too_many_arguments)]
fn collect_rings_rec(
    geom: &Geometry,
    feature: usize,
    path: &mut Vec<usize>,
    snap: f64,
    rings: &mut Vec<Vec<P>>,
    origins: &mut Vec<RingOrigin>,
    zms: &mut Vec<ZmMap>,
    static_barriers: &mut Vec<Vec<P>>,
) {
    let mut push_ring = |ring: &Ring, slot: RingSlot, eff_snap: f64| {
        let (pts, zm) = ring_points_with_zm(ring, eff_snap);
        if pts.len() >= 3 {
            rings.push(pts);
            origins.push(RingOrigin { feature, slot });
            zms.push(zm);
        } else {
            let (raw, _) = ring_points_with_zm(ring, 0.0);
            if !raw.is_empty() {
                static_barriers.push(raw);
            }
        }
    };

    match geom {
        Geometry::Polygon {
            exterior,
            interiors,
        } => {
            let eff_snap = safe_polygon_part_snap(exterior, interiors, snap);
            push_ring(
                exterior,
                RingSlot {
                    collection_path: path.clone(),
                    part: 0,
                    hole: None,
                },
                eff_snap,
            );
            for (h, hole) in interiors.iter().enumerate() {
                push_ring(
                    hole,
                    RingSlot {
                        collection_path: path.clone(),
                        part: 0,
                        hole: Some(h),
                    },
                    eff_snap,
                );
            }
        }
        Geometry::MultiPolygon(parts) => {
            for (p, (exterior, interiors)) in parts.iter().enumerate() {
                let eff_snap = safe_polygon_part_snap(exterior, interiors, snap);
                push_ring(
                    exterior,
                    RingSlot {
                        collection_path: path.clone(),
                        part: p,
                        hole: None,
                    },
                    eff_snap,
                );
                for (h, hole) in interiors.iter().enumerate() {
                    push_ring(
                        hole,
                        RingSlot {
                            collection_path: path.clone(),
                            part: p,
                            hole: Some(h),
                        },
                        eff_snap,
                    );
                }
            }
        }
        Geometry::GeometryCollection(items) => {
            for (item_idx, item) in items.iter().enumerate() {
                path.push(item_idx);
                collect_rings_rec(
                    item,
                    feature,
                    path,
                    snap,
                    rings,
                    origins,
                    zms,
                    static_barriers,
                );
                path.pop();
            }
        }
        _ => {}
    }
}

/// Collects all polygon rings (including nested GeometryCollections) at their
/// exact current coordinates for use as static barriers during line
/// simplification.
fn collect_barrier_rings_rec(geom: &Geometry, out: &mut Vec<Vec<P>>) {
    match geom {
        Geometry::Polygon {
            exterior,
            interiors,
        } => {
            let (ext, _) = ring_points_with_zm(exterior, 0.0);
            if !ext.is_empty() {
                out.push(ext);
            }
            for h in interiors {
                let (hp, _) = ring_points_with_zm(h, 0.0);
                if !hp.is_empty() {
                    out.push(hp);
                }
            }
        }
        Geometry::MultiPolygon(parts) => {
            for (exterior, interiors) in parts {
                let (ext, _) = ring_points_with_zm(exterior, 0.0);
                if !ext.is_empty() {
                    out.push(ext);
                }
                for h in interiors {
                    let (hp, _) = ring_points_with_zm(h, 0.0);
                    if !hp.is_empty() {
                        out.push(hp);
                    }
                }
            }
        }
        Geometry::GeometryCollection(items) => {
            for item in items {
                collect_barrier_rings_rec(item, out);
            }
        }
        _ => {}
    }
}

/// Collects all line chains (including nested GeometryCollections) as static
/// barriers during polygon simplification in mixed polygon+line layers.
fn collect_barrier_lines_rec(geom: &Geometry, snap: f64, out: &mut Vec<Vec<P>>) {
    let mut push = |coords: &[Coord]| {
        let (pts, _) = line_points_with_zm(coords, snap);
        if pts.len() >= 2 {
            out.push(pts);
        } else {
            let (raw, _) = line_points_with_zm(coords, 0.0);
            if !raw.is_empty() {
                out.push(raw);
            }
        }
    };
    match geom {
        Geometry::LineString(coords) => push(coords),
        Geometry::MultiLineString(parts) => {
            for coords in parts {
                push(coords);
            }
        }
        Geometry::GeometryCollection(items) => {
            for item in items {
                collect_barrier_lines_rec(item, snap, out);
            }
        }
        _ => {}
    }
}

/// Extracts a ring's canonical vertices and optional per-vertex `(z, m)` map,
/// dropping consecutive duplicates and the closing duplicate. Returns empty if
/// any coordinate is non-finite.
fn ring_points_with_zm(ring: &Ring, snap: f64) -> (Vec<P>, ZmMap) {
    let has_zm = ring.coords().iter().any(|c| c.z.is_some() || c.m.is_some());
    let mut pts: Vec<P> = Vec::with_capacity(ring.len());
    let mut zms: Vec<(Option<f64>, Option<f64>)> = if has_zm {
        Vec::with_capacity(ring.len())
    } else {
        Vec::new()
    };
    for c in ring.coords() {
        if !c.x.is_finite() || !c.y.is_finite() {
            return (Vec::new(), None);
        }
        let p = canonical(c.x, c.y, snap);
        if pts.last().is_none_or(|last| key(*last) != key(p)) {
            pts.push(p);
            if has_zm {
                zms.push((c.z, c.m));
            }
        }
    }
    while pts.len() >= 2 && key(pts[0]) == key(*pts.last().unwrap()) {
        pts.pop();
        if has_zm {
            zms.pop();
        }
    }
    let zm_map = if has_zm {
        let mut map: HashMap<Key, Vec<(Option<f64>, Option<f64>)>> =
            HashMap::with_capacity(pts.len());
        for (&p, &zm) in pts.iter().zip(&zms) {
            map.entry(key(p)).or_default().push(zm);
        }
        Some(map)
    } else {
        None
    };
    (pts, zm_map)
}

struct LineOrigin {
    feature: usize,
    slot: LineSlot,
}

#[derive(Clone, PartialEq, Eq)]
struct LineSlot {
    collection_path: Vec<usize>,
    /// `None` for LineString, `Some(p)` for MultiLineString part `p`.
    part: Option<usize>,
}

fn line_points_with_zm(coords: &[Coord], snap: f64) -> (Vec<P>, LineZm) {
    let has_zm = coords.iter().any(|c| c.z.is_some() || c.m.is_some());
    let mut pts: Vec<P> = Vec::with_capacity(coords.len());
    let mut zms: Vec<(Option<f64>, Option<f64>)> = if has_zm {
        Vec::with_capacity(coords.len())
    } else {
        Vec::new()
    };
    for c in coords {
        if !c.x.is_finite() || !c.y.is_finite() {
            return (Vec::new(), None);
        }
        let p = canonical(c.x, c.y, snap);
        if pts.last().is_none_or(|last| key(*last) != key(p)) {
            pts.push(p);
            if has_zm {
                zms.push((c.z, c.m));
            }
        }
    }
    (pts, has_zm.then_some(zms))
}

#[allow(clippy::too_many_arguments)]
fn collect_lines_rec(
    geom: &Geometry,
    feature: usize,
    path: &mut Vec<usize>,
    snap: f64,
    lines: &mut Vec<Vec<P>>,
    raw_lines: &mut Vec<Vec<P>>,
    origins: &mut Vec<LineOrigin>,
    zms: &mut Vec<LineZm>,
    raw_zms: &mut Vec<LineZm>,
    static_barriers: &mut Vec<Vec<P>>,
) {
    let mut push_line = |coords: &[Coord], slot: LineSlot| {
        let (pts, zm) = line_points_with_zm(coords, snap);
        let (raw, rzm) = if snap > 0.0 {
            line_points_with_zm(coords, 0.0)
        } else {
            (Vec::new(), None)
        };
        if pts.len() >= 2 {
            lines.push(pts);
            raw_lines.push(raw);
            origins.push(LineOrigin { feature, slot });
            zms.push(zm);
            raw_zms.push(rzm);
        } else {
            let fallback = if snap > 0.0 {
                raw
            } else {
                line_points_with_zm(coords, 0.0).0
            };
            if !fallback.is_empty() {
                static_barriers.push(fallback);
            }
        }
    };

    match geom {
        Geometry::LineString(coords) => {
            push_line(
                coords,
                LineSlot {
                    collection_path: path.clone(),
                    part: None,
                },
            );
        }
        Geometry::MultiLineString(parts) => {
            for (p, coords) in parts.iter().enumerate() {
                push_line(
                    coords,
                    LineSlot {
                        collection_path: path.clone(),
                        part: Some(p),
                    },
                );
            }
        }
        Geometry::GeometryCollection(items) => {
            for (item_idx, item) in items.iter().enumerate() {
                path.push(item_idx);
                collect_lines_rec(
                    item,
                    feature,
                    path,
                    snap,
                    lines,
                    raw_lines,
                    origins,
                    zms,
                    raw_zms,
                    static_barriers,
                );
                path.pop();
            }
        }
        _ => {}
    }
}

// ── Arc-node topology ────────────────────────────────────────────────────────

struct Arc {
    pts: Vec<P>,
    closed: bool,
    shared: bool,
}

struct RingArcs {
    refs: Vec<(usize, bool)>,
}

struct Topology {
    arcs: Vec<Arc>,
    ring_arcs: Vec<RingArcs>,
    arc_rings: Vec<Vec<usize>>,
}

impl Topology {
    fn build(rings: &[Vec<P>]) -> Topology {
        let mut edges: BTreeSet<(Key, Key)> = BTreeSet::new();
        let mut neighbors: HashMap<Key, BTreeSet<Key>> = HashMap::new();
        let mut coord: HashMap<Key, P> = HashMap::new();

        for ring in rings {
            let n = ring.len();
            for i in 0..n {
                let (a, b) = (ring[i], ring[(i + 1) % n]);
                coord.entry(key(a)).or_insert(a);
                coord.entry(key(b)).or_insert(b);
                if key(a) == key(b) {
                    continue;
                }
                edges.insert(edge_key(a, b));
                neighbors.entry(key(a)).or_default().insert(key(b));
                neighbors.entry(key(b)).or_default().insert(key(a));
            }
        }

        let is_node = |k: &Key| neighbors.get(k).map(|s| s.len()).unwrap_or(0) != 2;

        let mut edge_ring_count: HashMap<(Key, Key), usize> = HashMap::new();
        for ring in rings {
            let n = ring.len();
            let mut seen: HashSet<(Key, Key)> = HashSet::new();
            for i in 0..n {
                let e = edge_key(ring[i], ring[(i + 1) % n]);
                if e.0 != e.1 && seen.insert(e) {
                    *edge_ring_count.entry(e).or_default() += 1;
                }
            }
        }

        let mut arcs: Vec<Arc> = Vec::new();
        let mut edge_arc: HashMap<(Key, Key), usize> = HashMap::new();
        let mut used: HashSet<(Key, Key)> = HashSet::new();

        let mut node_keys: Vec<Key> = coord.keys().copied().filter(|k| is_node(k)).collect();
        node_keys.sort_unstable();

        for nk in &node_keys {
            let start = coord[nk];
            let nbr_list: Vec<P> = neighbors
                .get(nk)
                .map(|s| s.iter().map(|k| coord[k]).collect())
                .unwrap_or_default();
            for nbr in nbr_list {
                let e0 = edge_key(start, nbr);
                if used.contains(&e0) {
                    continue;
                }
                let arc = walk_arc(start, nbr, &is_node, &neighbors, &coord, &mut used);
                record_arc(arc, false, &edge_ring_count, &mut arcs, &mut edge_arc);
            }
        }

        for e in &edges {
            if used.contains(e) {
                continue;
            }
            let a = coord[&e.0];
            let b = coord[&e.1];
            let mut arc = walk_arc(a, b, &is_node, &neighbors, &coord, &mut used);
            while arc.len() >= 2 && key(arc[0]) == key(*arc.last().unwrap()) {
                arc.pop();
            }
            canonicalize_closed_loop(&mut arc);
            record_arc(arc, true, &edge_ring_count, &mut arcs, &mut edge_arc);
        }

        let node_set: HashSet<Key> = node_keys.into_iter().collect();
        let ring_arcs: Vec<RingArcs> = rings
            .iter()
            .map(|ring| decompose_ring(ring, &node_set, &edge_arc, &arcs))
            .collect();

        let mut arc_rings: Vec<Vec<usize>> = vec![Vec::new(); arcs.len()];
        for (ri, ra) in ring_arcs.iter().enumerate() {
            for &(aid, _) in &ra.refs {
                if arc_rings[aid].last() != Some(&ri) {
                    arc_rings[aid].push(ri);
                }
            }
        }
        for list in &mut arc_rings {
            list.sort_unstable();
            list.dedup();
        }

        Topology {
            arcs,
            ring_arcs,
            arc_rings,
        }
    }

    fn reassemble_ring(&self, ri: usize, arc_pts: &[Vec<P>]) -> Vec<P> {
        self.reassemble_ring_with_override(ri, arc_pts, None)
    }

    fn reassemble_ring_with_override(
        &self,
        ri: usize,
        arc_pts: &[Vec<P>],
        override_arc: Option<(usize, &[P])>,
    ) -> Vec<P> {
        let mut out: Vec<P> = Vec::new();
        for &(aid, forward) in &self.ring_arcs[ri].refs {
            let pts: &[P] = match override_arc {
                Some((oid, cand)) if oid == aid => cand,
                _ => &arc_pts[aid],
            };
            let mut seq: Vec<P> = if forward {
                pts.to_vec()
            } else {
                pts.iter().rev().copied().collect()
            };
            if out.is_empty() {
                out.append(&mut seq);
            } else {
                out.extend(seq.into_iter().skip(1));
            }
        }
        while out.len() >= 2 && key(out[0]) == key(*out.last().unwrap()) {
            out.pop();
        }
        out
    }
}

fn canonicalize_closed_loop(pts: &mut [P]) {
    if pts.len() < 2 {
        return;
    }
    let min_idx = pts
        .iter()
        .enumerate()
        .min_by(|(_, a), (_, b)| a.x.total_cmp(&b.x).then_with(|| a.y.total_cmp(&b.y)))
        .map(|(i, _)| i)
        .unwrap_or(0);
    pts.rotate_left(min_idx);
}

fn walk_arc(
    start: P,
    first: P,
    is_node: &impl Fn(&Key) -> bool,
    neighbors: &HashMap<Key, BTreeSet<Key>>,
    coord: &HashMap<Key, P>,
    used: &mut HashSet<(Key, Key)>,
) -> Vec<P> {
    let mut arc = vec![start, first];
    used.insert(edge_key(start, first));
    let mut prev = start;
    let mut cur = first;
    while !is_node(&key(cur)) {
        let nbrs = &neighbors[&key(cur)];
        let next_key = nbrs.iter().find(|&&nk| nk != key(prev));
        let Some(&nk) = next_key else { break };
        let next = coord[&nk];
        let e = edge_key(cur, next);
        if used.contains(&e) {
            break;
        }
        used.insert(e);
        arc.push(next);
        prev = cur;
        cur = next;
        if key(cur) == key(start) {
            break;
        }
    }
    arc
}

fn record_arc(
    pts: Vec<P>,
    closed: bool,
    edge_ring_count: &HashMap<(Key, Key), usize>,
    arcs: &mut Vec<Arc>,
    edge_arc: &mut HashMap<(Key, Key), usize>,
) {
    if pts.len() < 2 {
        return;
    }
    let id = arcs.len();
    let mut shared = false;
    let seg_count = if closed { pts.len() } else { pts.len() - 1 };
    for i in 0..seg_count {
        let e = edge_key(pts[i], pts[(i + 1) % pts.len()]);
        edge_arc.insert(e, id);
        if edge_ring_count.get(&e).copied().unwrap_or(0) > 1 {
            shared = true;
        }
    }
    arcs.push(Arc {
        pts,
        closed,
        shared,
    });
}

fn decompose_ring(
    ring: &[P],
    nodes: &HashSet<Key>,
    edge_arc: &HashMap<(Key, Key), usize>,
    arcs: &[Arc],
) -> RingArcs {
    let n = ring.len();
    let start = (0..n).find(|&i| nodes.contains(&key(ring[i])));
    let Some(s0) = start else {
        let e = edge_key(ring[0], ring[1]);
        let refs = edge_arc
            .get(&e)
            .map(|&aid| vec![(aid, closed_forward(ring, &arcs[aid]))])
            .unwrap_or_default();
        return RingArcs { refs };
    };

    let mut refs = Vec::new();
    let mut i = s0;
    let mut guard = 0;
    loop {
        let e = edge_key(ring[i], ring[(i + 1) % n]);
        let Some(&aid) = edge_arc.get(&e) else { break };
        let arc = &arcs[aid];
        let is_self_loop =
            !arc.closed && arc.pts.len() >= 3 && key(arc.pts[0]) == key(*arc.pts.last().unwrap());
        let forward = if is_self_loop {
            key(ring[(i + 1) % n]) == key(arc.pts[1])
        } else {
            key(ring[i]) == key(arc.pts[0])
        };
        refs.push((aid, forward));
        i = (i + arc.pts.len().saturating_sub(1)) % n;
        guard += 1;
        if i == s0 || guard > n {
            break;
        }
    }
    RingArcs { refs }
}

fn closed_forward(ring: &[P], arc: &Arc) -> bool {
    if arc.pts.len() < 2 || ring.len() < 2 {
        return true;
    }
    let start_k = key(ring[0]);
    if let Some(pos) = arc.pts.iter().position(|p| key(*p) == start_k) {
        let next_in_arc = key(arc.pts[(pos + 1) % arc.pts.len()]);
        return key(ring[1 % ring.len()]) == next_in_arc;
    }
    true
}

// ── Incremental topology-safe Douglas-Peucker ────────────────────────────────

/// Marks `split_idx` as kept inside span `(i, j)`, re-runs Douglas-Peucker on
/// both child spans `(i, split_idx)` and `(split_idx, j)` so every omitted
/// vertex stays within `tol`, and returns all newly kept indices strictly
/// inside `(i, j)` in ascending order.
fn split_and_recheck_rdp(
    chain: &[P],
    i: usize,
    j: usize,
    split_idx: usize,
    tol: f64,
    keep: &mut [bool],
) -> Vec<usize> {
    let mut added = Vec::new();
    if !keep[split_idx] {
        keep[split_idx] = true;
        added.push(split_idx);
    }
    rdp_mark_collect(chain, i, split_idx, tol, keep, &mut added);
    rdp_mark_collect(chain, split_idx, j, tol, keep, &mut added);
    added.sort_unstable();
    added
}

/// Checks whether span `(i, j)` (`j > i + 1`) conflicts with any **other**
/// arc's segments or vertices in `seg_tree`/`vert_tree`. Because other arcs do
/// not move while `aid` is being simplified, a span that passes this check
/// never needs to be re-tested against other arcs.
fn span_conflicts_other_arcs(
    aid: usize,
    chain: &[P],
    i: usize,
    j: usize,
    seg_tree: &RTree<SegEntry>,
    vert_tree: &RTree<VertEntry>,
) -> bool {
    let a = chain[i];
    let b = chain[j];
    let ka = key(a);
    let kb = key(b);

    let chord_env = AABB::from_corners([a.x.min(b.x), a.y.min(b.y)], [a.x.max(b.x), a.y.max(b.y)]);
    for seg in seg_tree.locate_in_envelope_intersecting(chord_env) {
        if seg.arc_id == aid {
            continue;
        }
        if segments_conflict(a, b, seg.a, seg.b, true) {
            return true;
        }
    }

    let sub = &chain[i..=j];
    let sweep_env = slice_aabb(sub);
    for v in vert_tree.locate_in_envelope_intersecting(sweep_env) {
        if v.arc_id == aid {
            continue;
        }
        let kv = key(v.p);
        if kv == ka || kv == kb {
            continue;
        }
        if point_in_or_on_swept_loop(v.p, sub) {
            return true;
        }
    }
    false
}

/// Resolves all external-arc conflicts for the spans in `initial_spans` in a
/// single incremental stack pass, without rescanning `keep[0..m]` or re-testing
/// unchanged spans. Appends every newly kept vertex index to `all_added`.
#[allow(clippy::too_many_arguments)]
fn resolve_external_spans(
    aid: usize,
    chain: &[P],
    tol: f64,
    keep: &mut [bool],
    mut stack: Vec<(usize, usize)>,
    seg_tree: &RTree<SegEntry>,
    vert_tree: &RTree<VertEntry>,
    all_added: &mut Vec<usize>,
) -> usize {
    let mut refinements = 0usize;
    while let Some((i, j)) = stack.pop() {
        if j <= i + 1 {
            continue;
        }
        if span_conflicts_other_arcs(aid, chain, i, j, seg_tree, vert_tree) {
            let split_idx = best_split(chain, i, j);
            let added = split_and_recheck_rdp(chain, i, j, split_idx, tol, keep);
            refinements += 1;
            let mut prev = i;
            for &idx in &added {
                all_added.push(idx);
                if idx > prev + 1 {
                    stack.push((prev, idx));
                }
                prev = idx;
            }
            if j > prev + 1 {
                stack.push((prev, j));
            }
        }
    }
    refinements
}

/// Splits span `kept[span_pos]..kept[span_pos + 1]` at `split_idx`, re-runs
/// Douglas-Peucker on both children, resolves any external-arc conflicts on
/// the newly formed child spans only, and splices all newly kept indices into
/// `kept` in place. Returns `(refinements_added, newly_added_indices)`.
#[allow(clippy::too_many_arguments)]
fn refine_span_in_place(
    aid: usize,
    chain: &[P],
    tol: f64,
    keep: &mut [bool],
    kept: &mut Vec<usize>,
    span_pos: usize,
    split_idx: usize,
    seg_tree: &RTree<SegEntry>,
    vert_tree: &RTree<VertEntry>,
) -> (usize, Vec<usize>) {
    let i = kept[span_pos];
    let j = kept[span_pos + 1];
    let mut added = split_and_recheck_rdp(chain, i, j, split_idx, tol, keep);

    let mut sub_stack = Vec::new();
    let mut prev = i;
    for &idx in &added {
        if idx > prev + 1 {
            sub_stack.push((prev, idx));
        }
        prev = idx;
    }
    if j > prev + 1 {
        sub_stack.push((prev, j));
    }

    let ext_refs = resolve_external_spans(
        aid, chain, tol, keep, sub_stack, seg_tree, vert_tree, &mut added,
    );
    added.sort_unstable();
    added.dedup();
    kept.splice((span_pos + 1)..(span_pos + 1), added.iter().copied());
    (1 + ext_refs, added)
}

#[inline]
fn slice_aabb(pts: &[P]) -> AABB<[f64; 2]> {
    let mut min_x = f64::INFINITY;
    let mut min_y = f64::INFINITY;
    let mut max_x = f64::NEG_INFINITY;
    let mut max_y = f64::NEG_INFINITY;
    for &p in pts {
        min_x = min_x.min(p.x);
        min_y = min_y.min(p.y);
        max_x = max_x.max(p.x);
        max_y = max_y.max(p.y);
    }
    AABB::from_corners([min_x, min_y], [max_x, max_y])
}

/// Checks simplified spans of `aid` against kept vertices of `aid` itself
/// (outside each span `i..=j`). Uses `clean_same_arc` to skip spans already
/// verified unless a newly added vertex fell inside their AABB.
fn find_same_arc_swept_split(
    aid: usize,
    chain: &[P],
    keep: &[bool],
    kept: &[usize],
    vert_tree: &RTree<VertEntry>,
    clean_same_arc: &mut HashSet<(usize, usize)>,
) -> Option<(usize, usize)> {
    for (s_pos, pair) in kept.windows(2).enumerate() {
        let (i, j) = (pair[0], pair[1]);
        if j <= i + 1 || clean_same_arc.contains(&(i, j)) {
            continue;
        }
        let ka = key(chain[i]);
        let kb = key(chain[j]);
        let sub = &chain[i..=j];
        let sweep_env = slice_aabb(sub);
        let mut conflict = false;
        for v in vert_tree.locate_in_envelope_intersecting(sweep_env) {
            if v.arc_id != aid {
                continue;
            }
            if (v.vert_idx >= i && v.vert_idx <= j) || v.vert_idx >= keep.len() || !keep[v.vert_idx]
            {
                continue;
            }
            let kv = key(v.p);
            if kv == ka || kv == kb {
                continue;
            }
            if point_in_or_on_swept_loop(v.p, sub) {
                conflict = true;
                break;
            }
        }
        if conflict {
            return Some((s_pos, best_split(chain, i, j)));
        }
        clean_same_arc.insert((i, j));
    }
    None
}

/// Invalidates cached same-arc swept checks only for spans whose bounding box
/// could contain any of the newly restored vertices.
fn invalidate_same_arc_cache(
    chain: &[P],
    kept: &[usize],
    added: &[usize],
    clean_same_arc: &mut HashSet<(usize, usize)>,
) {
    if added.is_empty() || clean_same_arc.is_empty() {
        return;
    }
    let mut min_x = f64::INFINITY;
    let mut min_y = f64::INFINITY;
    let mut max_x = f64::NEG_INFINITY;
    let mut max_y = f64::NEG_INFINITY;
    for &idx in added {
        let p = chain[idx];
        min_x = min_x.min(p.x);
        min_y = min_y.min(p.y);
        max_x = max_x.max(p.x);
        max_y = max_y.max(p.y);
    }
    for pair in kept.windows(2) {
        let span = (pair[0], pair[1]);
        if !clean_same_arc.contains(&span) {
            continue;
        }
        let env = slice_aabb(&chain[span.0..=span.1]);
        let lo = env.lower();
        let hi = env.upper();
        if !(hi[0] < min_x || lo[0] > max_x || hi[1] < min_y || lo[1] > max_y) {
            clean_same_arc.remove(&span);
        }
    }
}

/// Topology-safe Douglas-Peucker for one polygon coverage arc.
/// Returns `(simplified_pts, refined_span_count)`.
#[allow(clippy::too_many_arguments)]
fn simplify_arc_topo_safe(
    aid: usize,
    orig: &[P],
    closed: bool,
    tol: f64,
    topo: &Topology,
    current_arcs: &[Vec<P>],
    orig_areas: &[f64],
    seg_tree: &RTree<SegEntry>,
    vert_tree: &RTree<VertEntry>,
) -> (Vec<P>, usize) {
    let mut chain: Vec<P> = orig.to_vec();
    if closed {
        if chain.len() < 4 {
            return (orig.to_vec(), 0);
        }
        chain.push(orig[0]);
    }
    let m = chain.len();
    let is_loop = closed || (m >= 2 && key(chain[0]) == key(chain[m - 1]));
    if (!is_loop && m < 3) || (is_loop && m < 5) {
        return (orig.to_vec(), 0);
    }

    // Step 1: initial Douglas-Peucker keep mask.
    let mut keep = initial_dp_keep_mask(&chain, is_loop, None, tol);
    let init_kept: Vec<usize> = (0..m).filter(|&i| keep[i]).collect();

    // Phase 1: resolve ALL external-arc conflicts in one incremental pass.
    let init_stack: Vec<(usize, usize)> = init_kept
        .windows(2)
        .filter_map(|w| (w[1] > w[0] + 1).then_some((w[0], w[1])))
        .collect();
    let mut dummy_added = Vec::new();
    let mut refinements = resolve_external_spans(
        aid,
        &chain,
        tol,
        &mut keep,
        init_stack,
        seg_tree,
        vert_tree,
        &mut dummy_added,
    );

    let mut kept: Vec<usize> = (0..m).filter(|&i| keep[i]).collect();
    let mut clean_same_arc: HashSet<(usize, usize)> = HashSet::new();

    // Phase 2: resolve same-arc swept vertices, self-intersections, and
    // incident ring area/orientation invariants incrementally.
    loop {
        if let Some((span_pos, split_idx)) =
            find_same_arc_swept_split(aid, &chain, &keep, &kept, vert_tree, &mut clean_same_arc)
        {
            let (r, added) = refine_span_in_place(
                aid, &chain, tol, &mut keep, &mut kept, span_pos, split_idx, seg_tree, vert_tree,
            );
            refinements += r;
            invalidate_same_arc_cache(&chain, &kept, &added, &mut clean_same_arc);
            continue;
        }

        if let Some((span_pos, split_idx)) = find_self_conflict_split(&chain, &kept, is_loop) {
            let (r, added) = refine_span_in_place(
                aid, &chain, tol, &mut keep, &mut kept, span_pos, split_idx, seg_tree, vert_tree,
            );
            refinements += r;
            invalidate_same_arc_cache(&chain, &kept, &added, &mut clean_same_arc);
            continue;
        }

        let candidate: Vec<P> = if closed {
            kept[..kept.len() - 1]
                .iter()
                .map(|&idx| chain[idx])
                .collect()
        } else {
            kept.iter().map(|&idx| chain[idx]).collect()
        };

        let mut ring_ok = true;
        for &ri in &topo.arc_rings[aid] {
            let reassembled =
                topo.reassemble_ring_with_override(ri, current_arcs, Some((aid, &candidate)));
            if reassembled.len() < 3 {
                ring_ok = false;
                break;
            }
            let orig_a = orig_areas[ri];
            if orig_a.abs() > 1e-24 {
                let new_a = signed_area_2(&reassembled);
                let min_area = (orig_a.abs() * 1e-12).max(1e-24);
                if new_a.abs() <= min_area || new_a.signum() != orig_a.signum() {
                    ring_ok = false;
                    break;
                }
            }
        }

        if ring_ok {
            return (candidate, refinements);
        }

        if let Some((span_pos, split_idx)) = highest_deviation_split(&chain, &kept) {
            let (r, added) = refine_span_in_place(
                aid, &chain, tol, &mut keep, &mut kept, span_pos, split_idx, seg_tree, vert_tree,
            );
            refinements += r;
            invalidate_same_arc_cache(&chain, &kept, &added, &mut clean_same_arc);
        } else {
            return (orig.to_vec(), refinements);
        }
    }
}

/// Topology-safe Douglas-Peucker for one polyline in a line network.
/// Returns `(kept_indices, refined_span_count)` so rebuild preserves exact
/// per-occurrence Z/M ordinates even when endpoints or vertices repeat XY.
fn simplify_polyline_topo_safe(
    lid: usize,
    orig: &[P],
    is_closed_line: bool,
    pinned: &[bool],
    tol: f64,
    seg_tree: &RTree<SegEntry>,
    vert_tree: &RTree<VertEntry>,
) -> (Vec<usize>, usize) {
    let m = orig.len();
    if (!is_closed_line && m < 3) || (is_closed_line && m < 5) {
        return ((0..m).collect(), 0);
    }

    let mut keep = initial_dp_keep_mask(orig, is_closed_line, Some(pinned), tol);
    let init_kept: Vec<usize> = (0..m).filter(|&i| keep[i]).collect();

    // Phase 1: incremental external-arc conflict resolution.
    let init_stack: Vec<(usize, usize)> = init_kept
        .windows(2)
        .filter_map(|w| (w[1] > w[0] + 1).then_some((w[0], w[1])))
        .collect();
    let mut dummy_added = Vec::new();
    let mut refinements = resolve_external_spans(
        lid,
        orig,
        tol,
        &mut keep,
        init_stack,
        seg_tree,
        vert_tree,
        &mut dummy_added,
    );

    let mut kept: Vec<usize> = (0..m).filter(|&i| keep[i]).collect();
    let mut clean_same_arc: HashSet<(usize, usize)> = HashSet::new();

    // Phase 2: incremental same-line swept-vertex and self-intersection checks.
    loop {
        if let Some((span_pos, split_idx)) =
            find_same_arc_swept_split(lid, orig, &keep, &kept, vert_tree, &mut clean_same_arc)
        {
            let (r, added) = refine_span_in_place(
                lid, orig, tol, &mut keep, &mut kept, span_pos, split_idx, seg_tree, vert_tree,
            );
            refinements += r;
            invalidate_same_arc_cache(orig, &kept, &added, &mut clean_same_arc);
            continue;
        }

        if let Some((span_pos, split_idx)) = find_self_conflict_split(orig, &kept, is_closed_line) {
            let (r, added) = refine_span_in_place(
                lid, orig, tol, &mut keep, &mut kept, span_pos, split_idx, seg_tree, vert_tree,
            );
            refinements += r;
            invalidate_same_arc_cache(orig, &kept, &added, &mut clean_same_arc);
            continue;
        }

        return (kept, refinements);
    }
}

fn initial_dp_keep_mask(
    chain: &[P],
    is_loop: bool,
    extra_pinned: Option<&[bool]>,
    tol: f64,
) -> Vec<bool> {
    let m = chain.len();
    let mut keep = vec![false; m];
    keep[0] = true;
    keep[m - 1] = true;

    if let Some(pinned) = extra_pinned {
        for (i, &is_pin) in pinned.iter().enumerate() {
            if is_pin {
                keep[i] = true;
            }
        }
    }

    if is_loop && m >= 5 {
        let far = (1..(m - 1))
            .max_by(|&a, &b| dist(chain[0], chain[a]).total_cmp(&dist(chain[0], chain[b])))
            .unwrap_or((m - 1) / 2);
        keep[far] = true;

        let third = (1..(m - 1))
            .filter(|&k| k != far)
            .max_by(|&a, &b| {
                point_seg_dist(chain[a], chain[0], chain[far])
                    .total_cmp(&point_seg_dist(chain[b], chain[0], chain[far]))
            })
            .unwrap_or(if far > 1 { 1 } else { m - 2 });
        keep[third] = true;
    }

    let anchors: Vec<usize> = (0..m).filter(|&i| keep[i]).collect();
    for pair in anchors.windows(2) {
        rdp_mark(chain, pair[0], pair[1], tol, &mut keep);
    }
    keep
}

/// Checks for self-intersections or collinear foldbacks within this arc's own
/// candidate segments, returning `(span_pos, split_idx)` for an offending
/// simplified span if one exists.
fn find_self_conflict_split(chain: &[P], kept: &[usize], is_loop: bool) -> Option<(usize, usize)> {
    let num_segs = kept.len().saturating_sub(1);
    if num_segs < 2 {
        return None;
    }

    let check_pair = |s1: usize, s2: usize| -> Option<(usize, usize)> {
        let (i1, j1) = (kept[s1], kept[s1 + 1]);
        let (i2, j2) = (kept[s2], kept[s2 + 1]);
        let simp1 = j1 > i1 + 1;
        let simp2 = j2 > i2 + 1;
        if !simp1 && !simp2 {
            return None;
        }
        let adjacent = s2 == s1 + 1 || (is_loop && s1 == 0 && s2 == num_segs - 1);
        if segments_conflict(chain[i1], chain[j1], chain[i2], chain[j2], adjacent) {
            let pick_first = match (simp1, simp2) {
                (true, false) => true,
                (false, true) => false,
                (true, true) => span_max_dev(chain, i1, j1) >= span_max_dev(chain, i2, j2),
                (false, false) => unreachable!(),
            };
            if pick_first {
                Some((s1, best_split(chain, i1, j1)))
            } else {
                Some((s2, best_split(chain, i2, j2)))
            }
        } else {
            None
        }
    };

    if num_segs <= 64 {
        for s1 in 0..num_segs {
            for s2 in (s1 + 1)..num_segs {
                if let Some(split) = check_pair(s1, s2) {
                    return Some(split);
                }
            }
        }
        return None;
    }

    let local_segs: Vec<SegEntry> = (0..num_segs)
        .map(|s| SegEntry {
            a: chain[kept[s]],
            b: chain[kept[s + 1]],
            arc_id: 0,
            seg_idx: s,
        })
        .collect();
    let local_tree = RTree::bulk_load(local_segs);

    for s1 in 0..num_segs {
        let (i1, j1) = (kept[s1], kept[s1 + 1]);
        if j1 <= i1 + 1 {
            continue;
        }
        let a = chain[i1];
        let b = chain[j1];
        let env = AABB::from_corners([a.x.min(b.x), a.y.min(b.y)], [a.x.max(b.x), a.y.max(b.y)]);
        for other in local_tree.locate_in_envelope_intersecting(env) {
            let s2 = other.seg_idx;
            if s2 == s1 {
                continue;
            }
            let (lo, hi) = if s1 < s2 { (s1, s2) } else { (s2, s1) };
            if let Some(split) = check_pair(lo, hi) {
                return Some(split);
            }
        }
    }
    None
}

fn span_max_dev(chain: &[P], i: usize, j: usize) -> f64 {
    let mut best = 0.0_f64;
    for &p in chain.iter().take(j).skip(i + 1) {
        best = best.max(point_seg_dist(p, chain[i], chain[j]));
    }
    best
}

fn best_split(chain: &[P], i: usize, j: usize) -> usize {
    let (mut best_idx, mut best_d) = ((i + j) / 2, 0.0_f64);
    for (k, &p) in chain.iter().enumerate().take(j).skip(i + 1) {
        let d = point_seg_dist(p, chain[i], chain[j]);
        if d > best_d {
            best_d = d;
            best_idx = k;
        }
    }
    best_idx
}

fn highest_deviation_split(chain: &[P], kept: &[usize]) -> Option<(usize, usize)> {
    let mut best: Option<(f64, usize, usize, usize)> = None; // (dev, span_len, span_pos, split_idx)
    for (s_pos, pair) in kept.windows(2).enumerate() {
        let (i, j) = (pair[0], pair[1]);
        if j <= i + 1 {
            continue;
        }
        let dev = span_max_dev(chain, i, j);
        let split = best_split(chain, i, j);
        let len = j - i;
        let replace = match best {
            None => true,
            Some((bd, bl, _, _)) => dev > bd || (dev == bd && len > bl),
        };
        if replace {
            best = Some((dev, len, s_pos, split));
        }
    }
    best.map(|(_, _, pos, split)| (pos, split))
}

fn rdp_mark(points: &[P], start: usize, end: usize, tol: f64, keep: &mut [bool]) {
    let mut stack = vec![(start, end)];
    while let Some((i, j)) = stack.pop() {
        if j <= i + 1 {
            continue;
        }
        let (mut best, mut best_d) = (i + 1, -1.0);
        for (k, p) in points.iter().enumerate().take(j).skip(i + 1) {
            let d = point_seg_dist(*p, points[i], points[j]);
            if d > best_d {
                best_d = d;
                best = k;
            }
        }
        if best_d > tol {
            keep[best] = true;
            stack.push((i, best));
            stack.push((best, j));
        }
    }
}

fn rdp_mark_collect(
    points: &[P],
    start: usize,
    end: usize,
    tol: f64,
    keep: &mut [bool],
    added: &mut Vec<usize>,
) {
    let mut stack = vec![(start, end)];
    while let Some((i, j)) = stack.pop() {
        if j <= i + 1 {
            continue;
        }
        let (mut best, mut best_d) = (i + 1, -1.0);
        for (k, p) in points.iter().enumerate().take(j).skip(i + 1) {
            let d = point_seg_dist(*p, points[i], points[j]);
            if d > best_d {
                best_d = d;
                best = k;
            }
        }
        if best_d > tol {
            if !keep[best] {
                keep[best] = true;
                added.push(best);
            }
            stack.push((i, best));
            stack.push((best, j));
        }
    }
}

fn rdp_keep_mask(points: &[P], tol: f64) -> Vec<bool> {
    let n = points.len();
    let mut keep = vec![false; n];
    if n == 0 {
        return keep;
    }
    keep[0] = true;
    keep[n - 1] = true;
    if n >= 3 {
        rdp_mark(points, 0, n - 1, tol, &mut keep);
    }
    keep
}

fn rdp(points: &[P], tol: f64) -> Vec<P> {
    let keep = rdp_keep_mask(points, tol);
    points
        .iter()
        .zip(&keep)
        .filter_map(|(p, k)| k.then_some(*p))
        .collect()
}

fn rdp_closed_raw(pts: &[P], tol: f64) -> Vec<P> {
    let n = pts.len();
    if n < 4 {
        return pts.to_vec();
    }
    let far = (1..n)
        .max_by(|&a, &b| dist(pts[0], pts[a]).total_cmp(&dist(pts[0], pts[b])))
        .unwrap_or(n / 2);
    let first_half: Vec<P> = pts[0..=far].to_vec();
    let mut second_half: Vec<P> = pts[far..n].to_vec();
    second_half.push(pts[0]);
    let a = rdp(&first_half, tol);
    let b = rdp(&second_half, tol);
    let mut out = a;
    if b.len() > 2 {
        out.extend_from_slice(&b[1..b.len() - 1]);
    }
    if out.len() < 3 {
        pts.to_vec()
    } else {
        out
    }
}

#[inline]
fn dist(a: P, b: P) -> f64 {
    (a.x - b.x).hypot(a.y - b.y)
}

#[inline]
fn point_seg_dist(p: P, a: P, b: P) -> f64 {
    let (dx, dy) = (b.x - a.x, b.y - a.y);
    let len2 = dx * dx + dy * dy;
    if len2 <= 0.0 {
        return dist(p, a);
    }
    let t = (((p.x - a.x) * dx + (p.y - a.y) * dy) / len2).clamp(0.0, 1.0);
    dist(
        p,
        P {
            x: a.x + t * dx,
            y: a.y + t * dy,
        },
    )
}

// ── Recursive geometry rebuild (with Z/M preservation) ───────────────────────

fn pts_to_coords(
    pts: &[P],
    zm: Option<&HashMap<Key, Vec<(Option<f64>, Option<f64>)>>>,
) -> Vec<Coord> {
    let mut seen: HashMap<Key, usize> = HashMap::new();
    pts.iter()
        .map(|&p| {
            let (z, m) = zm
                .and_then(|map| {
                    let k = key(p);
                    let list = map.get(&k)?;
                    let occ = seen.entry(k).or_insert(0);
                    let val = list[*occ.min(&mut (list.len() - 1))];
                    *occ += 1;
                    Some(val)
                })
                .unwrap_or((None, None));
            Coord {
                x: p.x,
                y: p.y,
                z,
                m,
            }
        })
        .collect()
}

fn line_indices_to_coords(
    orig: &[P],
    kept_indices: &[usize],
    zm: Option<&[(Option<f64>, Option<f64>)]>,
) -> Vec<Coord> {
    kept_indices
        .iter()
        .map(|&idx| {
            let p = orig[idx];
            let (z, m) = zm
                .and_then(|arr| arr.get(idx).copied())
                .unwrap_or((None, None));
            Coord {
                x: p.x,
                y: p.y,
                z,
                m,
            }
        })
        .collect()
}

fn pts_to_ring(pts: &[P], zm: Option<&HashMap<Key, Vec<(Option<f64>, Option<f64>)>>>) -> Ring {
    Ring::new(pts_to_coords(pts, zm))
}

fn rebuild_geometry_rec(
    geom: &Geometry,
    path: &mut Vec<usize>,
    parts: &[(RingSlot, Ring)],
) -> Option<Geometry> {
    let lookup = |collection_path: &[usize], part: usize, hole: Option<usize>| -> Option<Ring> {
        parts
            .iter()
            .find(|(s, _)| {
                s.part == part && s.hole == hole && s.collection_path.as_slice() == collection_path
            })
            .map(|(_, r)| r.clone())
    };
    match geom {
        Geometry::Polygon {
            exterior,
            interiors,
        } => {
            let ext = lookup(path, 0, None).unwrap_or_else(|| exterior.clone());
            let holes = interiors
                .iter()
                .enumerate()
                .map(|(h, hole)| lookup(path, 0, Some(h)).unwrap_or_else(|| hole.clone()))
                .collect();
            Some(Geometry::Polygon {
                exterior: ext,
                interiors: holes,
            })
        }
        Geometry::MultiPolygon(orig_parts) => {
            let new_parts = orig_parts
                .iter()
                .enumerate()
                .map(|(p, (exterior, interiors))| {
                    let ext = lookup(path, p, None).unwrap_or_else(|| exterior.clone());
                    let holes = interiors
                        .iter()
                        .enumerate()
                        .map(|(h, hole)| lookup(path, p, Some(h)).unwrap_or_else(|| hole.clone()))
                        .collect();
                    (ext, holes)
                })
                .collect();
            Some(Geometry::MultiPolygon(new_parts))
        }
        Geometry::GeometryCollection(items) => {
            let new_items = items
                .iter()
                .enumerate()
                .map(|(item_idx, item)| {
                    path.push(item_idx);
                    let rebuilt =
                        rebuild_geometry_rec(item, path, parts).unwrap_or_else(|| item.clone());
                    path.pop();
                    rebuilt
                })
                .collect();
            Some(Geometry::GeometryCollection(new_items))
        }
        _ => None,
    }
}

fn rebuild_line_geometry_rec(
    geom: &Geometry,
    path: &mut Vec<usize>,
    parts: &[(LineSlot, Vec<Coord>)],
) -> Option<Geometry> {
    let lookup = |collection_path: &[usize], part: Option<usize>| -> Option<Vec<Coord>> {
        parts
            .iter()
            .find(|(s, _)| s.part == part && s.collection_path.as_slice() == collection_path)
            .map(|(_, cs)| cs.clone())
    };
    match geom {
        Geometry::LineString(orig) => Some(Geometry::LineString(
            lookup(path, None).unwrap_or_else(|| orig.clone()),
        )),
        Geometry::MultiLineString(orig_parts) => Some(Geometry::MultiLineString(
            orig_parts
                .iter()
                .enumerate()
                .map(|(p, coords)| lookup(path, Some(p)).unwrap_or_else(|| coords.clone()))
                .collect(),
        )),
        Geometry::GeometryCollection(items) => Some(Geometry::GeometryCollection(
            items
                .iter()
                .enumerate()
                .map(|(item_idx, item)| {
                    path.push(item_idx);
                    let rebuilt = rebuild_line_geometry_rec(item, path, parts)
                        .unwrap_or_else(|| item.clone());
                    path.pop();
                    rebuilt
                })
                .collect(),
        )),
        _ => None,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use geo::{Area, BooleanOps, LineString as GeoLineString, Polygon as GeoPolygon, Validation};
    use wbcore::{AllowAllCapabilities, ProgressSink};
    use wbvector::{memory_store, FieldDef, FieldType, Layer};

    struct NullProgress;
    impl ProgressSink for NullProgress {}

    fn ctx() -> ToolContext<'static> {
        ToolContext {
            progress: &NullProgress,
            capabilities: &AllowAllCapabilities,
        }
    }

    fn ring(coords: &[(f64, f64)]) -> Vec<Coord> {
        coords.iter().map(|&(x, y)| Coord::xy(x, y)).collect()
    }

    fn run_tool(args: serde_json::Value) -> (ToolRunResult, Layer) {
        let args: ToolArgs = serde_json::from_value(args).unwrap();
        let out = SimplifySharedEdgesTool.run(&args, &ctx()).unwrap();
        let layer = load_input_layer(out.outputs["output"].as_str().unwrap()).unwrap();
        (out, layer)
    }

    fn exterior(layer: &Layer, idx: usize) -> Vec<(f64, f64)> {
        match layer.features[idx].geometry.as_ref().unwrap() {
            Geometry::Polygon { exterior, .. } => {
                exterior.coords().iter().map(|c| (c.x, c.y)).collect()
            }
            other => panic!("expected polygon, got {other:?}"),
        }
    }

    fn to_geo_polygon(geom: &Geometry) -> GeoPolygon<f64> {
        match geom {
            Geometry::Polygon {
                exterior,
                interiors,
            } => {
                let to_ls = |r: &Ring| -> GeoLineString<f64> {
                    let mut cs: Vec<GeoCoord<f64>> = r
                        .coords()
                        .iter()
                        .map(|c| GeoCoord { x: c.x, y: c.y })
                        .collect();
                    if let Some(&first) = cs.first() {
                        if cs.last() != Some(&first) {
                            cs.push(first);
                        }
                    }
                    GeoLineString::new(cs)
                };
                GeoPolygon::new(to_ls(exterior), interiors.iter().map(to_ls).collect())
            }
            other => panic!("expected polygon, got {other:?}"),
        }
    }

    fn assert_valid_no_overlaps(layer: &Layer) {
        let polys: Vec<GeoPolygon<f64>> = layer
            .features
            .iter()
            .filter_map(|f| f.geometry.as_ref())
            .filter(|g| matches!(g, Geometry::Polygon { .. }))
            .map(to_geo_polygon)
            .collect();
        for (i, p) in polys.iter().enumerate() {
            assert!(p.is_valid(), "polygon {i} is invalid: {p:?}");
            assert!(
                p.unsigned_area() > 1e-9,
                "polygon {i} collapsed to zero area: {p:?}"
            );
        }
        for i in 0..polys.len() {
            for j in (i + 1)..polys.len() {
                let inter = polys[i].intersection(&polys[j]);
                let overlap = inter.unsigned_area();
                assert!(
                    overlap < 1e-9,
                    "polygons {i} and {j} overlap with area {overlap}"
                );
            }
        }
    }

    #[test]
    fn shared_edge_stays_coincident() {
        let shared: Vec<(f64, f64)> = vec![
            (10.0, 0.0),
            (10.0, 3.0),
            (10.2, 5.0),
            (10.0, 7.0),
            (10.0, 10.0),
        ];
        let mut left = vec![(0.0, 0.0), (0.0, 10.0)];
        left.extend(shared.iter().rev().copied());
        let right_ring: Vec<(f64, f64)> = {
            let mut r = vec![(10.0, 0.0), (20.0, 0.0), (20.0, 10.0), (10.0, 10.0)];
            for &pt in shared
                .iter()
                .rev()
                .skip(1)
                .take(shared.len().saturating_sub(2))
            {
                r.push(pt);
            }
            r
        };

        let mut layer = Layer::new("cov");
        layer.add_field(FieldDef::new("name", FieldType::Text));
        layer
            .add_feature(
                Some(Geometry::polygon(ring(&left), vec![])),
                &[("name", "L".into())],
            )
            .unwrap();
        layer
            .add_feature(
                Some(Geometry::polygon(ring(&right_ring), vec![])),
                &[("name", "R".into())],
            )
            .unwrap();
        let id = memory_store::put_vector(layer);
        let input = memory_store::make_vector_memory_path(&id);

        let (out, layer) = run_tool(json!({ "input": input, "tolerance": 0.5 }));
        assert!(out.outputs["shared_arc_count"].as_u64().unwrap() >= 1);
        assert_valid_no_overlaps(&layer);

        let l = exterior(&layer, 0);
        let r = exterior(&layer, 1);
        let on_shared = |v: &Vec<(f64, f64)>| -> Vec<(u64, u64)> {
            let mut s: Vec<(u64, u64)> = v
                .iter()
                .filter(|(x, _)| (*x - 10.0).abs() < 1.0)
                .map(|(x, y)| (x.to_bits(), y.to_bits()))
                .collect();
            s.sort_unstable();
            s
        };
        assert_eq!(
            on_shared(&l),
            on_shared(&r),
            "shared boundary diverged: {l:?} vs {r:?}"
        );
        assert!(!l.iter().any(|(x, _)| (*x - 10.2).abs() < 1e-9));
        assert!(!r.iter().any(|(x, _)| (*x - 10.2).abs() < 1e-9));
    }

    #[test]
    fn triple_junction_is_preserved() {
        let a = ring(&[(0.0, 0.0), (10.0, 0.0), (10.0, 10.0), (0.0, 10.0)]);
        let b = ring(&[(10.0, 0.0), (20.0, 0.0), (20.0, 10.0), (10.0, 10.0)]);
        let c = ring(&[
            (0.0, 10.0),
            (10.0, 10.0),
            (20.0, 10.0),
            (20.0, 20.0),
            (0.0, 20.0),
        ]);
        let mut layer = Layer::new("cov");
        for r in [a, b, c] {
            layer
                .add_feature(Some(Geometry::polygon(r, vec![])), &[])
                .unwrap();
        }
        let id = memory_store::put_vector(layer);
        let input = memory_store::make_vector_memory_path(&id);

        let (_out, layer) = run_tool(json!({ "input": input, "tolerance": 2.0 }));
        assert_valid_no_overlaps(&layer);
        for idx in 0..3 {
            let ext = exterior(&layer, idx);
            assert!(
                ext.iter()
                    .any(|(x, y)| (*x - 10.0).abs() < 1e-9 && (*y - 10.0).abs() < 1e-9),
                "polygon {idx} lost the triple junction (10,10): {ext:?}"
            );
        }
    }

    #[test]
    fn boundary_preserved_when_requested() {
        let left = ring(&[
            (0.0, 0.0),
            (0.1, 5.0),
            (0.0, 10.0),
            (10.0, 10.0),
            (10.0, 0.0),
        ]);
        let right = ring(&[(10.0, 0.0), (10.0, 10.0), (20.0, 10.0), (20.0, 0.0)]);
        let build = || {
            let mut layer = Layer::new("cov");
            layer
                .add_feature(Some(Geometry::polygon(left.clone(), vec![])), &[])
                .unwrap();
            layer
                .add_feature(Some(Geometry::polygon(right.clone(), vec![])), &[])
                .unwrap();
            let id = memory_store::put_vector(layer);
            memory_store::make_vector_memory_path(&id)
        };

        let (_o1, kept) =
            run_tool(json!({ "input": build(), "tolerance": 0.5, "simplify_boundary": false }));
        assert_valid_no_overlaps(&kept);
        assert!(
            exterior(&kept, 0)
                .iter()
                .any(|(x, _)| (*x - 0.1).abs() < 1e-9),
            "boundary jog was removed despite simplify_boundary=false"
        );
        let (_o2, simplified) =
            run_tool(json!({ "input": build(), "tolerance": 0.5, "simplify_boundary": true }));
        assert_valid_no_overlaps(&simplified);
        assert!(
            !exterior(&simplified, 0)
                .iter()
                .any(|(x, _)| (*x - 0.1).abs() < 1e-9),
            "boundary jog should be removed when simplify_boundary=true"
        );
    }

    #[test]
    fn snap_tolerance_merges_near_coincident_vertices() {
        let make = || {
            let left = ring(&[(0.0, 0.0), (0.0, 10.0), (5.0, 10.0), (5.0, 5.0), (5.0, 0.0)]);
            let right = ring(&[
                (5.001, 0.0),
                (5.001, 5.0),
                (5.001, 10.0),
                (10.0, 10.0),
                (10.0, 0.0),
            ]);
            let mut layer = Layer::new("cov");
            layer
                .add_feature(Some(Geometry::polygon(left, vec![])), &[])
                .unwrap();
            layer
                .add_feature(Some(Geometry::polygon(right, vec![])), &[])
                .unwrap();
            memory_store::make_vector_memory_path(&memory_store::put_vector(layer))
        };

        let (o0, _) = run_tool(json!({ "input": make(), "tolerance": 0.5 }));
        assert_eq!(o0.outputs["shared_arc_count"], json!(0));

        let (o1, layer1) =
            run_tool(json!({ "input": make(), "tolerance": 0.5, "snap_tolerance": 0.01 }));
        assert!(o1.outputs["shared_arc_count"].as_u64().unwrap() >= 1);
        assert_valid_no_overlaps(&layer1);
    }

    #[test]
    fn prevents_self_intersection_on_narrow_peninsula() {
        let poly = ring(&[
            (0.0, 0.0),
            (10.0, 0.0),
            (10.0, 10.0),
            (5.1, 10.0),
            (5.1, 2.0),
            (4.9, 2.0),
            (4.9, 10.0),
            (0.0, 10.0),
        ]);
        let mut layer = Layer::new("peninsula");
        layer
            .add_feature(Some(Geometry::polygon(poly, vec![])), &[])
            .unwrap();
        let input = memory_store::make_vector_memory_path(&memory_store::put_vector(layer));

        let (_out, result) = run_tool(json!({ "input": input, "tolerance": 5.0 }));
        assert_valid_no_overlaps(&result);
    }

    #[test]
    fn prevents_crossing_nearby_polygon_and_keeps_total_area() {
        let shared = [(5.0, 0.0), (7.5, 2.5), (5.0, 5.0), (7.5, 7.5), (5.0, 10.0)];
        let mut left = vec![(0.0, 0.0), (0.0, 10.0)];
        left.extend(shared.iter().rev().copied());

        let mut right = vec![(5.0, 0.0), (8.0, 0.0), (8.0, 10.0), (5.0, 10.0)];
        for &pt in shared.iter().rev().skip(1).take(shared.len() - 2) {
            right.push(pt);
        }

        let strip = vec![(8.0, 0.0), (8.3, 0.0), (8.3, 10.0), (8.0, 10.0)];

        let make = || {
            let mut layer = Layer::new("narrow_corridor");
            for pts in [&left, &right, &strip] {
                layer
                    .add_feature(Some(Geometry::polygon(ring(pts), vec![])), &[])
                    .unwrap();
            }
            memory_store::make_vector_memory_path(&memory_store::put_vector(layer))
        };

        let (_out, result_fixed) = run_tool(json!({
            "input": make(),
            "tolerance": 10.0,
            "simplify_boundary": false
        }));
        assert_valid_no_overlaps(&result_fixed);
        let p0 = to_geo_polygon(result_fixed.features[0].geometry.as_ref().unwrap());
        let p1 = to_geo_polygon(result_fixed.features[1].geometry.as_ref().unwrap());
        let p2 = to_geo_polygon(result_fixed.features[2].geometry.as_ref().unwrap());
        let sum_area = p0.unsigned_area() + p1.unsigned_area() + p2.unsigned_area();
        assert!(
            (sum_area - 83.0).abs() < 1e-6,
            "sliver or gap detected: sum of areas = {sum_area} (expected 83.0)"
        );
        let union = p0.union(&p1).union(&geo::MultiPolygon::new(vec![p2]));
        assert!(
            (union.unsigned_area() - 83.0).abs() < 1e-6,
            "union area mismatch: {}",
            union.unsigned_area()
        );
        assert!(
            union.0.iter().all(|poly| poly.interiors().is_empty()),
            "internal hole/sliver opened inside coverage union"
        );

        let (_out2, result_free) = run_tool(json!({
            "input": make(),
            "tolerance": 10.0,
            "simplify_boundary": true
        }));
        assert_valid_no_overlaps(&result_free);
        let q0 = to_geo_polygon(result_free.features[0].geometry.as_ref().unwrap());
        let q1 = to_geo_polygon(result_free.features[1].geometry.as_ref().unwrap());
        let q2 = to_geo_polygon(result_free.features[2].geometry.as_ref().unwrap());
        let sum_free = q0.unsigned_area() + q1.unsigned_area() + q2.unsigned_area();
        let union_free = q0.union(&q1).union(&geo::MultiPolygon::new(vec![q2]));
        assert!(
            (sum_free - union_free.unsigned_area()).abs() < 1e-6,
            "overlap/sliver mismatch: sum={sum_free} vs union={}",
            union_free.unsigned_area()
        );
        assert!(
            union_free.0.iter().all(|poly| poly.interiors().is_empty()),
            "internal hole/sliver opened inside simplified coverage union"
        );
    }

    #[test]
    fn prevents_chord_jumping_over_detached_island() {
        let main_poly = ring(&[
            (0.0, 0.0),
            (10.0, 0.0),
            (10.0, 2.0),
            (4.0, 2.0),
            (4.0, 8.0),
            (10.0, 8.0),
            (10.0, 10.0),
            (0.0, 10.0),
        ]);
        let island = ring(&[(6.0, 4.5), (7.0, 4.5), (7.0, 5.5), (6.0, 5.5)]);

        let mut layer = Layer::new("bay_and_island");
        layer
            .add_feature(Some(Geometry::polygon(main_poly, vec![])), &[])
            .unwrap();
        layer
            .add_feature(Some(Geometry::polygon(island, vec![])), &[])
            .unwrap();
        let input = memory_store::make_vector_memory_path(&memory_store::put_vector(layer));

        let (out, result) = run_tool(json!({ "input": input, "tolerance": 10.0 }));
        assert!(
            out.outputs["refined_span_count"].as_u64().unwrap() >= 1,
            "expected at least one topology refinement to avoid swallowing the island"
        );
        assert_valid_no_overlaps(&result);
    }

    #[test]
    fn preserves_hole_and_enclave_topology() {
        let ext = ring(&[
            (0.0, 0.0),
            (5.0, 0.1),
            (10.0, 0.0),
            (10.1, 5.0),
            (10.0, 10.0),
            (5.0, 9.9),
            (0.0, 10.0),
            (-0.1, 5.0),
        ]);
        let hole = ring(&[
            (3.0, 3.0),
            (5.0, 2.9),
            (7.0, 3.0),
            (7.1, 5.0),
            (7.0, 7.0),
            (5.0, 7.1),
            (3.0, 7.0),
            (2.9, 5.0),
        ]);
        let enclave = hole.clone();

        let mut layer = Layer::new("enclave");
        layer
            .add_feature(Some(Geometry::polygon(ext, vec![hole])), &[])
            .unwrap();
        layer
            .add_feature(Some(Geometry::polygon(enclave, vec![])), &[])
            .unwrap();
        let input = memory_store::make_vector_memory_path(&memory_store::put_vector(layer));

        let (out, result) = run_tool(json!({ "input": input, "tolerance": 5.0 }));
        assert!(out.outputs["shared_arc_count"].as_u64().unwrap() >= 1);
        assert_eq!(out.outputs["collapsed_ring_count"], json!(0));
        assert_valid_no_overlaps(&result);

        let outer = to_geo_polygon(result.features[0].geometry.as_ref().unwrap());
        let inner = to_geo_polygon(result.features[1].geometry.as_ref().unwrap());
        assert_eq!(outer.interiors().len(), 1);
        let hole_poly = GeoPolygon::new(outer.interiors()[0].clone(), vec![]);
        assert!(
            (hole_poly.unsigned_area() - inner.unsigned_area()).abs() < 1e-9,
            "enclave diverged from enclosing hole: {} vs {}",
            hole_poly.unsigned_area(),
            inner.unsigned_area()
        );
    }

    /// Regression for CodeRabbit #8: a small hole that collapses under
    /// `snap_tolerance` is retained verbatim in output, so it MUST still act as
    /// a barrier keeping the exterior ring from crossing or excluding it.
    #[test]
    fn snapped_collapsed_hole_still_blocks_exterior() {
        let ext = ring(&[(0.0, 0.0), (10.0, 0.0), (10.0, 10.0), (0.0, 10.0)]);
        let tiny_hole = ring(&[(1.0, 9.0), (1.2, 9.0), (1.2, 9.2), (1.0, 9.2)]);
        let mut layer = Layer::new("tiny_hole");
        layer
            .add_feature(Some(Geometry::polygon(ext, vec![tiny_hole])), &[])
            .unwrap();
        let input = memory_store::make_vector_memory_path(&memory_store::put_vector(layer));

        let (_out, result) = run_tool(json!({
            "input": input,
            "tolerance": 8.0,
            "snap_tolerance": 1.0
        }));
        assert_valid_no_overlaps(&result);
    }

    /// Regression for CodeRabbit #11: after splitting an offending span at
    /// vertex `k`, child spans `(i, k)` and `(k, j)` must re-run Douglas-Peucker
    /// so no dropped vertex ends up farther than `tolerance` from its final
    /// replacement segment.
    #[test]
    fn refined_child_spans_never_exceed_tolerance() {
        // Line A=(0,0), B=(1,1), C=(2,-1), D=(3,0) with tolerance=1.0:
        // initially B and C are <= 1.0 from A-D, so A-D skips both.
        // A vertical barrier at x=0.5, y=-0.2..0.2 crosses A-D (restoring B)
        // while sitting outside the B-C-D swept triangle, so ONLY child-span
        // Douglas-Peucker on B-D can restore C (deviation 3/sqrt(5) ≈ 1.34 > 1.0).
        let main_line: Vec<Coord> = [(0.0, 0.0), (1.0, 1.0), (2.0, -1.0), (3.0, 0.0)]
            .into_iter()
            .map(|(x, y)| Coord::xy(x, y))
            .collect();
        let barrier: Vec<Coord> = [(0.5, -0.2), (0.5, 0.2)]
            .into_iter()
            .map(|(x, y)| Coord::xy(x, y))
            .collect();
        let mut layer = Layer::new("child_tol");
        layer
            .add_feature(Some(Geometry::LineString(main_line)), &[])
            .unwrap();
        layer
            .add_feature(Some(Geometry::LineString(barrier)), &[])
            .unwrap();

        simplify_line_network(&mut layer, 1.0, 0.0);
        let Geometry::LineString(out) = layer.features[0].geometry.as_ref().unwrap() else {
            panic!("expected linestring");
        };
        // Both B=(1,1) and C=(2,-1) must survive so max deviation <= 1.0.
        assert!(
            out.iter()
                .any(|c| (c.x - 2.0).abs() < 1e-9 && (c.y + 1.0).abs() < 1e-9),
            "vertex C=(2,-1) was dropped with deviation 1.34 > tolerance 1.0: {out:?}"
        );
    }

    #[test]
    fn two_arc_lens_polygon_does_not_collapse_or_crack() {
        let upper = vec![(0.0, 0.0), (5.0, 1.0), (10.0, 0.0)];
        let mut lens = upper.clone();
        lens.push((5.0, -1.0));
        let neighbor = vec![
            (0.0, 0.0),
            (5.0, -1.0),
            (10.0, 0.0),
            (10.0, -10.0),
            (0.0, -10.0),
        ];

        let mut layer = Layer::new("lens");
        layer
            .add_feature(Some(Geometry::polygon(ring(&lens), vec![])), &[])
            .unwrap();
        layer
            .add_feature(Some(Geometry::polygon(ring(&neighbor), vec![])), &[])
            .unwrap();
        let input = memory_store::make_vector_memory_path(&memory_store::put_vector(layer));

        let (out, result) = run_tool(json!({ "input": input, "tolerance": 50.0 }));
        assert_eq!(out.outputs["collapsed_ring_count"], json!(0));
        assert_valid_no_overlaps(&result);

        let p0 = to_geo_polygon(result.features[0].geometry.as_ref().unwrap());
        let p1 = to_geo_polygon(result.features[1].geometry.as_ref().unwrap());
        let union = p0.union(&p1);
        assert!(
            ((p0.unsigned_area() + p1.unsigned_area()) - union.unsigned_area()).abs() < 1e-9,
            "sliver or overlap between lens and neighbor"
        );
    }

    #[test]
    fn nodes_t_junction_shared_boundaries() {
        let a = ring(&[(0.0, 0.0), (10.0, 0.0), (10.0, 10.0), (0.0, 10.0)]);
        let b = ring(&[(10.0, 0.0), (20.0, 0.0), (20.0, 5.0), (10.0, 5.0)]);
        let c = ring(&[(10.0, 5.0), (20.0, 5.0), (20.0, 10.0), (10.0, 10.0)]);

        let mut layer = Layer::new("tjunction");
        for r in [a, b, c] {
            layer
                .add_feature(Some(Geometry::polygon(r, vec![])), &[])
                .unwrap();
        }
        let input = memory_store::make_vector_memory_path(&memory_store::put_vector(layer));

        let (out, result) = run_tool(json!({ "input": input, "tolerance": 2.0 }));
        assert!(out.outputs["shared_arc_count"].as_u64().unwrap() >= 3);
        assert_valid_no_overlaps(&result);
        assert!(
            exterior(&result, 0)
                .iter()
                .any(|(x, y)| (*x - 10.0).abs() < 1e-9 && (*y - 5.0).abs() < 1e-9),
            "polygon A missed T-junction node (10, 5)"
        );
    }

    #[test]
    fn node_anchored_self_loop_preserves_orientation() {
        let left = ring(&[
            (0.0, 0.0),
            (5.0, 0.2),
            (10.0, 0.0),
            (10.0, 5.0),
            (5.0, 10.0),
            (0.0, 10.0),
        ]);
        let right = ring(&[(10.0, 5.0), (15.0, 2.0), (20.0, 5.0), (15.0, 8.0)]);

        let mut layer = Layer::new("pinch");
        layer
            .add_feature(Some(Geometry::polygon(left, vec![])), &[])
            .unwrap();
        layer
            .add_feature(Some(Geometry::polygon(right, vec![])), &[])
            .unwrap();
        let input = memory_store::make_vector_memory_path(&memory_store::put_vector(layer));

        let (_out, result) = run_tool(json!({ "input": input, "tolerance": 10.0 }));
        assert_valid_no_overlaps(&result);
        assert!(exterior(&result, 1)
            .iter()
            .any(|(x, y)| (*x - 10.0).abs() < 1e-9 && (*y - 5.0).abs() < 1e-9));
    }

    #[test]
    fn mosaic_coverage_remains_gap_and_sliver_free() {
        let h_edge = |col: usize, row: usize| -> Vec<(f64, f64)> {
            let x0 = (col as f64) * 10.0;
            let y0 = (row as f64) * 10.0;
            let steps = 12usize;
            (0..=steps)
                .map(|s| {
                    let t = (s as f64) / (steps as f64);
                    let amp = if row == 0 || row == 3 { 0.0 } else { 0.9 };
                    let dy = amp * (t * std::f64::consts::PI * 3.0).sin();
                    (x0 + t * 10.0, y0 + dy)
                })
                .collect()
        };
        let v_edge = |col: usize, row: usize| -> Vec<(f64, f64)> {
            let x0 = (col as f64) * 10.0;
            let y0 = (row as f64) * 10.0;
            let steps = 12usize;
            (0..=steps)
                .map(|s| {
                    let t = (s as f64) / (steps as f64);
                    let amp = if col == 0 || col == 3 { 0.0 } else { 0.9 };
                    let dx = amp * (t * std::f64::consts::PI * 3.0).sin();
                    (x0 + dx, y0 + t * 10.0)
                })
                .collect()
        };

        let mut layer = Layer::new("mosaic");
        layer.add_field(FieldDef::new("cell", FieldType::Integer));
        let mut cell_id = 0i64;
        for row in 0..3 {
            for col in 0..3 {
                let mut pts: Vec<(f64, f64)> = Vec::new();
                let bot = h_edge(col, row);
                let right = v_edge(col + 1, row);
                let top = h_edge(col, row + 1);
                let left = v_edge(col, row);
                pts.extend_from_slice(&bot[..bot.len() - 1]);
                pts.extend_from_slice(&right[..right.len() - 1]);
                for &p in top.iter().rev().take(top.len() - 1) {
                    pts.push(p);
                }
                for &p in left.iter().rev().take(left.len() - 1) {
                    pts.push(p);
                }
                let rot = (row * 5 + col * 7) % pts.len();
                pts.rotate_left(rot);
                layer
                    .add_feature(
                        Some(Geometry::polygon(ring(&pts), vec![])),
                        &[("cell", cell_id.into())],
                    )
                    .unwrap();
                cell_id += 1;
            }
        }
        let input = memory_store::make_vector_memory_path(&memory_store::put_vector(layer));

        let (out, result) = run_tool(json!({
            "input": input,
            "tolerance": 1.2,
            "simplify_boundary": false
        }));
        assert_eq!(out.outputs["collapsed_ring_count"], json!(0));
        assert!(
            out.outputs["vertices_after"].as_u64().unwrap()
                < out.outputs["vertices_before"].as_u64().unwrap()
        );
        assert_valid_no_overlaps(&result);

        let polys: Vec<GeoPolygon<f64>> = result
            .features
            .iter()
            .map(|f| to_geo_polygon(f.geometry.as_ref().unwrap()))
            .collect();
        let sum_area: f64 = polys.iter().map(Area::unsigned_area).sum();
        assert!(
            (sum_area - 900.0).abs() < 1e-5,
            "mosaic area sum = {sum_area} (expected 900.0)"
        );
        let union = geo::unary_union(polys.iter());
        assert!(
            (union.unsigned_area() - 900.0).abs() < 1e-5,
            "mosaic union area = {} (expected 900.0)",
            union.unsigned_area()
        );
        assert!(
            union.0.iter().all(|p| p.interiors().is_empty()),
            "internal hole/sliver opened in mosaic union"
        );
    }

    #[test]
    fn passes_non_polygons_through() {
        let mut layer = Layer::new("mixed");
        layer
            .add_feature(Some(Geometry::point(1.0, 2.0)), &[])
            .unwrap();
        layer
            .add_feature(
                Some(Geometry::polygon(
                    ring(&[(0.0, 0.0), (10.0, 0.0), (10.0, 10.0), (0.0, 10.0)]),
                    vec![],
                )),
                &[],
            )
            .unwrap();
        let id = memory_store::put_vector(layer);
        let input = memory_store::make_vector_memory_path(&id);

        let (_out, layer) = run_tool(json!({ "input": input, "tolerance": 1.0 }));
        assert_eq!(layer.features[0].geometry, Some(Geometry::point(1.0, 2.0)));
    }

    #[test]
    fn manifest_defaults_simplify_boundary_to_true() {
        let manifest = SimplifySharedEdgesTool.manifest();
        assert_eq!(manifest.defaults.get("tolerance"), Some(&json!(1.0)));
        assert_eq!(
            manifest.defaults.get("simplify_boundary"),
            Some(&json!(true))
        );
        assert_eq!(manifest.defaults.get("snap_tolerance"), Some(&json!(0.0)));
    }

    #[test]
    fn rejects_bad_parameters() {
        let tool = SimplifySharedEdgesTool;
        let bad = |v: serde_json::Value| {
            let args: ToolArgs = serde_json::from_value(v).unwrap();
            tool.validate(&args)
        };
        assert!(bad(json!({})).is_err());
        assert!(bad(json!({ "input": "x.geojson", "tolerance": 0 })).is_err());
        assert!(bad(json!({ "input": "x.geojson", "tolerance": -1 })).is_err());
        assert!(bad(json!({ "input": "x.geojson", "snap_tolerance": -1 })).is_err());
        assert!(bad(json!({ "input": "x.geojson", "tolerance": 1.0 })).is_ok());
        assert!(bad(json!({ "input": "x.geojson", "simplify_boundary": "false" })).is_ok());
    }
}
