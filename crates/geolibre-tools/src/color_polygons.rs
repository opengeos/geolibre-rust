//! GeoLibre tool: assign an adjacency-safe color index to polygons.
//!
//! Pure-Rust counterpart of ArcGIS Pro's *Calculate Color Theorem Field*
//! (Cartography). Given a polygon coverage, it assigns each polygon a small
//! integer so that no two adjacent polygons share a value, providing instant
//! choropleth-safe styling for `render_vector_png` and PMTiles outputs
//! (parcels, admin units, `build_balanced_zones` output).
//!
//! Adjacency is built via an R-tree over polygon boundary segments so shared
//! borders with T-junctions or partial collinear overlaps are detected
//! accurately: two features sharing a collinear border overlap longer than the
//! effective tolerance are `edge` (rook) neighbours; with
//! `adjacency=edge_or_corner` any vertex, corner, or crossing touch within
//! tolerance also makes them neighbours (queen). Coloring uses the DSATUR
//! heuristic followed by optional color balancing (`count`, `area`, `distance`,
//! or `none`) that equalizes color usage without adding extra colors or
//! introducing conflicts. The 1-based color index is written to `field`,
//! replacing that field in place if it already exists.

use std::collections::{BTreeMap, BTreeSet, HashSet};

use serde_json::{json, Value};
use wbcore::{
    LicenseTier, Tool, ToolArgs, ToolCategory, ToolContext, ToolError, ToolMetadata, ToolParamSpec,
    ToolRunResult,
};
use wbvector::{FieldDef, FieldType, FieldValue, Geometry, Ring, Schema};

use crate::polygon_adjacency::build_polygon_adjacency_graph;
use crate::vector_common::{load_input_layer, parse_optional_str, write_or_store_layer};

pub struct ColorPolygonsTool;

impl Tool for ColorPolygonsTool {
    fn metadata(&self) -> ToolMetadata {
        ToolMetadata {
            id: "color_polygons",
            display_name: "Color Polygons",
            summary: "Assign each polygon a small integer colour index so no two adjacent polygons share a value (like ArcGIS Calculate Color Theorem Field): adjacency-safe choropleth styling via DSATUR graph colouring with optional balancing over shared-edge (or shared-corner) contiguity.",
            category: ToolCategory::Vector,
            license_tier: LicenseTier::Open,
            params: vec![
                ToolParamSpec {
                    name: "input",
                    description: "Input polygon layer.",
                    required: true,
                },
                ToolParamSpec {
                    name: "output",
                    description: "Output polygon layer with the colour field written. If omitted, stored in memory.",
                    required: false,
                },
                ToolParamSpec {
                    name: "field",
                    description: "Name of the colour index field to write or replace (default 'color_id').",
                    required: false,
                },
                ToolParamSpec {
                    name: "adjacency",
                    description: "'edge' (rook, shared border; default) or 'edge_or_corner' (queen, shared border or vertex).",
                    required: false,
                },
                ToolParamSpec {
                    name: "snap_tolerance",
                    description: "Distance tolerance (CRS units) for matching near-coincident borders and vertices (default 0 = automatic scale-aware epsilon).",
                    required: false,
                },
                ToolParamSpec {
                    name: "balance",
                    description: "Balance colour assignments without increasing colour count: 'count' (default, equalize feature counts), 'area' (equalize total polygon area), 'distance' (maximize spacing between same-coloured polygons), or 'none' (raw DSATUR).",
                    required: false,
                },
            ],
        }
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
        let n = layer.features.len();

        let adj = build_polygon_adjacency_graph(&layer.features, prm.queen, prm.snap_tolerance);

        ctx.progress.info(&format!(
            "colouring {n} polygon(s) over the adjacency graph"
        ));

        let mut colors = dsatur(&adj);
        let base_k = colors.iter().copied().max().map(|c| c + 1).unwrap_or(0);

        if prm.balance != BalanceMode::None && base_k >= 2 {
            let areas: Vec<f64> = if prm.balance == BalanceMode::Area {
                layer
                    .features
                    .iter()
                    .map(|f| f.geometry.as_ref().map_or(0.0, polygon_area))
                    .collect()
            } else {
                Vec::new()
            };
            let centroids: Vec<Option<(f64, f64)>> = if prm.balance == BalanceMode::Distance {
                layer
                    .features
                    .iter()
                    .map(|f| f.geometry.as_ref().and_then(polygon_centroid))
                    .collect()
            } else {
                Vec::new()
            };

            colors = balance_coloring(colors, &adj, base_k, prm.balance, &areas, &centroids);
        }

        let num_colors = compact_colors(&mut colors);
        let mut color_counts = vec![0usize; num_colors];
        for &c in &colors {
            color_counts[c] += 1;
        }

        // Verify the coloring is proper (defensive: report conflicts if any).
        let conflicts = count_conflicts(&adj, &colors);

        // Write color field, replacing existing field definition and values in place.
        let col_idx = if let Some(existing) = layer.schema.field_index(&prm.field) {
            let mut new_schema = Schema::new();
            for (idx, fd) in layer.schema.fields().iter().enumerate() {
                if idx == existing {
                    new_schema.add_field(FieldDef::new(prm.field.clone(), FieldType::Integer));
                } else {
                    new_schema.add_field(fd.clone());
                }
            }
            layer.schema = new_schema;
            existing
        } else {
            layer.add_field(FieldDef::new(prm.field.clone(), FieldType::Integer));
            layer.schema.fields().len() - 1
        };

        let num_fields = layer.schema.fields().len();
        for (i, feat) in layer.features.iter_mut().enumerate() {
            if feat.attributes.len() < num_fields {
                feat.attributes.resize(num_fields, FieldValue::Null);
            }
            feat.attributes[col_idx] = FieldValue::Integer(colors[i] as i64 + 1);
        }

        let out_path = write_or_store_layer(layer, output)?;
        let mut outputs = BTreeMap::new();
        outputs.insert("output".to_string(), json!(out_path));
        outputs.insert("feature_count".to_string(), json!(n));
        outputs.insert("num_colors".to_string(), json!(num_colors));
        outputs.insert("conflicts".to_string(), json!(conflicts));
        outputs.insert("color_counts".to_string(), json!(color_counts));
        Ok(ToolRunResult { outputs })
    }
}

/// DSATUR greedy graph coloring. Returns a 0-based colour per vertex.
fn dsatur(adj: &[BTreeSet<usize>]) -> Vec<usize> {
    let n = adj.len();
    let mut color = vec![usize::MAX; n];
    let degree: Vec<usize> = adj.iter().map(|a| a.len()).collect();
    // Saturation = number of distinct colours among coloured neighbours.
    let mut sat_colors: Vec<HashSet<usize>> = vec![HashSet::new(); n];
    for _ in 0..n {
        // Pick the uncoloured vertex with max saturation, then max degree, then
        // smallest index (deterministic).
        let mut best: Option<usize> = None;
        for v in 0..n {
            if color[v] != usize::MAX {
                continue;
            }
            best = Some(match best {
                None => v,
                Some(b) => {
                    let key_v = (sat_colors[v].len(), degree[v]);
                    let key_b = (sat_colors[b].len(), degree[b]);
                    if key_v > key_b {
                        v
                    } else {
                        b
                    }
                }
            });
        }
        let Some(v) = best else { break };
        // Smallest colour not used by a neighbour.
        let used: HashSet<usize> = adj[v]
            .iter()
            .filter_map(|&u| (color[u] != usize::MAX).then_some(color[u]))
            .collect();
        let mut c = 0;
        while used.contains(&c) {
            c += 1;
        }
        color[v] = c;
        for &u in &adj[v] {
            sat_colors[u].insert(c);
        }
    }
    color
}

/// Balances an existing valid `k`-coloring without exceeding `k` colors or
/// introducing any conflicts.
fn balance_coloring(
    base: Vec<usize>,
    adj: &[BTreeSet<usize>],
    k: usize,
    mode: BalanceMode,
    areas: &[f64],
    centroids: &[Option<(f64, f64)>],
) -> Vec<usize> {
    let mut best = base;
    recolor_balance(&mut best, adj, k, mode, areas, centroids);

    if let Some(mut alt) = dsatur_balanced(adj, k, mode, areas, centroids) {
        recolor_balance(&mut alt, adj, k, mode, areas, centroids);
        if count_conflicts(adj, &alt) == 0
            && alt.iter().all(|&c| c < k)
            && is_strictly_better(&alt, &best, k, mode, areas, centroids)
        {
            best = alt;
        }
    }

    best
}

/// DSATUR pass constrained to colors `0..k` that chooses among valid colors
/// using the balance objective instead of always picking the smallest color.
/// Returns `None` if any vertex cannot be colored within `0..k`.
fn dsatur_balanced(
    adj: &[BTreeSet<usize>],
    k: usize,
    mode: BalanceMode,
    areas: &[f64],
    centroids: &[Option<(f64, f64)>],
) -> Option<Vec<usize>> {
    let n = adj.len();
    let mut color = vec![usize::MAX; n];
    let degree: Vec<usize> = adj.iter().map(|a| a.len()).collect();
    let mut sat_colors: Vec<HashSet<usize>> = vec![HashSet::new(); n];
    let mut counts = vec![0usize; k];
    let mut color_areas = vec![0.0f64; k];
    let mut used = vec![false; k];

    for _ in 0..n {
        let mut best: Option<usize> = None;
        for v in 0..n {
            if color[v] != usize::MAX {
                continue;
            }
            best = Some(match best {
                None => v,
                Some(b) => {
                    let key_v = (sat_colors[v].len(), degree[v]);
                    let key_b = (sat_colors[b].len(), degree[b]);
                    if key_v > key_b {
                        v
                    } else {
                        b
                    }
                }
            });
        }
        let v = best?;

        used.fill(false);
        for &u in &adj[v] {
            let cu = color[u];
            if cu < k {
                used[cu] = true;
            }
        }

        let chosen = match mode {
            BalanceMode::Count => (0..k).filter(|&c| !used[c]).min_by_key(|&c| (counts[c], c)),
            BalanceMode::Area => (0..k).filter(|&c| !used[c]).min_by(|&a, &b| {
                color_areas[a]
                    .total_cmp(&color_areas[b])
                    .then_with(|| counts[a].cmp(&counts[b]))
                    .then_with(|| a.cmp(&b))
            }),
            BalanceMode::Distance => {
                if let Some((vx, vy)) = centroids[v] {
                    let mut min_d2 = vec![f64::INFINITY; k];
                    for u in 0..n {
                        let cu = color[u];
                        if cu >= k || used[cu] {
                            continue;
                        }
                        if let Some((ux, uy)) = centroids[u] {
                            let dx = vx - ux;
                            let dy = vy - uy;
                            let d2 = dx * dx + dy * dy;
                            if d2 < min_d2[cu] {
                                min_d2[cu] = d2;
                            }
                        }
                    }
                    (0..k).filter(|&c| !used[c]).max_by(|&a, &b| {
                        min_d2[a]
                            .total_cmp(&min_d2[b])
                            .then_with(|| counts[b].cmp(&counts[a]))
                            .then_with(|| b.cmp(&a))
                    })
                } else {
                    (0..k).filter(|&c| !used[c]).min_by_key(|&c| (counts[c], c))
                }
            }
            BalanceMode::None => (0..k).find(|&c| !used[c]),
        }?;

        color[v] = chosen;
        counts[chosen] += 1;
        if mode == BalanceMode::Area {
            color_areas[chosen] += areas[v];
        }
        for &u in &adj[v] {
            sat_colors[u].insert(chosen);
        }
    }

    Some(color)
}

/// Deterministic greedy recoloring passes over a valid `k`-coloring.
fn recolor_balance(
    colors: &mut [usize],
    adj: &[BTreeSet<usize>],
    k: usize,
    mode: BalanceMode,
    areas: &[f64],
    centroids: &[Option<(f64, f64)>],
) {
    let n = colors.len();
    let mut used = vec![false; k];

    match mode {
        BalanceMode::None => {}
        BalanceMode::Count => {
            let mut counts = vec![0usize; k];
            for &c in colors.iter() {
                counts[c] += 1;
            }
            let max_passes = n.saturating_mul(4).max(16);
            for _ in 0..max_passes {
                let mut changed = false;
                for v in 0..n {
                    let cur = colors[v];
                    used.fill(false);
                    for &u in &adj[v] {
                        used[colors[u]] = true;
                    }
                    let Some(best_c) = (0..k).filter(|&c| !used[c]).min_by_key(|&c| (counts[c], c))
                    else {
                        continue;
                    };
                    if best_c != cur && counts[best_c] + 1 < counts[cur] {
                        counts[cur] -= 1;
                        counts[best_c] += 1;
                        colors[v] = best_c;
                        changed = true;
                    }
                }
                if !changed {
                    break;
                }
            }
        }
        BalanceMode::Area => {
            let mut color_areas = vec![0.0f64; k];
            let mut total_area = 0.0f64;
            for (v, &c) in colors.iter().enumerate() {
                color_areas[c] += areas[v];
                total_area += areas[v];
            }
            let eps = (total_area * 1e-12).max(1e-15);

            // Try larger polygons first (deterministic tie-break by index).
            let mut order: Vec<usize> = (0..n).collect();
            order.sort_by(|&a, &b| areas[b].total_cmp(&areas[a]).then_with(|| a.cmp(&b)));

            for _ in 0..50 {
                let mut changed = false;
                for &v in &order {
                    let a = areas[v];
                    if a <= 0.0 {
                        continue;
                    }
                    let cur = colors[v];
                    used.fill(false);
                    for &u in &adj[v] {
                        used[colors[u]] = true;
                    }
                    let Some(best_c) = (0..k)
                        .filter(|&c| !used[c])
                        .min_by(|&x, &y| color_areas[x].total_cmp(&color_areas[y]).then(x.cmp(&y)))
                    else {
                        continue;
                    };
                    if best_c != cur && color_areas[best_c] + a < color_areas[cur] - eps {
                        color_areas[cur] -= a;
                        color_areas[best_c] += a;
                        colors[v] = best_c;
                        changed = true;
                    }
                }
                if !changed {
                    break;
                }
            }
        }
        BalanceMode::Distance => {
            let mut min_d2 = vec![f64::INFINITY; k];
            for _ in 0..10 {
                let mut changed = false;
                for v in 0..n {
                    let Some((vx, vy)) = centroids[v] else {
                        continue;
                    };
                    let cur = colors[v];
                    used.fill(false);
                    for &u in &adj[v] {
                        used[colors[u]] = true;
                    }

                    min_d2.fill(f64::INFINITY);
                    for u in 0..n {
                        if u == v {
                            continue;
                        }
                        let cu = colors[u];
                        if used[cu] {
                            continue;
                        }
                        if let Some((ux, uy)) = centroids[u] {
                            let dx = vx - ux;
                            let dy = vy - uy;
                            let d2 = dx * dx + dy * dy;
                            if d2 < min_d2[cu] {
                                min_d2[cu] = d2;
                            }
                        }
                    }

                    let Some(best_c) = (0..k)
                        .filter(|&c| !used[c])
                        .max_by(|&a, &b| min_d2[a].total_cmp(&min_d2[b]).then_with(|| b.cmp(&a)))
                    else {
                        continue;
                    };
                    if best_c == cur {
                        continue;
                    }
                    let cur_d = min_d2[cur].sqrt();
                    let best_d = min_d2[best_c].sqrt();
                    let improves =
                        (best_d.is_finite() && cur_d.is_finite() && best_d > cur_d + 1e-9)
                            || (best_d.is_infinite() && cur_d.is_finite());
                    if improves {
                        colors[v] = best_c;
                        changed = true;
                    }
                }
                if !changed {
                    break;
                }
            }
        }
    }
}

fn is_strictly_better(
    cand: &[usize],
    curr: &[usize],
    k: usize,
    mode: BalanceMode,
    areas: &[f64],
    centroids: &[Option<(f64, f64)>],
) -> bool {
    match mode {
        BalanceMode::None => false,
        BalanceMode::Count => {
            let score = |cols: &[usize]| -> u128 {
                let mut counts = vec![0u128; k];
                for &c in cols {
                    counts[c] += 1;
                }
                counts.into_iter().map(|c| c * c).sum()
            };
            score(cand) < score(curr)
        }
        BalanceMode::Area => {
            let score = |cols: &[usize]| -> f64 {
                let mut totals = vec![0.0f64; k];
                for (v, &c) in cols.iter().enumerate() {
                    totals[c] += areas[v];
                }
                totals.into_iter().map(|a| a * a).sum()
            };
            score(cand) < score(curr) * (1.0 - 1e-12)
        }
        BalanceMode::Distance => {
            let (cand_min, cand_mean) = distance_objective(cand, centroids);
            let (curr_min, curr_mean) = distance_objective(curr, centroids);
            if cand_min.is_infinite() && curr_min.is_finite() {
                return true;
            }
            if curr_min.is_infinite() {
                return false;
            }
            cand_min > curr_min + 1e-9
                || ((cand_min - curr_min).abs() <= 1e-9 && cand_mean > curr_mean + 1e-9)
        }
    }
}

/// Computes `(min_nearest_same_color_dist, mean_nearest_same_color_dist)` over
/// all features that have a centroid and share their color with at least one
/// other feature.
fn distance_objective(colors: &[usize], centroids: &[Option<(f64, f64)>]) -> (f64, f64) {
    let n = colors.len();
    let mut min_all = f64::INFINITY;
    let mut sum = 0.0f64;
    let mut count = 0usize;

    for v in 0..n {
        let Some((vx, vy)) = centroids[v] else {
            continue;
        };
        let cv = colors[v];
        let mut best_d2 = f64::INFINITY;
        for u in 0..n {
            if u == v || colors[u] != cv {
                continue;
            }
            if let Some((ux, uy)) = centroids[u] {
                let dx = vx - ux;
                let dy = vy - uy;
                let d2 = dx * dx + dy * dy;
                if d2 < best_d2 {
                    best_d2 = d2;
                }
            }
        }
        if best_d2.is_finite() {
            let d = best_d2.sqrt();
            if d < min_all {
                min_all = d;
            }
            sum += d;
            count += 1;
        }
    }

    if count == 0 {
        (f64::INFINITY, f64::INFINITY)
    } else {
        (min_all, sum / count as f64)
    }
}

/// Compacts 0-based color indices so there are no unused gaps, returning the
/// final number of colors used.
fn compact_colors(colors: &mut [usize]) -> usize {
    let mut remap: BTreeMap<usize, usize> = BTreeMap::new();
    for c in colors.iter_mut() {
        let next_id = remap.len();
        let mapped = *remap.entry(*c).or_insert(next_id);
        *c = mapped;
    }
    remap.len()
}

fn count_conflicts(adj: &[BTreeSet<usize>], colors: &[usize]) -> usize {
    let mut conflicts = 0usize;
    for (a, nbrs) in adj.iter().enumerate() {
        for &b in nbrs {
            if b > a && colors[a] == colors[b] {
                conflicts += 1;
            }
        }
    }
    conflicts
}

// Geometry helpers for area and area-weighted centroid.

fn ring_signed_area_and_centroid(ring: &Ring) -> (f64, f64, f64) {
    let coords = ring.coords();
    let n = coords.len();
    if n < 3 {
        return (0.0, 0.0, 0.0);
    }
    let ox = coords[0].x;
    let oy = coords[0].y;
    let mut double_area = 0.0f64;
    let mut cx_acc = 0.0f64;
    let mut cy_acc = 0.0f64;

    for i in 0..n {
        let a = &coords[i];
        let b = &coords[(i + 1) % n];
        let ax = a.x - ox;
        let ay = a.y - oy;
        let bx = b.x - ox;
        let by = b.y - oy;
        let cross = ax * by - bx * ay;
        double_area += cross;
        cx_acc += (ax + bx) * cross;
        cy_acc += (ay + by) * cross;
    }

    let area = 0.5 * double_area;
    if area.abs() > 0.0 {
        let cx = ox + cx_acc / (3.0 * double_area);
        let cy = oy + cy_acc / (3.0 * double_area);
        (area, cx, cy)
    } else {
        let (sx, sy) = coords
            .iter()
            .fold((0.0, 0.0), |(sx, sy), c| (sx + c.x, sy + c.y));
        (0.0, sx / n as f64, sy / n as f64)
    }
}

fn accumulate_single_polygon(
    exterior: &Ring,
    interiors: &[Ring],
    total_area: &mut f64,
    wx: &mut f64,
    wy: &mut f64,
    fallback: &mut Option<(f64, f64)>,
) {
    let (ea, ecx, ecy) = ring_signed_area_and_centroid(exterior);
    let ext_a = ea.abs();
    if fallback.is_none() && exterior.len() >= 3 {
        *fallback = Some((ecx, ecy));
    }
    let mut hole_a_sum = 0.0f64;
    let mut hole_wx = 0.0f64;
    let mut hole_wy = 0.0f64;
    for hole in interiors {
        let (ha, hcx, hcy) = ring_signed_area_and_centroid(hole);
        let abs_ha = ha.abs();
        hole_a_sum += abs_ha;
        hole_wx += abs_ha * hcx;
        hole_wy += abs_ha * hcy;
    }
    if ext_a > hole_a_sum {
        *total_area += ext_a - hole_a_sum;
        *wx += ext_a * ecx - hole_wx;
        *wy += ext_a * ecy - hole_wy;
    }
}

fn accumulate_polygon_moments(
    geom: &Geometry,
    total_area: &mut f64,
    wx: &mut f64,
    wy: &mut f64,
    fallback: &mut Option<(f64, f64)>,
) {
    match geom {
        Geometry::Polygon {
            exterior,
            interiors,
        } => {
            accumulate_single_polygon(exterior, interiors, total_area, wx, wy, fallback);
        }
        Geometry::MultiPolygon(parts) => {
            for (exterior, interiors) in parts {
                accumulate_single_polygon(exterior, interiors, total_area, wx, wy, fallback);
            }
        }
        Geometry::GeometryCollection(parts) => {
            for part in parts {
                accumulate_polygon_moments(part, total_area, wx, wy, fallback);
            }
        }
        _ => {}
    }
}

fn polygon_area(geom: &Geometry) -> f64 {
    let mut total_area = 0.0;
    let mut wx = 0.0;
    let mut wy = 0.0;
    let mut fallback = None;
    accumulate_polygon_moments(geom, &mut total_area, &mut wx, &mut wy, &mut fallback);
    total_area
}

fn polygon_centroid(geom: &Geometry) -> Option<(f64, f64)> {
    let mut total_area = 0.0;
    let mut wx = 0.0;
    let mut wy = 0.0;
    let mut fallback = None;
    accumulate_polygon_moments(geom, &mut total_area, &mut wx, &mut wy, &mut fallback);
    if total_area > 0.0 {
        Some((wx / total_area, wy / total_area))
    } else {
        fallback
    }
}

// Parameters.

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum BalanceMode {
    Count,
    Area,
    Distance,
    None,
}

struct Params {
    field: String,
    queen: bool,
    snap_tolerance: f64,
    balance: BalanceMode,
}

fn parse_params(args: &ToolArgs) -> Result<Params, ToolError> {
    let field = parse_optional_str(args, "field")?
        .unwrap_or("color_id")
        .to_string();
    let queen = match args.get("adjacency").and_then(Value::as_str).map(str::trim) {
        None | Some("") | Some("edge") => false,
        Some("edge_or_corner") => true,
        Some(o) => {
            return Err(ToolError::Validation(format!(
                "'adjacency' must be 'edge' or 'edge_or_corner', got '{o}'"
            )))
        }
    };
    let snap_tolerance = match args.get("snap_tolerance") {
        None | Some(Value::Null) => 0.0,
        Some(Value::Number(n)) => n.as_f64().unwrap_or(0.0),
        Some(Value::String(s)) if s.trim().is_empty() => 0.0,
        Some(Value::String(s)) => s
            .trim()
            .parse::<f64>()
            .map_err(|_| ToolError::Validation("'snap_tolerance' must be a number".into()))?,
        _ => {
            return Err(ToolError::Validation(
                "'snap_tolerance' must be a number".into(),
            ))
        }
    };
    if !(snap_tolerance >= 0.0 && snap_tolerance.is_finite()) {
        return Err(ToolError::Validation(
            "'snap_tolerance' must be a non-negative number".to_string(),
        ));
    }
    let balance = match args.get("balance") {
        None | Some(Value::Null) => BalanceMode::Count,
        Some(Value::String(s)) => match s.trim().to_ascii_lowercase().as_str() {
            "" | "count" => BalanceMode::Count,
            "area" => BalanceMode::Area,
            "distance" => BalanceMode::Distance,
            "none" => BalanceMode::None,
            other => {
                return Err(ToolError::Validation(format!(
                    "'balance' must be 'count', 'area', 'distance', or 'none', got '{other}'"
                )));
            }
        },
        Some(_) => {
            return Err(ToolError::Validation(
                "'balance' must be a string ('count', 'area', 'distance', or 'none')".to_string(),
            ));
        }
    };
    Ok(Params {
        field,
        queen,
        snap_tolerance,
        balance,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use wbcore::{AllowAllCapabilities, ProgressSink};
    use wbvector::{memory_store, Coord, GeometryType, Layer};

    struct NullProgress;
    impl ProgressSink for NullProgress {}

    fn ctx() -> ToolContext<'static> {
        ToolContext {
            progress: &NullProgress,
            capabilities: &AllowAllCapabilities,
        }
    }

    fn square(x0: f64, y0: f64, s: f64) -> Geometry {
        rect(x0, y0, s, s)
    }

    fn rect(x0: f64, y0: f64, w: f64, h: f64) -> Geometry {
        let ring = Ring::new(vec![
            Coord::xy(x0, y0),
            Coord::xy(x0 + w, y0),
            Coord::xy(x0 + w, y0 + h),
            Coord::xy(x0, y0 + h),
            Coord::xy(x0, y0),
        ]);
        Geometry::Polygon {
            exterior: ring,
            interiors: vec![],
        }
    }

    fn poly(pts: &[(f64, f64)]) -> Geometry {
        let mut coords: Vec<Coord> = pts.iter().map(|&(x, y)| Coord::xy(x, y)).collect();
        if let Some(first) = coords.first().cloned() {
            coords.push(first);
        }
        Geometry::Polygon {
            exterior: Ring::new(coords),
            interiors: vec![],
        }
    }

    fn grid_layer(cols: usize, rows: usize) -> String {
        let mut l = Layer::new("grid")
            .with_geom_type(GeometryType::Polygon)
            .with_crs_epsg(3857);
        l.add_field(FieldDef::new("gid", FieldType::Integer));
        let mut gid = 0i64;
        for r in 0..rows {
            for c in 0..cols {
                l.add_feature(
                    Some(square(c as f64, r as f64, 1.0)),
                    &[("gid", gid.into())],
                )
                .unwrap();
                gid += 1;
            }
        }
        let id = memory_store::put_vector(l);
        memory_store::make_vector_memory_path(&id)
    }

    fn run(args: serde_json::Value) -> (ToolRunResult, Layer) {
        let args: ToolArgs = serde_json::from_value(args).unwrap();
        let out = ColorPolygonsTool.run(&args, &ctx()).unwrap();
        let l = load_input_layer(out.outputs["output"].as_str().unwrap()).unwrap();
        (out, l)
    }

    /// A rook-adjacency grid is 2-colourable (checkerboard); no adjacent pair
    /// shares a colour.
    #[test]
    fn grid_is_two_colorable_rook() {
        let (out, l) = run(json!({ "input": grid_layer(5, 5), "adjacency": "edge" }));
        assert_eq!(
            out.outputs["conflicts"],
            json!(0),
            "coloring must be proper"
        );
        assert_eq!(
            out.outputs["num_colors"],
            json!(2),
            "rook grid needs 2 colors"
        );
        let cf = l.schema.field_index("color_id").unwrap();
        // Neighbours (i, i+1) horizontally must differ.
        let colors: Vec<i64> = l
            .features
            .iter()
            .map(|f| f.attributes[cf].as_i64().unwrap())
            .collect();
        for r in 0..5 {
            for c in 0..4 {
                assert_ne!(colors[r * 5 + c], colors[r * 5 + c + 1]);
            }
        }
    }

    /// Queen adjacency (diagonal touches count) needs more than 2 colours on a
    /// grid, and is still a proper colouring.
    #[test]
    fn grid_queen_is_proper() {
        let (out, _l) = run(json!({ "input": grid_layer(4, 4), "adjacency": "edge_or_corner" }));
        assert_eq!(out.outputs["conflicts"], json!(0));
        assert!(
            out.outputs["num_colors"].as_i64().unwrap() >= 4,
            "queen grid needs >= 4 colors"
        );
    }

    /// Custom field name is honoured.
    #[test]
    fn custom_field_name() {
        let (_out, l) = run(json!({ "input": grid_layer(3, 3), "field": "hue" }));
        assert!(l.schema.field_index("hue").is_some());
    }

    #[test]
    fn rejects_bad_params() {
        let bad = |v: serde_json::Value| {
            let args: ToolArgs = serde_json::from_value(v).unwrap();
            ColorPolygonsTool.validate(&args)
        };
        assert!(bad(json!({})).is_err());
        assert!(bad(json!({ "input": "a.geojson", "adjacency": "touch" })).is_err());
        assert!(bad(json!({ "input": "a.geojson", "snap_tolerance": -1 })).is_err());
        assert!(bad(json!({ "input": "a.geojson", "balance": "rainbow" })).is_err());
        assert!(bad(json!({ "input": "a.geojson", "balance": 123 })).is_err());
        assert!(bad(json!({ "input": "a.geojson", "adjacency": "edge_or_corner" })).is_ok());
        assert!(bad(json!({ "input": "a.geojson", "balance": "count" })).is_ok());
        assert!(bad(json!({ "input": "a.geojson", "balance": "area" })).is_ok());
        assert!(bad(json!({ "input": "a.geojson", "balance": "distance" })).is_ok());
        assert!(bad(json!({ "input": "a.geojson", "balance": "none" })).is_ok());
    }

    /// Exact T-junction case from issue #682: polygon B carries an extra vertex
    /// along the shared vertical border with polygon A.
    #[test]
    fn t_junction_shared_border_is_detected() {
        let mut l = Layer::new("t_junction")
            .with_geom_type(GeometryType::Polygon)
            .with_crs_epsg(4326);
        l.add_field(FieldDef::new("name", FieldType::Text));
        let poly_a = poly(&[
            (-50.0, -10.0),
            (-49.9708333, -10.0),
            (-49.9708333, -9.9708333),
            (-50.0, -9.9708333),
        ]);
        let poly_b = poly(&[
            (-49.9708333, -10.0),
            (-49.9416667, -10.0),
            (-49.9416667, -9.9708333),
            (-49.9708333, -9.9708333),
            (-49.9708333, -9.9875),
        ]);
        l.add_feature(Some(poly_a), &[("name", "A".into())])
            .unwrap();
        l.add_feature(Some(poly_b), &[("name", "B".into())])
            .unwrap();
        let id = memory_store::put_vector(l);
        let input = memory_store::make_vector_memory_path(&id);

        for snap in [0.0, 0.001] {
            let (out, res) = run(json!({
                "input": input,
                "adjacency": "edge",
                "snap_tolerance": snap
            }));
            assert_eq!(out.outputs["conflicts"], json!(0));
            assert_eq!(
                out.outputs["num_colors"],
                json!(2),
                "T-junction pair must need 2 colors (snap={snap})"
            );
            let cf = res.schema.field_index("color_id").unwrap();
            let ca = res.features[0].attributes[cf].as_i64().unwrap();
            let cb = res.features[1].attributes[cf].as_i64().unwrap();
            assert_ne!(
                ca, cb,
                "A and B share a border with a T-junction (snap={snap})"
            );
        }
    }

    /// Diagonal T-junction (angled border with an intermediate vertex on one
    /// side) and staggered brick wall (partial collinear overlap).
    #[test]
    fn diagonal_t_junction_and_staggered_brick_wall_are_detected() {
        // Diagonal T-junction: two right triangles meeting along y = x from
        // (0,0) to (10,10), with an extra midpoint (5,5) on the second triangle.
        let mut diag = Layer::new("diag")
            .with_geom_type(GeometryType::Polygon)
            .with_crs_epsg(3857);
        diag.add_field(FieldDef::new("name", FieldType::Text));
        diag.add_feature(
            Some(poly(&[(0.0, 0.0), (10.0, 0.0), (10.0, 10.0)])),
            &[("name", "lower".into())],
        )
        .unwrap();
        diag.add_feature(
            Some(poly(&[(0.0, 0.0), (5.0, 5.0), (10.0, 10.0), (0.0, 10.0)])),
            &[("name", "upper".into())],
        )
        .unwrap();
        let diag_path = memory_store::make_vector_memory_path(&memory_store::put_vector(diag));
        let (out, res) = run(json!({ "input": diag_path, "adjacency": "edge" }));
        assert_eq!(out.outputs["conflicts"], json!(0));
        assert_eq!(out.outputs["num_colors"], json!(2));
        let cf = res.schema.field_index("color_id").unwrap();
        assert_ne!(
            res.features[0].attributes[cf].as_i64().unwrap(),
            res.features[1].attributes[cf].as_i64().unwrap()
        );

        // Staggered brick wall: row 0 has [0,10] and [10,20]; row 1 has [5,15].
        // The top brick shares partial borders with BOTH bottom bricks, forming
        // a 3-cycle that requires 3 colors.
        let mut bricks = Layer::new("bricks")
            .with_geom_type(GeometryType::Polygon)
            .with_crs_epsg(3857);
        bricks.add_field(FieldDef::new("id", FieldType::Integer));
        bricks
            .add_feature(Some(rect(0.0, 0.0, 10.0, 5.0)), &[("id", 0i64.into())])
            .unwrap();
        bricks
            .add_feature(Some(rect(10.0, 0.0, 10.0, 5.0)), &[("id", 1i64.into())])
            .unwrap();
        bricks
            .add_feature(Some(rect(5.0, 5.0, 10.0, 5.0)), &[("id", 2i64.into())])
            .unwrap();
        let brick_path = memory_store::make_vector_memory_path(&memory_store::put_vector(bricks));
        let (out, res) = run(json!({ "input": brick_path, "adjacency": "edge" }));
        assert_eq!(out.outputs["conflicts"], json!(0));
        assert_eq!(
            out.outputs["num_colors"],
            json!(3),
            "staggered brick triangle must require 3 colors"
        );
        let cf = res.schema.field_index("color_id").unwrap();
        let cols: Vec<i64> = res
            .features
            .iter()
            .map(|f| f.attributes[cf].as_i64().unwrap())
            .collect();
        assert_ne!(cols[0], cols[1]);
        assert_ne!(cols[0], cols[2]);
        assert_ne!(cols[1], cols[2]);
    }

    /// Re-running color_polygons on a layer that already has `color_id` (even
    /// with conflicting values or a non-Integer field type) replaces the field
    /// in place without adding a duplicate schema entry.
    #[test]
    fn existing_color_field_is_replaced_in_place() {
        let mut l = Layer::new("precolored")
            .with_geom_type(GeometryType::Polygon)
            .with_crs_epsg(3857);
        l.add_field(FieldDef::new("name", FieldType::Text));
        l.add_field(FieldDef::new("color_id", FieldType::Text));
        l.add_field(FieldDef::new("extra", FieldType::Integer));
        l.add_feature(
            Some(square(0.0, 0.0, 10.0)),
            &[
                ("name", "A".into()),
                ("color_id", "1".into()),
                ("extra", 100i64.into()),
            ],
        )
        .unwrap();
        l.add_feature(
            Some(square(10.0, 0.0, 10.0)),
            &[
                ("name", "B".into()),
                ("color_id", "1".into()),
                ("extra", 200i64.into()),
            ],
        )
        .unwrap();
        let input = memory_store::make_vector_memory_path(&memory_store::put_vector(l));

        let (out, res) = run(json!({ "input": input, "field": "color_id" }));
        assert_eq!(out.outputs["conflicts"], json!(0));
        assert_eq!(out.outputs["num_colors"], json!(2));

        // Schema must have exactly 3 fields, with color_id still at index 1 and
        // updated to FieldType::Integer.
        assert_eq!(res.schema.fields().len(), 3);
        let color_fields: Vec<_> = res
            .schema
            .fields()
            .iter()
            .filter(|f| f.name == "color_id")
            .collect();
        assert_eq!(color_fields.len(), 1, "must not duplicate color_id field");
        assert_eq!(color_fields[0].field_type, FieldType::Integer);
        assert_eq!(res.schema.field_index("color_id"), Some(1));

        let ca = res.features[0].attributes[1].as_i64().unwrap();
        let cb = res.features[1].attributes[1].as_i64().unwrap();
        assert_ne!(ca, cb);
        // Preserves sibling attributes intact.
        assert_eq!(res.features[0].attributes[2].as_i64(), Some(100));
        assert_eq!(res.features[1].attributes[2].as_i64(), Some(200));
    }

    /// Builds a planar map containing a 4-clique (requiring 4 colors) plus a
    /// 6x4 grid of rectangles (24 additional polygons). Raw DSATUR colors the
    /// grid using only 2 colors, yielding heavily skewed counts (~[13, 13, 1, 1]).
    fn skewed_planar_map_layer(varied_areas: bool) -> String {
        let mut l = Layer::new("planar_k4_plus_grid")
            .with_geom_type(GeometryType::Polygon)
            .with_crs_epsg(3857);
        l.add_field(FieldDef::new("id", FieldType::Integer));

        // Planar K4 tiling [0, 4] x [0, 4]: every pair shares a positive edge.
        let k4 = [
            poly(&[(1.0, 1.0), (3.0, 1.0), (2.0, 3.0)]),
            poly(&[(0.0, 0.0), (4.0, 0.0), (3.0, 1.0), (1.0, 1.0)]),
            poly(&[(4.0, 0.0), (4.0, 4.0), (2.0, 4.0), (2.0, 3.0), (3.0, 1.0)]),
            poly(&[(0.0, 0.0), (1.0, 1.0), (2.0, 3.0), (2.0, 4.0), (0.0, 4.0)]),
        ];
        let mut id = 0i64;
        for g in k4 {
            l.add_feature(Some(g), &[("id", id.into())]).unwrap();
            id += 1;
        }

        // Attach a 6x4 grid to the right at x >= 4.
        let col_widths: [f64; 6] = if varied_areas {
            [1.0, 4.0, 1.0, 5.0, 1.0, 3.0]
        } else {
            [1.0, 1.0, 1.0, 1.0, 1.0, 1.0]
        };
        for r in 0..4 {
            let mut x = 4.0;
            for &w in &col_widths {
                l.add_feature(Some(rect(x, r as f64, w, 1.0)), &[("id", id.into())])
                    .unwrap();
                id += 1;
                x += w;
            }
        }

        memory_store::make_vector_memory_path(&memory_store::put_vector(l))
    }

    #[test]
    fn balancing_improves_count_area_and_distance_without_adding_colors() {
        // 1. Count balancing
        let input = skewed_planar_map_layer(false);
        let (raw_out, _) = run(json!({ "input": input, "balance": "none" }));
        let (cnt_out, _) = run(json!({ "input": input, "balance": "count" }));

        assert_eq!(raw_out.outputs["conflicts"], json!(0));
        assert_eq!(cnt_out.outputs["conflicts"], json!(0));
        let raw_k = raw_out.outputs["num_colors"].as_u64().unwrap();
        let cnt_k = cnt_out.outputs["num_colors"].as_u64().unwrap();
        assert_eq!(raw_k, 4);
        assert!(cnt_k <= raw_k, "balancing must not increase color count");

        let counts_of = |out: &ToolRunResult| -> Vec<u64> {
            out.outputs["color_counts"]
                .as_array()
                .unwrap()
                .iter()
                .map(|v| v.as_u64().unwrap())
                .collect()
        };
        let raw_counts = counts_of(&raw_out);
        let cnt_counts = counts_of(&cnt_out);
        let spread = |cs: &[u64]| cs.iter().max().unwrap() - cs.iter().min().unwrap();
        assert!(
            spread(&raw_counts) >= 8,
            "raw DSATUR should be skewed on K4+grid, got {raw_counts:?}"
        );
        assert!(
            spread(&cnt_counts) <= 2,
            "count balancing should equalize counts, got {cnt_counts:?}"
        );

        // 2. Area balancing
        let area_input = skewed_planar_map_layer(true);
        let (raw_area_out, raw_area_layer) = run(json!({ "input": area_input, "balance": "none" }));
        let (bal_area_out, bal_area_layer) = run(json!({ "input": area_input, "balance": "area" }));
        assert_eq!(bal_area_out.outputs["conflicts"], json!(0));
        assert!(
            bal_area_out.outputs["num_colors"].as_u64().unwrap()
                <= raw_area_out.outputs["num_colors"].as_u64().unwrap()
        );
        let area_sq_sum = |layer: &Layer, k: usize| -> f64 {
            let cf = layer.schema.field_index("color_id").unwrap();
            let mut totals = vec![0.0; k];
            for f in &layer.features {
                let c = (f.attributes[cf].as_i64().unwrap() - 1) as usize;
                totals[c] += polygon_area(f.geometry.as_ref().unwrap());
            }
            totals.into_iter().map(|a| a * a).sum()
        };
        let k_raw_area = raw_area_out.outputs["num_colors"].as_u64().unwrap() as usize;
        let k_bal_area = bal_area_out.outputs["num_colors"].as_u64().unwrap() as usize;
        assert!(
            area_sq_sum(&bal_area_layer, k_bal_area) < area_sq_sum(&raw_area_layer, k_raw_area),
            "area balancing must strictly reduce sum of squared per-color areas"
        );

        // 3. Distance balancing
        let (raw_dist_out, raw_dist_layer) = run(json!({ "input": input, "balance": "none" }));
        let (bal_dist_out, bal_dist_layer) = run(json!({ "input": input, "balance": "distance" }));
        assert_eq!(bal_dist_out.outputs["conflicts"], json!(0));
        assert!(
            bal_dist_out.outputs["num_colors"].as_u64().unwrap()
                <= raw_dist_out.outputs["num_colors"].as_u64().unwrap()
        );
        let dist_metric = |layer: &Layer| -> (f64, f64) {
            let cf = layer.schema.field_index("color_id").unwrap();
            let cols: Vec<usize> = layer
                .features
                .iter()
                .map(|f| (f.attributes[cf].as_i64().unwrap() - 1) as usize)
                .collect();
            let cents: Vec<Option<(f64, f64)>> = layer
                .features
                .iter()
                .map(|f| f.geometry.as_ref().and_then(polygon_centroid))
                .collect();
            distance_objective(&cols, &cents)
        };
        let (raw_min_d, raw_mean_d) = dist_metric(&raw_dist_layer);
        let (bal_min_d, bal_mean_d) = dist_metric(&bal_dist_layer);
        assert!(
            bal_min_d > raw_min_d || (bal_min_d >= raw_min_d - 1e-9 && bal_mean_d > raw_mean_d),
            "distance balancing must increase spacing: raw=({raw_min_d}, {raw_mean_d}), bal=({bal_min_d}, {bal_mean_d})"
        );
    }
}
