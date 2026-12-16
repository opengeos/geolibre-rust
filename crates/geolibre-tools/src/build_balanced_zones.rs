//! GeoLibre tool: SKATER regionalization and target-based contiguous zoning.
//!
//! Pure-Rust counterpart of ArcGIS Pro's *Build Balanced Zones* and the core of
//! *Spatially Constrained Multivariate Clustering* (Spatial Statistics): group
//! contiguous polygons into either a fixed number of zones (`zones`) that
//! balance a criterion (equal feature count, equal sum of an attribute, or
//! attribute homogeneity), or as many contiguous zones as needed so every zone
//! reaches a minimum attribute sum (`target_sum`) or minimum polygon count
//! (`target_count`), while every zone stays spatially connected. Districting,
//! sales-territory design, statistical disclosure control, and ecological
//! regionalization have no answer in the bundled suite (its `dbscan` /
//! `k_means_clustering` ignore contiguity), and there is no other
//! pure-Rust/WASM SKATER.
//!
//! Algorithms:
//!
//! 1. Build a **contiguity graph**: polygons are adjacent under `rook` (a shared
//!    boundary segment) or `queen` (any shared boundary point) contiguity.
//! 2. With fixed `zones` and `homogeneity`, run SKATER (Kruskal minimum spanning
//!    forest weighted by standardized attribute dissimilarity, then greedy tree
//!    edge cutting).
//! 3. With fixed `zones` and `equal_count` / `equal_sum`, run deterministic
//!    farthest-point balanced region growing.
//! 4. With `target_sum` or `target_count`, grow contiguous zones from peripheral
//!    seeds inside each connected component until each zone reaches the target,
//!    then merge any remaining undersized fragments into their lightest adjacent
//!    zone. Components whose total is below the target stay as one zone and are
//!    counted in `zones_below_target`.
//!
//! Balance criteria (`criterion`):
//! - `homogeneity` (default with `zones`): minimize the total within-zone sum of
//!   squared deviations across the standardized `fields` (classic SKATER);
//! - `equal_count` (default with `target_count`): balance feature counts or meet
//!   a minimum count per zone;
//! - `equal_sum` (default with `target_sum`): balance or meet a minimum sum of
//!   the first field per zone.
//!
//! Each output feature keeps its attributes and gains a `zone` id (0-based),
//! plus `zone_sum` for `equal_sum` or `zone_count` for `equal_count`; the report
//! carries per-zone sizes and summary statistics. The graph build is O(n²); it
//! suits moderate polygon counts (counties, tracts, parcels). Deterministic
//! (no RNG).

use std::collections::BTreeMap;

use geo::{Centroid, Coord as GeoCoord, Intersects, LineString, MultiPolygon, Polygon};
use serde_json::{json, Value};
use wbcore::{
    LicenseTier, Tool, ToolArgs, ToolCategory, ToolContext, ToolError, ToolMetadata, ToolParamSpec,
    ToolRunResult,
};
use wbvector::{FieldDef, FieldType, FieldValue, Geometry, Ring};

use crate::vector_common::{
    load_input_layer, parse_optional_str, reject_field_collisions, write_or_store_layer,
};

pub struct BuildBalancedZonesTool;

impl Tool for BuildBalancedZonesTool {
    fn metadata(&self) -> ToolMetadata {
        ToolMetadata {
            id: "build_balanced_zones",
            display_name: "Build Balanced Zones",
            summary: "Group contiguous polygons into a target number of connected zones or into zones meeting a minimum attribute sum or polygon count.",
            category: ToolCategory::Vector,
            license_tier: LicenseTier::Open,
            params: vec![
                ToolParamSpec {
                    name: "input",
                    description: "Input polygon layer, format auto-detected (or in-memory handle).",
                    required: true,
                },
                ToolParamSpec {
                    name: "output",
                    description: "Optional output vector path (driver from its extension). If omitted, stored in memory.",
                    required: false,
                },
                ToolParamSpec {
                    name: "zones",
                    description: "Target number of zones to create (alternative to 'target_sum' and 'target_count').",
                    required: false,
                },
                ToolParamSpec {
                    name: "target_sum",
                    description: "Minimum attribute sum per zone (alternative to 'zones'; uses criterion 'equal_sum' on the first field).",
                    required: false,
                },
                ToolParamSpec {
                    name: "target_count",
                    description: "Minimum polygon count per zone (alternative to 'zones'; uses criterion 'equal_count').",
                    required: false,
                },
                ToolParamSpec {
                    name: "criterion",
                    description: "Balance objective: 'homogeneity' (default with 'zones'), 'equal_count' (default with 'target_count'), or 'equal_sum' (default with 'target_sum'; uses the first field).",
                    required: false,
                },
                ToolParamSpec {
                    name: "fields",
                    description: "Comma-separated numeric analysis field(s). Required for 'homogeneity' and 'equal_sum'; drives the spanning-tree edge weights.",
                    required: false,
                },
                ToolParamSpec {
                    name: "contiguity",
                    description: "Adjacency rule: 'rook' (shared edge, default) or 'queen' (shared edge or vertex).",
                    required: false,
                },
                ToolParamSpec {
                    name: "tolerance",
                    description: "Maximum distance for two boundary segments to count as shared (rook). Default 1e-6.",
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
        let mut appended_fields = vec!["zone"];
        match prm.criterion {
            Criterion::EqualSum => appended_fields.push("zone_sum"),
            Criterion::EqualCount => appended_fields.push("zone_count"),
            Criterion::Homogeneity => {}
        }
        reject_field_collisions(&layer, &appended_fields)?;
        let schema = layer.schema.clone();

        // Collect polygon nodes: geometry (as geo), attribute values.
        let mut polys: Vec<MultiPolygon> = Vec::new();
        let mut attrs: Vec<Vec<f64>> = Vec::new();
        let mut node_feature: Vec<usize> = Vec::new();
        for (fi, feature) in layer.features.iter().enumerate() {
            let Some(mp) = feature.geometry.as_ref().and_then(to_multipolygon) else {
                continue;
            };
            let row: Vec<f64> = prm
                .fields
                .iter()
                .map(|f| {
                    feature
                        .get(&schema, f)
                        .ok()
                        .and_then(FieldValue::as_f64)
                        .filter(|v| v.is_finite())
                        .unwrap_or(0.0)
                })
                .collect();
            polys.push(mp);
            attrs.push(row);
            node_feature.push(fi);
        }
        let n = polys.len();
        if n == 0 {
            return Err(ToolError::Execution(
                "no polygon features in input".to_string(),
            ));
        }
        match prm.mode {
            ZoneMode::FixedZones(k) => {
                if k < 1 || k > n {
                    return Err(ToolError::Validation(format!(
                        "'zones' must be between 1 and the polygon count ({n}), got {k}"
                    )));
                }
            }
            ZoneMode::TargetSum(_) => {
                for (idx, row) in attrs.iter().enumerate() {
                    if row[0] < 0.0 {
                        return Err(ToolError::Validation(format!(
                            "parameter 'target_sum' requires non-negative values in field '{}', found {} at polygon {idx}",
                            prm.fields[0], row[0]
                        )));
                    }
                }
            }
            ZoneMode::TargetCount(_) => {}
        }

        // Standardize attributes (z-scores) for homogeneity SSD and edge weights.
        let nf = prm.fields.len();
        let z = standardize(&attrs, nf);

        // Contiguity graph edges with dissimilarity weights.
        ctx.progress.info(&format!(
            "building {} contiguity graph over {n} polygon(s)",
            prm.contiguity.as_str()
        ));
        let segs: Vec<Segments> = polys.iter().map(Segments::of).collect();
        let centroids: Vec<(f64, f64)> = polys
            .iter()
            .map(|p| p.centroid().map(|c| (c.x(), c.y())).unwrap_or((0.0, 0.0)))
            .collect();
        let mut edges: Vec<Edge> = Vec::new();
        for i in 0..n {
            for j in i + 1..n {
                if !segs[i].bbox.intersects(&segs[j].bbox, prm.tolerance) {
                    continue;
                }
                let adjacent = match prm.contiguity {
                    Contiguity::Rook => segs[i].shared_len(&segs[j], prm.tolerance) > prm.tolerance,
                    Contiguity::Queen => polys[i].intersects(&polys[j]),
                };
                if adjacent {
                    // Homogeneity clusters attribute-similar neighbours, so its
                    // tree is weighted by attribute dissimilarity. The balance
                    // criteria want compact zones with balanced cuts available,
                    // so they use geographic (centroid) distance instead.
                    let w = if prm.criterion == Criterion::Homogeneity && nf > 0 {
                        (0..nf)
                            .map(|f| (z[i][f] - z[j][f]).powi(2))
                            .sum::<f64>()
                            .sqrt()
                    } else {
                        let (dx, dy) = (
                            centroids[i].0 - centroids[j].0,
                            centroids[i].1 - centroids[j].1,
                        );
                        (dx * dx + dy * dy).sqrt()
                    };
                    edges.push(Edge { a: i, b: j, w });
                }
            }
        }

        // Full contiguity adjacency (for region growing).
        let mut adj: Vec<Vec<usize>> = vec![Vec::new(); n];
        for e in &edges {
            adj[e.a].push(e.b);
            adj[e.b].push(e.a);
        }

        let (labels, num_zones, components, zones_below_target) = match prm.mode {
            ZoneMode::FixedZones(k) => {
                // Minimum spanning forest (Kruskal). Zones can't be fewer than the
                // number of disconnected components.
                let (forest, components) = min_spanning_forest(n, &mut edges);
                if k < components {
                    return Err(ToolError::Validation(format!(
                        "the contiguity graph has {components} disconnected component(s); 'zones' must be at least {components}"
                    )));
                }
                // Homogeneity uses SKATER (spanning-tree edge cutting); the balance
                // criteria use balanced region growing, which reliably produces
                // near-target zones a spanning-tree cut cannot guarantee.
                let labels = match prm.criterion {
                    Criterion::Homogeneity => skater(n, forest, k, &z, nf, &attrs, prm.criterion),
                    _ => {
                        let measure: Vec<f64> = (0..n)
                            .map(|i| match prm.criterion {
                                Criterion::EqualSum => attrs[i][0],
                                _ => 1.0,
                            })
                            .collect();
                        grow_balanced(n, &adj, &measure, &centroids, k)
                    }
                };
                (labels, k, components, None)
            }
            ZoneMode::TargetSum(target) => {
                let measure: Vec<f64> = (0..n).map(|i| attrs[i][0]).collect();
                let res = grow_to_target(n, &adj, &measure, &centroids, target);
                (
                    res.labels,
                    res.num_zones,
                    res.components,
                    Some(res.zones_below_target),
                )
            }
            ZoneMode::TargetCount(target) => {
                let measure = vec![1.0; n];
                let res = grow_to_target(n, &adj, &measure, &centroids, target as f64);
                (
                    res.labels,
                    res.num_zones,
                    res.components,
                    Some(res.zones_below_target),
                )
            }
        };

        // Per-zone counts and (for equal_sum) attribute sums.
        let mut counts = vec![0usize; num_zones];
        let mut zone_sums = if prm.criterion == Criterion::EqualSum {
            vec![0.0f64; num_zones]
        } else {
            Vec::new()
        };
        for (node, &l) in labels.iter().enumerate() {
            counts[l] += 1;
            if prm.criterion == Criterion::EqualSum {
                zone_sums[l] += attrs[node][0];
            }
        }

        // Write zone id (and zone_sum / zone_count) onto every feature (nulls for non-polygons).
        layer.add_field(FieldDef::new("zone", FieldType::Integer));
        match prm.criterion {
            Criterion::EqualSum => {
                layer.add_field(FieldDef::new("zone_sum", FieldType::Float));
            }
            Criterion::EqualCount => {
                layer.add_field(FieldDef::new("zone_count", FieldType::Integer));
            }
            Criterion::Homogeneity => {}
        }
        let mut zone_of_feature: Vec<Option<usize>> = vec![None; layer.features.len()];
        for (node, &fi) in node_feature.iter().enumerate() {
            zone_of_feature[fi] = Some(labels[node]);
        }
        for (fi, feature) in layer.features.iter_mut().enumerate() {
            match zone_of_feature[fi] {
                Some(z_idx) => {
                    feature.attributes.push(FieldValue::Integer(z_idx as i64));
                    match prm.criterion {
                        Criterion::EqualSum => {
                            feature.attributes.push(FieldValue::Float(zone_sums[z_idx]));
                        }
                        Criterion::EqualCount => {
                            feature
                                .attributes
                                .push(FieldValue::Integer(counts[z_idx] as i64));
                        }
                        Criterion::Homogeneity => {}
                    }
                }
                None => {
                    feature.attributes.push(FieldValue::Null);
                    if matches!(prm.criterion, Criterion::EqualSum | Criterion::EqualCount) {
                        feature.attributes.push(FieldValue::Null);
                    }
                }
            }
        }

        ctx.progress
            .info(&format!("{num_zones} zone(s), sizes {counts:?}"));

        let out_path = write_or_store_layer(layer, output)?;

        let mut outputs = BTreeMap::new();
        outputs.insert("output".to_string(), json!(out_path));
        outputs.insert("polygon_count".to_string(), json!(n));
        outputs.insert("zones".to_string(), json!(num_zones));
        outputs.insert("components".to_string(), json!(components));
        outputs.insert("criterion".to_string(), json!(prm.criterion.as_str()));
        outputs.insert("zone_sizes".to_string(), json!(counts));
        match prm.criterion {
            Criterion::EqualSum => {
                let min_sum = zone_sums.iter().copied().fold(f64::INFINITY, f64::min);
                let max_sum = zone_sums.iter().copied().fold(f64::NEG_INFINITY, f64::max);
                outputs.insert("zone_sums".to_string(), json!(zone_sums));
                outputs.insert("min_zone_sum".to_string(), json!(min_sum));
                outputs.insert("max_zone_sum".to_string(), json!(max_sum));
            }
            Criterion::EqualCount => {
                let min_count = counts.iter().copied().min().unwrap_or(0);
                let max_count = counts.iter().copied().max().unwrap_or(0);
                outputs.insert("min_zone_count".to_string(), json!(min_count));
                outputs.insert("max_zone_count".to_string(), json!(max_count));
            }
            Criterion::Homogeneity => {}
        }
        if let Some(below) = zones_below_target {
            outputs.insert("zones_below_target".to_string(), json!(below));
        }
        Ok(ToolRunResult { outputs })
    }
}

// ── SKATER ────────────────────────────────────────────────────────────────────

struct Edge {
    a: usize,
    b: usize,
    w: f64,
}

/// Kruskal minimum spanning forest. Returns the chosen tree edges and the number
/// of connected components.
fn min_spanning_forest(n: usize, edges: &mut [Edge]) -> (Vec<(usize, usize)>, usize) {
    edges.sort_by(|e, f| e.w.total_cmp(&f.w));
    let mut uf = UnionFind::new(n);
    let mut tree = Vec::new();
    for e in edges.iter() {
        if uf.union(e.a, e.b) {
            tree.push((e.a, e.b));
        }
    }
    let mut roots = std::collections::BTreeSet::new();
    for i in 0..n {
        roots.insert(uf.find(i));
    }
    (tree, roots.len())
}

/// Greedy SKATER cutting: repeatedly remove the forest edge whose removal most
/// improves the balance objective, until `zones` connected components remain.
fn skater(
    n: usize,
    forest: Vec<(usize, usize)>,
    zones: usize,
    z: &[Vec<f64>],
    nf: usize,
    attrs: &[Vec<f64>],
    criterion: Criterion,
) -> Vec<usize> {
    // Current partition: each cluster = (nodes, internal edges).
    let mut clusters = initial_clusters(n, &forest);

    // For the balance criteria, peel off zones whose measure is closest to the
    // per-zone target; homogeneity minimizes total within-zone SSD instead.
    let measure = |set: &[usize]| -> f64 {
        match criterion {
            Criterion::EqualSum => set.iter().map(|&nd| attrs[nd][0]).sum(),
            _ => set.len() as f64,
        }
    };
    let target = match criterion {
        Criterion::Homogeneity => 0.0,
        _ => measure(&(0..n).collect::<Vec<_>>()) / zones as f64,
    };

    while clusters.len() < zones {
        // (score, cluster_idx, edge_idx, partA, partB)
        let mut best: BestCut = None;
        for (ci, cl) in clusters.iter().enumerate() {
            if cl.edges.is_empty() {
                continue;
            }
            for ei in 0..cl.edges.len() {
                let (pa, pb) = split_component(&cl.nodes, &cl.edges, ei);
                let score = match criterion {
                    Criterion::Homogeneity => {
                        // Total SSD with cluster ci replaced by pa, pb.
                        let mut sets: Vec<Vec<usize>> = clusters
                            .iter()
                            .enumerate()
                            .filter(|(k, _)| *k != ci)
                            .map(|(_, c)| c.nodes.clone())
                            .collect();
                        sets.push(pa.clone());
                        sets.push(pb.clone());
                        objective(&sets, z, nf, attrs, criterion)
                    }
                    // Peel: reward a cut that carves off a near-target piece.
                    _ => (measure(&pa) - target)
                        .abs()
                        .min((measure(&pb) - target).abs()),
                };
                if best.as_ref().is_none_or(|b| score < b.0) {
                    best = Some((score, ci, ei, pa, pb));
                }
            }
        }
        let Some((_, ci, ei, pa, pb)) = best else {
            break; // no more cuttable edges
        };
        // Apply the cut: split cluster ci into (pa, pb).
        let old = clusters.swap_remove(ci);
        let (mut ea, mut eb) = (Vec::new(), Vec::new());
        let set_a: std::collections::HashSet<usize> = pa.iter().copied().collect();
        for (k, &e) in old.edges.iter().enumerate() {
            if k == ei {
                continue;
            }
            if set_a.contains(&e.0) {
                ea.push(e);
            } else {
                eb.push(e);
            }
        }
        clusters.push(Cluster {
            nodes: pa,
            edges: ea,
        });
        clusters.push(Cluster {
            nodes: pb,
            edges: eb,
        });
    }

    // Preserve determinism: label zones by their smallest member node.
    let mut order: Vec<usize> = (0..clusters.len()).collect();
    order.sort_by_key(|&k| *clusters[k].nodes.iter().min().unwrap());
    let mut labels = vec![0usize; n];
    for (zone, &k) in order.iter().enumerate() {
        for &node in &clusters[k].nodes {
            labels[node] = zone;
        }
    }
    labels
}

/// Balanced, contiguity-preserving region growing for the balance criteria.
///
/// Seeds are chosen by farthest-point sampling (deterministic). Growth then
/// repeatedly extends the zone with the smallest current measure by the adjacent
/// unassigned unit nearest that zone's seed — so zones stay compact and
/// connected while their measures stay close to the per-zone target. Any unit
/// left unreachable (in a component with no seed) is assigned to the nearest
/// zone by centroid.
fn grow_balanced(
    n: usize,
    adj: &[Vec<usize>],
    measure: &[f64],
    centroids: &[(f64, f64)],
    zones: usize,
) -> Vec<usize> {
    let dist = |a: usize, b: usize| {
        let (dx, dy) = (
            centroids[a].0 - centroids[b].0,
            centroids[a].1 - centroids[b].1,
        );
        (dx * dx + dy * dy).sqrt()
    };
    // Farthest-point seeds: start at node 0, then repeatedly the node maximizing
    // its distance to the nearest existing seed.
    let mut seeds = vec![0usize];
    while seeds.len() < zones {
        let mut best = (-1.0, 0usize);
        for i in 0..n {
            if seeds.contains(&i) {
                continue;
            }
            let d = seeds
                .iter()
                .map(|&s| dist(i, s))
                .fold(f64::INFINITY, f64::min);
            if d > best.0 {
                best = (d, i);
            }
        }
        seeds.push(best.1);
    }

    let mut label = vec![usize::MAX; n];
    let mut zmeasure = vec![0.0; zones];
    let mut seed_of = vec![0usize; zones];
    for (zone, &s) in seeds.iter().enumerate() {
        label[s] = zone;
        zmeasure[zone] = measure[s];
        seed_of[zone] = s;
    }
    let mut remaining = n - zones;

    while remaining > 0 {
        // The lightest zone that still has an adjacent unassigned unit.
        let mut order: Vec<usize> = (0..zones).collect();
        order.sort_by(|&a, &b| zmeasure[a].total_cmp(&zmeasure[b]));
        let mut grew = false;
        for &zone in &order {
            // Frontier: unassigned units adjacent to this zone.
            let mut best: Option<(f64, usize)> = None;
            for i in 0..n {
                if label[i] == zone {
                    for &nb in &adj[i] {
                        if label[nb] == usize::MAX {
                            let d = dist(nb, seed_of[zone]);
                            if best.is_none_or(|(bd, _)| d < bd) {
                                best = Some((d, nb));
                            }
                        }
                    }
                }
            }
            if let Some((_, node)) = best {
                label[node] = zone;
                zmeasure[zone] += measure[node];
                remaining -= 1;
                grew = true;
                break;
            }
        }
        if !grew {
            break; // remaining units are unreachable (disconnected)
        }
    }

    // Assign any stranded units to the nearest zone by centroid.
    if remaining > 0 {
        for (i, slot) in label.iter_mut().enumerate().take(n) {
            if *slot == usize::MAX {
                let z = (0..zones)
                    .min_by(|&a, &b| dist(i, seed_of[a]).total_cmp(&dist(i, seed_of[b])))
                    .unwrap();
                *slot = z;
            }
        }
    }
    label
}

struct TargetGrowResult {
    labels: Vec<usize>,
    num_zones: usize,
    components: usize,
    zones_below_target: usize,
}

/// Target-based contiguous zone growing (`target_sum` / `target_count`).
///
/// Partitions each connected component of `adj` independently:
/// - Components whose total measure is below `target` stay as one zone and
///   increment `zones_below_target`.
/// - Components whose total measure is at least `target` but strictly below
///   `2 * target` can hold at most one qualifying zone, so they stay as one
///   zone.
/// - Larger components iteratively grow zones from peripheral seeds (minimum
///   internal degree in the unassigned sub-component, breaking ties by farthest
///   distance from the sub-component centroid, then smallest node index) by
///   adding the closest unassigned neighbor to the seed until the zone reaches
///   `target`.
/// - Any remaining unassigned sub-components (each below `target`) are merged
///   in descending order of measure into the adjacent completed zone with the
///   smallest current measure.
fn grow_to_target(
    n: usize,
    adj: &[Vec<usize>],
    measure: &[f64],
    centroids: &[(f64, f64)],
    target: f64,
) -> TargetGrowResult {
    let tol = 1e-12 * target;
    let reaches_target = |sum: f64| sum + tol >= target;
    let dist_sq = |a: (f64, f64), b: (f64, f64)| {
        let (dx, dy) = (a.0 - b.0, a.1 - b.1);
        dx * dx + dy * dy
    };

    let all_nodes: Vec<usize> = (0..n).collect();
    let all_active = vec![true; n];
    let mut seen = vec![false; n];
    let initial_comps = connected_components_in_nodes(&all_nodes, adj, &all_active, &mut seen);
    let components = initial_comps.len();

    let mut all_zones: Vec<Vec<usize>> = Vec::new();
    let mut zones_below_target = 0usize;
    let mut unassigned = vec![false; n];
    let mut local_zone_of = vec![usize::MAX; n];

    for comp in initial_comps {
        let total: f64 = comp.iter().map(|&u| measure[u]).sum();
        if !reaches_target(total) {
            all_zones.push(comp);
            zones_below_target += 1;
            continue;
        }
        if !reaches_target(total / 2.0) {
            all_zones.push(comp);
            continue;
        }

        for &u in &comp {
            unassigned[u] = true;
            local_zone_of[u] = usize::MAX;
        }

        let mut c_zones: Vec<(Vec<usize>, f64)> = Vec::new();

        loop {
            let sub_comps = connected_components_in_nodes(&comp, adj, &unassigned, &mut seen);
            let chosen = sub_comps.into_iter().find(|sub| {
                let s: f64 = sub.iter().map(|&u| measure[u]).sum();
                reaches_target(s)
            });
            let Some(u_comp) = chosen else {
                break;
            };

            // Peripheral seed in u_comp: minimum degree within u_comp, then
            // farthest from u_comp's centroid, then smallest node index.
            let m = u_comp.len() as f64;
            let cx = u_comp.iter().map(|&u| centroids[u].0).sum::<f64>() / m;
            let cy = u_comp.iter().map(|&u| centroids[u].1).sum::<f64>() / m;
            let center = (cx, cy);

            let mut best_seed: Option<(usize, f64, usize)> = None;
            for &u in &u_comp {
                let deg = adj[u].iter().filter(|&&nb| unassigned[nb]).count();
                let d2 = dist_sq(centroids[u], center);
                let better = match best_seed {
                    None => true,
                    Some((bdeg, bd2, bu)) => {
                        deg < bdeg
                            || (deg == bdeg
                                && match d2.total_cmp(&bd2) {
                                    std::cmp::Ordering::Greater => true,
                                    std::cmp::Ordering::Equal => u < bu,
                                    std::cmp::Ordering::Less => false,
                                })
                    }
                };
                if better {
                    best_seed = Some((deg, d2, u));
                }
            }
            let seed = best_seed.unwrap().2;

            let mut z_nodes = vec![seed];
            let mut z_sum = measure[seed];
            unassigned[seed] = false;

            while !reaches_target(z_sum) {
                let mut best_nb: Option<(f64, usize)> = None;
                for &u in &z_nodes {
                    for &nb in &adj[u] {
                        if unassigned[nb] {
                            let d2 = dist_sq(centroids[nb], centroids[seed]);
                            let better = match best_nb {
                                None => true,
                                Some((bd2, bnb)) => match d2.total_cmp(&bd2) {
                                    std::cmp::Ordering::Less => true,
                                    std::cmp::Ordering::Equal => nb < bnb,
                                    std::cmp::Ordering::Greater => false,
                                },
                            };
                            if better {
                                best_nb = Some((d2, nb));
                            }
                        }
                    }
                }
                let Some((_, nb)) = best_nb else {
                    break;
                };
                z_nodes.push(nb);
                z_sum += measure[nb];
                unassigned[nb] = false;
            }

            let zi = c_zones.len();
            for &u in &z_nodes {
                local_zone_of[u] = zi;
            }
            c_zones.push((z_nodes, z_sum));
        }

        // Leftover merge pass: assign each remaining unassigned sub-component
        // (sorted by descending sum, then ascending min node index) to the
        // adjacent completed zone with the smallest current total measure.
        let mut leftovers: Vec<(Vec<usize>, f64, usize)> =
            connected_components_in_nodes(&comp, adj, &unassigned, &mut seen)
                .into_iter()
                .map(|sub| {
                    let s: f64 = sub.iter().map(|&u| measure[u]).sum();
                    let min_id = sub[0];
                    (sub, s, min_id)
                })
                .collect();
        leftovers.sort_by(|a, b| b.1.total_cmp(&a.1).then_with(|| a.2.cmp(&b.2)));

        for (l_nodes, l_sum, _) in leftovers {
            let mut best_zone: Option<(f64, usize)> = None;
            for &u in &l_nodes {
                for &nb in &adj[u] {
                    let zi = local_zone_of[nb];
                    if zi != usize::MAX {
                        let zm = c_zones[zi].1;
                        let better = match best_zone {
                            None => true,
                            Some((bzm, bzi)) => match zm.total_cmp(&bzm) {
                                std::cmp::Ordering::Less => true,
                                std::cmp::Ordering::Equal => zi < bzi,
                                std::cmp::Ordering::Greater => false,
                            },
                        };
                        if better {
                            best_zone = Some((zm, zi));
                        }
                    }
                }
            }
            if let Some((_, zi)) = best_zone {
                for &u in &l_nodes {
                    local_zone_of[u] = zi;
                    unassigned[u] = false;
                }
                c_zones[zi].0.extend(l_nodes);
                c_zones[zi].1 += l_sum;
            }
        }

        for (z_nodes, _) in c_zones {
            all_zones.push(z_nodes);
        }
    }

    // Relabel deterministically 0..num_zones ordered by each zone's smallest member node.
    let mut order: Vec<usize> = (0..all_zones.len()).collect();
    order.sort_by_key(|&k| *all_zones[k].iter().min().unwrap());
    let mut labels = vec![0usize; n];
    for (zone, &k) in order.iter().enumerate() {
        for &node in &all_zones[k] {
            labels[node] = zone;
        }
    }

    TargetGrowResult {
        labels,
        num_zones: all_zones.len(),
        components,
        zones_below_target,
    }
}

/// Finds connected components among the `active` nodes inside `nodes` (which must
/// be sorted ascending). Each returned component is sorted ascending, and
/// components are ordered by their smallest node index.
fn connected_components_in_nodes(
    nodes: &[usize],
    adj: &[Vec<usize>],
    active: &[bool],
    seen: &mut [bool],
) -> Vec<Vec<usize>> {
    for &u in nodes {
        seen[u] = false;
    }
    let mut comps = Vec::new();
    for &start in nodes {
        if !active[start] || seen[start] {
            continue;
        }
        let mut comp = Vec::new();
        let mut stack = vec![start];
        seen[start] = true;
        while let Some(u) = stack.pop() {
            comp.push(u);
            for &v in &adj[u] {
                if active[v] && !seen[v] {
                    seen[v] = true;
                    stack.push(v);
                }
            }
        }
        comp.sort_unstable();
        comps.push(comp);
    }
    comps
}

struct Cluster {
    nodes: Vec<usize>,
    edges: Vec<(usize, usize)>,
}

/// Best candidate cut in a greedy step: (score, cluster index, edge index within
/// that cluster, and the two node partitions the cut produces).
type BestCut = Option<(f64, usize, usize, Vec<usize>, Vec<usize>)>;

/// Connected components of the spanning forest as initial clusters.
fn initial_clusters(n: usize, forest: &[(usize, usize)]) -> Vec<Cluster> {
    let mut adj: Vec<Vec<usize>> = vec![Vec::new(); n];
    for &(a, b) in forest {
        adj[a].push(b);
        adj[b].push(a);
    }
    let mut seen = vec![false; n];
    let mut clusters = Vec::new();
    for s in 0..n {
        if seen[s] {
            continue;
        }
        let mut nodes = Vec::new();
        let mut stack = vec![s];
        seen[s] = true;
        while let Some(u) = stack.pop() {
            nodes.push(u);
            for &v in &adj[u] {
                if !seen[v] {
                    seen[v] = true;
                    stack.push(v);
                }
            }
        }
        let nset: std::collections::HashSet<usize> = nodes.iter().copied().collect();
        let edges: Vec<(usize, usize)> = forest
            .iter()
            .copied()
            .filter(|(a, b)| nset.contains(a) && nset.contains(b))
            .collect();
        clusters.push(Cluster { nodes, edges });
    }
    clusters
}

/// Splits a cluster's node set into the two components formed by removing edge
/// `skip` from its edge list.
fn split_component(
    nodes: &[usize],
    edges: &[(usize, usize)],
    skip: usize,
) -> (Vec<usize>, Vec<usize>) {
    let mut adj: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
    for &node in nodes {
        adj.entry(node).or_default();
    }
    for (k, &(a, b)) in edges.iter().enumerate() {
        if k == skip {
            continue;
        }
        adj.get_mut(&a).unwrap().push(b);
        adj.get_mut(&b).unwrap().push(a);
    }
    let start = edges[skip].0;
    let mut seen = std::collections::HashSet::new();
    let mut stack = vec![start];
    seen.insert(start);
    while let Some(u) = stack.pop() {
        for &v in &adj[&u] {
            if seen.insert(v) {
                stack.push(v);
            }
        }
    }
    let a: Vec<usize> = nodes
        .iter()
        .copied()
        .filter(|nd| seen.contains(nd))
        .collect();
    let b: Vec<usize> = nodes
        .iter()
        .copied()
        .filter(|nd| !seen.contains(nd))
        .collect();
    (a, b)
}

/// The balance objective (lower is better) for a full partition.
fn objective(
    sets: &[Vec<usize>],
    z: &[Vec<f64>],
    nf: usize,
    attrs: &[Vec<f64>],
    criterion: Criterion,
) -> f64 {
    match criterion {
        Criterion::Homogeneity => sets.iter().map(|s| ssd(s, z, nf)).sum(),
        Criterion::EqualCount => {
            let sizes: Vec<f64> = sets.iter().map(|s| s.len() as f64).collect();
            variance(&sizes)
        }
        Criterion::EqualSum => {
            let sums: Vec<f64> = sets
                .iter()
                .map(|s| s.iter().map(|&nd| attrs[nd][0]).sum())
                .collect();
            variance(&sums)
        }
    }
}

/// Within-set sum of squared deviations across the standardized fields.
#[allow(clippy::needless_range_loop)]
fn ssd(set: &[usize], z: &[Vec<f64>], nf: usize) -> f64 {
    if set.is_empty() {
        return 0.0;
    }
    let m = set.len() as f64;
    let mut total = 0.0;
    for f in 0..nf {
        let mean = set.iter().map(|&i| z[i][f]).sum::<f64>() / m;
        total += set.iter().map(|&i| (z[i][f] - mean).powi(2)).sum::<f64>();
    }
    total
}

fn variance(v: &[f64]) -> f64 {
    if v.is_empty() {
        return 0.0;
    }
    let m = v.iter().sum::<f64>() / v.len() as f64;
    v.iter().map(|x| (x - m).powi(2)).sum::<f64>() / v.len() as f64
}

/// Z-score standardization per field (std 0 -> leave centered at 0).
#[allow(clippy::needless_range_loop)]
fn standardize(attrs: &[Vec<f64>], nf: usize) -> Vec<Vec<f64>> {
    let n = attrs.len();
    let mut z = vec![vec![0.0; nf]; n];
    for f in 0..nf {
        let mean = attrs.iter().map(|a| a[f]).sum::<f64>() / n as f64;
        let var = attrs.iter().map(|a| (a[f] - mean).powi(2)).sum::<f64>() / n as f64;
        let sd = var.sqrt();
        for i in 0..n {
            z[i][f] = if sd > 0.0 {
                (attrs[i][f] - mean) / sd
            } else {
                0.0
            };
        }
    }
    z
}

// ── Union-Find ────────────────────────────────────────────────────────────────

struct UnionFind {
    parent: Vec<usize>,
    rank: Vec<u8>,
}

impl UnionFind {
    fn new(n: usize) -> Self {
        Self {
            parent: (0..n).collect(),
            rank: vec![0; n],
        }
    }
    fn find(&mut self, x: usize) -> usize {
        let mut r = x;
        while self.parent[r] != r {
            r = self.parent[r];
        }
        let mut c = x;
        while self.parent[c] != r {
            let next = self.parent[c];
            self.parent[c] = r;
            c = next;
        }
        r
    }
    fn union(&mut self, a: usize, b: usize) -> bool {
        let (ra, rb) = (self.find(a), self.find(b));
        if ra == rb {
            return false;
        }
        match self.rank[ra].cmp(&self.rank[rb]) {
            std::cmp::Ordering::Less => self.parent[ra] = rb,
            std::cmp::Ordering::Greater => self.parent[rb] = ra,
            std::cmp::Ordering::Equal => {
                self.parent[rb] = ra;
                self.rank[ra] += 1;
            }
        }
        true
    }
}

// ── Shared-boundary detection (rook) ──────────────────────────────────────────

#[derive(Clone, Copy)]
struct BBox {
    minx: f64,
    miny: f64,
    maxx: f64,
    maxy: f64,
}

impl BBox {
    fn empty() -> Self {
        Self {
            minx: f64::INFINITY,
            miny: f64::INFINITY,
            maxx: f64::NEG_INFINITY,
            maxy: f64::NEG_INFINITY,
        }
    }
    fn expand(&mut self, x: f64, y: f64) {
        self.minx = self.minx.min(x);
        self.miny = self.miny.min(y);
        self.maxx = self.maxx.max(x);
        self.maxy = self.maxy.max(y);
    }
    fn intersects(&self, o: &BBox, pad: f64) -> bool {
        self.minx <= o.maxx + pad
            && self.maxx >= o.minx - pad
            && self.miny <= o.maxy + pad
            && self.maxy >= o.miny - pad
    }
}

struct Segments {
    segs: Vec<(GeoCoord, GeoCoord)>,
    bbox: BBox,
}

impl Segments {
    fn of(mp: &MultiPolygon) -> Self {
        let mut segs = Vec::new();
        let mut bbox = BBox::empty();
        for poly in mp {
            for ring in std::iter::once(poly.exterior()).chain(poly.interiors()) {
                let pts = &ring.0;
                for w in pts.windows(2) {
                    segs.push((w[0], w[1]));
                    bbox.expand(w[0].x, w[0].y);
                }
                if let Some(last) = pts.last() {
                    bbox.expand(last.x, last.y);
                }
            }
        }
        Self { segs, bbox }
    }
    fn shared_len(&self, other: &Segments, tol: f64) -> f64 {
        let mut total = 0.0;
        for &(p1, p2) in &self.segs {
            for &(q1, q2) in &other.segs {
                total += collinear_overlap(p1, p2, q1, q2, tol);
            }
        }
        total
    }
}

fn collinear_overlap(p1: GeoCoord, p2: GeoCoord, q1: GeoCoord, q2: GeoCoord, tol: f64) -> f64 {
    let dx = p2.x - p1.x;
    let dy = p2.y - p1.y;
    let len = dx.hypot(dy);
    if len <= tol {
        return 0.0;
    }
    let (ux, uy) = (dx / len, dy / len);
    let perp = |q: GeoCoord| ((q.x - p1.x) * uy - (q.y - p1.y) * ux).abs();
    if perp(q1) > tol || perp(q2) > tol {
        return 0.0;
    }
    let proj = |q: GeoCoord| (q.x - p1.x) * ux + (q.y - p1.y) * uy;
    let (tq1, tq2) = (proj(q1), proj(q2));
    let lo = 0.0f64.max(tq1.min(tq2));
    let hi = len.min(tq1.max(tq2));
    (hi - lo).max(0.0)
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

// ── Parameters ────────────────────────────────────────────────────────────────

#[derive(Clone, Copy, PartialEq, Eq)]
enum Criterion {
    Homogeneity,
    EqualCount,
    EqualSum,
}

impl Criterion {
    fn as_str(self) -> &'static str {
        match self {
            Self::Homogeneity => "homogeneity",
            Self::EqualCount => "equal_count",
            Self::EqualSum => "equal_sum",
        }
    }
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum Contiguity {
    Rook,
    Queen,
}

impl Contiguity {
    fn as_str(self) -> &'static str {
        match self {
            Self::Rook => "rook",
            Self::Queen => "queen",
        }
    }
}

#[derive(Clone, Copy, PartialEq)]
enum ZoneMode {
    FixedZones(usize),
    TargetSum(f64),
    TargetCount(usize),
}

struct Params {
    mode: ZoneMode,
    criterion: Criterion,
    fields: Vec<String>,
    contiguity: Contiguity,
    tolerance: f64,
}

const MAX_EXACT_INT_F64: f64 = 9_007_199_254_740_992.0; // 2^53

fn parse_params(args: &ToolArgs) -> Result<Params, ToolError> {
    let zones_raw = parse_optional_f64(args, "zones")?;
    let target_sum_raw = parse_optional_f64(args, "target_sum")?;
    let target_count_raw = parse_optional_f64(args, "target_count")?;

    let provided = usize::from(zones_raw.is_some())
        + usize::from(target_sum_raw.is_some())
        + usize::from(target_count_raw.is_some());
    if provided == 0 {
        return Err(ToolError::Validation(
            "provide exactly one of 'zones', 'target_sum', or 'target_count'".to_string(),
        ));
    }
    if provided > 1 {
        return Err(ToolError::Validation(
            "parameters 'zones', 'target_sum', and 'target_count' are mutually exclusive; provide only one".to_string(),
        ));
    }

    let mode = if let Some(v) = zones_raw {
        if v.is_finite() && v.fract() == 0.0 && (1.0..=MAX_EXACT_INT_F64).contains(&v) {
            ZoneMode::FixedZones(v as usize)
        } else {
            return Err(ToolError::Validation(
                "parameter 'zones' must be a positive integer".to_string(),
            ));
        }
    } else if let Some(v) = target_sum_raw {
        if v.is_finite() && v > 0.0 {
            ZoneMode::TargetSum(v)
        } else {
            return Err(ToolError::Validation(
                "parameter 'target_sum' must be a positive number".to_string(),
            ));
        }
    } else {
        let v = target_count_raw.unwrap();
        if v.is_finite() && v.fract() == 0.0 && (1.0..=MAX_EXACT_INT_F64).contains(&v) {
            ZoneMode::TargetCount(v as usize)
        } else {
            return Err(ToolError::Validation(
                "parameter 'target_count' must be a positive integer".to_string(),
            ));
        }
    };

    let explicit_criterion = match parse_optional_str(args, "criterion")?
        .map(|s| s.trim().to_ascii_lowercase())
        .as_deref()
    {
        None => None,
        Some("homogeneity") => Some(Criterion::Homogeneity),
        Some("equal_count") => Some(Criterion::EqualCount),
        Some("equal_sum") => Some(Criterion::EqualSum),
        Some(other) => {
            return Err(ToolError::Validation(format!(
                "unknown criterion '{other}' (expected homogeneity, equal_count, or equal_sum)"
            )))
        }
    };

    let criterion = match mode {
        ZoneMode::FixedZones(_) => explicit_criterion.unwrap_or(Criterion::Homogeneity),
        ZoneMode::TargetSum(_) => match explicit_criterion {
            None | Some(Criterion::EqualSum) => Criterion::EqualSum,
            Some(other) => {
                return Err(ToolError::Validation(format!(
                    "parameter 'target_sum' requires criterion 'equal_sum', got '{}'",
                    other.as_str()
                )))
            }
        },
        ZoneMode::TargetCount(_) => match explicit_criterion {
            None | Some(Criterion::EqualCount) => Criterion::EqualCount,
            Some(other) => {
                return Err(ToolError::Validation(format!(
                    "parameter 'target_count' requires criterion 'equal_count', got '{}'",
                    other.as_str()
                )))
            }
        },
    };

    let fields: Vec<String> = parse_optional_str(args, "fields")?
        .map(|s| {
            s.split(',')
                .map(str::trim)
                .filter(|t| !t.is_empty())
                .map(str::to_string)
                .collect()
        })
        .unwrap_or_default();
    if matches!(criterion, Criterion::Homogeneity | Criterion::EqualSum) && fields.is_empty() {
        return Err(ToolError::Validation(format!(
            "criterion '{}' requires at least one analysis field",
            criterion.as_str()
        )));
    }
    let contiguity = match parse_optional_str(args, "contiguity")?
        .map(|s| s.trim().to_ascii_lowercase())
        .as_deref()
    {
        None | Some("rook") => Contiguity::Rook,
        Some("queen") => Contiguity::Queen,
        Some(other) => {
            return Err(ToolError::Validation(format!(
                "unknown contiguity '{other}' (expected rook or queen)"
            )))
        }
    };
    let tolerance = parse_optional_f64(args, "tolerance")?.unwrap_or(1e-6);
    if !(tolerance > 0.0 && tolerance.is_finite()) {
        return Err(ToolError::Validation(
            "parameter 'tolerance' must be a positive number".to_string(),
        ));
    }
    Ok(Params {
        mode,
        criterion,
        fields,
        contiguity,
        tolerance,
    })
}

fn parse_optional_f64(args: &ToolArgs, key: &str) -> Result<Option<f64>, ToolError> {
    match args.get(key) {
        None | Some(Value::Null) => Ok(None),
        Some(Value::Number(n)) => n
            .as_f64()
            .map(Some)
            .ok_or_else(|| ToolError::Validation(format!("parameter '{key}' must be a number"))),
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

#[cfg(test)]
mod tests {
    use super::*;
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

    fn cell(col: f64, row: f64) -> Geometry {
        use wbvector::Coord;
        Geometry::polygon(
            vec![
                Coord::xy(col, row),
                Coord::xy(col + 1.0, row),
                Coord::xy(col + 1.0, row + 1.0),
                Coord::xy(col, row + 1.0),
            ],
            vec![],
        )
    }

    /// Builds a 1xN strip of unit cells with a `val` attribute.
    fn strip(vals: &[f64]) -> String {
        let mut layer = Layer::new("cells");
        layer.add_field(FieldDef::new("val", FieldType::Float));
        for (i, &v) in vals.iter().enumerate() {
            layer
                .add_feature(Some(cell(i as f64, 0.0)), &[("val", FieldValue::Float(v))])
                .unwrap();
        }
        let id = memory_store::put_vector(layer);
        memory_store::make_vector_memory_path(&id)
    }

    fn run(args: serde_json::Value) -> (ToolRunResult, Layer) {
        let args: ToolArgs = serde_json::from_value(args).unwrap();
        let out = BuildBalancedZonesTool.run(&args, &ctx()).unwrap();
        let layer = load_input_layer(out.outputs["output"].as_str().unwrap()).unwrap();
        (out, layer)
    }

    fn zone(layer: &Layer, i: usize) -> i64 {
        match layer.features[i].get(&layer.schema, "zone").unwrap() {
            FieldValue::Integer(z) => *z,
            other => panic!("zone should be integer, got {other:?}"),
        }
    }

    #[test]
    fn homogeneity_splits_at_the_value_jump() {
        // Six cells in a row: values [1,1,1,9,9,9]. Two homogeneous zones should
        // split exactly between index 2 and 3.
        let (out, layer) = run(json!({
            "input": strip(&[1.0, 1.0, 1.0, 9.0, 9.0, 9.0]),
            "zones": 2, "criterion": "homogeneity", "fields": "val"
        }));
        assert_eq!(out.outputs["zones"], json!(2));
        let z: Vec<i64> = (0..6).map(|i| zone(&layer, i)).collect();
        // First three share a zone, last three share the other.
        assert_eq!(z[0], z[1]);
        assert_eq!(z[1], z[2]);
        assert_eq!(z[3], z[4]);
        assert_eq!(z[4], z[5]);
        assert_ne!(z[2], z[3], "the split must fall at the value jump");
    }

    #[test]
    fn zones_are_contiguous() {
        // A 1x8 strip cut into 3 zones: each zone is a contiguous run of cells.
        let (_, layer) = run(json!({
            "input": strip(&[1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0]),
            "zones": 3, "criterion": "equal_count"
        }));
        let z: Vec<i64> = (0..8).map(|i| zone(&layer, i)).collect();
        // Contiguity on a strip: each zone id forms one uninterrupted run.
        let mut runs = 0;
        for i in 0..8 {
            if i == 0 || z[i] != z[i - 1] {
                runs += 1;
            }
        }
        assert_eq!(
            runs, 3,
            "each of the 3 zones must be one contiguous run, got {z:?}"
        );
    }

    #[test]
    fn equal_count_balances_sizes() {
        let (out, _) = run(json!({
            "input": strip(&[1.0, 2.0, 3.0, 4.0, 5.0, 6.0]),
            "zones": 3, "criterion": "equal_count"
        }));
        // 6 cells / 3 zones -> sizes [2,2,2].
        let sizes: Vec<i64> = out.outputs["zone_sizes"]
            .as_array()
            .unwrap()
            .iter()
            .map(|v| v.as_i64().unwrap())
            .collect();
        assert_eq!(sizes, vec![2, 2, 2], "sizes {sizes:?}");
    }

    #[test]
    fn equal_sum_balances_attribute_totals() {
        // Values [1,1,1,1,1,5]: to equalize sums into 2 zones, the lone 5 becomes
        // one zone (sum 5) and the five 1s the other (sum 5).
        let (_, layer) = run(json!({
            "input": strip(&[1.0, 1.0, 1.0, 1.0, 1.0, 5.0]),
            "zones": 2, "criterion": "equal_sum", "fields": "val"
        }));
        let z: Vec<i64> = (0..6).map(|i| zone(&layer, i)).collect();
        assert_ne!(
            z[5], z[4],
            "the value-5 cell should be its own balancing zone"
        );
        for i in 0..5 {
            assert_eq!(z[i], z[0], "the five 1-cells share a zone");
        }
    }

    #[test]
    fn rejects_bad_parameters() {
        let tool = BuildBalancedZonesTool;
        let bad = |v: serde_json::Value| {
            let args: ToolArgs = serde_json::from_value(v).unwrap();
            tool.validate(&args)
        };
        assert!(bad(json!({})).is_err());
        assert!(
            bad(json!({ "input": "x.geojson" })).is_err(),
            "missing zones"
        );
        assert!(bad(json!({ "input": "x.geojson", "zones": 0 })).is_err());
        assert!(bad(json!({ "input": "x.geojson", "zones": 2, "criterion": "bogus" })).is_err());
        assert!(
            bad(json!({ "input": "x.geojson", "zones": 2, "criterion": "equal_count" })).is_ok()
        );
        // Mutually exclusive mode parameters.
        assert!(bad(json!({
            "input": "x.geojson", "zones": 2, "target_sum": 20, "fields": "val"
        }))
        .is_err());
        assert!(bad(json!({
            "input": "x.geojson", "zones": 2, "target_count": 5
        }))
        .is_err());
        assert!(bad(json!({
            "input": "x.geojson", "target_sum": 20, "target_count": 5, "fields": "val"
        }))
        .is_err());
        assert!(bad(json!({
            "input": "x.geojson", "zones": 2, "target_sum": 20, "target_count": 5, "fields": "val"
        }))
        .is_err());
        // Invalid target_sum values.
        assert!(bad(json!({ "input": "x.geojson", "target_sum": 0, "fields": "val" })).is_err());
        assert!(bad(json!({ "input": "x.geojson", "target_sum": -10, "fields": "val" })).is_err());
        assert!(
            bad(json!({ "input": "x.geojson", "target_sum": "NaN", "fields": "val" })).is_err()
        );
        assert!(
            bad(json!({ "input": "x.geojson", "target_sum": "inf", "fields": "val" })).is_err()
        );
        // Invalid target_count values.
        assert!(bad(json!({ "input": "x.geojson", "target_count": 0 })).is_err());
        assert!(bad(json!({ "input": "x.geojson", "target_count": -2 })).is_err());
        assert!(bad(json!({ "input": "x.geojson", "target_count": 2.5 })).is_err());
        // Mismatched criterion with target modes.
        assert!(bad(json!({
            "input": "x.geojson", "target_sum": 20, "criterion": "equal_count", "fields": "val"
        }))
        .is_err());
        assert!(bad(json!({
            "input": "x.geojson", "target_sum": 20, "criterion": "homogeneity", "fields": "val"
        }))
        .is_err());
        assert!(bad(json!({
            "input": "x.geojson", "target_count": 5, "criterion": "equal_sum", "fields": "val"
        }))
        .is_err());
        assert!(bad(json!({
            "input": "x.geojson", "target_count": 5, "criterion": "homogeneity", "fields": "val"
        }))
        .is_err());
        // target_sum requires fields.
        assert!(bad(json!({ "input": "x.geojson", "target_sum": 20 })).is_err());
        // Omitted criterion defaults cleanly for both target modes.
        assert!(bad(json!({ "input": "x.geojson", "target_sum": 20, "fields": "cases" })).is_ok());
        assert!(bad(json!({ "input": "x.geojson", "target_count": 7 })).is_ok());
    }

    /// Exact 8x8 grid of 100m blocks from issue #695 (Python random.seed(5), total = 187).
    const ISSUE_695_CASES: [i64; 64] = [
        4, 2, 5, 2, 6, 5, 6, 5, // col 0
        5, 4, 0, 6, 3, 6, 1, 5, // col 1
        0, 1, 0, 2, 3, 6, 1, 3, // col 2
        4, 0, 4, 1, 0, 5, 1, 3, // col 3
        2, 1, 6, 6, 3, 1, 6, 6, // col 4
        0, 1, 4, 4, 3, 1, 1, 0, // col 5
        6, 0, 1, 6, 1, 1, 6, 1, // col 6
        2, 2, 1, 4, 5, 5, 1, 1, // col 7
    ];

    fn block_100m(col: usize, row: usize) -> Geometry {
        use wbvector::Coord;
        let x = 500_000.0 + 100.0 * col as f64;
        let y = 7_000_000.0 + 100.0 * row as f64;
        Geometry::polygon(
            vec![
                Coord::xy(x, y),
                Coord::xy(x + 100.0, y),
                Coord::xy(x + 100.0, y + 100.0),
                Coord::xy(x, y + 100.0),
            ],
            vec![],
        )
    }

    fn issue_695_grid_layer() -> String {
        let mut layer = Layer::new("blocks");
        layer.add_field(FieldDef::new("id", FieldType::Integer));
        layer.add_field(FieldDef::new("cases", FieldType::Integer));
        for i in 0..8 {
            for j in 0..8 {
                let idx = 8 * i + j;
                layer
                    .add_feature(
                        Some(block_100m(i, j)),
                        &[
                            ("id", FieldValue::Integer((idx + 1) as i64)),
                            ("cases", FieldValue::Integer(ISSUE_695_CASES[idx])),
                        ],
                    )
                    .unwrap();
            }
        }
        let id = memory_store::put_vector(layer);
        memory_store::make_vector_memory_path(&id)
    }

    fn assert_grid_zones_rook_connected(labels: &[usize], cols: usize, rows: usize) {
        let mut by_zone: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
        for (idx, &z) in labels.iter().enumerate() {
            by_zone.entry(z).or_default().push(idx);
        }
        for (z, members) in by_zone {
            let member_set: std::collections::HashSet<usize> = members.iter().copied().collect();
            let mut seen = std::collections::HashSet::new();
            let mut stack = vec![members[0]];
            seen.insert(members[0]);
            while let Some(u) = stack.pop() {
                let (ci, cj) = (u / rows, u % rows);
                let neighbors = [
                    ci.checked_sub(1).map(|ni| ni * rows + cj),
                    (ci + 1 < cols).then_some((ci + 1) * rows + cj),
                    cj.checked_sub(1).map(|nj| ci * rows + nj),
                    (cj + 1 < rows).then_some(ci * rows + cj + 1),
                ];
                for nb in neighbors.into_iter().flatten() {
                    if member_set.contains(&nb) && seen.insert(nb) {
                        stack.push(nb);
                    }
                }
            }
            assert_eq!(
                seen.len(),
                members.len(),
                "zone {z} is not rook-connected: visited {} of {} members",
                seen.len(),
                members.len()
            );
        }
    }

    #[test]
    fn target_sum_issue_695_grid_repro() {
        assert_eq!(ISSUE_695_CASES.iter().sum::<i64>(), 187);

        let (out, layer) = run(json!({
            "input": issue_695_grid_layer(),
            "target_sum": 20,
            "criterion": "equal_sum",
            "fields": "cases"
        }));

        let num_zones = out.outputs["zones"].as_u64().unwrap() as usize;
        assert!(
            (7..=9).contains(&num_zones),
            "expected 7..=9 zones for 187 cases at target 20, got {num_zones}"
        );
        assert_eq!(out.outputs["zones_below_target"], json!(0));
        assert_eq!(out.outputs["criterion"], json!("equal_sum"));
        assert_eq!(out.outputs["components"], json!(1));

        let min_zone_sum = out.outputs["min_zone_sum"].as_f64().unwrap();
        let max_zone_sum = out.outputs["max_zone_sum"].as_f64().unwrap();
        assert!(
            min_zone_sum >= 20.0,
            "min_zone_sum should be >= 20, got {min_zone_sum}"
        );
        assert!(max_zone_sum >= min_zone_sum);

        let report_sums: Vec<f64> = out.outputs["zone_sums"]
            .as_array()
            .unwrap()
            .iter()
            .map(|v| v.as_f64().unwrap())
            .collect();
        assert_eq!(report_sums.len(), num_zones);

        let mut actual_sums = vec![0.0f64; num_zones];
        let mut labels = Vec::with_capacity(64);
        for (i, &cases) in ISSUE_695_CASES.iter().enumerate() {
            let z = zone(&layer, i) as usize;
            labels.push(z);
            actual_sums[z] += cases as f64;
        }
        assert_eq!(actual_sums.iter().sum::<f64>(), 187.0);
        for (zi, &s) in actual_sums.iter().enumerate() {
            assert!(s >= 20.0, "zone {zi} sum {s} fell below target 20");
            assert!(
                (s - report_sums[zi]).abs() < 1e-9,
                "report sum mismatch for zone {zi}"
            );
        }
        for i in 0..64 {
            let z = labels[i];
            let attr_sum = match layer.features[i].get(&layer.schema, "zone_sum").unwrap() {
                FieldValue::Float(v) => *v,
                other => panic!("zone_sum should be float, got {other:?}"),
            };
            assert!(
                (attr_sum - actual_sums[z]).abs() < 1e-9,
                "feature {i} zone_sum {attr_sum} != actual zone sum {}",
                actual_sums[z]
            );
        }

        assert_grid_zones_rook_connected(&labels, 8, 8);

        // Omitted criterion defaults to equal_sum and yields identical zones.
        let (out_default, _) = run(json!({
            "input": issue_695_grid_layer(),
            "target_sum": 20,
            "fields": "cases"
        }));
        assert_eq!(out_default.outputs["criterion"], json!("equal_sum"));
        assert_eq!(out_default.outputs["zones"], out.outputs["zones"]);
        assert_eq!(out_default.outputs["zone_sums"], out.outputs["zone_sums"]);
    }

    #[test]
    fn target_count_on_grid() {
        let (out, layer) = run(json!({
            "input": issue_695_grid_layer(),
            "target_count": 7
        }));

        let num_zones = out.outputs["zones"].as_u64().unwrap() as usize;
        assert!(
            (7..=9).contains(&num_zones),
            "expected 7..=9 zones for 64 cells at target_count 7, got {num_zones}"
        );
        assert_eq!(out.outputs["criterion"], json!("equal_count"));
        assert_eq!(out.outputs["zones_below_target"], json!(0));
        assert!(out.outputs["min_zone_count"].as_u64().unwrap() >= 7);
        assert!(
            out.outputs["max_zone_count"].as_u64().unwrap()
                >= out.outputs["min_zone_count"].as_u64().unwrap()
        );

        let mut actual_counts = vec![0usize; num_zones];
        let mut labels = Vec::with_capacity(64);
        for i in 0..64 {
            let z = zone(&layer, i) as usize;
            labels.push(z);
            actual_counts[z] += 1;
        }
        assert_eq!(actual_counts.iter().sum::<usize>(), 64);
        for (zi, &c) in actual_counts.iter().enumerate() {
            assert!(c >= 7, "zone {zi} has {c} features, expected >= 7");
        }
        for i in 0..64 {
            let z = labels[i];
            let attr_count = match layer.features[i].get(&layer.schema, "zone_count").unwrap() {
                FieldValue::Integer(v) => *v as usize,
                other => panic!("zone_count should be integer, got {other:?}"),
            };
            assert_eq!(attr_count, actual_counts[z]);
        }

        assert_grid_zones_rook_connected(&labels, 8, 8);
    }

    #[test]
    fn target_sum_keeps_undersized_disconnected_island() {
        // Main 4x4 block (16 cells * 3 = 48 >= 20) plus a disconnected 2-cell island (sum = 8 < 20).
        let mut layer = Layer::new("islands");
        layer.add_field(FieldDef::new("cases", FieldType::Float));
        for col in 0..4 {
            for row in 0..4 {
                layer
                    .add_feature(
                        Some(cell(col as f64, row as f64)),
                        &[("cases", FieldValue::Float(3.0))],
                    )
                    .unwrap();
            }
        }
        // Disconnected island far to the right: two adjacent cells summing to 8.
        layer
            .add_feature(Some(cell(20.0, 0.0)), &[("cases", FieldValue::Float(5.0))])
            .unwrap();
        layer
            .add_feature(Some(cell(21.0, 0.0)), &[("cases", FieldValue::Float(3.0))])
            .unwrap();
        let id = memory_store::put_vector(layer);
        let input = memory_store::make_vector_memory_path(&id);

        let (out, out_layer) = run(json!({
            "input": input,
            "target_sum": 20,
            "fields": "cases"
        }));

        assert_eq!(out.outputs["components"], json!(2));
        assert_eq!(out.outputs["zones_below_target"], json!(1));
        assert_eq!(out.outputs["min_zone_sum"], json!(8.0));

        let island_z0 = zone(&out_layer, 16);
        let island_z1 = zone(&out_layer, 17);
        assert_eq!(island_z0, island_z1, "the 2-cell island must stay one zone");

        let island_sum = match out_layer.features[16]
            .get(&out_layer.schema, "zone_sum")
            .unwrap()
        {
            FieldValue::Float(v) => *v,
            other => panic!("expected float zone_sum, got {other:?}"),
        };
        assert!((island_sum - 8.0).abs() < 1e-9);

        // Every mainland zone reaches target >= 20.
        let report_sums: Vec<f64> = out.outputs["zone_sums"]
            .as_array()
            .unwrap()
            .iter()
            .map(|v| v.as_f64().unwrap())
            .collect();
        for (zi, &s) in report_sums.iter().enumerate() {
            if zi as i64 == island_z0 {
                assert!((s - 8.0).abs() < 1e-9);
            } else {
                assert!(s >= 20.0, "mainland zone {zi} sum {s} < 20");
            }
        }
    }

    #[test]
    fn target_sum_rejects_negative_values() {
        let args: ToolArgs = serde_json::from_value(json!({
            "input": strip(&[5.0, 0.0, -1.0, 10.0, 10.0]),
            "target_sum": 10,
            "fields": "val"
        }))
        .unwrap();
        let err = BuildBalancedZonesTool.run(&args, &ctx()).unwrap_err();
        assert!(
            matches!(err, ToolError::Validation(_)),
            "expected validation error for negative value, got {err:?}"
        );

        // Zeros are allowed.
        let (out, _) = run(json!({
            "input": strip(&[5.0, 0.0, 5.0, 0.0, 10.0]),
            "target_sum": 10,
            "fields": "val"
        }));
        assert_eq!(out.outputs["zones_below_target"], json!(0));
        assert!(out.outputs["min_zone_sum"].as_f64().unwrap() >= 10.0);
    }
}
