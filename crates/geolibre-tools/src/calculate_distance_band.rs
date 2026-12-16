//! GeoLibre tool: distance band from a neighbour count.
//!
//! Pure-Rust counterpart of ArcGIS Pro's *Calculate Distance Band from Neighbor
//! Count* (Spatial Statistics). It reports the minimum, average, and maximum
//! distance at which every feature has at least `neighbors` neighbours — the
//! diagnostic used to choose a distance-band threshold before running any
//! distance-based spatial statistic (`getis_ord_general_g`, incremental
//! Moran's I, distance-band spatial weights, …).
//!
//! For each feature the distance to its `neighbors`-th nearest neighbour is
//! computed with a kd-tree; the three summary statistics are the min / mean /
//! max of those per-feature distances. Using the **maximum** as the band
//! guarantees no feature is left with fewer than `neighbors` neighbours.
//!
//! `distance_method` is `euclidean` (default) or `manhattan`. An optional
//! `output` CSV writes the per-feature k-th-neighbour distance. Use a projected
//! CRS so distances are in its linear units.

use std::collections::BTreeMap;

use kdtree::KdTree;
use serde_json::{json, Value};
use wbcore::{
    LicenseTier, Tool, ToolArgs, ToolCategory, ToolContext, ToolError, ToolMetadata, ToolParamSpec,
    ToolRunResult,
};
use wbvector::Geometry;

use crate::common::write_text_output;
use crate::hotspot_common::geometry_centroid;
use crate::vector_common::{load_input_layer, parse_optional_str};

pub struct CalculateDistanceBandTool;

impl Tool for CalculateDistanceBandTool {
    fn metadata(&self) -> ToolMetadata {
        ToolMetadata {
            id: "calculate_distance_band",
            display_name: "Calculate Distance Band",
            summary: "Report the minimum, average, and maximum distance at which every feature has at least N neighbours (like ArcGIS Calculate Distance Band from Neighbor Count) — the threshold diagnostic that guarantees no feature is left with zero neighbours before distance-based spatial stats. The bundled generate_spatial_weights_matrix builds the matrix but never reports this band.",
            category: ToolCategory::Vector,
            license_tier: LicenseTier::Open,
            params: vec![
                ToolParamSpec {
                    name: "input",
                    description: "Input vector layer (points, lines, or polygons; projected CRS; non-point geometries are measured from their centroids).",
                    required: true,
                },
                ToolParamSpec {
                    name: "neighbors",
                    description: "Neighbour count k (>= 1). Default 1.",
                    required: false,
                },
                ToolParamSpec {
                    name: "distance_method",
                    description: "'euclidean' (default) or 'manhattan'.",
                    required: false,
                },
                ToolParamSpec {
                    name: "output",
                    description: "Optional CSV path for a feature_id,kth_neighbor_distance table.",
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
        let prm = parse_params(args)?;
        let output = parse_optional_str(args, "output")?;

        let layer = load_input_layer(input)?;

        // Representative point per feature; remember which feature it came from.
        // Non-point geometries (polygons, lines, multipoints, collections) are
        // measured from their geometric centroid; empty or non-finite geometries
        // are skipped and counted in `skipped_no_location`.
        let mut pts: Vec<[f64; 2]> = Vec::new();
        let mut feat_of: Vec<usize> = Vec::new();
        let mut skipped_no_location = 0usize;
        let mut centroid_features = 0usize;
        for (fi, feature) in layer.features.iter().enumerate() {
            if let Some(geom) = feature.geometry.as_ref() {
                if let Some((x, y)) = geometry_centroid(geom) {
                    if !matches!(geom, Geometry::Point(_)) {
                        centroid_features += 1;
                    }
                    pts.push([x, y]);
                    feat_of.push(fi);
                    continue;
                }
            }
            skipped_no_location += 1;
        }
        if skipped_no_location > 0 {
            ctx.progress.info(&format!(
                "skipped {skipped_no_location} feature(s) with empty or non-finite geometry"
            ));
        }
        let n = pts.len();
        if n <= prm.neighbors {
            return Err(ToolError::Execution(format!(
                "need more than 'neighbors' ({}) features with a location, found {n}",
                prm.neighbors
            )));
        }

        if centroid_features > 0 {
            ctx.progress.info(&format!(
                "{n} feature(s) ({centroid_features} measured from centroid), {}-nearest, {} distance",
                prm.neighbors,
                prm.method.label()
            ));
        } else {
            ctx.progress.info(&format!(
                "{n} feature(s), {}-nearest, {} distance",
                prm.neighbors,
                prm.method.label()
            ));
        }

        // kd-tree over the representative points.
        let mut tree: KdTree<f64, usize, [f64; 2]> = KdTree::new(2);
        for (i, p) in pts.iter().enumerate() {
            tree.add(*p, i)
                .map_err(|e| ToolError::Execution(format!("kd-tree insert failed: {e:?}")))?;
        }

        // Distance to the k-th nearest neighbour (excluding self) per feature.
        // Query for neighbors+1 then drop the feature's own index, so a *different*
        // feature at distance 0 (coincident point) still counts as a neighbour.
        let mut kth: Vec<f64> = Vec::with_capacity(n);
        for (i, p) in pts.iter().enumerate() {
            let found = match prm.method {
                Distance::Euclidean => {
                    tree.nearest(p, prm.neighbors + 1, &kdtree::distance::squared_euclidean)
                }
                Distance::Manhattan => tree.nearest(p, prm.neighbors + 1, &manhattan),
            }
            .map_err(|e| ToolError::Execution(format!("kd-tree query failed: {e:?}")))?;
            let kth_d = found
                .into_iter()
                .filter(|(_, &j)| j != i)
                .take(prm.neighbors)
                .last()
                .map(|(d, _)| match prm.method {
                    Distance::Euclidean => d.sqrt(),
                    Distance::Manhattan => d,
                })
                .ok_or_else(|| {
                    ToolError::Execution(format!(
                        "feature {i} has no {}-th neighbour",
                        prm.neighbors
                    ))
                })?;
            kth.push(kth_d);
        }

        let (mut mn, mut mx, mut sum) = (f64::INFINITY, f64::NEG_INFINITY, 0.0f64);
        for &d in &kth {
            mn = mn.min(d);
            mx = mx.max(d);
            sum += d;
        }
        let avg = sum / n as f64;

        ctx.progress.info(&format!(
            "distance band: min {mn:.4}, avg {avg:.4}, max {mx:.4}"
        ));

        let mut out_path: Option<String> = None;
        if let Some(path) = output {
            let mut csv = String::from("feature_id,kth_neighbor_distance\n");
            for (i, &d) in kth.iter().enumerate() {
                csv.push_str(&format!("{},{d}\n", feat_of[i]));
            }
            write_text_output(&csv, path)?;
            out_path = Some(path.to_string());
        }

        let mut outputs = BTreeMap::new();
        outputs.insert("neighbors".to_string(), json!(prm.neighbors));
        outputs.insert("feature_count".to_string(), json!(n));
        outputs.insert("centroid_features".to_string(), json!(centroid_features));
        outputs.insert("min_distance".to_string(), json!(mn));
        outputs.insert("avg_distance".to_string(), json!(avg));
        outputs.insert("max_distance".to_string(), json!(mx));
        outputs.insert("distance_method".to_string(), json!(prm.method.label()));
        outputs.insert(
            "skipped_no_location".to_string(),
            json!(skipped_no_location),
        );
        if let Some(p) = out_path {
            outputs.insert("output".to_string(), json!(p));
        }
        Ok(ToolRunResult { outputs })
    }
}

/// L1 (Manhattan) distance for the kd-tree query.
fn manhattan(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(x, y)| (x - y).abs()).sum()
}

// ── Parameters ──────────────────────────────────────────────────────────────

#[derive(Clone, Copy, PartialEq, Eq)]
enum Distance {
    Euclidean,
    Manhattan,
}

impl Distance {
    fn label(&self) -> &'static str {
        match self {
            Distance::Euclidean => "euclidean",
            Distance::Manhattan => "manhattan",
        }
    }
}

struct Params {
    neighbors: usize,
    method: Distance,
}

fn parse_params(args: &ToolArgs) -> Result<Params, ToolError> {
    // Accept only integers >= 1: reject non-integers (3.5), negatives, and 0
    // rather than silently coercing them to 1.
    let invalid_neighbors =
        || ToolError::Validation("'neighbors' must be an integer >= 1".to_string());
    let neighbors = match args.get("neighbors") {
        None | Some(Value::Null) => 1,
        Some(Value::Number(n)) => {
            // Integer JSON numbers, or whole-valued floats like 3.0.
            let k = if let Some(u) = n.as_u64() {
                u
            } else {
                let f = n.as_f64().ok_or_else(invalid_neighbors)?;
                if f.fract() != 0.0 || f < 1.0 {
                    return Err(invalid_neighbors());
                }
                f as u64
            };
            if k < 1 {
                return Err(invalid_neighbors());
            }
            k as usize
        }
        Some(Value::String(s)) if s.trim().is_empty() => 1,
        Some(Value::String(s)) => {
            let k = s.trim().parse::<usize>().map_err(|_| invalid_neighbors())?;
            if k < 1 {
                return Err(invalid_neighbors());
            }
            k
        }
        Some(_) => return Err(invalid_neighbors()),
    };
    let method = match args
        .get("distance_method")
        .and_then(Value::as_str)
        .map(str::trim)
    {
        None | Some("") | Some("euclidean") => Distance::Euclidean,
        Some("manhattan") => Distance::Manhattan,
        Some(o) => {
            return Err(ToolError::Validation(format!(
                "'distance_method' must be 'euclidean' or 'manhattan', got '{o}'"
            )))
        }
    };
    Ok(Params { neighbors, method })
}

#[cfg(test)]
mod tests {
    use super::*;
    use wbcore::{AllowAllCapabilities, ProgressSink};
    use wbvector::{memory_store, Coord, GeometryType, Layer, Ring};

    struct NullProgress;
    impl ProgressSink for NullProgress {}

    fn ctx() -> ToolContext<'static> {
        ToolContext {
            progress: &NullProgress,
            capabilities: &AllowAllCapabilities,
        }
    }

    fn layer_of(pts: &[(f64, f64)]) -> String {
        let mut l = Layer::new("pts")
            .with_geom_type(GeometryType::Point)
            .with_crs_epsg(3857);
        for &(x, y) in pts {
            l.add_feature(Some(Geometry::point(x, y)), &[]).unwrap();
        }
        let id = memory_store::put_vector(l);
        memory_store::make_vector_memory_path(&id)
    }

    fn run(args: serde_json::Value) -> ToolRunResult {
        let args: ToolArgs = serde_json::from_value(args).unwrap();
        CalculateDistanceBandTool.run(&args, &ctx()).unwrap()
    }

    /// A regular unit-spaced 1-D chain: 1st-neighbour distance is 1 for every
    /// point, so min = avg = max = 1.
    #[test]
    fn unit_chain_first_neighbor() {
        let pts: Vec<(f64, f64)> = (0..6).map(|i| (i as f64, 0.0)).collect();
        let out = run(json!({ "input": layer_of(&pts), "neighbors": 1 }));
        assert!((out.outputs["min_distance"].as_f64().unwrap() - 1.0).abs() < 1e-9);
        assert!((out.outputs["max_distance"].as_f64().unwrap() - 1.0).abs() < 1e-9);
        assert!((out.outputs["avg_distance"].as_f64().unwrap() - 1.0).abs() < 1e-9);
        assert_eq!(out.outputs["centroid_features"].as_u64().unwrap(), 0);
        assert_eq!(out.outputs["skipped_no_location"].as_u64().unwrap(), 0);
    }

    /// 2nd-nearest neighbour on the same chain: interior points have their 2nd
    /// neighbour at distance 2, endpoints at distance 2 as well (0->2). So max=2.
    #[test]
    fn second_neighbor_band() {
        let pts: Vec<(f64, f64)> = (0..6).map(|i| (i as f64, 0.0)).collect();
        let out = run(json!({ "input": layer_of(&pts), "neighbors": 2 }));
        // Endpoint 0: neighbours at 1 and 2 -> 2nd = 2. Interior: 1 and 1(other side)? no,
        // neighbours of point 2 are {1,3} at dist 1, then {0,4} at dist 2 -> 2nd nearest = 1.
        // So min = 1 (interior), max = 2 (endpoints).
        assert!((out.outputs["min_distance"].as_f64().unwrap() - 1.0).abs() < 1e-9);
        assert!((out.outputs["max_distance"].as_f64().unwrap() - 2.0).abs() < 1e-9);
    }

    /// Manhattan distance on a diagonal pair: L1 of (0,0)->(3,4) is 7.
    #[test]
    fn manhattan_metric() {
        let pts = vec![(0.0, 0.0), (3.0, 4.0)];
        let out =
            run(json!({ "input": layer_of(&pts), "neighbors": 1, "distance_method": "manhattan" }));
        assert!((out.outputs["max_distance"].as_f64().unwrap() - 7.0).abs() < 1e-9);
        // Euclidean would be 5.
        let oute = run(json!({ "input": layer_of(&pts), "neighbors": 1 }));
        assert!((oute.outputs["max_distance"].as_f64().unwrap() - 5.0).abs() < 1e-9);
    }

    /// Duplicate (coincident) points: a second point at distance 0 is a real
    /// neighbour, so the 1st-neighbour distance for a duplicated location is 0.
    #[test]
    fn coincident_points_zero_distance() {
        let pts = vec![(0.0, 0.0), (0.0, 0.0), (10.0, 0.0)];
        let out = run(json!({ "input": layer_of(&pts), "neighbors": 1 }));
        assert!((out.outputs["min_distance"].as_f64().unwrap()).abs() < 1e-9);
    }

    #[test]
    fn rejects_bad_params() {
        let bad = |v: serde_json::Value| {
            let args: ToolArgs = serde_json::from_value(v).unwrap();
            CalculateDistanceBandTool.validate(&args)
        };
        assert!(bad(json!({})).is_err());
        assert!(bad(json!({ "input": "a.geojson", "distance_method": "chebyshev" })).is_err());
        assert!(bad(json!({ "input": "a.geojson", "neighbors": 3 })).is_ok());
        // Strict neighbors: reject non-integers, 0, and negatives; accept 3.0.
        assert!(bad(json!({ "input": "a.geojson", "neighbors": 3.5 })).is_err());
        assert!(bad(json!({ "input": "a.geojson", "neighbors": 0 })).is_err());
        assert!(bad(json!({ "input": "a.geojson", "neighbors": -2 })).is_err());
        assert!(bad(json!({ "input": "a.geojson", "neighbors": 3.0 })).is_ok());
    }

    fn ring_of(pts: &[(f64, f64)]) -> Ring {
        Ring::new(pts.iter().map(|&(x, y)| Coord::xy(x, y)).collect())
    }

    /// Issue #696: 12 polygons on a 4x3 grid spaced by 100 km, alternating
    /// 80x40 km rectangles and 80x80 km L-shapes (40x40 km corner cut out).
    /// True area-weighted centroids yield min = avg = max = 94280.904158 m
    /// (vertex mean would yield 100000.0 m).
    #[test]
    fn polygon_layer_uses_area_centroids() {
        let mut l = Layer::new("polys")
            .with_geom_type(GeometryType::Polygon)
            .with_crs_epsg(5070);
        for i in 0..12 {
            let x0 = (i % 4) as f64 * 100_000.0;
            let y0 = (i / 4) as f64 * 100_000.0;
            let exterior = if i % 2 == 0 {
                ring_of(&[
                    (x0, y0),
                    (x0 + 80_000.0, y0),
                    (x0 + 80_000.0, y0 + 40_000.0),
                    (x0, y0 + 40_000.0),
                    (x0, y0),
                ])
            } else {
                ring_of(&[
                    (x0, y0),
                    (x0 + 80_000.0, y0),
                    (x0 + 80_000.0, y0 + 40_000.0),
                    (x0 + 40_000.0, y0 + 40_000.0),
                    (x0 + 40_000.0, y0 + 80_000.0),
                    (x0, y0 + 80_000.0),
                    (x0, y0),
                ])
            };
            l.add_feature(
                Some(Geometry::Polygon {
                    exterior,
                    interiors: vec![],
                }),
                &[],
            )
            .unwrap();
        }
        let id = memory_store::put_vector(l);
        let path = memory_store::make_vector_memory_path(&id);

        let out = run(json!({ "input": path, "neighbors": 1 }));
        let expected = 94_280.904_158;
        assert!((out.outputs["min_distance"].as_f64().unwrap() - expected).abs() < 0.1);
        assert!((out.outputs["avg_distance"].as_f64().unwrap() - expected).abs() < 0.1);
        assert!((out.outputs["max_distance"].as_f64().unwrap() - expected).abs() < 0.1);
        assert_eq!(out.outputs["feature_count"].as_u64().unwrap(), 12);
        assert_eq!(out.outputs["centroid_features"].as_u64().unwrap(), 12);
        assert_eq!(out.outputs["skipped_no_location"].as_u64().unwrap(), 0);
    }

    /// LineString features are measured from their length-weighted centroids,
    /// not their vertex means.
    #[test]
    fn linestring_layer_uses_length_weighted_centroids() {
        let mut l = Layer::new("lines")
            .with_geom_type(GeometryType::LineString)
            .with_crs_epsg(3857);
        // Line 1: [0, 10] along x-axis with dense vertices near x=0; true centroid is (5, 0).
        l.add_feature(
            Some(Geometry::LineString(vec![
                Coord::xy(0.0, 0.0),
                Coord::xy(0.1, 0.0),
                Coord::xy(0.2, 0.0),
                Coord::xy(0.3, 0.0),
                Coord::xy(0.4, 0.0),
                Coord::xy(10.0, 0.0),
            ])),
            &[],
        )
        .unwrap();
        // Line 2: [20, 30] along x-axis; true centroid is (25, 0). Distance to Line 1 is 20.0.
        l.add_feature(
            Some(Geometry::LineString(vec![
                Coord::xy(20.0, 0.0),
                Coord::xy(30.0, 0.0),
            ])),
            &[],
        )
        .unwrap();
        let id = memory_store::put_vector(l);
        let path = memory_store::make_vector_memory_path(&id);

        let out = run(json!({ "input": path, "neighbors": 1 }));
        assert!((out.outputs["min_distance"].as_f64().unwrap() - 20.0).abs() < 1e-9);
        assert!((out.outputs["avg_distance"].as_f64().unwrap() - 20.0).abs() < 1e-9);
        assert!((out.outputs["max_distance"].as_f64().unwrap() - 20.0).abs() < 1e-9);
        assert_eq!(out.outputs["feature_count"].as_u64().unwrap(), 2);
        assert_eq!(out.outputs["centroid_features"].as_u64().unwrap(), 2);
        assert_eq!(out.outputs["skipped_no_location"].as_u64().unwrap(), 0);
    }

    /// Empty and missing geometries are counted in `skipped_no_location` while
    /// valid features still succeed.
    #[test]
    fn skips_empty_and_missing_geometries() {
        let mut l = Layer::new("mixed")
            .with_geom_type(GeometryType::Polygon)
            .with_crs_epsg(3857);
        l.add_feature(None, &[]).unwrap();
        l.add_feature(
            Some(Geometry::Polygon {
                exterior: Ring::new(vec![]),
                interiors: vec![],
            }),
            &[],
        )
        .unwrap();
        l.add_feature(
            Some(Geometry::Polygon {
                exterior: ring_of(&[(0.0, 0.0), (10.0, 0.0), (10.0, 10.0), (0.0, 10.0)]),
                interiors: vec![],
            }),
            &[],
        )
        .unwrap();
        l.add_feature(
            Some(Geometry::Polygon {
                exterior: ring_of(&[(100.0, 0.0), (110.0, 0.0), (110.0, 10.0), (100.0, 10.0)]),
                interiors: vec![],
            }),
            &[],
        )
        .unwrap();
        let id = memory_store::put_vector(l);
        let path = memory_store::make_vector_memory_path(&id);

        let out = run(json!({ "input": path, "neighbors": 1 }));
        assert_eq!(out.outputs["feature_count"].as_u64().unwrap(), 2);
        assert_eq!(out.outputs["centroid_features"].as_u64().unwrap(), 2);
        assert_eq!(out.outputs["skipped_no_location"].as_u64().unwrap(), 2);
        assert!((out.outputs["max_distance"].as_f64().unwrap() - 100.0).abs() < 1e-9);
    }
}
