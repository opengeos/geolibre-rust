//! GeoLibre tool: topology-safe feature simplification (Douglas-Peucker).
//!
//! Overrides the bundled `wbtools_oss::SimplifyFeaturesTool` (which ran plain,
//! unconstrained per-feature Douglas-Peucker that opened slivers and gaps along
//! shared polygon boundaries) with a topology-safe default mirroring GRASS GIS
//! `v.generalize method=douglas`.
//!
//! - When `preserve_topology` is `true` (default):
//!   - Polygons and MultiPolygons (including arbitrarily nested
//!     `GeometryCollection`s) are simplified together as a planar arc-node
//!     coverage via [`crate::simplify_shared_edges::simplify_polygon_coverage`],
//!     keeping shared boundaries coincident, checking against any existing line
//!     geometries in mixed layers, and rejecting any chord that causes
//!     self-intersections, arc crossings, swept-over islands/holes, orientation
//!     flips, or collapsed rings.
//!   - LineStrings and MultiLineStrings are simplified via
//!     [`crate::simplify_shared_edges::simplify_line_network`], preserving shared
//!     junction vertices and preventing self-intersections and crossings against
//!     other lines and the updated polygon boundaries.
//!   - Points and MultiPoints pass through unchanged.
//!   - Z and M ordinates are preserved per feature/ring occurrence on all
//!     retained vertices.
//! - When `preserve_topology` is `false`:
//!   - Each feature is simplified independently with standard Douglas-Peucker
//!     while preserving Z and M ordinates on retained vertices.

use std::collections::BTreeMap;

use serde_json::{json, Value};
use wbcore::{
    parse_vector_path_value, LicenseTier, Tool, ToolArgs, ToolCategory, ToolContext, ToolError,
    ToolManifest, ToolMetadata, ToolParamSpec, ToolRunResult, IMPLICIT_MEMORY_VECTOR_OUTPUT_PATH,
};
use wbvector::Geometry;

use crate::args_common::opt_f64 as parse_optional_f64;
use crate::simplify_shared_edges::{
    parse_optional_bool, simplify_geometry_unconstrained, simplify_line_network,
    simplify_polygon_coverage, CoverageSimplifyOptions,
};
use crate::vector_common::{load_input_layer, write_or_store_layer};

pub struct SimplifyFeaturesTool;

impl Tool for SimplifyFeaturesTool {
    fn metadata(&self) -> ToolMetadata {
        ToolMetadata {
            id: "simplify_features",
            display_name: "Simplify Features",
            summary: "Simplifies vector geometries using Douglas-Peucker. By default (preserve_topology=true), uses topology-safe shared-arc simplification (like GRASS v.generalize method=douglas) so adjacent polygons remain free of slivers, gaps, holes, and self-intersections, and line networks preserve junctions without crossings.",
            category: ToolCategory::Vector,
            license_tier: LicenseTier::Open,
            params: vec![
                ToolParamSpec {
                    name: "input",
                    description: "Input vector layer path, format auto-detected (or in-memory handle).",
                    required: true,
                },
                ToolParamSpec {
                    name: "tolerance",
                    description: "Douglas-Peucker simplification tolerance in CRS units (>= 0; 0 passes input through unchanged without snapping).",
                    required: true,
                },
                ToolParamSpec {
                    name: "preserve_topology",
                    description: "Preserve coverage and ring topology using shared-arc Douglas-Peucker with intersection and area checks (like GRASS v.generalize method=douglas). Default true; set false for unconstrained per-feature Douglas-Peucker.",
                    required: false,
                },
                ToolParamSpec {
                    name: "snap_tolerance",
                    description: "Quantize vertices onto a grid of this size (CRS units) before building topology when preserve_topology is true and tolerance > 0, so nearly-coincident shared vertices are treated as one (note: moves polygon and line vertices onto the snap grid unless doing so would introduce a crossing or invalid hole contact). Default 0.",
                    required: false,
                },
                ToolParamSpec {
                    name: "output",
                    description: "Optional output vector path (driver from its extension). If omitted, stored in memory.",
                    required: false,
                },
            ],
        }
    }

    fn manifest(&self) -> ToolManifest {
        let mut manifest = ToolManifest::from(self.metadata());
        manifest
            .defaults
            .insert("preserve_topology".to_string(), json!(true));
        manifest
            .defaults
            .insert("snap_tolerance".to_string(), json!(0.0));
        manifest
    }

    fn validate(&self, args: &ToolArgs) -> Result<(), ToolError> {
        parse_input_path(args)?;
        parse_output_path(args)?;
        parse_params(args)?;
        Ok(())
    }

    fn run(&self, args: &ToolArgs, ctx: &ToolContext) -> Result<ToolRunResult, ToolError> {
        let input = parse_input_path(args)?;
        let output = parse_output_path(args)?;
        let prm = parse_params(args)?;

        let mut layer = load_input_layer(&input)?;
        let vertices_before = count_layer_vertices(&layer);

        let (shared_arcs, refined_spans) = if prm.tolerance == 0.0 {
            (0, 0)
        } else if prm.preserve_topology {
            let poly_report = simplify_polygon_coverage(
                &mut layer,
                &CoverageSimplifyOptions {
                    tolerance: prm.tolerance,
                    simplify_boundary: true,
                    snap_tolerance: prm.snap_tolerance,
                    respect_lines_as_barriers: true,
                },
            );
            let line_report = simplify_line_network(&mut layer, prm.tolerance, prm.snap_tolerance);
            (
                poly_report.shared_arc_count,
                poly_report.refined_spans + line_report.refined_spans,
            )
        } else {
            for feature in &mut layer.features {
                if let Some(geom) = feature.geometry.as_ref() {
                    feature.geometry = Some(simplify_geometry_unconstrained(geom, prm.tolerance));
                }
            }
            layer.extent = None;
            (0, 0)
        };

        let vertices_after = count_layer_vertices(&layer);

        ctx.progress.info(&format!(
            "Simplified {} feature(s) (tolerance={}, preserve_topology={}): vertices {} -> {} ({} shared arc(s), {} topology refinement(s))",
            layer.len(),
            prm.tolerance,
            prm.preserve_topology,
            vertices_before,
            vertices_after,
            shared_arcs,
            refined_spans,
        ));

        let feature_count = layer.len();
        let out_path = write_or_store_layer(layer, output.as_deref())?;

        let mut outputs = BTreeMap::new();
        outputs.insert("output".to_string(), json!(out_path));
        // Preserve legacy Whitebox result locator key alongside `output`.
        outputs.insert("path".to_string(), json!(out_path));
        outputs.insert("feature_count".to_string(), json!(feature_count));
        outputs.insert(
            "preserve_topology".to_string(),
            json!(prm.preserve_topology),
        );
        outputs.insert("shared_arc_count".to_string(), json!(shared_arcs));
        outputs.insert("refined_span_count".to_string(), json!(refined_spans));
        outputs.insert("vertices_before".to_string(), json!(vertices_before));
        outputs.insert("vertices_after".to_string(), json!(vertices_after));
        Ok(ToolRunResult { outputs })
    }
}

struct Params {
    tolerance: f64,
    preserve_topology: bool,
    snap_tolerance: f64,
}

fn parse_input_path(args: &ToolArgs) -> Result<String, ToolError> {
    let val = args
        .get("input")
        .ok_or_else(|| ToolError::Validation("missing required parameter 'input'".to_string()))?;
    let path = parse_vector_path_value(val, "input")?;
    let trimmed = path.trim();
    if trimmed.is_empty() {
        return Err(ToolError::Validation(
            "missing required string parameter 'input'".to_string(),
        ));
    }
    Ok(trimmed.to_string())
}

fn parse_output_path(args: &ToolArgs) -> Result<Option<String>, ToolError> {
    match args.get("output") {
        None | Some(Value::Null) => Ok(None),
        Some(Value::String(s)) if s.trim().is_empty() => Ok(None),
        Some(val) => {
            let path = parse_vector_path_value(val, "output")?;
            let trimmed = path.trim();
            if trimmed.is_empty() || trimmed == IMPLICIT_MEMORY_VECTOR_OUTPUT_PATH {
                Ok(None)
            } else {
                Ok(Some(trimmed.to_string()))
            }
        }
    }
}

fn parse_params(args: &ToolArgs) -> Result<Params, ToolError> {
    let tolerance = parse_optional_f64(args, "tolerance")?.ok_or_else(|| {
        ToolError::Validation("missing required parameter 'tolerance'".to_string())
    })?;
    if !tolerance.is_finite() || tolerance < 0.0 {
        return Err(ToolError::Validation(
            "parameter 'tolerance' must be a finite value >= 0".to_string(),
        ));
    }
    let preserve_topology = parse_optional_bool(args, "preserve_topology")?.unwrap_or(true);
    let snap_tolerance = parse_optional_f64(args, "snap_tolerance")?.unwrap_or(0.0);
    if !snap_tolerance.is_finite() || snap_tolerance < 0.0 {
        return Err(ToolError::Validation(
            "parameter 'snap_tolerance' must be a non-negative number".to_string(),
        ));
    }
    Ok(Params {
        tolerance,
        preserve_topology,
        snap_tolerance,
    })
}

fn count_geom_vertices(geom: &Geometry) -> usize {
    match geom {
        Geometry::Point(_) => 1,
        Geometry::MultiPoint(pts) => pts.len(),
        Geometry::LineString(coords) => coords.len(),
        Geometry::MultiLineString(lines) => lines.iter().map(Vec::len).sum(),
        Geometry::Polygon {
            exterior,
            interiors,
        } => exterior.len() + interiors.iter().map(|r| r.len()).sum::<usize>(),
        Geometry::MultiPolygon(parts) => parts
            .iter()
            .map(|(ext, holes)| ext.len() + holes.iter().map(|r| r.len()).sum::<usize>())
            .sum(),
        Geometry::GeometryCollection(items) => items.iter().map(count_geom_vertices).sum(),
    }
}

fn count_layer_vertices(layer: &wbvector::Layer) -> usize {
    layer
        .features
        .iter()
        .filter_map(|f| f.geometry.as_ref())
        .map(count_geom_vertices)
        .sum()
}

#[cfg(test)]
mod tests {
    use super::*;
    use geo::{
        Area, BooleanOps, Coord as GeoCoord, Intersects, LineString as GeoLineString,
        Polygon as GeoPolygon, Validation,
    };
    use wbcore::{AllowAllCapabilities, ProgressSink};
    use wbvector::{memory_store, Coord, FieldDef, FieldType, Layer, Ring};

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
        let out = SimplifyFeaturesTool.run(&args, &ctx()).unwrap();
        let layer = load_input_layer(out.outputs["output"].as_str().unwrap()).unwrap();
        (out, layer)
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

    fn adjacent_zigzag_coverage() -> String {
        let shared = [
            (10.0, 0.0),
            (10.8, 1.5),
            (9.3, 3.0),
            (10.7, 4.5),
            (9.4, 6.0),
            (10.6, 7.5),
            (9.5, 8.8),
            (10.0, 10.0),
        ];
        let mut left = vec![(0.0, 0.0), (0.0, 10.0)];
        left.extend(shared.iter().rev().copied());
        let right = [
            (10.7, 4.5),
            (9.4, 6.0),
            (10.6, 7.5),
            (9.5, 8.8),
            (10.0, 10.0),
            (20.0, 10.0),
            (20.0, 0.0),
            (10.0, 0.0),
            (10.8, 1.5),
            (9.3, 3.0),
        ];

        let mut layer = Layer::new("coverage");
        layer.add_field(FieldDef::new("id", FieldType::Integer));
        layer
            .add_feature(
                Some(Geometry::polygon(ring(&left), vec![])),
                &[("id", 1i64.into())],
            )
            .unwrap();
        layer
            .add_feature(
                Some(Geometry::polygon(ring(&right), vec![])),
                &[("id", 2i64.into())],
            )
            .unwrap();
        memory_store::make_vector_memory_path(&memory_store::put_vector(layer))
    }

    #[test]
    fn default_preserve_topology_produces_zero_slivers_and_zero_overlaps() {
        let input = adjacent_zigzag_coverage();
        let (out, layer) = run_tool(json!({ "input": input, "tolerance": 1.2 }));
        assert_eq!(out.outputs["preserve_topology"], json!(true));
        assert_eq!(out.outputs["output"], out.outputs["path"]);
        assert!(out.outputs["shared_arc_count"].as_u64().unwrap() >= 1);

        let p0 = to_geo_polygon(layer.features[0].geometry.as_ref().unwrap());
        let p1 = to_geo_polygon(layer.features[1].geometry.as_ref().unwrap());
        assert!(p0.is_valid());
        assert!(p1.is_valid());
        assert!(p0.intersection(&p1).unsigned_area() < 1e-9);
        let union = p0.union(&p1);
        assert!(
            (union.unsigned_area() - 200.0).abs() < 1e-6,
            "gap or sliver opened: union area = {}",
            union.unsigned_area()
        );
        assert!(
            ((p0.unsigned_area() + p1.unsigned_area()) - 200.0).abs() < 1e-6,
            "area sum mismatch: {}",
            p0.unsigned_area() + p1.unsigned_area()
        );
    }

    #[test]
    fn preserve_topology_false_matches_unconstrained_douglas_peucker() {
        let input = adjacent_zigzag_coverage();
        let (out, layer) = run_tool(json!({
            "input": input,
            "tolerance": 1.2,
            "preserve_topology": false
        }));
        assert_eq!(out.outputs["preserve_topology"], json!(false));
        assert_eq!(layer.len(), 2);
        assert!(
            out.outputs["vertices_after"].as_u64().unwrap()
                < out.outputs["vertices_before"].as_u64().unwrap()
        );
    }

    #[test]
    fn line_network_preserves_junctions_and_avoids_self_intersection() {
        let main_line: Vec<Coord> = [
            (0.0, 0.0),
            (5.0, 5.0),
            (10.0, 5.2),
            (10.0, 4.8),
            (5.5, 4.8),
            (5.5, 10.0),
        ]
        .into_iter()
        .map(|(x, y)| Coord::xy(x, y))
        .collect();
        let branch: Vec<Coord> = [(5.0, 5.0), (2.5, 7.6), (0.0, 10.0)]
            .into_iter()
            .map(|(x, y)| Coord::xy(x, y))
            .collect();

        let mut layer = Layer::new("network");
        layer
            .add_feature(Some(Geometry::LineString(main_line)), &[])
            .unwrap();
        layer
            .add_feature(Some(Geometry::LineString(branch)), &[])
            .unwrap();
        let input = memory_store::make_vector_memory_path(&memory_store::put_vector(layer));

        let (_out, result) = run_tool(json!({ "input": input, "tolerance": 2.0 }));
        for (idx, feat) in result.features.iter().enumerate().take(2) {
            let Geometry::LineString(coords) = feat.geometry.as_ref().unwrap() else {
                panic!("expected linestring");
            };
            assert!(
                coords
                    .iter()
                    .any(|c| (c.x - 5.0).abs() < 1e-9 && (c.y - 5.0).abs() < 1e-9),
                "line {idx} lost junction (5, 5): {coords:?}"
            );
        }
    }

    /// Mixed polygon+line layer: a line sitting inside a polygon must prevent
    /// the polygon pass from cutting across the line.
    #[test]
    fn mixed_polygon_and_line_prevents_crossing() {
        let square = ring(&[(0.0, 0.0), (10.0, 0.0), (10.0, 10.0), (0.0, 10.0)]);
        let inside_line: Vec<Coord> = [(1.0, 9.0), (9.0, 1.0)]
            .into_iter()
            .map(|(x, y)| Coord::xy(x, y))
            .collect();

        let mut layer = Layer::new("mixed");
        layer
            .add_feature(Some(Geometry::polygon(square, vec![])), &[])
            .unwrap();
        layer
            .add_feature(Some(Geometry::LineString(inside_line)), &[])
            .unwrap();
        let input = memory_store::make_vector_memory_path(&memory_store::put_vector(layer));

        let (_out, result) = run_tool(json!({ "input": input, "tolerance": 8.0 }));
        let poly = to_geo_polygon(result.features[0].geometry.as_ref().unwrap());
        let Geometry::LineString(lcoords) = result.features[1].geometry.as_ref().unwrap() else {
            panic!("expected linestring");
        };
        let line = GeoLineString::new(
            lcoords
                .iter()
                .map(|c| GeoCoord { x: c.x, y: c.y })
                .collect(),
        );
        assert!(poly.is_valid());
        assert!(
            !poly.exterior().intersects(&line),
            "polygon exterior crossed interior line: poly={poly:?}, line={line:?}"
        );
    }

    /// Nested GeometryCollection (2+ levels): inner members still act as
    /// barriers and are simplified cleanly.
    #[test]
    fn nested_geometry_collection_blocks_crossings() {
        let top_line: Vec<Coord> = [(0.0, 0.0), (0.0, 2.0), (4.0, 2.0)]
            .into_iter()
            .map(|(x, y)| Coord::xy(x, y))
            .collect();
        let nested_barrier: Vec<Coord> = [(2.0, 0.5), (2.0, 1.5)]
            .into_iter()
            .map(|(x, y)| Coord::xy(x, y))
            .collect();
        let deep_gc = Geometry::GeometryCollection(vec![Geometry::GeometryCollection(vec![
            Geometry::LineString(nested_barrier),
        ])]);

        let mut layer = Layer::new("nested_gc");
        layer
            .add_feature(Some(Geometry::LineString(top_line)), &[])
            .unwrap();
        layer.add_feature(Some(deep_gc), &[]).unwrap();
        let input = memory_store::make_vector_memory_path(&memory_store::put_vector(layer));

        let (_out, result) = run_tool(json!({ "input": input, "tolerance": 3.0 }));
        let Geometry::LineString(out_top) = result.features[0].geometry.as_ref().unwrap() else {
            panic!("expected linestring");
        };
        // (0, 2) must survive so the top line does not cut through the nested barrier at (2, 1).
        assert!(
            out_top
                .iter()
                .any(|c| (c.x - 0.0).abs() < 1e-9 && (c.y - 2.0).abs() < 1e-9),
            "top line crossed nested GeometryCollection barrier: {out_top:?}"
        );
    }

    /// Retains Z (and M) ordinates on lines and polygons in both modes, keeping
    /// each feature's own Z even at shared XY vertices.
    #[test]
    fn preserves_z_and_m_ordinates_per_feature() {
        let line3d = vec![
            Coord {
                x: 0.0,
                y: 0.0,
                z: Some(1.0),
                m: Some(10.0),
            },
            Coord {
                x: 1.0,
                y: 1.0,
                z: Some(2.0),
                m: Some(20.0),
            },
            Coord {
                x: 2.0,
                y: 0.0,
                z: Some(3.0),
                m: Some(30.0),
            },
        ];
        // Two adjacent squares sharing (10,0)-(10,10) with DIFFERENT Z per polygon.
        let left_poly = vec![
            Coord::xyz(0.0, 0.0, 100.0),
            Coord::xyz(10.0, 0.0, 100.0),
            Coord::xyz(10.0, 10.0, 100.0),
            Coord::xyz(0.0, 10.0, 100.0),
        ];
        let right_poly = vec![
            Coord::xyz(10.0, 0.0, 200.0),
            Coord::xyz(20.0, 0.0, 200.0),
            Coord::xyz(20.0, 10.0, 200.0),
            Coord::xyz(10.0, 10.0, 200.0),
        ];

        for preserve in [true, false] {
            let mut layer = Layer::new("ztest");
            layer
                .add_feature(Some(Geometry::LineString(line3d.clone())), &[])
                .unwrap();
            layer
                .add_feature(Some(Geometry::polygon(left_poly.clone(), vec![])), &[])
                .unwrap();
            layer
                .add_feature(Some(Geometry::polygon(right_poly.clone(), vec![])), &[])
                .unwrap();
            let input = memory_store::make_vector_memory_path(&memory_store::put_vector(layer));

            let (_out, result) = run_tool(json!({
                "input": input,
                "tolerance": 0.1,
                "preserve_topology": preserve
            }));

            let Geometry::LineString(out_line) = result.features[0].geometry.as_ref().unwrap()
            else {
                panic!("expected linestring");
            };
            assert_eq!(out_line.len(), 3);
            assert_eq!(out_line[0].z, Some(1.0));
            assert_eq!(out_line[0].m, Some(10.0));
            assert_eq!(out_line[1].z, Some(2.0));
            assert_eq!(out_line[2].z, Some(3.0));

            let Geometry::Polygon {
                exterior: ext_l, ..
            } = result.features[1].geometry.as_ref().unwrap()
            else {
                panic!("expected polygon");
            };
            let Geometry::Polygon {
                exterior: ext_r, ..
            } = result.features[2].geometry.as_ref().unwrap()
            else {
                panic!("expected polygon");
            };
            assert!(
                ext_l.coords().iter().all(|c| c.z == Some(100.0)),
                "left polygon lost its own Z (preserve={preserve}): {:?}",
                ext_l.coords()
            );
            assert!(
                ext_r.coords().iter().all(|c| c.z == Some(200.0)),
                "right polygon lost its own Z (preserve={preserve}): {:?}",
                ext_r.coords()
            );
        }
    }

    /// Point-only layers report consistent whole-layer vertex counts across all modes.
    #[test]
    fn point_layer_reports_consistent_vertex_counts() {
        let mut layer = Layer::new("pts");
        layer
            .add_feature(Some(Geometry::point(1.0, 2.0)), &[])
            .unwrap();
        let input = memory_store::make_vector_memory_path(&memory_store::put_vector(layer));

        for args in [
            json!({ "input": input, "tolerance": 1.0, "preserve_topology": true }),
            json!({ "input": input, "tolerance": 1.0, "preserve_topology": false }),
            json!({ "input": input, "tolerance": 0.0, "preserve_topology": true }),
        ] {
            let (out, _) = run_tool(args);
            assert_eq!(out.outputs["vertices_before"], json!(1));
            assert_eq!(out.outputs["vertices_after"], json!(1));
        }
    }

    /// Accepts typed Whitebox vector path objects for input and output and
    /// emits both `output` and legacy `path` result keys.
    #[test]
    fn accepts_typed_vector_paths_and_returns_legacy_path_key() {
        let input = adjacent_zigzag_coverage();
        let out_file = std::env::temp_dir().join(format!(
            "geolibre_simplify_typed_path_{}.geojson",
            std::process::id()
        ));
        let out_str = out_file.to_string_lossy().into_owned();

        let raw_args = json!({
            "input": { "__wbw_type__": "vector", "path": input },
            "tolerance": 1.0,
            "output": { "__wbw_type__": "vector", "path": out_str }
        });
        let args: ToolArgs = serde_json::from_value(raw_args).unwrap();
        SimplifyFeaturesTool.validate(&args).unwrap();
        let res = SimplifyFeaturesTool.run(&args, &ctx()).unwrap();
        assert_eq!(res.outputs["output"], json!(out_str));
        assert_eq!(res.outputs["path"], json!(out_str));
        let _ = std::fs::remove_file(&out_file);
    }

    /// Incremental external refinement handles a dense straight river with
    /// barriers touching every segment midpoint (triggering ~N refinements)
    /// without quadratic mask rescanning.
    #[test]
    fn dense_river_with_midpoint_tributaries_stays_fast_and_clean() {
        let n = 1000usize;
        let river: Vec<Coord> = (0..=n).map(|i| Coord::xy(i as f64, 0.0)).collect();
        let mut layer = Layer::new("river");
        layer
            .add_feature(Some(Geometry::LineString(river)), &[])
            .unwrap();
        for i in 0..n {
            // Short tributary touching each segment midpoint (i + 0.5, 0.0):
            // does not share a river vertex (so not pinned up front), yet every
            // skipping chord (a, b) with b > a + 1 hits a tributary interior.
            let trib = vec![
                Coord::xy(i as f64 + 0.5, 0.0),
                Coord::xy(i as f64 + 0.5, 2.0),
            ];
            layer
                .add_feature(Some(Geometry::LineString(trib)), &[])
                .unwrap();
        }
        let input = memory_store::make_vector_memory_path(&memory_store::put_vector(layer));

        let (out, result) = run_tool(json!({ "input": input, "tolerance": 5.0 }));
        assert_eq!(
            out.outputs["refined_span_count"].as_u64().unwrap(),
            (n - 1) as u64
        );
        let Geometry::LineString(out_river) = result.features[0].geometry.as_ref().unwrap() else {
            panic!("expected linestring");
        };
        assert_eq!(out_river.len(), n + 1);
    }

    /// 3-vertex closed return-trip line (0,0)->(1,0)->(0,0) must not collapse
    /// to a zero-length line.
    #[test]
    fn three_vertex_return_trip_line_does_not_collapse() {
        let trip = vec![
            Coord::xy(0.0, 0.0),
            Coord::xy(1.0, 0.0),
            Coord::xy(0.0, 0.0),
        ];
        let mut layer = Layer::new("trip");
        layer
            .add_feature(Some(Geometry::LineString(trip)), &[])
            .unwrap();
        let input = memory_store::make_vector_memory_path(&memory_store::put_vector(layer));

        let (_out, result) = run_tool(json!({ "input": input, "tolerance": 1.0 }));
        let Geometry::LineString(out) = result.features[0].geometry.as_ref().unwrap() else {
            panic!("expected linestring");
        };
        assert_eq!(out.len(), 3);
        assert!((out[1].x - 1.0).abs() < 1e-9);
    }

    /// Measured closed LineString with distinct M values at coincident start
    /// and end vertices must preserve both endpoint measures independently.
    #[test]
    fn measured_closed_linestring_keeps_distinct_endpoint_measures() {
        let closed_m = vec![
            Coord {
                x: 0.0,
                y: 0.0,
                z: None,
                m: Some(0.0),
            },
            Coord {
                x: 1.0,
                y: 0.0,
                z: None,
                m: Some(1.0),
            },
            Coord {
                x: 0.0,
                y: 1.0,
                z: None,
                m: Some(2.0),
            },
            Coord {
                x: 0.0,
                y: 0.0,
                z: None,
                m: Some(3.0),
            },
        ];
        let mut layer = Layer::new("measured_closed");
        layer
            .add_feature(Some(Geometry::LineString(closed_m)), &[])
            .unwrap();
        let input = memory_store::make_vector_memory_path(&memory_store::put_vector(layer));

        let (_out, result) = run_tool(json!({ "input": input, "tolerance": 0.01 }));
        let Geometry::LineString(out) = result.features[0].geometry.as_ref().unwrap() else {
            panic!("expected linestring");
        };
        assert_eq!(out.len(), 4);
        assert_eq!(out[0].m, Some(0.0));
        assert_eq!(out[1].m, Some(1.0));
        assert_eq!(out[2].m, Some(2.0));
        assert_eq!(out[3].m, Some(3.0));
    }

    /// 3D T-junction noding interpolates Z from the split ring's own endpoints
    /// rather than leaving Z=None or copying the neighbor's Z.
    #[test]
    fn t_junction_noding_interpolates_ring_z() {
        let a = vec![
            Coord::xyz(0.0, 0.0, 100.0),
            Coord::xyz(10.0, 0.0, 100.0),
            Coord::xyz(10.0, 10.0, 110.0),
            Coord::xyz(0.0, 10.0, 110.0),
        ];
        let b = vec![
            Coord::xyz(10.0, 0.0, 500.0),
            Coord::xyz(20.0, 0.0, 500.0),
            Coord::xyz(20.0, 5.0, 500.0),
            Coord::xyz(10.0, 5.0, 500.0),
        ];
        let c = vec![
            Coord::xyz(10.0, 5.0, 500.0),
            Coord::xyz(20.0, 5.0, 500.0),
            Coord::xyz(20.0, 10.0, 500.0),
            Coord::xyz(10.0, 10.0, 500.0),
        ];
        let mut layer = Layer::new("tj3d");
        for r in [a, b, c] {
            layer
                .add_feature(Some(Geometry::polygon(r, vec![])), &[])
                .unwrap();
        }
        let input = memory_store::make_vector_memory_path(&memory_store::put_vector(layer));

        let (_out, result) = run_tool(json!({ "input": input, "tolerance": 1.0 }));
        let Geometry::Polygon {
            exterior: ext_a, ..
        } = result.features[0].geometry.as_ref().unwrap()
        else {
            panic!("expected polygon");
        };
        let junction = ext_a
            .coords()
            .iter()
            .find(|c| (c.x - 10.0).abs() < 1e-9 && (c.y - 5.0).abs() < 1e-9)
            .expect("left polygon should carry T-junction (10, 5)");
        assert!(
            (junction.z.unwrap() - 105.0).abs() < 1e-9,
            "expected interpolated Z=105.0 on left ring, got {:?}",
            junction.z
        );
    }

    /// Snapping must not move a disjoint line across a retained polygon or
    /// collapse a hole onto its exterior edge.
    #[test]
    fn snap_tolerance_does_not_introduce_crossings_or_invalid_holes() {
        // Case A: tiny square that collapses under snap_tolerance=1 plus a
        // disjoint line at y=0.3 that would snap onto y=0 through the square.
        let tiny_sq = ring(&[(0.2, -0.2), (0.4, -0.2), (0.4, 0.2), (0.2, 0.2)]);
        let line = vec![Coord::xy(-1.0, 0.3), Coord::xy(1.0, 0.3)];
        let mut layer_a = Layer::new("snap_line");
        layer_a
            .add_feature(Some(Geometry::polygon(tiny_sq, vec![])), &[])
            .unwrap();
        layer_a
            .add_feature(Some(Geometry::LineString(line)), &[])
            .unwrap();
        let input_a = memory_store::make_vector_memory_path(&memory_store::put_vector(layer_a));

        let (_out_a, res_a) = run_tool(json!({
            "input": input_a,
            "tolerance": 0.01,
            "snap_tolerance": 1.0
        }));
        let poly_a = to_geo_polygon(res_a.features[0].geometry.as_ref().unwrap());
        let Geometry::LineString(la) = res_a.features[1].geometry.as_ref().unwrap() else {
            panic!("expected linestring");
        };
        let gl_a = GeoLineString::new(la.iter().map(|c| GeoCoord { x: c.x, y: c.y }).collect());
        assert!(
            !poly_a.intersects(&gl_a),
            "snapping caused disjoint line to cross retained polygon: {gl_a:?}"
        );

        // Case B: [0,10]^2 exterior with hole at x=[0.2,2], y=[2,4]; snapping
        // with snap_tolerance=1 would pull the hole's left edge onto x=0.
        let ext = ring(&[(0.0, 0.0), (10.0, 0.0), (10.0, 10.0), (0.0, 10.0)]);
        let hole = ring(&[(0.2, 2.0), (2.0, 2.0), (2.0, 4.0), (0.2, 4.0)]);
        let mut layer_b = Layer::new("snap_hole");
        layer_b
            .add_feature(Some(Geometry::polygon(ext, vec![hole])), &[])
            .unwrap();
        let input_b = memory_store::make_vector_memory_path(&memory_store::put_vector(layer_b));

        let (_out_b, res_b) = run_tool(json!({
            "input": input_b,
            "tolerance": 0.1,
            "snap_tolerance": 1.0
        }));
        let poly_b = to_geo_polygon(res_b.features[0].geometry.as_ref().unwrap());
        assert!(
            poly_b.is_valid(),
            "snapping collapsed hole onto exterior edge: {poly_b:?}"
        );
    }

    #[test]
    fn tolerance_zero_is_a_noop() {
        let input = adjacent_zigzag_coverage();
        let (out, _layer) = run_tool(json!({ "input": input, "tolerance": 0.0 }));
        assert_eq!(
            out.outputs["vertices_before"],
            out.outputs["vertices_after"]
        );
    }

    #[test]
    fn manifest_defaults_preserve_topology_to_true() {
        let manifest = SimplifyFeaturesTool.manifest();
        assert_eq!(
            manifest.defaults.get("preserve_topology"),
            Some(&json!(true))
        );
        assert_eq!(manifest.defaults.get("snap_tolerance"), Some(&json!(0.0)));
    }

    #[test]
    fn validates_parameters() {
        let tool = SimplifyFeaturesTool;
        let check = |v: serde_json::Value| {
            let args: ToolArgs = serde_json::from_value(v).unwrap();
            tool.validate(&args)
        };
        assert!(check(json!({})).is_err());
        assert!(check(json!({ "input": "x.geojson" })).is_err());
        assert!(check(json!({ "input": "x.geojson", "tolerance": -0.1 })).is_err());
        assert!(check(json!({ "input": "x.geojson", "tolerance": 0.0 })).is_ok());
        assert!(check(json!({ "input": "x.geojson", "tolerance": 1.0 })).is_ok());
        assert!(check(json!({
            "input": "x.geojson",
            "tolerance": 1.0,
            "output": { "__wbw_type__": "vector", "path": "out.geojson" }
        }))
        .is_ok());
        assert!(check(json!({
            "input": "x.geojson",
            "tolerance": 1.0,
            "output": 42
        }))
        .is_err());
        assert!(check(json!({
            "input": "x.geojson",
            "tolerance": 1.0,
            "preserve_topology": false,
            "snap_tolerance": 0.01
        }))
        .is_ok());
        assert!(check(json!({
            "input": "x.geojson",
            "tolerance": 1.0,
            "snap_tolerance": -1.0
        }))
        .is_err());
    }
}
