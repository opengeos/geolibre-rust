//! GeoLibre tool: topology-safe feature simplification (Douglas-Peucker).
//!
//! Overrides the bundled `wbtools_oss::SimplifyFeaturesTool` (which ran plain,
//! unconstrained per-feature Douglas-Peucker that opened slivers and gaps along
//! shared polygon boundaries) with a topology-safe default mirroring GRASS GIS
//! `v.generalize method=douglas`.
//!
//! - When `preserve_topology` is `true` (default):
//!   - Polygons and MultiPolygons are simplified together as a planar arc-node
//!     coverage via [`crate::simplify_shared_edges::simplify_polygon_coverage`],
//!     keeping shared boundaries coincident and rejecting any chord that causes
//!     self-intersections, arc crossings, swept-over islands/holes, orientation
//!     flips, or collapsed rings.
//!   - LineStrings and MultiLineStrings are simplified via
//!     [`crate::simplify_shared_edges::simplify_line_network`], preserving shared
//!     junction vertices and preventing self-intersections and crossings.
//!   - Points and MultiPoints pass through unchanged.
//! - When `preserve_topology` is `false`:
//!   - Each feature is simplified independently with standard Douglas-Peucker.

use std::collections::BTreeMap;

use serde_json::{json, Value};
use wbcore::{
    LicenseTier, Tool, ToolArgs, ToolCategory, ToolContext, ToolError, ToolManifest, ToolMetadata,
    ToolParamSpec, ToolRunResult,
};
use wbvector::Geometry;

use crate::simplify_shared_edges::{
    parse_optional_bool, parse_optional_f64, simplify_geometry_unconstrained,
    simplify_line_network, simplify_polygon_coverage, CoverageSimplifyOptions,
};
use crate::vector_common::{load_input_layer, parse_optional_str, write_or_store_layer};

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
                    description: "Douglas-Peucker simplification tolerance in CRS units (>= 0).",
                    required: true,
                },
                ToolParamSpec {
                    name: "preserve_topology",
                    description: "Preserve coverage and ring topology using shared-arc Douglas-Peucker with intersection and area checks (like GRASS v.generalize method=douglas). Default true; set false for unconstrained per-feature Douglas-Peucker.",
                    required: false,
                },
                ToolParamSpec {
                    name: "snap_tolerance",
                    description: "Quantize vertices onto a grid of this size (CRS units) before building topology when preserve_topology is true, so nearly-coincident shared vertices are treated as one. Default 0.",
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

        let (vertices_before, vertices_after, shared_arcs, refined_spans) = if prm.tolerance == 0.0
        {
            let v = count_layer_vertices(&layer);
            (v, v, 0, 0)
        } else if prm.preserve_topology {
            let poly_report = simplify_polygon_coverage(
                &mut layer,
                &CoverageSimplifyOptions {
                    tolerance: prm.tolerance,
                    simplify_boundary: true,
                    snap_tolerance: prm.snap_tolerance,
                },
            );
            let line_report = simplify_line_network(&mut layer, prm.tolerance, prm.snap_tolerance);
            (
                poly_report.vertices_before + line_report.vertices_before,
                poly_report.vertices_after + line_report.vertices_after,
                poly_report.shared_arc_count,
                poly_report.refined_spans + line_report.refined_spans,
            )
        } else {
            let before = count_layer_vertices(&layer);
            for feature in &mut layer.features {
                if let Some(geom) = feature.geometry.as_ref() {
                    feature.geometry = Some(simplify_geometry_unconstrained(geom, prm.tolerance));
                }
            }
            layer.extent = None;
            let after = count_layer_vertices(&layer);
            (before, after, 0, 0)
        };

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
        let out_path = write_or_store_layer(layer, output)?;

        let mut outputs = BTreeMap::new();
        outputs.insert("output".to_string(), json!(out_path));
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
        Area, BooleanOps, Coord as GeoCoord, LineString as GeoLineString, Polygon as GeoPolygon,
        Validation,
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

    /// Build two adjacent polygons with a zig-zag shared border whose vertex
    /// traversal starts at different corners so plain per-feature DP diverges
    /// and creates slivers, whereas topology-safe DP keeps them seamless.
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
        // Left polygon starts at (0, 0) and walks shared top-to-bottom.
        let mut left = vec![(0.0, 0.0), (0.0, 10.0)];
        left.extend(shared.iter().rev().copied());
        // Right polygon starts at (10.7, 4.5) in the middle of the shared edge
        // so unconstrained closed-ring DP anchors differently and tears the edge!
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
        assert!(out.outputs["shared_arc_count"].as_u64().unwrap() >= 1);

        let p0 = to_geo_polygon(layer.features[0].geometry.as_ref().unwrap());
        let p1 = to_geo_polygon(layer.features[1].geometry.as_ref().unwrap());
        assert!(p0.is_valid());
        assert!(p1.is_valid());
        // Zero overlap.
        assert!(p0.intersection(&p1).unsigned_area() < 1e-9);
        // Zero gap: union equals the full 20x10 rectangle (area 200).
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
        // Unconstrained simplification reduces vertices independently.
        assert!(
            out.outputs["vertices_after"].as_u64().unwrap()
                < out.outputs["vertices_before"].as_u64().unwrap()
        );
    }

    #[test]
    fn line_network_preserves_junctions_and_avoids_self_intersection() {
        // A tight hairpin line (would self-intersect if simplified recklessly)
        // plus a tributary meeting it at (5, 5).
        let main_line: Vec<Coord> = vec![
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
        let branch: Vec<Coord> = vec![(5.0, 5.0), (2.5, 7.6), (0.0, 10.0)]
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
        // Junction (5, 5) must survive in both lines!
        for idx in 0..2 {
            let Geometry::LineString(coords) = result.features[idx].geometry.as_ref().unwrap()
            else {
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
