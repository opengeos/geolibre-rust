//! GeoLibre tool: optimized hot spot analysis (Getis-Ord Gi\*).
//!
//! Pure-Rust counterpart of ArcGIS Pro's *Optimized Hot Spot Analysis* (Spatial
//! Statistics). The registry exposes only the raw statistic (whitebox's
//! `getis_ord_gi_star`), which makes the user pre-aggregate incidents, hand-pick a
//! distance band, and read raw z-scores. This tool is the workflow wrapper: it
//! aggregates raw incident points (fishnet grid, flat-topped hexagon grid,
//! user-supplied polygons, or snap-to-weighted-points), auto-selects the analysis
//! distance band, runs Gi\*, and reports a False Discovery Rate-corrected
//! hot/cold-spot bin.
//!
//! With an `analysis_field`, input features are analyzed directly (weighted, no
//! aggregation) while preserving input geometries, original row order (including
//! skipped rows with null statistic fields), and all input attributes, appending
//! `SOURCE_ID`, `GiZScore`, `GiPValue`, `NNeighbors`, and `Gi_Bin`. Without an
//! `analysis_field`, each feature is a unit incident aggregated into cells
//! (defaulting to polygon output for fishnet/hexagon/polygons, or points for
//! snap) carrying `VALUE`, `GiZScore`, `GiPValue`, `NNeighbors`, and `Gi_Bin`
//! (-3..3; +/-1, +/-2, +/-3 = 90/95/99% FDR-significant cold/hot spots, 0 = not
//! significant). Reuses the shared incident/statistics machinery in
//! [`crate::hotspot_common`], as does `optimized_outlier_analysis`.

use std::collections::BTreeMap;

use serde_json::{json, Value};
use wbcore::{
    LicenseTier, Tool, ToolArgs, ToolCategory, ToolContext, ToolError, ToolMetadata, ToolParamSpec,
    ToolRunResult,
};
use wbvector::{FieldDef, FieldType, FieldValue, Geometry, GeometryType, Layer};

use crate::hotspot_common::{
    aggregate_cells, auto_distance_band, default_cell_size, default_cell_size_for_extent,
    extract_points_indexed, fdr_bins, getis_gi_star, parse_aggregation, parse_output_geometry,
    Aggregation, OutputGeometry, Pt,
};
use crate::vector_common::{
    load_input_layer, parse_optional_str, reject_field_collisions, write_or_store_layer,
};

pub struct OptimizedHotSpotAnalysisTool;

impl Tool for OptimizedHotSpotAnalysisTool {
    fn metadata(&self) -> ToolMetadata {
        ToolMetadata {
            id: "optimized_hot_spot_analysis",
            display_name: "Optimized Hot Spot Analysis",
            summary: "Auto-aggregate incidents (fishnet, hexagon, polygons, or snap), auto-select the analysis distance band, run Getis-Ord Gi*, and report an FDR-corrected hot/cold-spot bin (like ArcGIS Optimized Hot Spot Analysis).",
            category: ToolCategory::Vector,
            license_tier: LicenseTier::Open,
            params: vec![
                ToolParamSpec {
                    name: "input",
                    description: "Input feature layer (incident points, or features with an analysis field).",
                    required: true,
                },
                ToolParamSpec {
                    name: "output",
                    description: "Output layer with Gi* results. If omitted, stored in memory.",
                    required: false,
                },
                ToolParamSpec {
                    name: "analysis_field",
                    description: "Numeric field to analyze (weighted, no aggregation, preserving input geometries and attributes). Omit to count incidents.",
                    required: false,
                },
                ToolParamSpec {
                    name: "aggregation",
                    description: "Incident aggregation when no analysis_field: 'fishnet' (square grid; default), 'hexagon' (flat-topped hex grid), 'polygons' (count inside aggregation_polygons), or 'snap' (merge coincident).",
                    required: false,
                },
                ToolParamSpec {
                    name: "aggregation_polygons",
                    description: "Polygon layer whose features define aggregation zones when aggregation='polygons' (or when aggregation is omitted).",
                    required: false,
                },
                ToolParamSpec {
                    name: "bounding_polygons",
                    description: "Optional study-area polygon layer clipping fishnet or hexagon grids so cells outside the study area are excluded.",
                    required: false,
                },
                ToolParamSpec {
                    name: "output_geometry",
                    description: "Output geometry for aggregated incidents: 'polygons' (default for fishnet, hexagon, polygons) or 'points' (default for snap). Ignored when analysis_field is set.",
                    required: false,
                },
                ToolParamSpec {
                    name: "cell_size",
                    description: "Aggregation cell/snap size in CRS units. Default: extent's longer side / 30.",
                    required: false,
                },
                ToolParamSpec {
                    name: "distance_band",
                    description: "Analysis distance band in CRS units. Default: auto-selected by peak clustering intensity.",
                    required: false,
                },
            ],
        }
    }

    fn validate(&self, args: &ToolArgs) -> Result<(), ToolError> {
        require_str(args, "input")?;
        parse_optional_str(args, "output")?;
        let has_field = parse_optional_str(args, "analysis_field")?.is_some();
        let mode = parse_aggregation(args)?;
        parse_output_geometry(args, mode, has_field)?;
        opt_pos(args, "cell_size")?;
        opt_pos(args, "distance_band")?;
        Ok(())
    }

    fn run(&self, args: &ToolArgs, ctx: &ToolContext) -> Result<ToolRunResult, ToolError> {
        let input = require_str(args, "input")?;
        let output = parse_optional_str(args, "output")?;
        let field = parse_optional_str(args, "analysis_field")?.map(String::from);
        let mode = parse_aggregation(args)?;
        let out_geom = parse_output_geometry(args, mode, field.is_some())?;
        let agg_polys_path = parse_optional_str(args, "aggregation_polygons")?;
        let bounding_polys_path = parse_optional_str(args, "bounding_polygons")?;
        let cell_arg = opt_pos(args, "cell_size")?;
        let band_arg = opt_pos(args, "distance_band")?;

        let layer = load_input_layer(input)?;

        if let Some(ref field_name) = field {
            reject_field_collisions(
                &layer,
                &["SOURCE_ID", "GiZScore", "GiPValue", "NNeighbors", "Gi_Bin"],
            )?;
            let (indexed_pts, skipped) = extract_points_indexed(&layer, Some(field_name))?;
            if indexed_pts.len() < 3 {
                return Err(ToolError::Execution(format!(
                    "need at least 3 usable features, got {}",
                    indexed_pts.len()
                )));
            }

            let pts: Vec<Pt> = indexed_pts.iter().map(|(_, p)| *p).collect();
            let cell = cell_arg.unwrap_or_else(|| default_cell_size(&pts));
            let band = band_arg.unwrap_or_else(|| auto_distance_band(&pts));
            ctx.progress.info(&format!(
                "{} usable feature(s) ({} skipped), distance band {band:.4}",
                pts.len(),
                skipped
            ));

            let gi = getis_gi_star(&pts, band);
            let zs: Vec<f64> = gi.iter().map(|r| r.z).collect();
            let ps: Vec<f64> = gi.iter().map(|r| r.p).collect();
            let bins = fdr_bins(&ps, &zs);

            let hot = bins.iter().filter(|&&b| b > 0).count();
            let cold = bins.iter().filter(|&&b| b < 0).count();

            let mut fi_to_k: Vec<Option<usize>> = vec![None; layer.features.len()];
            for (k, &(fi, _)) in indexed_pts.iter().enumerate() {
                fi_to_k[fi] = Some(k);
            }

            let mut out = Layer::new("optimized_hot_spots");
            out.geom_type = layer.geom_type;
            out.crs = layer.crs.clone();
            let input_field_names: Vec<String> = layer
                .schema
                .fields()
                .iter()
                .map(|f| {
                    out.add_field(f.clone());
                    f.name.clone()
                })
                .collect();
            out.add_field(FieldDef::new("SOURCE_ID", FieldType::Integer));
            out.add_field(FieldDef::new("GiZScore", FieldType::Float));
            out.add_field(FieldDef::new("GiPValue", FieldType::Float));
            out.add_field(FieldDef::new("NNeighbors", FieldType::Integer));
            out.add_field(FieldDef::new("Gi_Bin", FieldType::Integer));

            for (fi, feat) in layer.iter().enumerate() {
                let mut attrs: Vec<(&str, FieldValue)> =
                    Vec::with_capacity(input_field_names.len() + 5);
                for (col_idx, name) in input_field_names.iter().enumerate() {
                    let val = feat
                        .attributes
                        .get(col_idx)
                        .cloned()
                        .unwrap_or(FieldValue::Null);
                    attrs.push((name.as_str(), val));
                }
                attrs.push(("SOURCE_ID", FieldValue::Integer(fi as i64)));
                if let Some(k) = fi_to_k[fi] {
                    attrs.push(("GiZScore", FieldValue::Float(gi[k].z)));
                    attrs.push(("GiPValue", FieldValue::Float(gi[k].p)));
                    attrs.push(("NNeighbors", FieldValue::Integer(gi[k].n_neighbors as i64)));
                    attrs.push(("Gi_Bin", FieldValue::Integer(bins[k] as i64)));
                } else {
                    attrs.push(("GiZScore", FieldValue::Null));
                    attrs.push(("GiPValue", FieldValue::Null));
                    attrs.push(("NNeighbors", FieldValue::Null));
                    attrs.push(("Gi_Bin", FieldValue::Null));
                }
                out.add_feature(feat.geometry.clone(), &attrs)
                    .map_err(|e| ToolError::Execution(format!("failed adding feature: {e}")))?;
            }

            let feature_count = out.features.len();
            let out_path = write_or_store_layer(out, output)?;
            let mut outputs = BTreeMap::new();
            outputs.insert("output".to_string(), json!(out_path));
            outputs.insert("feature_count".to_string(), json!(feature_count));
            outputs.insert("skipped".to_string(), json!(skipped));
            outputs.insert("distance_band".to_string(), json!(band));
            outputs.insert("cell_size".to_string(), json!(cell));
            outputs.insert("aggregated".to_string(), json!(false));
            outputs.insert("hot_spots".to_string(), json!(hot));
            outputs.insert("cold_spots".to_string(), json!(cold));
            return Ok(ToolRunResult { outputs });
        }

        // Incident aggregation path (no analysis_field).
        let (raw_indexed, skipped) = extract_points_indexed(&layer, None)?;
        if raw_indexed.len() < 3 {
            return Err(ToolError::Execution(format!(
                "need at least 3 usable features, got {}",
                raw_indexed.len()
            )));
        }
        let raw_pts: Vec<Pt> = raw_indexed.into_iter().map(|(_, p)| p).collect();

        let bounding_layer = match bounding_polys_path {
            Some(p) => Some(load_input_layer(p)?),
            None => None,
        };
        let agg_layer = match agg_polys_path {
            Some(p) => Some(load_input_layer(p)?),
            None => None,
        };

        if mode == Aggregation::Polygons {
            if let Some(ref al) = agg_layer {
                reject_field_collisions(
                    al,
                    &["VALUE", "GiZScore", "GiPValue", "NNeighbors", "Gi_Bin"],
                )?;
            }
        }

        let cell = cell_arg
            .unwrap_or_else(|| default_cell_size_for_extent(&raw_pts, bounding_layer.as_ref()));
        let (cells, cells_outside_study_area) = aggregate_cells(
            &raw_pts,
            mode,
            cell,
            bounding_layer.as_ref(),
            agg_layer.as_ref(),
        )?;
        if cells.len() < 3 {
            return Err(ToolError::Execution(
                "aggregation produced fewer than 3 features; try a smaller cell_size".to_string(),
            ));
        }

        let pts: Vec<Pt> = cells.iter().map(|c| c.pt).collect();
        let band = band_arg.unwrap_or_else(|| auto_distance_band(&pts));
        ctx.progress.info(&format!(
            "{} feature(s) after aggregation, distance band {band:.4}",
            pts.len()
        ));

        let gi = getis_gi_star(&pts, band);
        let zs: Vec<f64> = gi.iter().map(|r| r.z).collect();
        let ps: Vec<f64> = gi.iter().map(|r| r.p).collect();
        let bins = fdr_bins(&ps, &zs);

        let hot = bins.iter().filter(|&&b| b > 0).count();
        let cold = bins.iter().filter(|&&b| b < 0).count();

        let mut out = Layer::new("optimized_hot_spots");
        out.crs = layer
            .crs
            .clone()
            .or_else(|| agg_layer.as_ref().and_then(|l| l.crs.clone()));
        out.geom_type = match out_geom {
            OutputGeometry::Points => Some(GeometryType::Point),
            OutputGeometry::Polygons => match mode {
                Aggregation::Polygons => agg_layer
                    .as_ref()
                    .and_then(|l| l.geom_type)
                    .or(Some(GeometryType::Polygon)),
                _ => Some(GeometryType::Polygon),
            },
        };

        let agg_field_names: Vec<String> = if mode == Aggregation::Polygons {
            if let Some(ref al) = agg_layer {
                al.schema
                    .fields()
                    .iter()
                    .map(|f| {
                        out.add_field(f.clone());
                        f.name.clone()
                    })
                    .collect()
            } else {
                Vec::new()
            }
        } else {
            Vec::new()
        };

        out.add_field(FieldDef::new("VALUE", FieldType::Float));
        out.add_field(FieldDef::new("GiZScore", FieldType::Float));
        out.add_field(FieldDef::new("GiPValue", FieldType::Float));
        out.add_field(FieldDef::new("NNeighbors", FieldType::Integer));
        out.add_field(FieldDef::new("Gi_Bin", FieldType::Integer));

        for (k, cell_rec) in cells.iter().enumerate() {
            let geom = match out_geom {
                OutputGeometry::Polygons => cell_rec.polygon.clone(),
                OutputGeometry::Points => Some(Geometry::point(cell_rec.pt.x, cell_rec.pt.y)),
            };
            let mut attrs: Vec<(&str, FieldValue)> = Vec::with_capacity(agg_field_names.len() + 5);
            if mode == Aggregation::Polygons {
                if let (Some(ref al), Some(src_idx)) = (&agg_layer, cell_rec.source_idx) {
                    let src_feat = &al.features[src_idx];
                    for (col_idx, name) in agg_field_names.iter().enumerate() {
                        let val = src_feat
                            .attributes
                            .get(col_idx)
                            .cloned()
                            .unwrap_or(FieldValue::Null);
                        attrs.push((name.as_str(), val));
                    }
                }
            }
            attrs.push(("VALUE", FieldValue::Float(cell_rec.pt.val)));
            attrs.push(("GiZScore", FieldValue::Float(gi[k].z)));
            attrs.push(("GiPValue", FieldValue::Float(gi[k].p)));
            attrs.push(("NNeighbors", FieldValue::Integer(gi[k].n_neighbors as i64)));
            attrs.push(("Gi_Bin", FieldValue::Integer(bins[k] as i64)));

            out.add_feature(geom, &attrs)
                .map_err(|e| ToolError::Execution(format!("failed adding feature: {e}")))?;
        }

        let feature_count = out.features.len();
        let out_path = write_or_store_layer(out, output)?;
        let mut outputs = BTreeMap::new();
        outputs.insert("output".to_string(), json!(out_path));
        outputs.insert("feature_count".to_string(), json!(feature_count));
        outputs.insert("skipped".to_string(), json!(skipped));
        outputs.insert("distance_band".to_string(), json!(band));
        outputs.insert("cell_size".to_string(), json!(cell));
        outputs.insert("aggregated".to_string(), json!(true));
        outputs.insert(
            "cells_outside_study_area".to_string(),
            json!(cells_outside_study_area),
        );
        outputs.insert("hot_spots".to_string(), json!(hot));
        outputs.insert("cold_spots".to_string(), json!(cold));
        Ok(ToolRunResult { outputs })
    }
}

fn require_str<'a>(args: &'a ToolArgs, key: &str) -> Result<&'a str, ToolError> {
    args.get(key)
        .and_then(Value::as_str)
        .map(str::trim)
        .filter(|s| !s.is_empty())
        .ok_or_else(|| ToolError::Validation(format!("missing required string parameter '{key}'")))
}

fn opt_pos(args: &ToolArgs, key: &str) -> Result<Option<f64>, ToolError> {
    match args.get(key) {
        None | Some(Value::Null) => Ok(None),
        Some(Value::String(s)) if s.trim().is_empty() => Ok(None),
        Some(Value::Number(n)) => check_pos(n.as_f64(), key),
        Some(Value::String(s)) => check_pos(s.trim().parse::<f64>().ok(), key),
        Some(_) => Err(ToolError::Validation(format!(
            "parameter '{key}' must be a number"
        ))),
    }
}

fn check_pos(v: Option<f64>, key: &str) -> Result<Option<f64>, ToolError> {
    match v {
        Some(x) if x.is_finite() && x > 0.0 => Ok(Some(x)),
        Some(_) => Err(ToolError::Validation(format!(
            "parameter '{key}' must be a positive number"
        ))),
        None => Err(ToolError::Validation(format!(
            "parameter '{key}' must be a number"
        ))),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::hotspot_common::geometry_centroid;
    use crate::vector_common::geometry_contains_point;
    use wbcore::{AllowAllCapabilities, ProgressSink};
    use wbvector::{memory_store, Coord, Layer};

    struct NullProgress;
    impl ProgressSink for NullProgress {}

    fn ctx() -> ToolContext<'static> {
        ToolContext {
            progress: &NullProgress,
            capabilities: &AllowAllCapabilities,
        }
    }

    /// A point layer of incidents (no attributes).
    fn point_layer(pts: &[(f64, f64)]) -> String {
        let mut l = Layer::new("inc")
            .with_geom_type(GeometryType::Point)
            .with_crs_epsg(3857);
        for (x, y) in pts {
            l.add_feature(Some(Geometry::Point(Coord::xy(*x, *y))), &[])
                .unwrap();
        }
        let id = memory_store::put_vector(l);
        memory_store::make_vector_memory_path(&id)
    }

    fn store_layer(l: Layer) -> String {
        let id = memory_store::put_vector(l);
        memory_store::make_vector_memory_path(&id)
    }

    fn run(args: serde_json::Value) -> (ToolRunResult, Layer) {
        let args: ToolArgs = serde_json::from_value(args).unwrap();
        let out = OptimizedHotSpotAnalysisTool.run(&args, &ctx()).unwrap();
        let l = load_input_layer(out.outputs["output"].as_str().unwrap()).unwrap();
        (out, l)
    }

    /// L-shaped town `(0..3000, 0..1000) U (0..1000, 1000..3000)` shifted by `(500000, 7000000)`.
    fn l_town_geometry() -> Geometry {
        let ox = 500_000.0;
        let oy = 7_000_000.0;
        Geometry::polygon(
            vec![
                Coord::xy(ox, oy),
                Coord::xy(ox + 3000.0, oy),
                Coord::xy(ox + 3000.0, oy + 1000.0),
                Coord::xy(ox + 1000.0, oy + 1000.0),
                Coord::xy(ox + 1000.0, oy + 3000.0),
                Coord::xy(ox, oy + 3000.0),
            ],
            vec![],
        )
    }

    fn l_town_layer() -> String {
        let mut l = Layer::new("town")
            .with_geom_type(GeometryType::Polygon)
            .with_crs_epsg(32633);
        l.add_feature(Some(l_town_geometry()), &[]).unwrap();
        store_layer(l)
    }

    /// 150 deterministic incidents distributed across the L-shaped town (spanning the full extent).
    fn l_town_incidents() -> Vec<(f64, f64)> {
        let ox = 500_000.0;
        let oy = 7_000_000.0;
        let mut pts = Vec::with_capacity(150);
        // Anchor near extreme corners of the L so extent without bounding_polygons is 3000x3000.
        pts.push((ox + 10.0, oy + 10.0));
        pts.push((ox + 2990.0, oy + 10.0));
        pts.push((ox + 10.0, oy + 2990.0));
        // Deterministic LCG scatter inside the L (lower bar + upper-left bar).
        let mut state: u64 = 0x5EED_1234_5678_9ABC;
        let mut next_u = || -> f64 {
            state = state
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            ((state >> 11) as f64) / ((1u64 << 53) as f64)
        };
        while pts.len() < 150 {
            let ux = next_u() * 3000.0;
            let uy = next_u() * 3000.0;
            if uy < 1000.0 || ux < 1000.0 {
                pts.push((ox + ux, oy + uy));
            }
        }
        pts
    }

    /// A dense cluster of incidents against a sparse background yields a positive
    /// Gi* hot-spot bin somewhere.
    #[test]
    fn detects_hot_cluster() {
        let mut pts = Vec::new();
        // Dense 6x6 cluster near the origin.
        for i in 0..6 {
            for j in 0..6 {
                pts.push((i as f64 * 0.5, j as f64 * 0.5));
            }
        }
        // Sparse scatter far away.
        for k in 0..6 {
            pts.push((100.0 + k as f64 * 10.0, 100.0 + k as f64 * 10.0));
        }
        let (out, l) = run(json!({ "input": point_layer(&pts), "aggregation": "fishnet" }));
        assert!(
            out.outputs["hot_spots"].as_i64().unwrap() > 0,
            "expected at least one hot-spot cell"
        );
        // Output carries the result fields.
        for f in ["VALUE", "GiZScore", "GiPValue", "NNeighbors", "Gi_Bin"] {
            assert!(l.schema.field_index(f).is_some(), "missing field {f}");
        }
        // Default output geometry for fishnet is polygons.
        assert_eq!(l.geom_type, Some(GeometryType::Polygon));
        assert!(matches!(
            l.features[0].geometry,
            Some(Geometry::Polygon { .. })
        ));
    }

    /// distance_band and cell_size overrides are honoured and reported.
    #[test]
    fn honours_overrides() {
        let pts: Vec<(f64, f64)> = (0..20).map(|i| (i as f64, (i % 3) as f64)).collect();
        let (out, _l) = run(json!({
            "input": point_layer(&pts),
            "cell_size": 2.0, "distance_band": 5.0,
        }));
        assert_eq!(out.outputs["cell_size"].as_f64().unwrap(), 2.0);
        assert_eq!(out.outputs["distance_band"].as_f64().unwrap(), 5.0);
    }

    /// #694: Fishnet on an L-shaped town without bounding_polygons creates 144 cells
    /// (with empty outside cells becoming cold spots); with bounding_polygons it clips
    /// to 80 polygon cells inside the town and reports 64 cells_outside_study_area.
    #[test]
    fn l_shaped_town_fishnet_with_bounding_polygons() {
        let pts = l_town_incidents();
        let inc_path = point_layer(&pts);
        let town_path = l_town_layer();
        let town_geom = l_town_geometry();

        // Without bounding_polygons: 12x12 = 144 cells, outside empty notch creates cold spots.
        let (out_unclipped, l_unclipped) = run(json!({
            "input": inc_path,
            "aggregation": "fishnet",
            "cell_size": 250.0,
        }));
        assert_eq!(
            out_unclipped.outputs["feature_count"].as_u64().unwrap(),
            144
        );
        assert_eq!(
            out_unclipped.outputs["cells_outside_study_area"]
                .as_u64()
                .unwrap(),
            0
        );
        assert!(
            out_unclipped.outputs["cold_spots"].as_i64().unwrap() > 0,
            "expected empty cells outside L-shaped town to create cold spots"
        );
        assert_eq!(l_unclipped.features.len(), 144);

        // With bounding_polygons: clipped to 80 inside cells, 64 excluded.
        let (out_clipped, l_clipped) = run(json!({
            "input": inc_path,
            "aggregation": "fishnet",
            "cell_size": 250.0,
            "bounding_polygons": town_path,
        }));
        assert_eq!(out_clipped.outputs["feature_count"].as_u64().unwrap(), 80);
        assert_eq!(
            out_clipped.outputs["cells_outside_study_area"]
                .as_u64()
                .unwrap(),
            64
        );
        assert_eq!(l_clipped.features.len(), 80);
        assert_eq!(l_clipped.geom_type, Some(GeometryType::Polygon));

        let mut total_incidents = 0.0;
        let val_idx = l_clipped.schema.field_index("VALUE").unwrap();
        for feat in l_clipped.iter() {
            let geom = feat.geometry.as_ref().expect("polygon geometry");
            assert!(
                matches!(geom, Geometry::Polygon { .. }),
                "expected Polygon geometry"
            );
            let (cx, cy) = geometry_centroid(geom).expect("centroid");
            assert!(
                geometry_contains_point(&town_geom, cx, cy),
                "cell centroid ({cx}, {cy}) must be inside L-shaped town"
            );
            total_incidents += feat.attributes[val_idx].as_f64().unwrap();
        }
        assert!(
            (total_incidents - 150.0).abs() < 1e-9,
            "expected all 150 incidents accounted for, got {total_incidents}"
        );
    }

    /// #694: Flat-topped hexagon grid with bounding_polygons produces 6-vertex
    /// hexagons with opposite flat edge distance == cell_size, all centered inside
    /// the town, and supports output_geometry='points'.
    #[test]
    fn l_shaped_town_hexagon_with_bounding_polygons() {
        let pts = l_town_incidents();
        let inc_path = point_layer(&pts);
        let town_path = l_town_layer();
        let town_geom = l_town_geometry();

        let (out_hex, l_hex) = run(json!({
            "input": inc_path,
            "aggregation": "hexagon",
            "cell_size": 250.0,
            "bounding_polygons": town_path,
        }));
        assert!(out_hex.outputs["feature_count"].as_u64().unwrap() > 10);
        assert!(
            out_hex.outputs["cells_outside_study_area"]
                .as_u64()
                .unwrap()
                > 0
        );
        assert_eq!(l_hex.geom_type, Some(GeometryType::Polygon));

        for feat in l_hex.iter() {
            let geom = feat.geometry.as_ref().expect("hexagon geometry");
            let Geometry::Polygon {
                exterior,
                interiors,
            } = geom
            else {
                panic!("expected Polygon geometry for hexagon");
            };
            assert!(interiors.is_empty());
            let coords = exterior.coords();
            let distinct = if coords.len() >= 2 && coords.first() == coords.last() {
                &coords[..coords.len() - 1]
            } else {
                coords
            };
            assert_eq!(distinct.len(), 6, "hexagon must have 6 distinct vertices");

            // Check opposite flat edges distance (top flat edge v1-v2 vs bottom flat edge v4-v5).
            let mut min_y = f64::INFINITY;
            let mut max_y = f64::NEG_INFINITY;
            for c in distinct {
                min_y = min_y.min(c.y);
                max_y = max_y.max(c.y);
            }
            let flat_dist = max_y - min_y;
            assert!(
                (flat_dist - 250.0).abs() < 1e-9,
                "expected opposite flat edge distance 250.0, got {flat_dist}"
            );

            // Check flat top & bottom edges (two vertices share max_y and two share min_y).
            let top_count = distinct
                .iter()
                .filter(|c| (c.y - max_y).abs() < 1e-9)
                .count();
            let bot_count = distinct
                .iter()
                .filter(|c| (c.y - min_y).abs() < 1e-9)
                .count();
            assert_eq!(top_count, 2, "flat-topped hexagon must have 2 top vertices");
            assert_eq!(
                bot_count, 2,
                "flat-topped hexagon must have 2 bottom vertices"
            );

            let (cx, cy) = geometry_centroid(geom).unwrap();
            assert!(
                geometry_contains_point(&town_geom, cx, cy),
                "hex center ({cx}, {cy}) must be inside L-shaped town"
            );
        }

        // output_geometry = "points" writes Point geometries with identical feature count.
        let (out_pts, l_pts) = run(json!({
            "input": inc_path,
            "aggregation": "hexagon",
            "cell_size": 250.0,
            "bounding_polygons": town_path,
            "output_geometry": "points",
        }));
        assert_eq!(
            out_pts.outputs["feature_count"],
            out_hex.outputs["feature_count"]
        );
        assert_eq!(l_pts.geom_type, Some(GeometryType::Point));
        for feat in l_pts.iter() {
            assert!(matches!(feat.geometry, Some(Geometry::Point(_))));
        }
    }

    /// #694: aggregation='polygons' counts incidents inside custom zones, preserves
    /// polygon attributes and geometries, and supports output_geometry='points'.
    #[test]
    fn aggregation_polygons_preserves_zones_and_counts() {
        let mut zones = Layer::new("zones")
            .with_geom_type(GeometryType::Polygon)
            .with_crs_epsg(3857);
        zones.add_field(FieldDef::new("zone_name", FieldType::Text));
        let specs = [
            ("north_west", 0.0, 10.0, 10.0, 20.0),
            ("north_east", 10.0, 10.0, 20.0, 20.0),
            ("south_west", 0.0, 0.0, 10.0, 10.0),
            ("south_east", 10.0, 0.0, 20.0, 10.0),
        ];
        for (name, x0, y0, x1, y1) in specs {
            let g = Geometry::polygon(
                vec![
                    Coord::xy(x0, y0),
                    Coord::xy(x1, y0),
                    Coord::xy(x1, y1),
                    Coord::xy(x0, y1),
                ],
                vec![],
            );
            zones
                .add_feature(Some(g), &[("zone_name", name.to_string().into())])
                .unwrap();
        }
        let zones_path = store_layer(zones);

        // 5 incidents in north_west, 2 in north_east, 0 in south_west, 1 in south_east, 1 outside.
        let incidents = vec![
            (2.0, 12.0),
            (3.0, 13.0),
            (4.0, 14.0),
            (5.0, 15.0),
            (6.0, 16.0),
            (12.0, 12.0),
            (14.0, 14.0),
            (15.0, 5.0),
            (50.0, 50.0), // outside all zones
        ];
        let inc_path = point_layer(&incidents);

        // Omitting 'aggregation' defaults to 'polygons' when aggregation_polygons is set.
        let (out, l) = run(json!({
            "input": inc_path,
            "aggregation_polygons": zones_path,
        }));
        assert_eq!(out.outputs["feature_count"].as_u64().unwrap(), 4);
        assert_eq!(l.geom_type, Some(GeometryType::Polygon));
        let name_idx = l.schema.field_index("zone_name").unwrap();
        let val_idx = l.schema.field_index("VALUE").unwrap();
        let expected = [
            ("north_west", 5.0),
            ("north_east", 2.0),
            ("south_west", 0.0),
            ("south_east", 1.0),
        ];
        for (i, (want_name, want_count)) in expected.iter().enumerate() {
            let feat = &l.features[i];
            assert!(matches!(feat.geometry, Some(Geometry::Polygon { .. })));
            assert_eq!(feat.attributes[name_idx].as_str(), Some(*want_name));
            assert_eq!(feat.attributes[val_idx].as_f64(), Some(*want_count));
        }

        // output_geometry = "points" outputs polygon centroids while preserving zone_name.
        let (_out_p, l_p) = run(json!({
            "input": inc_path,
            "aggregation": "polygons",
            "aggregation_polygons": zones_path,
            "output_geometry": "points",
        }));
        assert_eq!(l_p.geom_type, Some(GeometryType::Point));
        let name_idx_p = l_p.schema.field_index("zone_name").unwrap();
        let expected_centroids = [(5.0, 15.0), (15.0, 15.0), (5.0, 5.0), (15.0, 5.0)];
        for (i, (wx, wy)) in expected_centroids.iter().enumerate() {
            let feat = &l_p.features[i];
            assert_eq!(feat.attributes[name_idx_p].as_str(), Some(expected[i].0));
            let Some(Geometry::Point(c)) = feat.geometry.as_ref() else {
                panic!("expected Point geometry");
            };
            assert!((c.x - wx).abs() < 1e-9 && (c.y - wy).abs() < 1e-9);
        }
    }

    /// #697: 200-point analysis_field with null at row 3 preserves all 200 rows,
    /// attributes, and exact order; skipped row gets null Gi* fields; non-skipped
    /// rows match direct getis_gi_star to 1e-12.
    #[test]
    fn analysis_field_preserves_rows_attributes_and_handles_nulls() {
        let mut l = Layer::new("pts")
            .with_geom_type(GeometryType::Point)
            .with_crs_epsg(3857);
        l.add_field(FieldDef::new("id", FieldType::Integer));
        l.add_field(FieldDef::new("name", FieldType::Text));
        l.add_field(FieldDef::new("v", FieldType::Float));

        let mut valid_pts = Vec::with_capacity(199);
        for i in 0..200usize {
            let x = (i % 20) as f64 * 100_000.0;
            let y = (i / 20) as f64 * 100_000.0;
            let name = format!("p{i:03}");
            let val = if i == 3 {
                FieldValue::Null
            } else {
                let v = if i % 20 < 5 && i / 20 < 4 {
                    100.0 + (i as f64)
                } else {
                    10.0 + ((i * 7) % 13) as f64
                };
                valid_pts.push(Pt { x, y, val: v });
                FieldValue::Float(v)
            };
            l.add_feature(
                Some(Geometry::point(x, y)),
                &[
                    ("id", FieldValue::Integer(i as i64)),
                    ("name", FieldValue::Text(name)),
                    ("v", val),
                ],
            )
            .unwrap();
        }
        let path = store_layer(l);

        let band = 600_000.0;
        let (out, res) = run(json!({
            "input": path,
            "analysis_field": "v",
            "distance_band": band,
        }));
        assert_eq!(out.outputs["feature_count"].as_u64().unwrap(), 200);
        assert_eq!(out.outputs["skipped"].as_u64().unwrap(), 1);
        assert!(!out.outputs["aggregated"].as_bool().unwrap());
        assert_eq!(res.features.len(), 200);

        let id_i = res.schema.field_index("id").unwrap();
        let name_i = res.schema.field_index("name").unwrap();
        let sid_i = res.schema.field_index("SOURCE_ID").unwrap();
        let z_i = res.schema.field_index("GiZScore").unwrap();
        let p_i = res.schema.field_index("GiPValue").unwrap();
        let n_i = res.schema.field_index("NNeighbors").unwrap();
        let bin_i = res.schema.field_index("Gi_Bin").unwrap();

        // Row 3 (skipped null).
        let f3 = &res.features[3];
        assert_eq!(f3.attributes[id_i], FieldValue::Integer(3));
        assert_eq!(f3.attributes[name_i], FieldValue::Text("p003".to_string()));
        assert_eq!(f3.attributes[sid_i], FieldValue::Integer(3));
        assert_eq!(f3.attributes[z_i], FieldValue::Null);
        assert_eq!(f3.attributes[p_i], FieldValue::Null);
        assert_eq!(f3.attributes[n_i], FieldValue::Null);
        assert_eq!(f3.attributes[bin_i], FieldValue::Null);

        // Row 4 (valid).
        let f4 = &res.features[4];
        assert_eq!(f4.attributes[id_i], FieldValue::Integer(4));
        assert_eq!(f4.attributes[name_i], FieldValue::Text("p004".to_string()));
        assert_eq!(f4.attributes[sid_i], FieldValue::Integer(4));
        assert!(f4.attributes[z_i].as_f64().is_some());
        assert!(f4.attributes[p_i].as_f64().is_some());
        assert!(f4.attributes[n_i].as_i64().unwrap() >= 1);
        assert!(f4.attributes[bin_i].as_i64().is_some());

        // Compare every non-skipped feature against direct getis_gi_star on the 199 valid points.
        let direct = getis_gi_star(&valid_pts, band);
        let mut vk = 0usize;
        for (i, feat) in res.iter().enumerate() {
            assert_eq!(feat.attributes[id_i], FieldValue::Integer(i as i64));
            assert_eq!(
                feat.attributes[name_i],
                FieldValue::Text(format!("p{i:03}"))
            );
            assert_eq!(feat.attributes[sid_i], FieldValue::Integer(i as i64));
            if i == 3 {
                continue;
            }
            let got_z = feat.attributes[z_i].as_f64().unwrap();
            let got_p = feat.attributes[p_i].as_f64().unwrap();
            let got_n = feat.attributes[n_i].as_i64().unwrap() as usize;
            assert!(
                (got_z - direct[vk].z).abs() < 1e-12,
                "row {i}: z={got_z} != direct {}",
                direct[vk].z
            );
            assert!(
                (got_p - direct[vk].p).abs() < 1e-12,
                "row {i}: p={got_p} != direct {}",
                direct[vk].p
            );
            assert_eq!(got_n, direct[vk].n_neighbors);
            vk += 1;
        }
        assert_eq!(vk, 199);
    }

    /// #697: 12-polygon analysis_field input (alternating rectangles and L-shapes)
    /// keeps all 12 Polygon geometries intact, preserves attributes, sets SOURCE_ID 0..11,
    /// NNeighbors >= 1, and computes Gi* from area-weighted centroids.
    #[test]
    fn analysis_field_preserves_polygon_geometries_and_uses_area_centroids() {
        let mut l = Layer::new("polys")
            .with_geom_type(GeometryType::Polygon)
            .with_crs_epsg(3857);
        l.add_field(FieldDef::new("poly_name", FieldType::Text));
        l.add_field(FieldDef::new("rate", FieldType::Float));

        let mut expected_geoms = Vec::with_capacity(12);
        let mut expected_pts = Vec::with_capacity(12);
        for i in 0..12usize {
            let ox = (i % 4) as f64 * 100.0;
            let oy = (i / 4) as f64 * 100.0;
            let geom = if i % 2 == 0 {
                // Rectangle
                Geometry::polygon(
                    vec![
                        Coord::xy(ox, oy),
                        Coord::xy(ox + 80.0, oy),
                        Coord::xy(ox + 80.0, oy + 80.0),
                        Coord::xy(ox, oy + 80.0),
                    ],
                    vec![],
                )
            } else {
                // L-shape (area-weighted centroid differs from vertex mean!)
                Geometry::polygon(
                    vec![
                        Coord::xy(ox, oy),
                        Coord::xy(ox + 80.0, oy),
                        Coord::xy(ox + 80.0, oy + 40.0),
                        Coord::xy(ox + 40.0, oy + 40.0),
                        Coord::xy(ox + 40.0, oy + 80.0),
                        Coord::xy(ox, oy + 80.0),
                    ],
                    vec![],
                )
            };
            let (cx, cy) = geometry_centroid(&geom).unwrap();
            let rate = if i < 4 {
                90.0 + i as f64
            } else {
                10.0 + i as f64
            };
            expected_geoms.push(geom.clone());
            expected_pts.push(Pt {
                x: cx,
                y: cy,
                val: rate,
            });
            l.add_feature(
                Some(geom),
                &[
                    ("poly_name", FieldValue::Text(format!("poly_{i}"))),
                    ("rate", FieldValue::Float(rate)),
                ],
            )
            .unwrap();
        }
        let path = store_layer(l);

        let band = 150.0;
        let (out, res) = run(json!({
            "input": path,
            "analysis_field": "rate",
            "distance_band": band,
        }));
        assert_eq!(out.outputs["feature_count"].as_u64().unwrap(), 12);
        assert_eq!(res.geom_type, Some(GeometryType::Polygon));
        assert_eq!(res.features.len(), 12);

        let direct = getis_gi_star(&expected_pts, band);
        let name_i = res.schema.field_index("poly_name").unwrap();
        let sid_i = res.schema.field_index("SOURCE_ID").unwrap();
        let z_i = res.schema.field_index("GiZScore").unwrap();
        let n_i = res.schema.field_index("NNeighbors").unwrap();

        for (i, feat) in res.iter().enumerate() {
            assert_eq!(feat.geometry.as_ref(), Some(&expected_geoms[i]));
            assert_eq!(
                feat.attributes[name_i],
                FieldValue::Text(format!("poly_{i}"))
            );
            assert_eq!(feat.attributes[sid_i], FieldValue::Integer(i as i64));
            assert!(feat.attributes[n_i].as_i64().unwrap() >= 1);
            let got_z = feat.attributes[z_i].as_f64().unwrap();
            assert!((got_z - direct[i].z).abs() < 1e-12);
        }
    }

    #[test]
    fn rejects_field_collision_on_analysis_field() {
        let mut l = Layer::new("clash").with_geom_type(GeometryType::Point);
        l.add_field(FieldDef::new("v", FieldType::Float));
        l.add_field(FieldDef::new("GiZScore", FieldType::Float));
        for i in 0..4 {
            l.add_feature(
                Some(Geometry::point(i as f64, 0.0)),
                &[("v", (i as f64).into()), ("GiZScore", 0.0.into())],
            )
            .unwrap();
        }
        let args: ToolArgs = serde_json::from_value(json!({
            "input": store_layer(l),
            "analysis_field": "v",
        }))
        .unwrap();
        let err = OptimizedHotSpotAnalysisTool.run(&args, &ctx()).unwrap_err();
        assert!(matches!(err, ToolError::Validation(_)));
    }

    #[test]
    fn rejects_bad_params() {
        let bad = |v: serde_json::Value| {
            let args: ToolArgs = serde_json::from_value(v).unwrap();
            OptimizedHotSpotAnalysisTool.validate(&args)
        };
        assert!(bad(json!({})).is_err());
        assert!(bad(json!({ "input": "a.geojson", "aggregation": "kmeans" })).is_err());
        assert!(bad(json!({ "input": "a.geojson", "distance_band": -1 })).is_err());
        assert!(bad(json!({ "input": "a.geojson", "aggregation": "snap" })).is_ok());
        assert!(bad(json!({ "input": "a.geojson", "aggregation": "hexagon" })).is_ok());
        // polygons requires aggregation_polygons
        assert!(bad(json!({ "input": "a.geojson", "aggregation": "polygons" })).is_err());
        assert!(bad(json!({
            "input": "a.geojson",
            "aggregation": "polygons",
            "aggregation_polygons": "z.geojson"
        }))
        .is_ok());
        // aggregation_polygons cannot pair with fishnet, hexagon, or snap
        assert!(bad(json!({
            "input": "a.geojson",
            "aggregation": "fishnet",
            "aggregation_polygons": "z.geojson"
        }))
        .is_err());
        assert!(bad(json!({
            "input": "a.geojson",
            "aggregation": "hexagon",
            "aggregation_polygons": "z.geojson"
        }))
        .is_err());
        assert!(bad(json!({
            "input": "a.geojson",
            "aggregation": "snap",
            "aggregation_polygons": "z.geojson"
        }))
        .is_err());
        // bounding_polygons cannot pair with snap or polygons
        assert!(bad(json!({
            "input": "a.geojson",
            "aggregation": "snap",
            "bounding_polygons": "b.geojson"
        }))
        .is_err());
        assert!(bad(json!({
            "input": "a.geojson",
            "aggregation": "polygons",
            "aggregation_polygons": "z.geojson",
            "bounding_polygons": "b.geojson"
        }))
        .is_err());
        assert!(bad(json!({
            "input": "a.geojson",
            "aggregation": "fishnet",
            "bounding_polygons": "b.geojson"
        }))
        .is_ok());
        assert!(bad(json!({
            "input": "a.geojson",
            "aggregation": "hexagon",
            "bounding_polygons": "b.geojson"
        }))
        .is_ok());
        // analysis_field cannot pair with aggregation_polygons or bounding_polygons
        assert!(bad(json!({
            "input": "a.geojson",
            "analysis_field": "v",
            "bounding_polygons": "b.geojson"
        }))
        .is_err());
        assert!(bad(json!({
            "input": "a.geojson",
            "analysis_field": "v",
            "aggregation_polygons": "z.geojson"
        }))
        .is_err());
        // output_geometry validation
        assert!(bad(json!({ "input": "a.geojson", "output_geometry": "lines" })).is_err());
        assert!(bad(json!({
            "input": "a.geojson",
            "aggregation": "snap",
            "output_geometry": "polygons"
        }))
        .is_err());
        assert!(bad(json!({
            "input": "a.geojson",
            "aggregation": "snap",
            "output_geometry": "points"
        }))
        .is_ok());
        assert!(bad(json!({
            "input": "a.geojson",
            "analysis_field": "v",
            "output_geometry": "lines"
        }))
        .is_err());
    }
}
