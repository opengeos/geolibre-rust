//! GeoLibre tool: optimized outlier analysis (Anselin Local Moran's I).
//!
//! Pure-Rust counterpart of ArcGIS Pro's *Optimized Outlier Analysis* (Spatial
//! Statistics). It is the Local Moran companion to `optimized_hot_spot_analysis`:
//! aggregate raw incidents (fishnet, flat-topped hexagon, user-supplied polygons,
//! or snap), auto-select the analysis distance band, run Anselin Local Moran's I,
//! and report False Discovery Rate-corrected cluster/outlier types (HH, LL, HL,
//! LH).
//!
//! The registry exposes the raw `local_morans_i_lisa` (whitebox) but no optimized
//! wrapper, and its two existing outlier tools solve different problems:
//! `local_outlier_analysis` (#164) is the *space-time* Local Moran on a
//! space-time cube, and `spatial_outlier_detection` (#159) is a Local Outlier
//! Factor (density) score. Neither is the non-temporal Anselin Local Moran with
//! automatic aggregation, band selection, and FDR correction.
//!
//! With an `analysis_field`, input features are analyzed directly while preserving
//! input geometries, original row order (including skipped rows with null
//! statistic fields), and all input attributes, appending `SOURCE_ID`, `VALUE`,
//! `LMiIndex`, `LMiZScore`, `LMiPValue`, `NNeighbors`, and `COType` (HH/LL/HL/LH
//! or empty when not FDR-significant). Without an `analysis_field`, incidents are
//! aggregated (defaulting to polygon output for fishnet/hexagon/polygons, or
//! points for snap). Shares [`crate::hotspot_common`].

use std::collections::BTreeMap;

use serde_json::{json, Value};
use wbcore::{
    LicenseTier, Tool, ToolArgs, ToolCategory, ToolContext, ToolError, ToolMetadata, ToolParamSpec,
    ToolRunResult,
};
use wbvector::{FieldDef, FieldType, FieldValue, Geometry, GeometryType, Layer};

use crate::hotspot_common::{
    aggregate_cells, auto_distance_band, bh_significant, default_cell_size,
    default_cell_size_for_extent, extract_points_indexed, local_moran, parse_aggregation,
    parse_output_geometry, Aggregation, OutputGeometry, Pt,
};
use crate::vector_common::{
    load_input_layer, parse_optional_str, reject_field_collisions, write_or_store_layer,
};

pub struct OptimizedOutlierAnalysisTool;

impl Tool for OptimizedOutlierAnalysisTool {
    fn metadata(&self) -> ToolMetadata {
        ToolMetadata {
            id: "optimized_outlier_analysis",
            display_name: "Optimized Outlier Analysis",
            summary: "Auto-aggregate incidents (fishnet, hexagon, polygons, or snap), auto-select the analysis distance band, run Anselin Local Moran's I, and report FDR-corrected cluster/outlier types (HH/LL/HL/LH) like ArcGIS Optimized Outlier Analysis.",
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
                    description: "Output layer with Local Moran results. If omitted, stored in memory.",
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
                ToolParamSpec {
                    name: "fdr_alpha",
                    description: "False Discovery Rate level for COType significance (default 0.05).",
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
        parse_alpha(args)?;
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
        let alpha = parse_alpha(args)?;

        let layer = load_input_layer(input)?;

        if let Some(ref field_name) = field {
            reject_field_collisions(
                &layer,
                &[
                    "SOURCE_ID",
                    "VALUE",
                    "LMiIndex",
                    "LMiZScore",
                    "LMiPValue",
                    "NNeighbors",
                    "COType",
                ],
            )?;
            let (indexed_pts, skipped) = extract_points_indexed(&layer, Some(field_name))?;
            if indexed_pts.len() < 4 {
                return Err(ToolError::Execution(format!(
                    "need at least 4 usable features, got {}",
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

            let lm = local_moran(&pts, band);
            let ps: Vec<f64> = lm.iter().map(|r| r.p).collect();
            let sig = bh_significant(&ps, alpha);

            let mut counts: BTreeMap<&'static str, usize> = BTreeMap::new();
            let cotypes: Vec<&'static str> = lm
                .iter()
                .enumerate()
                .map(|(k, r)| classify_cotype(r.z, r.high, sig[k], &mut counts))
                .collect();

            let mut fi_to_k: Vec<Option<usize>> = vec![None; layer.features.len()];
            for (k, &(fi, _)) in indexed_pts.iter().enumerate() {
                fi_to_k[fi] = Some(k);
            }

            let mut out = Layer::new("optimized_outliers");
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
            out.add_field(FieldDef::new("VALUE", FieldType::Float));
            out.add_field(FieldDef::new("LMiIndex", FieldType::Float));
            out.add_field(FieldDef::new("LMiZScore", FieldType::Float));
            out.add_field(FieldDef::new("LMiPValue", FieldType::Float));
            out.add_field(FieldDef::new("NNeighbors", FieldType::Integer));
            out.add_field(FieldDef::new("COType", FieldType::Text));

            for (fi, feat) in layer.iter().enumerate() {
                let mut attrs: Vec<(&str, FieldValue)> =
                    Vec::with_capacity(input_field_names.len() + 7);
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
                    attrs.push(("VALUE", FieldValue::Float(pts[k].val)));
                    attrs.push(("LMiIndex", FieldValue::Float(lm[k].i)));
                    attrs.push(("LMiZScore", FieldValue::Float(lm[k].z)));
                    attrs.push(("LMiPValue", FieldValue::Float(lm[k].p)));
                    attrs.push(("NNeighbors", FieldValue::Integer(lm[k].n_neighbors as i64)));
                    attrs.push(("COType", FieldValue::Text(cotypes[k].to_string())));
                } else {
                    attrs.push(("VALUE", FieldValue::Null));
                    attrs.push(("LMiIndex", FieldValue::Null));
                    attrs.push(("LMiZScore", FieldValue::Null));
                    attrs.push(("LMiPValue", FieldValue::Null));
                    attrs.push(("NNeighbors", FieldValue::Null));
                    attrs.push(("COType", FieldValue::Null));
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
            for t in ["HH", "LL", "HL", "LH"] {
                outputs.insert(t.to_string(), json!(counts.get(t).copied().unwrap_or(0)));
            }
            return Ok(ToolRunResult { outputs });
        }

        // Incident aggregation path (no analysis_field).
        let (raw_indexed, skipped) = extract_points_indexed(&layer, None)?;
        if raw_indexed.len() < 4 {
            return Err(ToolError::Execution(format!(
                "need at least 4 usable features, got {}",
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
                    &[
                        "VALUE",
                        "LMiIndex",
                        "LMiZScore",
                        "LMiPValue",
                        "NNeighbors",
                        "COType",
                    ],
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
        if cells.len() < 4 {
            return Err(ToolError::Execution(
                "aggregation produced fewer than 4 features; try a smaller cell_size".to_string(),
            ));
        }

        let pts: Vec<Pt> = cells.iter().map(|c| c.pt).collect();
        let band = band_arg.unwrap_or_else(|| auto_distance_band(&pts));
        ctx.progress.info(&format!(
            "{} feature(s) after aggregation, distance band {band:.4}",
            pts.len()
        ));

        let lm = local_moran(&pts, band);
        let ps: Vec<f64> = lm.iter().map(|r| r.p).collect();
        let sig = bh_significant(&ps, alpha);

        let mut counts: BTreeMap<&'static str, usize> = BTreeMap::new();
        let cotypes: Vec<&'static str> = lm
            .iter()
            .enumerate()
            .map(|(k, r)| classify_cotype(r.z, r.high, sig[k], &mut counts))
            .collect();

        let mut out = Layer::new("optimized_outliers");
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
        out.add_field(FieldDef::new("LMiIndex", FieldType::Float));
        out.add_field(FieldDef::new("LMiZScore", FieldType::Float));
        out.add_field(FieldDef::new("LMiPValue", FieldType::Float));
        out.add_field(FieldDef::new("NNeighbors", FieldType::Integer));
        out.add_field(FieldDef::new("COType", FieldType::Text));

        for (k, cell_rec) in cells.iter().enumerate() {
            let geom = match out_geom {
                OutputGeometry::Polygons => cell_rec.polygon.clone(),
                OutputGeometry::Points => Some(Geometry::point(cell_rec.pt.x, cell_rec.pt.y)),
            };
            let mut attrs: Vec<(&str, FieldValue)> = Vec::with_capacity(agg_field_names.len() + 6);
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
            attrs.push(("LMiIndex", FieldValue::Float(lm[k].i)));
            attrs.push(("LMiZScore", FieldValue::Float(lm[k].z)));
            attrs.push(("LMiPValue", FieldValue::Float(lm[k].p)));
            attrs.push(("NNeighbors", FieldValue::Integer(lm[k].n_neighbors as i64)));
            attrs.push(("COType", FieldValue::Text(cotypes[k].to_string())));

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
        for t in ["HH", "LL", "HL", "LH"] {
            outputs.insert(t.to_string(), json!(counts.get(t).copied().unwrap_or(0)));
        }
        Ok(ToolRunResult { outputs })
    }
}

fn classify_cotype(
    z: f64,
    high: bool,
    significant: bool,
    counts: &mut BTreeMap<&'static str, usize>,
) -> &'static str {
    if !significant || z == 0.0 {
        return "";
    }
    let t = if z > 0.0 {
        // Positive local autocorrelation -> cluster (HH or LL).
        if high {
            "HH"
        } else {
            "LL"
        }
    } else {
        // Negative -> spatial outlier (HL or LH).
        if high {
            "HL"
        } else {
            "LH"
        }
    };
    *counts.entry(t).or_insert(0) += 1;
    t
}

fn parse_alpha(args: &ToolArgs) -> Result<f64, ToolError> {
    match args.get("fdr_alpha") {
        None | Some(Value::Null) => Ok(0.05),
        Some(Value::String(s)) if s.trim().is_empty() => Ok(0.05),
        v => {
            let x = match v {
                Some(Value::Number(n)) => n.as_f64(),
                Some(Value::String(s)) => s.trim().parse::<f64>().ok(),
                _ => None,
            };
            match x {
                Some(a) if a > 0.0 && a < 1.0 => Ok(a),
                _ => Err(ToolError::Validation(
                    "'fdr_alpha' must be in (0, 1)".to_string(),
                )),
            }
        }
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
    use wbvector::{memory_store, Coord, GeometryType, Layer};

    struct NullProgress;
    impl ProgressSink for NullProgress {}

    fn ctx() -> ToolContext<'static> {
        ToolContext {
            progress: &NullProgress,
            capabilities: &AllowAllCapabilities,
        }
    }

    fn store_layer(l: Layer) -> String {
        let id = memory_store::put_vector(l);
        memory_store::make_vector_memory_path(&id)
    }

    /// A point layer with a numeric analysis field.
    fn valued_layer(pts: &[(f64, f64, f64)]) -> String {
        let mut l = Layer::new("v")
            .with_geom_type(GeometryType::Point)
            .with_crs_epsg(3857);
        l.add_field(FieldDef::new("val", FieldType::Float));
        for (x, y, v) in pts {
            l.add_feature(
                Some(Geometry::Point(Coord::xy(*x, *y))),
                &[("val", (*v).into())],
            )
            .unwrap();
        }
        store_layer(l)
    }

    fn run(args: serde_json::Value) -> (ToolRunResult, Layer) {
        let args: ToolArgs = serde_json::from_value(args).unwrap();
        let out = OptimizedOutlierAnalysisTool.run(&args, &ctx()).unwrap();
        let l = load_input_layer(out.outputs["output"].as_str().unwrap()).unwrap();
        (out, l)
    }

    /// A single high value surrounded by low values is a High-Low spatial
    /// outlier; the output carries the result fields.
    #[test]
    fn detects_high_low_outlier() {
        // 5x5 grid, all value 1 except a spike of 100 at the center.
        let mut pts = Vec::new();
        for r in 0..5 {
            for c in 0..5 {
                let v = if r == 2 && c == 2 { 100.0 } else { 1.0 };
                pts.push((c as f64, r as f64, v));
            }
        }
        let (out, l) = run(json!({
            "input": valued_layer(&pts), "analysis_field": "val", "distance_band": 1.5,
        }));
        for f in [
            "val",
            "SOURCE_ID",
            "VALUE",
            "LMiIndex",
            "LMiZScore",
            "LMiPValue",
            "NNeighbors",
            "COType",
        ] {
            assert!(l.schema.field_index(f).is_some(), "missing field {f}");
        }
        // With a strong spike the tool should flag at least one HL outlier.
        assert!(
            out.outputs["HL"].as_i64().unwrap() >= 1,
            "expected a High-Low outlier, got {:?}",
            out.outputs
        );
    }

    /// Two adjacent high-value clusters produce High-High clustering.
    #[test]
    fn detects_high_high_cluster() {
        let mut pts = Vec::new();
        for r in 0..6 {
            for c in 0..6 {
                // Left half high, right half low.
                let v = if c < 3 { 50.0 } else { 1.0 };
                pts.push((c as f64, r as f64, v));
            }
        }
        let (out, _l) = run(json!({
            "input": valued_layer(&pts), "analysis_field": "val", "distance_band": 1.5,
        }));
        assert!(
            out.outputs["HH"].as_i64().unwrap() >= 1 || out.outputs["LL"].as_i64().unwrap() >= 1,
            "expected clustering, got {:?}",
            out.outputs
        );
    }

    /// #694: Hexagon aggregation with bounding_polygons outputs polygon hexagons
    /// clipped to the study area and reports cells_outside_study_area.
    #[test]
    fn hexagon_aggregation_with_bounding_polygons() {
        let town_geom = Geometry::polygon(
            vec![
                Coord::xy(0.0, 0.0),
                Coord::xy(300.0, 0.0),
                Coord::xy(300.0, 100.0),
                Coord::xy(100.0, 100.0),
                Coord::xy(100.0, 300.0),
                Coord::xy(0.0, 300.0),
            ],
            vec![],
        );
        let mut town = Layer::new("town")
            .with_geom_type(GeometryType::Polygon)
            .with_crs_epsg(3857);
        town.add_feature(Some(town_geom.clone()), &[]).unwrap();
        let town_path = store_layer(town);

        let mut inc = Layer::new("inc")
            .with_geom_type(GeometryType::Point)
            .with_crs_epsg(3857);
        for i in 0..30 {
            let x = (i % 10) as f64 * 25.0 + 10.0;
            let y = (i / 10) as f64 * 25.0 + 10.0;
            inc.add_feature(Some(Geometry::point(x, y)), &[]).unwrap();
        }
        for i in 0..10 {
            let x = 20.0 + (i % 3) as f64 * 20.0;
            let y = 120.0 + (i / 3) as f64 * 40.0;
            inc.add_feature(Some(Geometry::point(x, y)), &[]).unwrap();
        }
        let inc_path = store_layer(inc);

        let (out, l) = run(json!({
            "input": inc_path,
            "aggregation": "hexagon",
            "cell_size": 50.0,
            "bounding_polygons": town_path,
        }));
        assert!(out.outputs["cells_outside_study_area"].as_u64().unwrap() > 0);
        assert_eq!(l.geom_type, Some(GeometryType::Polygon));
        assert!(l.schema.field_index("NNeighbors").is_some());
        for feat in l.iter() {
            let geom = feat.geometry.as_ref().unwrap();
            assert!(matches!(geom, Geometry::Polygon { .. }));
            let (cx, cy) = geometry_centroid(geom).unwrap();
            assert!(geometry_contains_point(&town_geom, cx, cy));
        }

        let (out_pts, l_pts) = run(json!({
            "input": inc_path,
            "aggregation": "hexagon",
            "cell_size": 50.0,
            "bounding_polygons": town_path,
            "output_geometry": "points",
        }));
        assert_eq!(
            out_pts.outputs["feature_count"],
            out.outputs["feature_count"]
        );
        assert_eq!(l_pts.geom_type, Some(GeometryType::Point));
    }

    /// #697: Polygon analysis_field with a skipped null feature preserves polygon
    /// geometries, input attributes, exact row order, and sets null Local Moran
    /// fields on the skipped row.
    #[test]
    fn analysis_field_preserves_polygons_attributes_and_skipped_rows() {
        let mut l = Layer::new("districts")
            .with_geom_type(GeometryType::Polygon)
            .with_crs_epsg(3857);
        l.add_field(FieldDef::new("code", FieldType::Text));
        l.add_field(FieldDef::new("metric", FieldType::Float));

        let mut expected_geoms = Vec::new();
        for i in 0..9usize {
            let ox = (i % 3) as f64 * 10.0;
            let oy = (i / 3) as f64 * 10.0;
            let g = Geometry::polygon(
                vec![
                    Coord::xy(ox, oy),
                    Coord::xy(ox + 8.0, oy),
                    Coord::xy(ox + 8.0, oy + 8.0),
                    Coord::xy(ox, oy + 8.0),
                ],
                vec![],
            );
            expected_geoms.push(g.clone());
            let metric = if i == 4 {
                FieldValue::Null
            } else if i == 0 {
                FieldValue::Float(100.0)
            } else {
                FieldValue::Float(1.0 + i as f64)
            };
            l.add_feature(
                Some(g),
                &[
                    ("code", FieldValue::Text(format!("D{i:02}"))),
                    ("metric", metric),
                ],
            )
            .unwrap();
        }
        let path = store_layer(l);

        let (out, res) = run(json!({
            "input": path,
            "analysis_field": "metric",
            "distance_band": 15.0,
        }));
        assert_eq!(out.outputs["feature_count"].as_u64().unwrap(), 9);
        assert_eq!(out.outputs["skipped"].as_u64().unwrap(), 1);
        assert_eq!(res.geom_type, Some(GeometryType::Polygon));
        assert_eq!(res.features.len(), 9);

        let code_i = res.schema.field_index("code").unwrap();
        let sid_i = res.schema.field_index("SOURCE_ID").unwrap();
        let val_i = res.schema.field_index("VALUE").unwrap();
        let idx_i = res.schema.field_index("LMiIndex").unwrap();
        let z_i = res.schema.field_index("LMiZScore").unwrap();
        let p_i = res.schema.field_index("LMiPValue").unwrap();
        let n_i = res.schema.field_index("NNeighbors").unwrap();
        let co_i = res.schema.field_index("COType").unwrap();

        for (i, feat) in res.iter().enumerate() {
            assert_eq!(feat.geometry.as_ref(), Some(&expected_geoms[i]));
            assert_eq!(
                feat.attributes[code_i],
                FieldValue::Text(format!("D{i:02}"))
            );
            assert_eq!(feat.attributes[sid_i], FieldValue::Integer(i as i64));
            if i == 4 {
                assert_eq!(feat.attributes[val_i], FieldValue::Null);
                assert_eq!(feat.attributes[idx_i], FieldValue::Null);
                assert_eq!(feat.attributes[z_i], FieldValue::Null);
                assert_eq!(feat.attributes[p_i], FieldValue::Null);
                assert_eq!(feat.attributes[n_i], FieldValue::Null);
                assert_eq!(feat.attributes[co_i], FieldValue::Null);
            } else {
                assert!(feat.attributes[val_i].as_f64().is_some());
                assert!(feat.attributes[idx_i].as_f64().is_some());
                assert!(feat.attributes[z_i].as_f64().is_some());
                assert!(feat.attributes[p_i].as_f64().is_some());
                assert!(feat.attributes[n_i].as_i64().is_some());
                assert!(feat.attributes[co_i].as_str().is_some());
            }
        }
    }

    #[test]
    fn rejects_bad_params() {
        let bad = |v: serde_json::Value| {
            let args: ToolArgs = serde_json::from_value(v).unwrap();
            OptimizedOutlierAnalysisTool.validate(&args)
        };
        assert!(bad(json!({})).is_err());
        assert!(bad(json!({ "input": "a.geojson", "fdr_alpha": 1.5 })).is_err());
        assert!(bad(json!({ "input": "a.geojson", "aggregation": "grid" })).is_err());
        assert!(bad(json!({ "input": "a.geojson", "fdr_alpha": 0.1 })).is_ok());
        assert!(bad(json!({ "input": "a.geojson", "aggregation": "hexagon" })).is_ok());
        assert!(bad(json!({ "input": "a.geojson", "aggregation": "polygons" })).is_err());
        assert!(bad(json!({
            "input": "a.geojson",
            "aggregation": "snap",
            "output_geometry": "polygons"
        }))
        .is_err());
        assert!(bad(json!({
            "input": "a.geojson",
            "analysis_field": "val",
            "bounding_polygons": "b.geojson"
        }))
        .is_err());
    }
}
