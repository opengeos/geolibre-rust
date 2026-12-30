//! Small shared argument parsers for GeoLibre tools.
//!
//! `common.rs` covers raster I/O and `vector_common.rs` covers vector I/O, but
//! the scalar parsers (`bool`, `f64`, `usize`, required strings) have
//! historically been redeclared privately in each tool module. That is fine for
//! one tool and wasteful across a batch, so the canonical versions live here.
//!
//! Semantics match the existing private copies exactly, so behaviour is
//! unchanged for callers: JSON booleans/numbers pass through, strings are
//! parsed, and an empty string means "not supplied" (the same convention
//! `common::parse_optional_output` uses when it maps `""` to `None`).

use serde_json::Value;
use wbcore::{ToolArgs, ToolError};
use wbraster::Raster;

/// Optional boolean. Accepts JSON `true`/`false`, numbers (non-zero = true),
/// and the strings `true`/`1`/`yes` and `false`/`0`/`no` (case-insensitive).
pub(crate) fn opt_bool(args: &ToolArgs, key: &str) -> Result<Option<bool>, ToolError> {
    match args.get(key) {
        None | Some(Value::Null) => Ok(None),
        Some(Value::Bool(b)) => Ok(Some(*b)),
        Some(Value::Number(n)) => Ok(Some(n.as_f64().unwrap_or(0.0) != 0.0)),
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

/// Optional boolean with a default.
pub(crate) fn bool_or(args: &ToolArgs, key: &str, default: bool) -> Result<bool, ToolError> {
    Ok(opt_bool(args, key)?.unwrap_or(default))
}

/// Optional finite `f64`. Rejects NaN/infinity so downstream geometry never
/// silently propagates a non-finite coordinate.
pub(crate) fn opt_f64(args: &ToolArgs, key: &str) -> Result<Option<f64>, ToolError> {
    let v = match args.get(key) {
        None | Some(Value::Null) => return Ok(None),
        Some(Value::Number(n)) => n.as_f64().unwrap_or(f64::NAN),
        Some(Value::String(s)) if s.trim().is_empty() => return Ok(None),
        Some(Value::String(s)) => s
            .trim()
            .parse::<f64>()
            .map_err(|_| ToolError::Validation(format!("parameter '{key}' must be a number")))?,
        Some(_) => {
            return Err(ToolError::Validation(format!(
                "parameter '{key}' must be a number"
            )))
        }
    };
    if !v.is_finite() {
        return Err(ToolError::Validation(format!(
            "parameter '{key}' must be a finite number"
        )));
    }
    Ok(Some(v))
}

/// Optional `f64` with a default.
pub(crate) fn f64_or(args: &ToolArgs, key: &str, default: f64) -> Result<f64, ToolError> {
    Ok(opt_f64(args, key)?.unwrap_or(default))
}

/// Optional strictly-positive `f64`.
pub(crate) fn opt_positive_f64(args: &ToolArgs, key: &str) -> Result<Option<f64>, ToolError> {
    match opt_f64(args, key)? {
        None => Ok(None),
        Some(v) if v > 0.0 => Ok(Some(v)),
        Some(v) => Err(ToolError::Validation(format!(
            "parameter '{key}' must be > 0, got {v}"
        ))),
    }
}

/// Optional non-negative integer.
pub(crate) fn opt_usize(args: &ToolArgs, key: &str) -> Result<Option<usize>, ToolError> {
    match opt_f64(args, key)? {
        None => Ok(None),
        Some(v) if v >= 0.0 && v.fract() == 0.0 => Ok(Some(v as usize)),
        Some(v) => Err(ToolError::Validation(format!(
            "parameter '{key}' must be a non-negative whole number, got {v}"
        ))),
    }
}

/// Optional integer with a default.
pub(crate) fn usize_or(args: &ToolArgs, key: &str, default: usize) -> Result<usize, ToolError> {
    Ok(opt_usize(args, key)?.unwrap_or(default))
}

/// Required non-empty string.
pub(crate) fn req_str<'a>(args: &'a ToolArgs, key: &str) -> Result<&'a str, ToolError> {
    let s = args
        .get(key)
        .and_then(Value::as_str)
        .map(str::trim)
        .filter(|s| !s.is_empty())
        .ok_or_else(|| ToolError::Validation(format!("missing required parameter '{key}'")))?;
    Ok(s)
}

/// Optional lower-cased enum-ish string, with `""` treated as absent.
pub(crate) fn opt_choice(args: &ToolArgs, key: &str) -> Option<String> {
    args.get(key)
        .and_then(Value::as_str)
        .map(|s| s.trim().to_ascii_lowercase())
        .filter(|s| !s.is_empty())
}

/// Resolves a choice parameter against an allowed set, defaulting when absent.
pub(crate) fn choice_or<'a>(
    args: &ToolArgs,
    key: &str,
    allowed: &[&'a str],
    default: &'a str,
) -> Result<&'a str, ToolError> {
    match opt_choice(args, key) {
        None => Ok(default),
        Some(v) => allowed.iter().find(|a| **a == v).copied().ok_or_else(|| {
            ToolError::Validation(format!(
                "'{key}' must be one of {}, got '{v}'",
                allowed.join("|")
            ))
        }),
    }
}

/// 1-based band selector, returned as the 0-based index `wbraster` expects.
pub(crate) fn band_index(args: &ToolArgs, key: &str) -> Result<isize, ToolError> {
    match opt_usize(args, key)? {
        None => Ok(0),
        Some(0) => Err(ToolError::Validation(format!(
            "'{key}' is 1-based; use 1 for the first band"
        ))),
        Some(b) => Ok((b - 1) as isize),
    }
}

/// [`band_index`], also checked against the bands `raster` has. `Raster::get`
/// returns no-data for a band that does not exist, so without this check a
/// wrong band number looks like an empty raster.
pub(crate) fn validated_band(
    args: &ToolArgs,
    key: &str,
    raster: &Raster,
) -> Result<isize, ToolError> {
    let band = band_index(args, key)?;
    if band as usize >= raster.bands {
        return Err(ToolError::Validation(format!(
            "'{key}' {} is out of range; the raster has {} band(s)",
            band as usize + 1,
            raster.bands
        )));
    }
    Ok(band)
}

#[cfg(test)]
mod tests {
    use super::*;
    use serde_json::json;
    use wbcore::{AllowAllCapabilities, ProgressSink, Tool, ToolContext};
    use wbraster::{memory_store, CrsInfo, DataType, RasterConfig};
    use wbvector::{Coord, Geometry, GeometryType, Layer};

    struct NullProgress;
    impl ProgressSink for NullProgress {}

    /// A 6x6 raster of ones.
    fn raster(bands: usize) -> Raster {
        let mut r = Raster::new(RasterConfig {
            cols: 6,
            rows: 6,
            bands,
            x_min: 0.0,
            y_min: 0.0,
            cell_size: 1.0,
            cell_size_y: Some(1.0),
            nodata: -9999.0,
            data_type: DataType::F32,
            crs: CrsInfo::default(),
            metadata: Vec::new(),
        });
        for b in 0..bands {
            for i in 0..36 {
                r.set(b as isize, i / 6, i % 6, 1.0).unwrap();
            }
        }
        r
    }

    fn layer(kind: GeometryType, geom: Geometry) -> String {
        let mut l = Layer::new("l");
        l.geom_type = Some(kind);
        l.add_field(wbvector::FieldDef::new("c", wbvector::FieldType::Text));
        l.add_feature(
            Some(geom),
            &[("c", wbvector::FieldValue::Text("a".to_string()))],
        )
        .unwrap();
        let id = wbvector::memory_store::put_vector(l);
        wbvector::memory_store::make_vector_memory_path(&id)
    }

    #[test]
    fn validated_band_checks_the_band_count() {
        let r = raster(2);
        let band = |v: Value| {
            let args: ToolArgs = serde_json::from_value(json!({ "band": v })).unwrap();
            validated_band(&args, "band", &r)
        };
        assert_eq!(band(Value::Null).unwrap(), 0);
        assert_eq!(band(json!(2)).unwrap(), 1);
        assert!(band(json!(0)).is_err());
        let err = band(json!(3)).unwrap_err().to_string();
        assert!(err.contains("2 band(s)"), "{err}");
        let err = band(json!(1u64 << 63)).unwrap_err().to_string();
        assert!(err.contains("'band' 9223372036854775808 is out"), "{err}");
    }

    /// `Raster::get` returns no-data for a missing band, so a tool that does
    /// not check the band reports an empty result instead of the mistake.
    #[test]
    fn tools_reject_a_band_the_raster_does_not_have() {
        let path = |bands| {
            let id = memory_store::put_raster(raster(bands));
            memory_store::make_raster_memory_path(&id)
        };
        // A tool that takes several surfaces must check all of them.
        let (r, three_bands) = (path(2), path(3));
        let point = layer(GeometryType::Point, Geometry::point(3.0, 3.0));
        let cs = [(1.0, 1.0), (5.0, 1.0), (5.0, 5.0), (1.0, 5.0)];
        let cs: Vec<Coord> = cs.iter().map(|(x, y)| Coord::xy(*x, *y)).collect();
        let line = layer(
            GeometryType::LineString,
            Geometry::LineString(cs[..2].to_vec()),
        );
        let polygon = layer(GeometryType::Polygon, Geometry::polygon(cs, vec![]));

        let cases: Vec<(Box<dyn Tool>, Value)> = vec![
            (
                Box::new(crate::contour_list::ContourListTool),
                json!({ "input": r, "contour_values": "1", "band": 3 }),
            ),
            (
                Box::new(crate::detect_bright_ocean_objects::DetectBrightOceanObjectsTool),
                json!({ "input": r, "band": 3 }),
            ),
            (
                Box::new(crate::detect_dark_ocean_areas::DetectDarkOceanAreasTool),
                json!({ "input": r, "band": 3 }),
            ),
            (
                Box::new(crate::extract_water_sar::ExtractWaterSarTool),
                json!({ "input": r, "band": 3 }),
            ),
            (
                Box::new(crate::extrude_between::ExtrudeBetweenTool),
                json!({ "input": polygon, "surface_upper": r, "surface_lower": three_bands, "band": 3 }),
            ),
            (
                Box::new(crate::extrude_between::ExtrudeBetweenTool),
                json!({ "input": polygon, "surface_upper": three_bands, "surface_lower": r, "band": 3 }),
            ),
            (
                Box::new(crate::fence_diagram::FenceDiagramTool),
                json!({ "input": line, "surfaces": format!("{three_bands},{r}"), "band": 3 }),
            ),
            (
                Box::new(crate::intersect_3d_line_with_surface::Intersect3dLineWithSurfaceTool),
                json!({ "input": line, "surface": r, "band": 3 }),
            ),
            (
                Box::new(crate::observer_points::ObserverPointsTool),
                json!({ "input": r, "observers": point, "band": 3 }),
            ),
            (
                Box::new(crate::radiometric_terrain_flattening::RadiometricTerrainFlatteningTool),
                json!({ "input": r, "dem": r, "incidence_angle": 35, "band": 3 }),
            ),
            (
                Box::new(crate::raster_domain::RasterDomainTool),
                json!({ "input": r, "band": 3 }),
            ),
            (
                Box::new(crate::raster_to_weighted_points::RasterToWeightedPointsTool),
                json!({ "input": r, "band": 3 }),
            ),
            (
                Box::new(crate::remove_thermal_noise::RemoveThermalNoiseTool),
                json!({ "input": r, "noise_constant": 0.1, "band": 3 }),
            ),
            (
                Box::new(crate::surface_difference::SurfaceDifferenceTool),
                json!({ "input": r, "reference": "0", "band": 3 }),
            ),
            (
                Box::new(crate::surface_difference::SurfaceDifferenceTool),
                json!({ "input": r, "reference": r, "reference_band": 3 }),
            ),
            (
                Box::new(crate::validate_flow_direction::ValidateFlowDirectionTool),
                json!({ "input": r, "band": 3 }),
            ),
            (
                Box::new(crate::add_surface_information::AddSurfaceInformationTool),
                json!({ "input": point, "surface": r, "band": 3 }),
            ),
            (
                Box::new(crate::classification_accuracy_assessment::ClassificationAccuracyAssessmentTool),
                json!({ "points": point, "class_field": "c", "input": r, "band": 3 }),
            ),
            (
                Box::new(crate::corridor::CorridorTool),
                json!({ "cost1": three_bands, "cost2": r, "band": 3 }),
            ),
            (
                Box::new(crate::corridor::CorridorTool),
                json!({ "cost": three_bands, "source1": three_bands, "source2": r, "band": 3 }),
            ),
            (
                Box::new(crate::darcy_flow::DarcyFlowTool),
                json!({ "input": three_bands, "transmissivity": r, "porosity": three_bands, "band": 3 }),
            ),
            (
                Box::new(crate::darcy_flow::DarcyFlowTool),
                json!({ "input": three_bands, "transmissivity": three_bands, "porosity": three_bands, "thickness": r, "band": 3 }),
            ),
            (
                Box::new(crate::enforce_river_monotonicity::EnforceRiverMonotonicityTool),
                json!({ "input": line, "surface": r, "band": 3 }),
            ),
            (
                Box::new(crate::interpolate_shape::InterpolateShapeTool),
                json!({ "input": line, "surface": r, "band": 3 }),
            ),
            (
                Box::new(crate::line_of_sight::LineOfSightTool),
                json!({ "dem": r, "observers": point, "targets": point, "band": 3 }),
            ),
            (
                Box::new(crate::path_distance::PathDistanceTool),
                json!({ "source": three_bands, "cost": r, "band": 3 }),
            ),
            (
                Box::new(crate::path_distance::PathDistanceTool),
                json!({ "source": three_bands, "surface": r, "band": 3 }),
            ),
            (
                Box::new(crate::porous_puff::PorousPuffTool),
                json!({
                    "magnitude": three_bands,
                    "direction": r,
                    "x": 1.0,
                    "y": 1.0,
                    "mass": 10.0,
                    "porosity": 0.3,
                    "thickness": 1.0,
                    "dispersivity_long": 1.0,
                    "dispersivity_trans": 0.5,
                    "time": "1",
                    "output": "out.tif",
                    "band": 3
                }),
            ),
        ];
        let ctx = ToolContext {
            progress: &NullProgress,
            capabilities: &AllowAllCapabilities,
        };
        let mut unchecked = Vec::new();
        for (tool, args) in cases {
            let args: ToolArgs = serde_json::from_value(args).unwrap();
            let result = tool.run(&args, &ctx).map(|_| "no error".to_string());
            let message = result.unwrap_or_else(|e| e.to_string());
            if !message.contains("3 is out of range; the raster has 2 band(s)") {
                unchecked.push(format!("{}: {message}", tool.metadata().id));
            }
        }
        assert!(unchecked.is_empty(), "{unchecked:#?}");
    }
}
