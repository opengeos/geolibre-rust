//! GeoLibre tool: render a raster into a single PMTiles archive.
//!
//! Like `raster_to_tiles`, but instead of a `{z}/{x}/{y}.png` directory tree it
//! packs the Web Mercator tile pyramid into one `.pmtiles` file (the modern
//! single-file web-map tile format), so a whole basemap layer is one download.

use std::f64::consts::PI;

use serde_json::{json, Value};
use wbcore::{
    LicenseTier, Tool, ToolArgs, ToolCategory, ToolContext, ToolError, ToolMetadata,
    ToolParamSpec, ToolRunResult,
};
use crate::common::write_bytes;
use crate::pmtiles::{self, LonLatBounds, Tile};
use crate::raster_to_tiles::{render_tile_pyramid, ORIGIN, TILE_SIZE};
use crate::render::Colormap;
use crate::reproject_raster::parse_resample;

/// Web Mercator (EPSG:3857) sphere radius, for the meters -> lon/lat inverse.
const R: f64 = 6_378_137.0;

/// Renders a raster into a single PMTiles archive.
pub struct WritePmTilesTool;

impl Tool for WritePmTilesTool {
    fn metadata(&self) -> ToolMetadata {
        ToolMetadata {
            id: "write_pmtiles",
            display_name: "Raster to PMTiles",
            summary: "Render a raster into a single PMTiles archive (Web Mercator PNG tile pyramid).",
            category: ToolCategory::Conversion,
            license_tier: LicenseTier::Open,
            params: vec![
                ToolParamSpec { name: "input", description: "Input raster file path. Must carry a source CRS (EPSG or WKT).", required: true },
                ToolParamSpec { name: "output", description: "Output PMTiles file path (e.g. /work/dem.pmtiles).", required: true },
                ToolParamSpec { name: "min_zoom", description: "Minimum zoom level (default: a single native zoom matching the raster resolution).", required: false },
                ToolParamSpec { name: "max_zoom", description: "Maximum zoom level (default: same as min_zoom).", required: false },
                ToolParamSpec { name: "band", description: "1-based band to render (default 1).", required: false },
                ToolParamSpec { name: "colormap", description: "Colormap: viridis (default), magma, turbo, terrain, or grayscale.", required: false },
                ToolParamSpec { name: "method", description: "Resampling method: bilinear (default), nearest, cubic.", required: false },
                ToolParamSpec { name: "min", description: "Value mapped to the low end of the colormap (default: band minimum).", required: false },
                ToolParamSpec { name: "max", description: "Value mapped to the high end of the colormap (default: band maximum).", required: false },
            ],
        }
    }

    fn validate(&self, args: &ToolArgs) -> Result<(), ToolError> {
        for key in ["input", "output"] {
            if args.get(key).and_then(Value::as_str).is_none() {
                return Err(ToolError::Validation(format!(
                    "missing required string parameter '{key}'"
                )));
            }
        }
        if let Some(c) = args.get("colormap").and_then(Value::as_str) {
            Colormap::parse(c)?;
        }
        if let Some(m) = args.get("method").and_then(Value::as_str) {
            parse_resample(m)?;
        }
        Ok(())
    }

    fn run(&self, args: &ToolArgs, ctx: &ToolContext) -> Result<ToolRunResult, ToolError> {
        let input = require_str(args, "input")?;
        let output = require_str(args, "output")?;

        let mut tiles: Vec<Tile> = Vec::new();
        let pyramid = render_tile_pyramid(args, ctx, input, |z, tx, ty, png| {
            tiles.push(Tile {
                z: z as u8,
                x: tx as u32,
                y: ty as u32,
                data: png,
            });
            Ok(())
        })?;

        let tile_count = tiles.len();
        if tile_count == 0 {
            return Err(ToolError::Execution(
                "no tiles produced (raster band is entirely no-data?)".to_string(),
            ));
        }

        let ex = pyramid.merc_extent;
        let min_zoom = pyramid.min_zoom;
        let max_zoom = pyramid.max_zoom;
        let bounds = LonLatBounds {
            min_lon: merc_to_lon(ex.x_min),
            min_lat: merc_to_lat(ex.y_min),
            max_lon: merc_to_lon(ex.x_max),
            max_lat: merc_to_lat(ex.y_max),
        };

        ctx.progress.info("packing PMTiles archive");
        let archive = pmtiles::build(tiles, &bounds, min_zoom as u8, max_zoom as u8)?;
        write_bytes(output, &archive)?;

        let mut outputs = std::collections::BTreeMap::new();
        outputs.insert("output".to_string(), json!(output));
        outputs.insert("min_zoom".to_string(), json!(min_zoom));
        outputs.insert("max_zoom".to_string(), json!(max_zoom));
        outputs.insert("tiles".to_string(), json!(tile_count));
        outputs.insert("bytes".to_string(), json!(archive.len()));
        let _ = TILE_SIZE; // referenced for clarity that tiles are 256px
        Ok(ToolRunResult { outputs })
    }
}

/// Web Mercator meters -> longitude (degrees).
fn merc_to_lon(x: f64) -> f64 {
    (x / ORIGIN) * 180.0
}

/// Web Mercator meters -> latitude (degrees).
fn merc_to_lat(y: f64) -> f64 {
    (2.0 * (y / R).exp().atan() - PI / 2.0).to_degrees()
}

fn require_str<'a>(args: &'a ToolArgs, key: &str) -> Result<&'a str, ToolError> {
    args.get(key)
        .and_then(Value::as_str)
        .filter(|s| !s.trim().is_empty())
        .ok_or_else(|| ToolError::Validation(format!("missing required string parameter '{key}'")))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::raster_to_tiles::WEB_MERCATOR_EPSG;
    use wbcore::{AllowAllCapabilities, ProgressSink};
    use wbraster::{CrsInfo, DataType, Raster, RasterConfig};

    struct NullProgress;
    impl ProgressSink for NullProgress {}

    fn ctx() -> ToolContext<'static> {
        ToolContext {
            progress: &NullProgress,
            capabilities: &AllowAllCapabilities,
        }
    }

    fn merc_raster(span: f64) -> String {
        let mut r = Raster::new(RasterConfig {
            cols: 4,
            rows: 4,
            bands: 1,
            x_min: -span,
            y_min: -span,
            cell_size: (2.0 * span) / 4.0,
            cell_size_y: Some((2.0 * span) / 4.0),
            nodata: -9999.0,
            data_type: DataType::F32,
            crs: CrsInfo {
                epsg: Some(WEB_MERCATOR_EPSG),
                wkt: None,
                proj4: None,
            },
            metadata: Vec::new(),
        });
        for row in 0..4 {
            for col in 0..4 {
                r.set(0, row, col, 1.0).unwrap();
            }
        }
        let id = wbraster::memory_store::put_raster(r);
        wbraster::memory_store::make_raster_memory_path(&id)
    }

    #[test]
    fn rejects_u64_wraparound_zoom_and_band() {
        let input = merc_raster(ORIGIN / 2.0);
        let out = std::env::temp_dir().join(format!("pmtiles_wrap_{}.pmtiles", std::process::id()));

        let args: ToolArgs = serde_json::from_value(json!({
            "input": input,
            "output": out.to_str().unwrap(),
            "min_zoom": 1u64 << 32,
            "max_zoom": (1u64 << 32) + 1,
        }))
        .unwrap();
        assert!(matches!(
            WritePmTilesTool.run(&args, &ctx()),
            Err(ToolError::Validation(_))
        ));

        let args_band: ToolArgs = serde_json::from_value(json!({
            "input": input,
            "output": out.to_str().unwrap(),
            "band": (1u64 << 32) + 1,
        }))
        .unwrap();
        assert!(matches!(
            WritePmTilesTool.run(&args_band, &ctx()),
            Err(ToolError::Validation(_))
        ));

        let _ = std::fs::remove_file(&out);
    }

    #[test]
    fn rejects_zoom_24_world_extent_tile_overflow() {
        let input = merc_raster(ORIGIN);
        let out = std::env::temp_dir().join(format!("pmtiles_z24_{}.pmtiles", std::process::id()));
        let args: ToolArgs = serde_json::from_value(json!({
            "input": input,
            "output": out.to_str().unwrap(),
            "min_zoom": 24,
            "max_zoom": 24,
        }))
        .unwrap();
        assert!(WritePmTilesTool.run(&args, &ctx()).is_err());
        let _ = std::fs::remove_file(&out);
    }
}
