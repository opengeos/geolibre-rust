//! PMTiles bbox extraction over host-driven range requests.
//!
//! Mirrors the [`crate::CogStream`] pattern: the wasm module does **no network
//! I/O**. [`PmtilesExtractor`] publishes the absolute byte ranges it needs;
//! the JS host `fetch`es them (with `Range:` headers, any order, any
//! concurrency) and feeds the bytes back. Typical flow:
//!
//! ```js
//! const ex = new PmtilesExtractor(minLon, minLat, maxLon, maxLat, 0, 15);
//! while (!ex.done) {
//!   const wants = JSON.parse(ex.wanted_json());
//!   await Promise.all(wants.map(async ({ offset, length }) => {
//!     const res = await fetch(url, { headers: {
//!       Range: `bytes=${offset}-${offset + length - 1}` } });
//!     ex.feed(offset, new Uint8Array(await res.arrayBuffer()));
//!   }));
//!   onProgress?.(JSON.parse(ex.progress_json()));
//! }
//! const archive = ex.finish(); // Uint8Array: a complete .pmtiles file
//! ```
//!
//! The output is a self-contained clustered PMTiles v3 archive of every tile
//! intersecting the bbox across the zoom range, with the source's tile type,
//! tile compression, and metadata carried through — suitable for offline use.

use wasm_bindgen::prelude::*;

use geolibre_pmtiles::extract::{ExtractOptions, Extractor};
use geolibre_pmtiles::format::{
    decompress, parse_directory, Entry, Header, TILETYPE_MVT, TILETYPE_PNG,
};
use geolibre_pmtiles::tilemath::zxy_to_tile_id;
use geolibre_pmtiles::writer::{build_mvt, build_png, Tile};
use geolibre_pmtiles::LonLatBounds;

use crate::jerr;

/// Maximum leaf directory hops when looking up a tile in a PMTiles archive.
const MAX_LEAF_DEPTH: usize = 4;

fn slice_checked<'a>(data: &'a [u8], offset: u64, length: u64, what: &str) -> Result<&'a [u8], String> {
    let start = usize::try_from(offset).map_err(|_| format!("{what}: offset overflows usize"))?;
    let len = usize::try_from(length).map_err(|_| format!("{what}: length overflows usize"))?;
    let end = start
        .checked_add(len)
        .ok_or_else(|| format!("{what}: range overflow"))?;
    data.get(start..end)
        .ok_or_else(|| format!("{what}: range {start}..{end} out of bounds (len={})", data.len()))
}

fn pmtiles_info_impl(data: &[u8]) -> Result<String, String> {
    let h = Header::parse(data).map_err(|e| format!("pmtiles: {e}"))?;
    let b = h.bounds();
    let meta_json = if h.metadata_length > 0 {
        let raw = slice_checked(data, h.metadata_offset, h.metadata_length, "metadata")?;
        let dec = decompress(raw, h.internal_compression).map_err(|e| format!("pmtiles: {e}"))?;
        let s = std::str::from_utf8(&dec)
            .map_err(|e| format!("pmtiles: metadata is not UTF-8: {e}"))?;
        format!("\"{}\"", crate::json_escape(s))
    } else {
        "null".to_string()
    };
    Ok(format!(
        "{{\"ok\":true,\"tile_type\":{},\"tile_compression\":{},\"internal_compression\":{},\
         \"min_zoom\":{},\"max_zoom\":{},\"num_addressed_tiles\":{},\"num_tile_entries\":{},\
         \"num_tile_contents\":{},\"clustered\":{},\"bounds\":[{},{},{},{}],\
         \"center\":[{},{},{}],\"metadata\":{}}}",
        h.tile_type,
        h.tile_compression,
        h.internal_compression,
        h.min_zoom,
        h.max_zoom,
        h.num_addressed_tiles,
        h.num_tile_entries,
        h.num_tile_contents,
        h.clustered,
        crate::json_f64(b.min_lon),
        crate::json_f64(b.min_lat),
        crate::json_f64(b.max_lon),
        crate::json_f64(b.max_lat),
        crate::json_f64(h.center_lon_e7 as f64 / 1e7),
        crate::json_f64(h.center_lat_e7 as f64 / 1e7),
        h.center_zoom,
        meta_json,
    ))
}

fn find_entry(entries: &[Entry], tile_id: u64) -> Option<Entry> {
    if entries.is_empty() {
        return None;
    }
    let idx = entries.partition_point(|e| e.tile_id <= tile_id);
    if idx == 0 {
        return None;
    }
    let e = entries[idx - 1];
    if e.run_length == 0 || tile_id < e.tile_id.saturating_add(u64::from(e.run_length)) {
        Some(e)
    } else {
        None
    }
}

fn check_zxy(z: u8, x: u32, y: u32) -> Result<u64, String> {
    if z > 26 {
        return Err(format!("pmtiles: zoom {z} out of range (max 26)"));
    }
    let dim = 1u32 << z;
    if x >= dim || y >= dim {
        return Err(format!("pmtiles: tile ({z}, {x}, {y}) out of range for zoom {z}"));
    }
    Ok(zxy_to_tile_id(z, x, y))
}

fn pmtiles_get_tile_impl(data: &[u8], z: u8, x: u32, y: u32) -> Result<Option<Vec<u8>>, String> {
    let h = Header::parse(data).map_err(|e| format!("pmtiles: {e}"))?;
    let tile_id = check_zxy(z, x, y)?;
    let mut dir_offset = h.root_dir_offset;
    let mut dir_length = h.root_dir_length;
    for _ in 0..=MAX_LEAF_DEPTH {
        let raw_dir = slice_checked(data, dir_offset, dir_length, "directory")?;
        let dec = decompress(raw_dir, h.internal_compression).map_err(|e| format!("pmtiles: {e}"))?;
        let entries = parse_directory(&dec).map_err(|e| format!("pmtiles: {e}"))?;
        let Some(entry) = find_entry(&entries, tile_id) else {
            return Ok(None);
        };
        if entry.run_length > 0 {
            let abs_off = h
                .tile_data_offset
                .checked_add(entry.offset)
                .ok_or_else(|| "pmtiles: tile offset overflow".to_string())?;
            let bytes = slice_checked(data, abs_off, u64::from(entry.length), "tile")?;
            return Ok(Some(bytes.to_vec()));
        }
        dir_offset = h
            .leaf_dirs_offset
            .checked_add(entry.offset)
            .ok_or_else(|| "pmtiles: leaf directory offset overflow".to_string())?;
        dir_length = u64::from(entry.length);
    }
    Err("pmtiles: exceeded maximum leaf directory depth".to_string())
}

/// Inspect a PMTiles v3 archive held in memory and return its header + metadata
/// as a JSON string.
#[wasm_bindgen]
pub fn pmtiles_info(data: &[u8]) -> Result<String, JsValue> {
    pmtiles_info_impl(data).map_err(|e| JsValue::from_str(&e))
}

/// Fetch one tile `(z, x, y)` from an in-memory PMTiles v3 archive. Returns
/// `undefined` when the tile is not present.
///
/// Tile bytes are returned verbatim as stored in the archive (they may still be
/// compressed according to the `tile_compression` field reported by
/// [`pmtiles_info`]).
#[wasm_bindgen]
pub fn pmtiles_get_tile(data: &[u8], z: u8, x: u32, y: u32) -> Result<Option<Vec<u8>>, JsValue> {
    pmtiles_get_tile_impl(data, z, x, y).map_err(|e| JsValue::from_str(&e))
}

/// Stateful builder that packs PNG or MVT tiles into a complete PMTiles v3
/// archive in memory.
#[wasm_bindgen]
pub struct PmtilesWriter {
    tile_type: u8,
    tiles: Vec<Tile>,
    seen_coords: std::collections::HashSet<(u8, u32, u32)>,
    bounds: Option<LonLatBounds>,
    metadata_json: Option<String>,
}

#[wasm_bindgen]
impl PmtilesWriter {
    /// Create a writer for `"png"` or `"mvt"` tiles.
    #[wasm_bindgen(constructor)]
    pub fn new(tile_type: &str) -> Result<PmtilesWriter, JsValue> {
        let tt = match tile_type.trim().to_ascii_lowercase().as_str() {
            "png" => TILETYPE_PNG,
            "mvt" | "pbf" => TILETYPE_MVT,
            other => {
                return Err(JsValue::from_str(&format!(
                    "unsupported tile_type '{other}' (expected 'png' or 'mvt')"
                )))
            }
        };
        Ok(PmtilesWriter {
            tile_type: tt,
            tiles: Vec::new(),
            seen_coords: std::collections::HashSet::new(),
            bounds: None,
            metadata_json: None,
        })
    }

    /// Override the WGS84 geographic bounds `[min_lon, min_lat, max_lon, max_lat]`.
    pub fn set_bounds(
        &mut self,
        min_lon: f64,
        min_lat: f64,
        max_lon: f64,
        max_lat: f64,
    ) -> Result<(), JsValue> {
        self.set_bounds_impl(min_lon, min_lat, max_lon, max_lat)
            .map_err(|e| JsValue::from_str(&e))
    }

    /// Optional JSON metadata string (used for MVT archives). Validated as JSON
    /// immediately so malformed metadata fails before `finish()`.
    pub fn set_metadata(&mut self, metadata_json: &str) -> Result<(), JsValue> {
        self.set_metadata_impl(metadata_json)
            .map_err(|e| JsValue::from_str(&e))
    }

    /// Add one tile at `(z, x, y)`. Rejects out-of-range or duplicate `(z, x, y)`
    /// coordinates immediately.
    pub fn add_tile(&mut self, z: u8, x: u32, y: u32, data: &[u8]) -> Result<(), JsValue> {
        self.add_tile_impl(z, x, y, data)
            .map_err(|e| JsValue::from_str(&e))
    }

    /// Number of tiles buffered so far.
    #[wasm_bindgen(getter)]
    pub fn tile_count(&self) -> usize {
        self.tiles.len()
    }

    /// Assemble and return the complete `.pmtiles` archive bytes. Preserves
    /// buffered tiles if assembly fails so callers can inspect or retry.
    pub fn finish(&mut self) -> Result<Vec<u8>, JsValue> {
        self.finish_impl().map_err(|e| JsValue::from_str(&e))
    }
}

impl PmtilesWriter {
    fn set_bounds_impl(
        &mut self,
        min_lon: f64,
        min_lat: f64,
        max_lon: f64,
        max_lat: f64,
    ) -> Result<(), String> {
        if !(min_lon.is_finite()
            && min_lat.is_finite()
            && max_lon.is_finite()
            && max_lat.is_finite())
            || min_lon > max_lon
            || min_lat > max_lat
        {
            return Err("bounds must be finite and ordered min <= max".to_string());
        }
        if !(-180.0..=180.0).contains(&min_lon)
            || !(-180.0..=180.0).contains(&max_lon)
            || !(-90.0..=90.0).contains(&min_lat)
            || !(-90.0..=90.0).contains(&max_lat)
        {
            return Err(
                "bounds must be within WGS84 ranges (lon in [-180, 180], lat in [-90, 90])"
                    .to_string(),
            );
        }
        self.bounds = Some(LonLatBounds {
            min_lon,
            min_lat,
            max_lon,
            max_lat,
        });
        Ok(())
    }

    fn set_metadata_impl(&mut self, metadata_json: &str) -> Result<(), String> {
        let parsed: serde_json::Value = serde_json::from_str(metadata_json)
            .map_err(|e| format!("invalid metadata JSON: {e}"))?;
        if self.tile_type == TILETYPE_MVT {
            validate_mvt_metadata(&parsed)?;
        }
        self.metadata_json = Some(metadata_json.to_string());
        Ok(())
    }

    fn add_tile_impl(&mut self, z: u8, x: u32, y: u32, data: &[u8]) -> Result<(), String> {
        check_zxy(z, x, y)?;
        if !self.seen_coords.insert((z, x, y)) {
            return Err(format!("duplicate tile coordinate ({z}, {x}, {y})"));
        }
        self.tiles.push(Tile {
            z,
            x,
            y,
            data: data.to_vec(),
        });
        Ok(())
    }

    fn finish_impl(&mut self) -> Result<Vec<u8>, String> {
        if self.tiles.is_empty() {
            return Err("PmtilesWriter: no tiles added".to_string());
        }
        // Validate everything before taking ownership of `self.tiles` so any
        // validation error preserves buffered tiles without doubling memory
        // via a deep clone.
        match self.tile_type {
            TILETYPE_PNG => {}
            TILETYPE_MVT => {
                let raw = self.metadata_json.as_deref().ok_or_else(|| {
                    "PmtilesWriter: MVT archives require metadata JSON with a 'vector_layers' array (call set_metadata first)".to_string()
                })?;
                let parsed: serde_json::Value = serde_json::from_str(raw)
                    .map_err(|e| format!("invalid metadata JSON: {e}"))?;
                validate_mvt_metadata(&parsed)?;
            }
            other => return Err(format!("unsupported tile_type code: {other}")),
        }
        let min_zoom = self.tiles.iter().map(|t| t.z).min().unwrap_or(0);
        let max_zoom = self.tiles.iter().map(|t| t.z).max().unwrap_or(0);
        let bounds = self.bounds.unwrap_or(LonLatBounds {
            min_lon: -180.0,
            min_lat: -85.051_128_78,
            max_lon: 180.0,
            max_lat: 85.051_128_78,
        });
        let tiles = std::mem::take(&mut self.tiles);
        self.seen_coords.clear();
        match self.tile_type {
            TILETYPE_PNG => build_png(tiles, &bounds, min_zoom, max_zoom)
                .map_err(|e| format!("pmtiles write: {e}")),
            TILETYPE_MVT => {
                let meta = self.metadata_json.as_deref().unwrap_or("{}");
                build_mvt(tiles, &bounds, min_zoom, max_zoom, meta.as_bytes())
                    .map_err(|e| format!("pmtiles write: {e}"))
            }
            other => Err(format!("unsupported tile_type code: {other}")),
        }
    }
}

fn validate_mvt_metadata(value: &serde_json::Value) -> Result<(), String> {
    let Some(obj) = value.as_object() else {
        return Err("MVT metadata must be a JSON object with a 'vector_layers' array".to_string());
    };
    let Some(layers) = obj.get("vector_layers").and_then(|v| v.as_array()) else {
        return Err("MVT metadata must include a 'vector_layers' array".to_string());
    };
    if layers.is_empty() {
        return Err("MVT metadata 'vector_layers' array must not be empty".to_string());
    }
    Ok(())
}

#[wasm_bindgen]
pub struct PmtilesExtractor {
    inner: Option<Extractor>,
}

impl PmtilesExtractor {
    fn inner(&self) -> Result<&Extractor, JsValue> {
        self.inner
            .as_ref()
            .ok_or_else(|| JsValue::from_str("extractor already finished"))
    }
}

#[wasm_bindgen]
impl PmtilesExtractor {
    /// Plan an extraction of `min_zoom..=max_zoom` tiles intersecting the
    /// WGS84 bbox. Zooms are clamped to what the source archive contains once
    /// its header arrives; `min_zoom` 0 keeps the basemap usable zoomed out.
    #[wasm_bindgen(constructor)]
    pub fn new(
        min_lon: f64,
        min_lat: f64,
        max_lon: f64,
        max_lat: f64,
        min_zoom: u8,
        max_zoom: u8,
    ) -> Result<PmtilesExtractor, JsValue> {
        let bbox = LonLatBounds { min_lon, min_lat, max_lon, max_lat };
        let inner = Extractor::new(ExtractOptions::new(bbox, min_zoom, max_zoom))
            .map_err(jerr("extract"))?;
        Ok(PmtilesExtractor { inner: Some(inner) })
    }

    /// Cap on addressed tiles (default 2,000,000). Raise for huge desktop
    /// extracts; lower to fail fast in memory-constrained embeds. Must be a
    /// finite non-negative safe integer (`<= Number.MAX_SAFE_INTEGER`);
    /// non-finite values such as `Infinity` or `NaN` are rejected.
    pub fn set_max_tiles(&mut self, max_tiles: f64) -> Result<(), JsValue> {
        self.set_max_tiles_impl(max_tiles)
            .map_err(|e| JsValue::from_str(&e))
    }

    /// Coalesce tile-data requests whose byte gap is at most this (default
    /// 65,536). Larger values trade overfetch for fewer HTTP round-trips. Must
    /// be a finite non-negative safe integer (`<= Number.MAX_SAFE_INTEGER`);
    /// non-finite values such as `Infinity` or `NaN` are rejected.
    pub fn set_max_range_gap(&mut self, max_gap: f64) -> Result<(), JsValue> {
        self.set_max_range_gap_impl(max_gap)
            .map_err(|e| JsValue::from_str(&e))
    }

    /// Outstanding byte ranges the host should fetch, as a JSON array of
    /// `{"offset":n,"length":n}`. Empty array when nothing is outstanding.
    pub fn wanted_json(&self) -> Result<String, JsValue> {
        let parts: Vec<String> = self
            .inner()?
            .wanted()
            .iter()
            .map(|r| format!("{{\"offset\":{},\"length\":{}}}", r.offset, r.length))
            .collect();
        Ok(format!("[{}]", parts.join(",")))
    }

    /// Hand back the bytes of one `wanted_json()` range, identified by its
    /// offset. Ranges may be fed in any order.
    pub fn feed(&mut self, offset: f64, bytes: &[u8]) -> Result<(), JsValue> {
        self.feed_impl(offset, bytes)
            .map_err(|e| JsValue::from_str(&e))
    }

    /// True once every needed range has been fed; `finish()` is then valid.
    #[wasm_bindgen(getter)]
    pub fn done(&self) -> bool {
        self.inner.as_ref().is_some_and(|ex| ex.is_done())
    }

    /// Source archive header as JSON (`{}` until the first feed): zooms,
    /// bounds, tile type/compression, tile counts. Lets a UI validate the
    /// request and describe the source before committing to the download.
    pub fn header_json(&self) -> Result<String, JsValue> {
        let ex = self.inner()?;
        Ok(match ex.header() {
            None => "{}".to_string(),
            Some(h) => {
                let b = h.bounds();
                format!(
                    "{{\"tile_type\":{},\"tile_compression\":{},\"min_zoom\":{},\"max_zoom\":{},\
                     \"num_addressed_tiles\":{},\"bounds\":[{},{},{},{}]}}",
                    h.tile_type,
                    h.tile_compression,
                    h.min_zoom,
                    h.max_zoom,
                    h.num_addressed_tiles,
                    crate::json_f64(b.min_lon),
                    crate::json_f64(b.min_lat),
                    crate::json_f64(b.max_lon),
                    crate::json_f64(b.max_lat),
                )
            }
        })
    }

    /// Progress as JSON: `{"phase":"header|directories|data|done",
    /// "tiles_selected":n,"blobs_total":n,"data_bytes_total":n,
    /// "data_bytes_received":n,"estimated_output_bytes":n}`.
    pub fn progress_json(&self) -> Result<String, JsValue> {
        let p = self.inner()?.progress();
        Ok(format!(
            "{{\"phase\":\"{}\",\"tiles_selected\":{},\"blobs_total\":{},\
             \"data_bytes_total\":{},\"data_bytes_received\":{},\
             \"estimated_output_bytes\":{}}}",
            p.phase,
            p.tiles_selected,
            p.blobs_total,
            p.data_bytes_total,
            p.data_bytes_received,
            p.estimated_output_bytes,
        ))
    }

    /// Assemble the extracted archive. Consumes the extractor's buffers; the
    /// returned `Uint8Array` is a complete `.pmtiles` file.
    pub fn finish(&mut self) -> Result<Vec<u8>, JsValue> {
        self.finish_impl().map_err(|e| JsValue::from_str(&e))
    }
}

/// Maximum integer representable without precision loss in an IEEE 754 `f64`
/// (`Number.MAX_SAFE_INTEGER`, 2^53 - 1).
const MAX_SAFE_INT: f64 = ((1u64 << 53) - 1) as f64;

fn parse_u64_arg(name: &str, v: f64) -> Result<u64, String> {
    if !v.is_finite() || v < 0.0 || v.fract() != 0.0 || v > MAX_SAFE_INT {
        return Err(format!("{name} must be a non-negative safe integer, got {v}"));
    }
    Ok(v as u64)
}

impl PmtilesExtractor {
    fn set_max_tiles_impl(&mut self, max_tiles: f64) -> Result<(), String> {
        let v = parse_u64_arg("max_tiles", max_tiles)?;
        match self.inner.as_mut() {
            Some(ex) => {
                ex.set_max_tiles(v);
                Ok(())
            }
            None => Err("extractor already finished".into()),
        }
    }

    fn set_max_range_gap_impl(&mut self, max_gap: f64) -> Result<(), String> {
        let v = parse_u64_arg("max_range_gap", max_gap)?;
        match self.inner.as_mut() {
            Some(ex) => {
                ex.set_max_range_gap(v);
                Ok(())
            }
            None => Err("extractor already finished".into()),
        }
    }

    fn feed_impl(&mut self, offset: f64, bytes: &[u8]) -> Result<(), String> {
        let off = parse_u64_arg("offset", offset)?;
        self.inner
            .as_mut()
            .ok_or_else(|| "extractor already finished".to_string())?
            .feed(off, bytes)
            .map_err(|e| format!("extract: {e}"))
    }

    fn finish_impl(&mut self) -> Result<Vec<u8>, String> {
        let ex = self
            .inner
            .as_ref()
            .ok_or_else(|| "extractor already finished".to_string())?;
        if !ex.is_done() {
            return Err(
                "extract: protocol error: finish() called before extraction completed".into(),
            );
        }
        self.inner
            .take()
            .expect("checked above")
            .finish()
            .map_err(|e| format!("extract: {e}"))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use geolibre_pmtiles::writer::{build_png, Tile};

    fn sample_archive() -> Vec<u8> {
        let bounds = LonLatBounds { min_lon: -180.0, min_lat: -85.0, max_lon: 180.0, max_lat: 85.0 };
        build_png(vec![Tile { z: 0, x: 0, y: 0, data: b"png".to_vec() }], &bounds, 0, 0).unwrap()
    }

    #[test]
    fn rejects_invalid_f64_arguments() {
        let bounds = LonLatBounds { min_lon: -10.0, min_lat: -10.0, max_lon: 10.0, max_lat: 10.0 };
        let inner = Extractor::new(ExtractOptions::new(bounds, 0, 0)).unwrap();
        let mut ex = PmtilesExtractor { inner: Some(inner) };

        for bad in [-1.0, f64::NAN, f64::INFINITY, f64::NEG_INFINITY, 1.5, 1e20] {
            assert!(ex.set_max_tiles_impl(bad).is_err(), "set_max_tiles accepted {bad}");
            assert!(ex.set_max_range_gap_impl(bad).is_err(), "set_max_range_gap accepted {bad}");
        }
        let archive = sample_archive();
        for bad in [-1.0, f64::NAN, f64::INFINITY, 0.5, 1e20] {
            assert!(ex.feed_impl(bad, &archive).is_err(), "feed accepted offset {bad}");
        }
    }

    #[test]
    fn premature_finish_preserves_extractor_state() {
        let bounds = LonLatBounds { min_lon: -10.0, min_lat: -10.0, max_lon: 10.0, max_lat: 10.0 };
        let inner = Extractor::new(ExtractOptions::new(bounds, 0, 0)).unwrap();
        let mut ex = PmtilesExtractor { inner: Some(inner) };

        assert!(ex.finish_impl().is_err());

        // Extractor must still be usable after a premature finish() call.
        let archive = sample_archive();
        while !ex.done() {
            let wants = ex.inner.as_ref().expect("inner must remain intact").wanted();
            for r in wants {
                let start = r.offset as usize;
                let end = (r.offset + r.length).min(archive.len() as u64) as usize;
                ex.feed_impl(r.offset as f64, &archive[start..end]).unwrap();
            }
        }
        assert!(ex.finish_impl().is_ok());
    }

    #[test]
    fn pmtiles_writer_info_and_get_tile_roundtrip() {
        let mut writer = PmtilesWriter {
            tile_type: TILETYPE_PNG,
            tiles: Vec::new(),
            seen_coords: std::collections::HashSet::new(),
            bounds: Some(LonLatBounds {
                min_lon: -10.0,
                min_lat: -10.0,
                max_lon: 10.0,
                max_lat: 10.0,
            }),
            metadata_json: None,
        };
        writer.add_tile_impl(0, 0, 0, b"tile-z0").unwrap();
        writer.add_tile_impl(1, 1, 0, b"tile-z1").unwrap();
        // Duplicate tile rejected immediately.
        assert!(writer.add_tile_impl(0, 0, 0, b"dup").is_err());
        // Invalid metadata JSON rejected immediately.
        assert!(writer.set_metadata_impl("{not valid json").is_err());
        writer.set_metadata_impl("{\"name\":\"demo\"}").unwrap();
        assert_eq!(writer.tile_count(), 2);

        let bytes = writer.finish_impl().unwrap();
        assert_eq!(writer.tile_count(), 0);

        let info = pmtiles_info_impl(&bytes).unwrap();
        assert!(info.contains("\"ok\":true"), "{info}");
        assert!(info.contains("\"min_zoom\":0"), "{info}");
        assert!(info.contains("\"max_zoom\":1"), "{info}");
        assert!(info.contains("\"num_addressed_tiles\":2"), "{info}");

        assert_eq!(
            pmtiles_get_tile_impl(&bytes, 0, 0, 0).unwrap(),
            Some(b"tile-z0".to_vec())
        );
        assert_eq!(
            pmtiles_get_tile_impl(&bytes, 1, 1, 0).unwrap(),
            Some(b"tile-z1".to_vec())
        );
        assert_eq!(pmtiles_get_tile_impl(&bytes, 1, 0, 1).unwrap(), None);
    }

    #[test]
    fn pmtiles_writer_preserves_tiles_on_failed_finish() {
        let mut writer = PmtilesWriter {
            tile_type: TILETYPE_MVT,
            tiles: Vec::new(),
            seen_coords: std::collections::HashSet::new(),
            bounds: None,
            metadata_json: None,
        };
        // Out-of-range WGS84 bounds rejected.
        assert!(writer.set_bounds_impl(-300.0, -90.0, 300.0, 90.0).is_err());
        writer.set_bounds_impl(-10.0, -10.0, 10.0, 10.0).unwrap();

        writer.add_tile_impl(0, 0, 0, b"tile-z0").unwrap();
        // MVT finish without vector_layers metadata fails and preserves tiles.
        assert!(writer.finish_impl().is_err());
        assert_eq!(writer.tile_count(), 1);
        assert!(writer.set_metadata_impl("{}").is_err());
        writer
            .set_metadata_impl(r#"{"vector_layers":[{"id":"roads"}]}"#)
            .unwrap();
        assert!(writer.finish_impl().is_ok());
        assert_eq!(writer.tile_count(), 0);
    }
}
