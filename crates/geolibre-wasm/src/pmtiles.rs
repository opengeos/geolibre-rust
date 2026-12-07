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
use geolibre_pmtiles::LonLatBounds;

use crate::jerr;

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
}
