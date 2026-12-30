//! WebAssembly bindings for the pure-Rust Whitebox GeoTIFF engine ([`wbgeotiff`]).
//!
//! The whole stack is pure Rust with no C dependencies (no GDAL/PROJ/HDF5),
//! so it compiles to `wasm32-unknown-unknown` and runs in any browser, Node,
//! Deno, or Wasmtime host. All functions operate on in-memory byte buffers.
//!
//! Two layers are exposed:
//! - **Convenience functions** ([`geotiff_info`], [`geotiff_stats`],
//!   [`geotiff_read_band_f64`]) for one-shot use.
//! - **Stateful classes** ([`GeoTiffReader`] parses once and serves many reads;
//!   [`CogBuilder`] encodes Cloud Optimized GeoTIFFs to bytes).
#[cfg(feature = "arrow")]
mod arrow_ipc;
mod binary;
#[cfg(feature = "geoparquet")]
mod geoparquet_mem;
mod vector;
mod lidar;
mod analysis;
mod network;
mod pmtiles;
use wasm_bindgen::prelude::*;
use wbgeotiff::{CogLayout, CogWriter, Compression, GeoKeyDirectory, GeoTiff, GeoTransform, SampleFormat};

/// Install a panic hook so Rust panics surface as readable `console.error`
/// messages instead of an opaque `RuntimeError: unreachable`.
#[wasm_bindgen(start)]
pub fn __start() {
    console_error_panic_hook::set_once();
}

// ───────────────────────── helpers ─────────────────────────

/// Format an `f64` as a JSON value: a finite number, or `null` for NaN /
/// infinity (which are not representable in JSON). Mirrors `JSON.stringify`.
pub(crate) fn json_f64(v: f64) -> String {
    if v.is_finite() { v.to_string() } else { "null".to_string() }
}

/// Escape a string for embedding inside a JSON string literal (RFC 8259).
pub(crate) fn json_escape(s: &str) -> String {
    let mut out = String::with_capacity(s.len());
    for c in s.chars() {
        match c {
            '"' => out.push_str("\\\""),
            '\\' => out.push_str("\\\\"),
            '\x08' => out.push_str("\\b"),
            '\x0c' => out.push_str("\\f"),
            '\n' => out.push_str("\\n"),
            '\r' => out.push_str("\\r"),
            '\t' => out.push_str("\\t"),
            c if (c as u32) < 0x20 => {
                use std::fmt::Write;
                let _ = write!(out, "\\u{:04x}", c as u32);
            }
            c => out.push(c),
        }
    }
    out
}

fn json_opt_f64(v: Option<f64>) -> String {
    v.map(json_f64).unwrap_or_else(|| "null".to_string())
}

fn err_json(msg: &str) -> String {
    format!("{{\"ok\":false,\"error\":\"{}\"}}", json_escape(msg))
}

fn jerr<E: std::fmt::Display>(ctx: &str) -> impl Fn(E) -> JsValue + '_ {
    move |e| JsValue::from_str(&format!("{ctx}: {e}"))
}

fn sample_format_str(sf: SampleFormat) -> String {
    format!("{:?}", sf).to_lowercase()
}

/// Axis-aligned bounds `[min_x, min_y, max_x, max_y]` (dataset CRS) from an
/// affine geo-transform and image size, accounting for rotation and shear by
/// transforming all four corners `(0,0)`, `(w,0)`, `(0,h)`, `(w,h)`.
fn bbox_from_gt(g: &GeoTransform, width: u32, height: u32) -> [f64; 4] {
    let w = width as f64;
    let h = height as f64;
    let corners = [
        (0.0, 0.0),
        (w, 0.0),
        (0.0, h),
        (w, h),
    ];
    let mut min_x = f64::INFINITY;
    let mut min_y = f64::INFINITY;
    let mut max_x = f64::NEG_INFINITY;
    let mut max_y = f64::NEG_INFINITY;
    for (col, row) in corners {
        let x = g.x_origin + col * g.pixel_width + row * g.row_rotation;
        let y = g.y_origin + col * g.col_rotation + row * g.pixel_height;
        min_x = min_x.min(x);
        min_y = min_y.min(y);
        max_x = max_x.max(x);
        max_y = max_y.max(y);
    }
    [min_x, min_y, max_x, max_y]
}

/// Build the source CRS for lon/lat conversion using the pure-Rust
/// `wbprojection` engine (full EPSG support, no PROJ/C). A user-defined
/// projection's PROJ string is preferred (e.g. NLCD's Albers, which has no EPSG
/// code and only reports its geographic base 4326); otherwise the EPSG code.
fn lonlat_crs(epsg: Option<u16>, proj_string: Option<&str>) -> Option<wbprojection::Crs> {
    if let Some(ps) = proj_string {
        if let Ok(c) = wbprojection::from_proj_string(ps) { return Some(c); }
    }
    wbprojection::Crs::from_epsg(epsg? as u32).ok()
}

/// Transform one point from `src` to WGS84 `(lon, lat)`, rejecting implausible
/// results (which catches a wrong/ambiguous CRS tag).
fn project_lonlat(src: &wbprojection::Crs, x: f64, y: f64) -> Option<(f64, f64)> {
    let wgs84 = wbprojection::Crs::wgs84_geographic();
    let (lon, lat) = src.transform_to(x, y, &wgs84).ok()?;
    if lon.is_finite() && lat.is_finite() && lon.abs() <= 180.000_001 && lat.abs() <= 90.000_001 {
        Some((lon, lat))
    } else {
        None
    }
}

/// WGS84 `(lon, lat)` of a single coordinate, or `None` if not convertible.
fn to_lonlat(epsg: Option<u16>, proj_string: Option<&str>, x: f64, y: f64) -> Option<(f64, f64)> {
    project_lonlat(&lonlat_crs(epsg, proj_string)?, x, y)
}

/// `[min_lon, min_lat, max_lon, max_lat]` (WGS84) for a CRS-native bbox.
///
/// The bbox is densified - corners, edge midpoints, and center are reprojected
/// and the min/max taken - so the geographic envelope is correct even for
/// projections where the extremes fall on edges rather than corners. Returns
/// empty if the CRS is not convertible.
fn bounds_lonlat(epsg: Option<u16>, proj_string: Option<&str>, b: [f64; 4]) -> Vec<f64> {
    let src = match lonlat_crs(epsg, proj_string) { Some(c) => c, None => return Vec::new() };
    let (x0, y0, x1, y1) = (b[0], b[1], b[2], b[3]);
    let (mx, my) = ((x0 + x1) / 2.0, (y0 + y1) / 2.0);
    let samples = [
        (x0, y0), (x1, y0), (x0, y1), (x1, y1), // corners
        (mx, y0), (mx, y1), (x0, my), (x1, my), // edge midpoints
        (mx, my),                               // center
    ];
    let (mut min_lon, mut min_lat, mut max_lon, mut max_lat) =
        (f64::INFINITY, f64::INFINITY, f64::NEG_INFINITY, f64::NEG_INFINITY);
    let mut any = false;
    for (x, y) in samples {
        if let Some((lon, lat)) = project_lonlat(&src, x, y) {
            any = true;
            min_lon = min_lon.min(lon); max_lon = max_lon.max(lon);
            min_lat = min_lat.min(lat); max_lat = max_lat.max(lat);
        }
    }
    if any { vec![min_lon, min_lat, max_lon, max_lat] } else { Vec::new() }
}

fn transform_bbox_between_crs(src: &wbprojection::Crs, dst: &wbprojection::Crs, bbox: &[f64]) -> Result<Vec<f64>, JsValue> {
    let (min_x, min_y, max_x, max_y) = (bbox[0], bbox[1], bbox[2], bbox[3]);
    if !(min_x.is_finite() && min_y.is_finite() && max_x.is_finite() && max_y.is_finite())
        || min_x > max_x
        || min_y > max_y
    {
        return Err(JsValue::from_str("bbox must be finite and ordered min <= max"));
    }

    let mut out_min_x = f64::INFINITY;
    let mut out_min_y = f64::INFINITY;
    let mut out_max_x = f64::NEG_INFINITY;
    let mut out_max_y = f64::NEG_INFINITY;

    for i in 0..=8 {
        let t = i as f64 / 8.0;
        let x = min_x + (max_x - min_x) * t;
        let y = min_y + (max_y - min_y) * t;
        let points = [(x, min_y), (x, max_y), (min_x, y), (max_x, y)];
        for (px, py) in points {
            let (tx, ty) = src
                .transform_to(px, py, dst)
                .map_err(|e| JsValue::from_str(&format!("bbox reprojection failed: {e}")))?;
            if tx.is_finite() && ty.is_finite() {
                out_min_x = out_min_x.min(tx);
                out_min_y = out_min_y.min(ty);
                out_max_x = out_max_x.max(tx);
                out_max_y = out_max_y.max(ty);
            }
        }
    }

    if !out_min_x.is_finite() {
        return Err(JsValue::from_str("bbox reprojection produced no finite coordinates"));
    }
    Ok(vec![out_min_x, out_min_y, out_max_x, out_max_y])
}

/// Reproject a bbox between two EPSG CRSs.
///
/// Input and output order is `[min_x, min_y, max_x, max_y]`. The bbox edges are
/// densified so projected extrema that fall along an edge are preserved better
/// than a corner-only transform.
#[wasm_bindgen]
pub fn transform_bbox_epsg(src_epsg: u32, dst_epsg: u32, bbox: Vec<f64>) -> Result<Vec<f64>, JsValue> {
    if bbox.len() != 4 {
        return Err(JsValue::from_str("bbox must contain [min_x,min_y,max_x,max_y]"));
    }
    let (min_x, min_y, max_x, max_y) = (bbox[0], bbox[1], bbox[2], bbox[3]);
    if !(min_x.is_finite() && min_y.is_finite() && max_x.is_finite() && max_y.is_finite())
        || min_x > max_x
        || min_y > max_y
    {
        return Err(JsValue::from_str("bbox must be finite and ordered min <= max"));
    }

    let src = wbprojection::Crs::from_epsg(src_epsg)
        .map_err(|e| JsValue::from_str(&format!("invalid source EPSG:{src_epsg}: {e}")))?;
    if src_epsg == dst_epsg {
        return Ok(bbox);
    }
    let dst = wbprojection::Crs::from_epsg(dst_epsg)
        .map_err(|e| JsValue::from_str(&format!("invalid destination EPSG:{dst_epsg}: {e}")))?;

    transform_bbox_between_crs(&src, &dst, &bbox)
}

fn transform_points_between_crs(src: &wbprojection::Crs, dst: &wbprojection::Crs, xy: &[f64]) -> Result<Vec<f64>, JsValue> {
    if !xy.len().is_multiple_of(2) {
        return Err(JsValue::from_str("coordinates must contain x,y pairs"));
    }
    let mut out = Vec::with_capacity(xy.len());
    for &[x, y] in xy.as_chunks::<2>().0 {
        if !(x.is_finite() && y.is_finite()) {
            out.push(f64::NAN);
            out.push(f64::NAN);
            continue;
        }
        let (tx, ty) = src
            .transform_to(x, y, dst)
            .map_err(|e| JsValue::from_str(&format!("point reprojection failed: {e}")))?;
        out.push(tx);
        out.push(ty);
    }
    Ok(out)
}

/// Reproject x,y coordinate pairs between two EPSG CRSs.
#[wasm_bindgen]
pub fn transform_points_epsg(src_epsg: u32, dst_epsg: u32, xy: Vec<f64>) -> Result<Vec<f64>, JsValue> {
    if !xy.len().is_multiple_of(2) {
        return Err(JsValue::from_str("coordinates must contain x,y pairs"));
    }
    let src = wbprojection::Crs::from_epsg(src_epsg)
        .map_err(|e| JsValue::from_str(&format!("invalid source EPSG:{src_epsg}: {e}")))?;
    if src_epsg == dst_epsg {
        let mut out = Vec::with_capacity(xy.len());
        for &[x, y] in xy.as_chunks::<2>().0 {
            if x.is_finite() && y.is_finite() {
                out.push(x);
                out.push(y);
            } else {
                out.push(f64::NAN);
                out.push(f64::NAN);
            }
        }
        return Ok(out);
    }
    let dst = wbprojection::Crs::from_epsg(dst_epsg)
        .map_err(|e| JsValue::from_str(&format!("invalid destination EPSG:{dst_epsg}: {e}")))?;

    transform_points_between_crs(&src, &dst, &xy)
}

/// Largest full-raster allocation we will attempt, in bytes. WASM is 32-bit
/// (4 GiB linear memory) and the input file already occupies part of it, so we
/// cap whole-raster decodes well below that. Beyond this, callers get a clean
/// error instead of a `capacity overflow` panic (which would poison the module).
const MAX_FULL_READ_BYTES: u64 = 1_200_000_000;

/// Validate that decoding `width * height * bands` elements of `elem_bytes`
/// each will not overflow 32-bit `usize` or blow the memory budget.
fn guard_full_read(width: u32, height: u32, bands: usize, elem_bytes: usize) -> Result<(), String> {
    let cells = (width as u64)
        .checked_mul(height as u64)
        .and_then(|v| v.checked_mul(bands as u64));
    let bytes = cells.and_then(|c| c.checked_mul(elem_bytes as u64));
    match bytes {
        Some(b) if b <= MAX_FULL_READ_BYTES => Ok(()),
        _ => Err(format!(
            "raster too large to fully decode in 32-bit WASM: {}x{} x {} band(s) = {} cells. \
Use geotiff_info for metadata, or stream tiles with CogStream.",
            width, height, bands,
            cells.map(|c| c.to_string()).unwrap_or_else(|| "overflow".into())
        )),
    }
}

/// Decode a single band as `Vec<f64>` using native per-band reads whenever
/// supported by `wbgeotiff`, avoiding a full multi-band `read_all_f64()` decode
/// on multi-band imagery.
fn read_single_band_f64(gt: &GeoTiff, band: usize) -> Result<Vec<f64>, String> {
    let (w, h, bands) = (gt.width(), gt.height(), gt.band_count());
    if band >= bands {
        return Err(format!("band {band} out of range (bands={bands})"));
    }
    let bps = gt.bits_per_sample();
    let sf = gt.sample_format();
    let native_elem_bytes = (bps as usize).div_ceil(8).max(1);
    // On chunky (interleaved) multi-band TIFFs, `wbgeotiff` decodes all bands
    // in the native sample type before extracting one band; guard both that
    // native allocation and the returned single-band `Vec<f64>`.
    guard_full_read(w, h, bands, native_elem_bytes)?;
    match (sf, bps) {
        (SampleFormat::Uint, 8) => {
            guard_full_read(w, h, 1, 8)?;
            gt.read_band_u8(band)
                .map(|v| v.into_iter().map(f64::from).collect())
                .map_err(|e| format!("read: {e}"))
        }
        (SampleFormat::Int, 8) => {
            guard_full_read(w, h, 1, 8)?;
            gt.read_band_i8(band)
                .map(|v| v.into_iter().map(f64::from).collect())
                .map_err(|e| format!("read: {e}"))
        }
        (SampleFormat::Uint, 16) => {
            guard_full_read(w, h, 1, 8)?;
            gt.read_band_u16(band)
                .map(|v| v.into_iter().map(f64::from).collect())
                .map_err(|e| format!("read: {e}"))
        }
        (SampleFormat::Int, 16) => {
            guard_full_read(w, h, 1, 8)?;
            gt.read_band_i16(band)
                .map(|v| v.into_iter().map(f64::from).collect())
                .map_err(|e| format!("read: {e}"))
        }
        (SampleFormat::Uint, 32) => {
            guard_full_read(w, h, 1, 8)?;
            gt.read_band_u32(band)
                .map(|v| v.into_iter().map(f64::from).collect())
                .map_err(|e| format!("read: {e}"))
        }
        (SampleFormat::Int, 32) => {
            guard_full_read(w, h, 1, 8)?;
            gt.read_band_i32(band)
                .map(|v| v.into_iter().map(f64::from).collect())
                .map_err(|e| format!("read: {e}"))
        }
        (SampleFormat::IeeeFloat, 32) => {
            guard_full_read(w, h, 1, 8)?;
            gt.read_band_f32(band)
                .map(|v| v.into_iter().map(f64::from).collect())
                .map_err(|e| format!("read: {e}"))
        }
        _ => {
            guard_full_read(w, h, bands, 8)?;
            let all = gt.read_all_f64().map_err(|e| format!("read: {e}"))?;
            if bands <= 1 {
                Ok(all)
            } else {
                Ok(all.into_iter().skip(band).step_by(bands).collect())
            }
        }
    }
}

/// Compute min/max/mean/valid over `band` (0-based), returned as a JSON string.
fn band_stats_json_from(gt: &GeoTiff, band: usize) -> String {
    let (w, h, bands) = (gt.width(), gt.height(), gt.band_count());
    let epsg = gt.epsg().map(|e| e.to_string()).unwrap_or_else(|| "null".into());
    let values = match read_single_band_f64(gt, band) {
        Ok(v) => v,
        Err(e) => return err_json(&e),
    };
    let nodata = gt.no_data();
    let (mut min, mut max, mut sum, mut count) = (f64::INFINITY, f64::NEG_INFINITY, 0.0f64, 0u64);
    for v in values {
        if !v.is_finite() { continue; }
        if let Some(nd) = nodata { if v == nd { continue; } }
        if v < min { min = v; }
        if v > max { max = v; }
        sum += v;
        count += 1;
    }
    if count == 0 {
        return format!(
            "{{\"ok\":true,\"width\":{w},\"height\":{h},\"bands\":{bands},\"band\":{band},\"epsg\":{epsg},\
\"valid\":0,\"min\":null,\"max\":null,\"mean\":null}}"
        );
    }
    let mean = sum / count as f64;
    format!(
        "{{\"ok\":true,\"width\":{w},\"height\":{h},\"bands\":{bands},\"band\":{band},\"epsg\":{epsg},\
\"valid\":{count},\"min\":{},\"max\":{},\"mean\":{}}}",
        json_f64(min), json_f64(max), json_f64(mean)
    )
}

/// Compute min/max/mean/valid over band 0, returned as a JSON string.
fn stats_json_from(gt: &GeoTiff) -> String {
    band_stats_json_from(gt, 0)
}

/// Format shared GeoTIFF metadata JSON used by both [`geotiff_info`] and
/// [`GeoTiffReader::info_json`].
#[allow(clippy::too_many_arguments)]
fn format_geotiff_info(
    width: u32,
    height: u32,
    bands: usize,
    epsg: Option<u16>,
    proj_string: Option<&str>,
    nodata: Option<f64>,
    bits_per_sample: u16,
    sample_format: SampleFormat,
    compression: Compression,
    tiled: bool,
    is_bigtiff: bool,
    geo_transform: Option<&GeoTransform>,
) -> String {
    let epsg_json = epsg.map(|e| e.to_string()).unwrap_or_else(|| "null".into());
    let (bbox, center, center_lonlat, bbox_lonlat) = match geo_transform {
        Some(g) => {
            let b = bbox_from_gt(g, width, height);
            let cx = (b[0] + b[2]) / 2.0;
            let cy = (b[1] + b[3]) / 2.0;
            let bbox = format!(
                "[{},{},{},{}]",
                json_f64(b[0]), json_f64(b[1]), json_f64(b[2]), json_f64(b[3])
            );
            let center = format!("[{},{}]", json_f64(cx), json_f64(cy));
            let cll = match to_lonlat(epsg, proj_string, cx, cy) {
                Some((lon, lat)) => format!("[{},{}]", json_f64(lon), json_f64(lat)),
                None => "null".into(),
            };
            let bll = match bounds_lonlat(epsg, proj_string, b).as_slice() {
                [a, c, d, e] => format!(
                    "[{},{},{},{}]",
                    json_f64(*a), json_f64(*c), json_f64(*d), json_f64(*e)
                ),
                _ => "null".into(),
            };
            (bbox, center, cll, bll)
        }
        None => ("null".into(), "null".into(), "null".into(), "null".into()),
    };
    format!(
        "{{\"ok\":true,\"width\":{width},\"height\":{height},\"bands\":{bands},\"epsg\":{epsg_json},\"nodata\":{},\
\"bits_per_sample\":{bits_per_sample},\"sample_format\":\"{}\",\"compression\":\"{}\",\"tiled\":{tiled},\"bigtiff\":{is_bigtiff},\
\"bbox\":{bbox},\"center\":{center},\"center_lonlat\":{center_lonlat},\"bbox_lonlat\":{bbox_lonlat}}}",
        json_opt_f64(nodata),
        json_escape(&sample_format_str(sample_format)),
        json_escape(&format!("{compression:?}")),
    )
}

// ───────────────────────── convenience functions ─────────────────────────

/// Decode only a GeoTIFF's header and return its metadata as JSON. O(header)
/// memory, so it works on multi-gigabyte rasters that whole-image reads cannot
/// fit in WASM's 4 GiB address space.
///
/// `{"ok":true,"width","height","bands","epsg"|null,"nodata"|null,
///   "bits_per_sample","sample_format","compression","tiled","bigtiff"}`
#[wasm_bindgen]
pub fn geotiff_info(data: &[u8]) -> String {
    let m = match GeoTiff::peek_meta(data) {
        Ok(m) => m,
        Err(e) => return err_json(&format!("decode: {e}")),
    };
    format_geotiff_info(
        m.width,
        m.height,
        m.bands.into(),
        m.epsg,
        m.proj_string.as_deref(),
        m.no_data,
        m.bits_per_sample,
        m.sample_format,
        m.compression,
        m.tiled,
        m.is_bigtiff,
        m.geo_transform.as_ref(),
    )
}

/// Decode a GeoTIFF and return band-0 summary statistics as JSON:
/// `{"ok":true,"width","height","bands","band","epsg","valid","min","max","mean"}`.
#[wasm_bindgen]
pub fn geotiff_stats(data: &[u8]) -> String {
    match GeoTiff::from_bytes(data) {
        Ok(gt) => stats_json_from(&gt),
        Err(e) => err_json(&format!("decode: {e}")),
    }
}

/// Decode a GeoTIFF and return summary statistics for 0-based `band` as JSON.
#[wasm_bindgen]
pub fn geotiff_band_stats(data: &[u8], band: usize) -> String {
    match GeoTiff::from_bytes(data) {
        Ok(gt) => band_stats_json_from(&gt, band),
        Err(e) => err_json(&format!("decode: {e}")),
    }
}

/// Read a single band of pixel values as an `f64` `Float64Array` (any on-disk
/// sample format is converted), row-major, length `width * height`.
#[wasm_bindgen]
pub fn geotiff_read_band_f64(data: &[u8], band: usize) -> Result<Vec<f64>, JsValue> {
    GeoTiffReader::new(data)?.read_band_f64(band)
}

/// Semantic version of this crate, exposed for runtime feature detection.
#[wasm_bindgen]
pub fn version() -> String {
    env!("CARGO_PKG_VERSION").to_string()
}

// ───────────────────────── GeoTiffReader ─────────────────────────

/// A parsed GeoTIFF held in memory. Construct once, then call the accessor and
/// `read_*` methods many times without re-parsing the file.
#[wasm_bindgen]
pub struct GeoTiffReader {
    inner: GeoTiff,
    tiled: bool,
}

#[wasm_bindgen]
impl GeoTiffReader {
    /// Parse a GeoTIFF / BigTIFF / COG from raw bytes.
    #[wasm_bindgen(constructor)]
    pub fn new(data: &[u8]) -> Result<GeoTiffReader, JsValue> {
        let tiled = GeoTiff::peek_meta(data).map(|m| m.tiled).unwrap_or(false);
        let inner = GeoTiff::from_bytes(data).map_err(jerr("decode"))?;
        Ok(GeoTiffReader { inner, tiled })
    }

    // ── metadata accessors ──
    #[wasm_bindgen(getter)]
    pub fn width(&self) -> u32 { self.inner.width() }
    #[wasm_bindgen(getter)]
    pub fn height(&self) -> u32 { self.inner.height() }
    #[wasm_bindgen(getter)]
    pub fn bands(&self) -> usize { self.inner.band_count() }
    #[wasm_bindgen(getter)]
    pub fn bits_per_sample(&self) -> u16 { self.inner.bits_per_sample() }
    #[wasm_bindgen(getter)]
    pub fn sample_format(&self) -> String { sample_format_str(self.inner.sample_format()) }
    #[wasm_bindgen(getter)]
    pub fn compression(&self) -> String { format!("{:?}", self.inner.compression()) }
    #[wasm_bindgen(getter)]
    pub fn is_bigtiff(&self) -> bool { self.inner.is_bigtiff }
    /// EPSG code, or `undefined` if the file is not georeferenced by EPSG.
    #[wasm_bindgen(getter)]
    pub fn epsg(&self) -> Option<u32> { self.inner.epsg().map(|e| e as u32) }
    /// PROJ string of a user-defined projected CRS (no EPSG code, e.g. ESRI:102567
    /// Lo29), built from the projection GeoKeys, or `undefined`.
    #[wasm_bindgen(getter)]
    pub fn proj_string(&self) -> Option<String> { self.inner.proj_string() }
    /// No-data sentinel, or `undefined` if none is declared.
    #[wasm_bindgen(getter)]
    pub fn nodata(&self) -> Option<f64> { self.inner.no_data() }

    /// Affine geo-transform as `[x_origin, pixel_width, row_rotation,
    /// y_origin, col_rotation, pixel_height]`, or an empty array if absent.
    pub fn geo_transform(&self) -> Vec<f64> {
        match self.inner.geo_transform() {
            Some(g) => vec![g.x_origin, g.pixel_width, g.row_rotation,
                            g.y_origin, g.col_rotation, g.pixel_height],
            None => Vec::new(),
        }
    }

    fn computed_bbox(&self) -> Option<[f64; 4]> {
        self.inner
            .geo_transform()
            .map(|g| bbox_from_gt(g, self.inner.width(), self.inner.height()))
    }

    /// Bounding box as `[min_x, min_y, max_x, max_y]`, or empty if not georeferenced.
    pub fn bounding_box(&self) -> Vec<f64> {
        match self.computed_bbox() {
            Some(b) => b.to_vec(),
            None => Vec::new(),
        }
    }

    /// Image center `[x, y]` in the dataset CRS, or empty if not georeferenced.
    pub fn center(&self) -> Vec<f64> {
        match self.computed_bbox() {
            Some(b) => vec![(b[0] + b[2]) / 2.0, (b[1] + b[3]) / 2.0],
            None => Vec::new(),
        }
    }

    /// Image center `[lon, lat]` in WGS84 degrees, or empty if not georeferenced
    /// or the CRS is not convertible.
    pub fn center_lonlat(&self) -> Vec<f64> {
        let Some(b) = self.computed_bbox() else { return Vec::new() };
        let cx = (b[0] + b[2]) / 2.0;
        let cy = (b[1] + b[3]) / 2.0;
        match to_lonlat(self.inner.epsg(), self.inner.proj_string().as_deref(), cx, cy) {
            Some((lon, lat)) => vec![lon, lat],
            None => Vec::new(),
        }
    }

    /// Bounds `[min_lon, min_lat, max_lon, max_lat]` in WGS84 degrees, or empty
    /// if not convertible.
    pub fn bounds_lonlat(&self) -> Vec<f64> {
        match self.computed_bbox() {
            Some(b) => bounds_lonlat(self.inner.epsg(), self.inner.proj_string().as_deref(), b),
            None => Vec::new(),
        }
    }

    /// GDAL value transform as `[scale, offset]` (physical = raw*scale+offset),
    /// or empty if none. Apply to `read_*` outputs to get physical values.
    pub fn value_transform(&self) -> Vec<f64> {
        match self.inner.value_transform() {
            Some(t) => vec![t.scale, t.offset],
            None => Vec::new(),
        }
    }

    /// Full metadata as a JSON string (same shape as [`geotiff_info`]).
    pub fn info_json(&self) -> String {
        format_geotiff_info(
            self.inner.width(),
            self.inner.height(),
            self.inner.band_count(),
            self.inner.epsg(),
            self.inner.proj_string().as_deref(),
            self.inner.no_data(),
            self.inner.bits_per_sample(),
            self.inner.sample_format(),
            self.inner.compression(),
            self.tiled,
            self.inner.is_bigtiff,
            self.inner.geo_transform(),
        )
    }

    /// Band-0 statistics as a JSON string (same shape as [`geotiff_stats`]).
    pub fn stats_json(&self) -> String { stats_json_from(&self.inner) }

    /// Statistics for 0-based `band` as a JSON string (same shape as [`geotiff_band_stats`]).
    pub fn band_stats_json(&self, band: usize) -> String {
        band_stats_json_from(&self.inner, band)
    }

    // ── data reads ──
    fn check_band(&self, band: usize) -> Result<(), JsValue> {
        let n = self.inner.band_count();
        if band >= n {
            return Err(JsValue::from_str(&format!("band {band} out of range (bands={n})")));
        }
        Ok(())
    }

    /// Read a band as `f64`, converting from any on-disk type. `Float64Array`.
    /// Uses single-band decoding when supported to avoid decoding unrelated bands.
    pub fn read_band_f64(&self, band: usize) -> Result<Vec<f64>, JsValue> {
        read_single_band_f64(&self.inner, band).map_err(|e| JsValue::from_str(&e))
    }

    /// Read every band as `f64`, interleaved per pixel (`band0,band1,...`).
    pub fn read_all_f64(&self) -> Result<Vec<f64>, JsValue> {
        guard_full_read(self.inner.width(), self.inner.height(), self.inner.band_count(), 8)
            .map_err(|e| JsValue::from_str(&e))?;
        self.inner.read_all_f64().map_err(jerr("read"))
    }

    // Guard a native full-image decode (the engine decodes all tiles/strips at
    // `elem_bytes` per sample) against 32-bit overflow / memory blowup.
    fn guard_native(&self, band: usize, elem_bytes: usize) -> Result<(), JsValue> {
        self.check_band(band)?;
        guard_full_read(self.inner.width(), self.inner.height(), self.inner.band_count(), elem_bytes)
            .map_err(|e| JsValue::from_str(&e))
    }

    /// Read a band's raw, undecoded-to-native bytes. `Uint8Array`.
    pub fn read_band_bytes(&self, band: usize) -> Result<Vec<u8>, JsValue> {
        self.guard_native(band, (self.inner.bits_per_sample() as usize).div_ceil(8))?;
        self.inner.read_band_bytes(band).map_err(jerr("read"))
    }

    // Native typed reads: these require the band's on-disk type to match and
    // error otherwise. Use `read_band_f64` for format-agnostic access.
    /// Native `u8` band. `Uint8Array`.
    pub fn read_band_u8(&self, band: usize) -> Result<Vec<u8>, JsValue> {
        self.guard_native(band, 1)?; self.inner.read_band_u8(band).map_err(jerr("read"))
    }
    /// Native `i8` band. `Int8Array`.
    pub fn read_band_i8(&self, band: usize) -> Result<Vec<i8>, JsValue> {
        self.guard_native(band, 1)?; self.inner.read_band_i8(band).map_err(jerr("read"))
    }
    /// Native `u16` band. `Uint16Array`.
    pub fn read_band_u16(&self, band: usize) -> Result<Vec<u16>, JsValue> {
        self.guard_native(band, 2)?; self.inner.read_band_u16(band).map_err(jerr("read"))
    }
    /// Native `i16` band. `Int16Array`.
    pub fn read_band_i16(&self, band: usize) -> Result<Vec<i16>, JsValue> {
        self.guard_native(band, 2)?; self.inner.read_band_i16(band).map_err(jerr("read"))
    }
    /// Native `u32` band. `Uint32Array`.
    pub fn read_band_u32(&self, band: usize) -> Result<Vec<u32>, JsValue> {
        self.guard_native(band, 4)?; self.inner.read_band_u32(band).map_err(jerr("read"))
    }
    /// Native `i32` band. `Int32Array`.
    pub fn read_band_i32(&self, band: usize) -> Result<Vec<i32>, JsValue> {
        self.guard_native(band, 4)?; self.inner.read_band_i32(band).map_err(jerr("read"))
    }
    /// Native `f32` band. `Float32Array`.
    pub fn read_band_f32(&self, band: usize) -> Result<Vec<f32>, JsValue> {
        self.guard_native(band, 4)?; self.inner.read_band_f32(band).map_err(jerr("read"))
    }
}

// ───────────────────────── CogBuilder (writer) ─────────────────────────

/// Builder for encoding a Cloud Optimized GeoTIFF (tiled, with overviews and
/// GDAL ghost metadata) to bytes. A COG is also a valid plain GeoTIFF.
///
/// Configure with the `set_*` methods, then call one of `write_*` with the
/// pixel data to get a `Uint8Array` of the encoded file.
#[wasm_bindgen]
pub struct CogBuilder {
    width: u32,
    height: u32,
    bands: u16,
    epsg: Option<u16>,
    user_crs: Option<GeoKeyDirectory>,
    nodata: Option<f64>,
    geo_transform: Option<[f64; 6]>,
    compression: Compression,
    tile_size: Option<u32>,
    bigtiff: bool,
    overview_levels: Option<Vec<u32>>,
}

#[wasm_bindgen]
impl CogBuilder {
    /// New builder for a `width` x `height` raster with `bands` bands.
    #[wasm_bindgen(constructor)]
    pub fn new(width: u32, height: u32, bands: u16) -> CogBuilder {
        CogBuilder {
            width, height, bands: bands.max(1),
            epsg: None, user_crs: None, nodata: None, geo_transform: None,
            compression: Compression::Deflate, tile_size: None,
            bigtiff: false, overview_levels: None,
        }
    }

    /// Set the EPSG code (1..=65535).
    /// Replaces any CRS set by `set_proj_string`.
    pub fn set_epsg(&mut self, epsg: u32) {
        if (1..=65535).contains(&epsg) {
            self.epsg = Some(epsg as u16);
            self.user_crs = None;
        }
    }
    /// Set a user-defined projected CRS from a PROJ string (as returned by
    /// `GeoTiffReader.proj_string`), for a CRS with no EPSG code. Replaces any
    /// EPSG code set by `set_epsg`. Throws for a projection the GeoKey encoder
    /// does not cover.
    pub fn set_proj_string(&mut self, proj: &str) -> Result<(), JsValue> {
        let gkd = GeoKeyDirectory::from_proj_string(proj)
            .ok_or_else(|| JsValue::from_str(&format!("unsupported PROJ string: {proj}")))?;
        self.user_crs = Some(gkd);
        self.epsg = None;
        Ok(())
    }
    /// Set the no-data sentinel value.
    pub fn set_nodata(&mut self, v: f64) { self.nodata = Some(v); }
    /// Set the full affine geo-transform:
    /// `[x_origin, pixel_width, row_rotation, y_origin, col_rotation, pixel_height]`.
    pub fn set_geo_transform(&mut self, gt: Vec<f64>) -> Result<(), JsValue> {
        if gt.len() != 6 { return Err(JsValue::from_str("geo_transform needs 6 values")); }
        self.geo_transform = Some([gt[0], gt[1], gt[2], gt[3], gt[4], gt[5]]);
        Ok(())
    }
    /// Convenience: north-up geo-transform from upper-left origin and pixel size.
    pub fn set_origin(&mut self, x_min: f64, y_max: f64, pixel_size: f64) {
        self.geo_transform = Some([x_min, pixel_size, 0.0, y_max, 0.0, -pixel_size]);
    }
    /// Compression: `none`, `lzw`, `deflate`, `packbits`, `webp`, `jpeg`, `jpegxl`.
    pub fn set_compression(&mut self, name: &str) -> Result<(), JsValue> {
        self.compression = match name.to_lowercase().as_str() {
            "none" => Compression::None,
            "lzw" => Compression::Lzw,
            "deflate" | "zip" => Compression::Deflate,
            "packbits" => Compression::PackBits,
            "webp" => Compression::WebP,
            "jpeg" => Compression::Jpeg,
            "jpegxl" | "jxl" => Compression::JpegXl,
            other => return Err(JsValue::from_str(&format!("unknown compression: {other}"))),
        };
        Ok(())
    }
    /// Internal tile size in pixels (default 512).
    pub fn set_tile_size(&mut self, px: u32) { self.tile_size = Some(px); }
    /// Force BigTIFF (64-bit offsets) for very large outputs.
    pub fn set_bigtiff(&mut self, on: bool) { self.bigtiff = on; }
    /// Explicit overview decimation factors (e.g. `[2,4,8]`); empty disables overviews.
    pub fn set_overview_levels(&mut self, levels: Vec<u32>) { self.overview_levels = Some(levels); }

    fn build(&self) -> CogWriter {
        let mut w = CogWriter::new(self.width, self.height, self.bands)
            .compression(self.compression);
        if let Some(e) = self.epsg {
            w = w.epsg(e);
        } else if let Some(ref gkd) = self.user_crs {
            w = w.geo_key_directory(gkd.clone());
        }
        if let Some(nd) = self.nodata { w = w.no_data(nd); }
        if let Some(g) = self.geo_transform {
            w = w.geo_transform(GeoTransform::new(g[0], g[1], g[2], g[3], g[4], g[5]));
        }
        if let Some(ts) = self.tile_size { w = w.tile_size(ts); }
        if self.bigtiff { w = w.bigtiff(true); }
        if let Some(ref lv) = self.overview_levels { w = w.overview_levels(lv.clone()); }
        w
    }

    fn check_len(&self, len: usize) -> Result<(), JsValue> {
        self.check_len_impl(len).map_err(|e| JsValue::from_str(&e))
    }

    /// Encode `u8` pixel data to a COG. `Uint8Array`.
    pub fn write_u8(&self, data: &[u8]) -> Result<Vec<u8>, JsValue> {
        self.check_len(data.len())?;
        self.build().write_u8_to_vec(data).map_err(jerr("write"))
    }
    /// Encode `i8` pixel data (`Int8Array`) to a COG. `Uint8Array`.
    pub fn write_i8(&self, data: &[i8]) -> Result<Vec<u8>, JsValue> {
        self.check_len(data.len())?;
        self.build().write_i8_to_vec(data).map_err(jerr("write"))
    }
    /// Encode `u16` pixel data (`Uint16Array`) to a COG. `Uint8Array`.
    pub fn write_u16(&self, data: &[u16]) -> Result<Vec<u8>, JsValue> {
        self.check_len(data.len())?;
        self.build().write_u16_to_vec(data).map_err(jerr("write"))
    }
    /// Encode `i16` pixel data (`Int16Array`) to a COG. `Uint8Array`.
    pub fn write_i16(&self, data: &[i16]) -> Result<Vec<u8>, JsValue> {
        self.check_len(data.len())?;
        self.build().write_i16_to_vec(data).map_err(jerr("write"))
    }
    /// Encode `u32` pixel data (`Uint32Array`) to a COG. `Uint8Array`.
    pub fn write_u32(&self, data: &[u32]) -> Result<Vec<u8>, JsValue> {
        self.check_len(data.len())?;
        self.build().write_u32_to_vec(data).map_err(jerr("write"))
    }
    /// Encode `i32` pixel data (`Int32Array`) to a COG. `Uint8Array`.
    pub fn write_i32(&self, data: &[i32]) -> Result<Vec<u8>, JsValue> {
        self.check_len(data.len())?;
        self.build().write_i32_to_vec(data).map_err(jerr("write"))
    }
    /// Encode `f32` pixel data to a COG. `Uint8Array`.
    pub fn write_f32(&self, data: &[f32]) -> Result<Vec<u8>, JsValue> {
        self.check_len(data.len())?;
        self.build().write_f32_to_vec(data).map_err(jerr("write"))
    }
    /// Encode `f64` pixel data to a COG. `Uint8Array`.
    pub fn write_f64(&self, data: &[f64]) -> Result<Vec<u8>, JsValue> {
        self.check_len(data.len())?;
        self.build().write_f64_to_vec(data).map_err(jerr("write"))
    }
}

impl CogBuilder {
    fn check_len_impl(&self, len: usize) -> Result<(), String> {
        if self.width == 0 || self.height == 0 || self.bands == 0 {
            return Err(format!(
                "invalid raster dimensions: {}x{}x{} (must be non-zero)",
                self.width, self.height, self.bands
            ));
        }
        let expected = usize::try_from(self.width)
            .ok()
            .and_then(|w| usize::try_from(self.height).ok().and_then(|h| w.checked_mul(h)))
            .and_then(|wh| wh.checked_mul(usize::from(self.bands)))
            .ok_or_else(|| {
                format!(
                    "raster dimensions overflow usize: {}x{}x{}",
                    self.width, self.height, self.bands
                )
            })?;
        if len != expected {
            return Err(format!("data length {len} != width*height*bands {expected}"));
        }
        Ok(())
    }
}

// ───────────────────────── CogStream (range-request reading) ─────────────────────────

/// Range-request reader for a (tiled) Cloud Optimized GeoTIFF.
///
/// The wasm module does no network I/O itself; this class parses the header and
/// tells the JS host exactly which byte ranges to fetch, then decodes the tiles
/// the host fetches. Typical flow:
///
/// 1. Range-fetch the first chunk of the file (e.g. 0..1 MiB) and
///    `new CogStream(headerBytes)`. If it throws "need more header bytes", fetch
///    a larger prefix and retry.
/// 2. Pick a level (0 = full res, higher = overviews) and a pixel window.
/// 3. `tiles_for_window(level, x, y, w, h)` returns the tiles and their byte
///    ranges; range-fetch each, then `decode_tile_f64(level, bytes)`.
#[wasm_bindgen]
pub struct CogStream {
    layout: CogLayout,
}

#[wasm_bindgen]
impl CogStream {
    /// Parse a COG's tile layout from front-of-file header bytes.
    #[wasm_bindgen(constructor)]
    pub fn new(header_bytes: &[u8]) -> Result<CogStream, JsValue> {
        let layout = GeoTiff::parse_cog_layout(header_bytes).map_err(jerr("header"))?;
        Ok(CogStream { layout })
    }

    /// Number of resolution levels (1 + overview count).
    #[wasm_bindgen(getter)]
    pub fn num_levels(&self) -> usize { self.layout.levels.len() }
    /// EPSG code of the full-resolution level, if any.
    #[wasm_bindgen(getter)]
    pub fn epsg(&self) -> Option<u32> { self.layout.epsg.map(|e| e as u32) }
    /// True when the COG CRS is represented by a user-defined projection string.
    #[wasm_bindgen(getter)]
    pub fn has_projection_string(&self) -> bool { self.layout.proj_string.is_some() }
    /// No-data sentinel, if declared.
    #[wasm_bindgen(getter)]
    pub fn nodata(&self) -> Option<f64> { self.layout.no_data }

    /// Level-0 geo-transform `[x_origin, pixel_width, row_rot, y_origin, col_rot,
    /// pixel_height]`, or empty if not georeferenced.
    pub fn geo_transform(&self) -> Vec<f64> {
        match self.layout.geo_transform.as_ref() {
            Some(g) => vec![g.x_origin, g.pixel_width, g.row_rotation,
                            g.y_origin, g.col_rotation, g.pixel_height],
            None => Vec::new(),
        }
    }

    // Full-resolution bbox (dataset CRS) from the level-0 geo-transform.
    fn bbox(&self) -> Option<[f64; 4]> {
        let g = self.layout.geo_transform.as_ref()?;
        let l0 = self.layout.levels.first()?;
        Some(bbox_from_gt(g, l0.width, l0.height))
    }

    /// Bounding box `[min_x, min_y, max_x, max_y]` in the dataset CRS, or empty.
    pub fn bounding_box(&self) -> Vec<f64> {
        self.bbox().map(|b| b.to_vec()).unwrap_or_default()
    }

    /// Image center `[x, y]` in the dataset CRS, or empty.
    pub fn center(&self) -> Vec<f64> {
        match self.bbox() {
            Some(b) => vec![(b[0] + b[2]) / 2.0, (b[1] + b[3]) / 2.0],
            None => Vec::new(),
        }
    }

    /// Image center `[lon, lat]` in WGS84 degrees, or empty if not convertible.
    pub fn center_lonlat(&self) -> Vec<f64> {
        let ps = self.layout.proj_string.as_deref();
        match self.bbox() {
            Some(b) => match to_lonlat(self.layout.epsg, ps, (b[0] + b[2]) / 2.0, (b[1] + b[3]) / 2.0) {
                Some((lon, lat)) => vec![lon, lat],
                None => Vec::new(),
            },
            None => Vec::new(),
        }
    }

    /// Bounds `[min_lon, min_lat, max_lon, max_lat]` in WGS84 degrees, or empty.
    pub fn bounds_lonlat(&self) -> Vec<f64> {
        match self.bbox() {
            Some(b) => bounds_lonlat(self.layout.epsg, self.layout.proj_string.as_deref(), b),
            None => Vec::new(),
        }
    }

    /// Reproject a bbox from `bbox_epsg` into this COG's dataset CRS.
    ///
    /// The COG projection string is preferred over its EPSG tag when available,
    /// because some user-defined projected GeoTIFFs expose only their geographic
    /// base EPSG code.
    pub fn bbox_to_dataset_crs(&self, bbox_epsg: u32, bbox: Vec<f64>) -> Result<Vec<f64>, JsValue> {
        if bbox.len() != 4 {
            return Err(JsValue::from_str("bbox must contain [min_x,min_y,max_x,max_y]"));
        }
        let src = wbprojection::Crs::from_epsg(bbox_epsg)
            .map_err(|e| JsValue::from_str(&format!("invalid bbox EPSG:{bbox_epsg}: {e}")))?;
        let dst = lonlat_crs(self.layout.epsg, self.layout.proj_string.as_deref())
            .ok_or_else(|| JsValue::from_str("COG has no supported CRS"))?;
        transform_bbox_between_crs(&src, &dst, &bbox)
    }

    /// Reproject x,y coordinate pairs from an EPSG CRS into this COG's dataset CRS.
    pub fn points_to_dataset_crs(&self, src_epsg: u32, xy: Vec<f64>) -> Result<Vec<f64>, JsValue> {
        let src = wbprojection::Crs::from_epsg(src_epsg)
            .map_err(|e| JsValue::from_str(&format!("invalid source EPSG:{src_epsg}: {e}")))?;
        let dst = lonlat_crs(self.layout.epsg, self.layout.proj_string.as_deref())
            .ok_or_else(|| JsValue::from_str("COG has no supported CRS"))?;
        transform_points_between_crs(&src, &dst, &xy)
    }

    /// Reproject x,y coordinate pairs from this COG's dataset CRS to an EPSG CRS.
    pub fn points_from_dataset_crs(&self, dst_epsg: u32, xy: Vec<f64>) -> Result<Vec<f64>, JsValue> {
        let src = lonlat_crs(self.layout.epsg, self.layout.proj_string.as_deref())
            .ok_or_else(|| JsValue::from_str("COG has no supported CRS"))?;
        let dst = wbprojection::Crs::from_epsg(dst_epsg)
            .map_err(|e| JsValue::from_str(&format!("invalid destination EPSG:{dst_epsg}: {e}")))?;
        transform_points_between_crs(&src, &dst, &xy)
    }

    /// JSON array describing every level: `[{level,width,height,tile_width,
    /// tile_height,tiles_x,tiles_y,bands,bits_per_sample,sample_format,compression}]`.
    pub fn levels_json(&self) -> String {
        let mut parts = Vec::with_capacity(self.layout.levels.len());
        for (i, lv) in self.layout.levels.iter().enumerate() {
            parts.push(format!(
                "{{\"level\":{},\"width\":{},\"height\":{},\"tile_width\":{},\"tile_height\":{},\
\"tiles_x\":{},\"tiles_y\":{},\"bands\":{},\"bits_per_sample\":{},\"sample_format\":\"{}\",\"compression\":\"{:?}\"}}",
                i, lv.width, lv.height, lv.tile_width, lv.tile_height, lv.tiles_x, lv.tiles_y,
                lv.samples_per_pixel, lv.bits_per_sample, sample_format_str(lv.sample_format), lv.compression
            ));
        }
        format!("[{}]", parts.join(","))
    }

    fn level(&self, level: usize) -> Result<&wbgeotiff::CogLevel, JsValue> {
        self.layout.levels.get(level)
            .ok_or_else(|| JsValue::from_str(&format!("level {level} out of range (levels={})", self.layout.levels.len())))
    }

    /// `[offset, length]` byte range of the tile at `(col, row)` on `level`.
    pub fn tile_range(&self, level: usize, col: u32, row: u32) -> Result<Vec<f64>, JsValue> {
        let lv = self.level(level)?;
        let (off, len) = lv.tile_range(col, row)
            .ok_or_else(|| JsValue::from_str(&format!("tile ({col},{row}) out of range")))?;
        Ok(vec![off as f64, len as f64])
    }

    /// Tiles covering a pixel window on `level`, as a JSON array of
    /// `{col,row,offset,length}`. Fetch each byte range, then `decode_tile_f64`.
    pub fn tiles_for_window(&self, level: usize, x: u32, y: u32, w: u32, h: u32) -> Result<String, JsValue> {
        let lv = self.level(level)?;
        tiles_for_window_level(lv, x, y, w, h).map_err(|e| JsValue::from_str(&e))
    }

    /// Decode one tile's fetched (compressed) bytes into an `f64` `Float64Array`,
    /// pixel-interleaved, length `tile_width * tile_height * bands`. Edge tiles
    /// come back full-size; clip to the image/window on the JS side.
    pub fn decode_tile_f64(&self, level: usize, tile_bytes: &[u8]) -> Result<Vec<f64>, JsValue> {
        self.level(level)?.decode_tile_f64(tile_bytes).map_err(jerr("decode tile"))
    }
}

fn tiles_for_window_level(
    lv: &wbgeotiff::CogLevel,
    x: u32,
    y: u32,
    w: u32,
    h: u32,
) -> Result<String, String> {
    if lv.tile_width == 0 || lv.tile_height == 0 {
        return Err("invalid COG level: tile_width and tile_height must be non-zero".into());
    }
    if w == 0 || h == 0 || lv.tiles_x == 0 || lv.tiles_y == 0 {
        return Ok("[]".to_string());
    }
    if x >= lv.width || y >= lv.height {
        return Err("window origin outside image".into());
    }
    let x1 = (x.saturating_add(w).min(lv.width)).saturating_sub(1);
    let y1 = (y.saturating_add(h).min(lv.height)).saturating_sub(1);
    let c0 = x / lv.tile_width;
    let c1 = (x1 / lv.tile_width).min(lv.tiles_x - 1);
    let r0 = y / lv.tile_height;
    let r1 = (y1 / lv.tile_height).min(lv.tiles_y - 1);
    let mut parts = Vec::new();
    for row in r0..=r1 {
        for col in c0..=c1 {
            if let Some((off, len)) = lv.tile_range(col, row) {
                parts.push(format!(
                    "{{\"col\":{col},\"row\":{row},\"offset\":{off},\"length\":{len}}}"));
            }
        }
    }
    Ok(format!("[{}]", parts.join(",")))
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A user-defined projection (South Africa's Lo29, ESRI:102567) has no EPSG
    /// code and must round-trip through `CogBuilder` as its PROJ string.
    #[test]
    fn user_defined_projection_round_trips() {
        let lo29 = "+proj=tmerc +lat_0=0 +lon_0=29 +k_0=1 +x_0=0 +y_0=0 +a=6378137 +rf=298.257223563 +units=m +no_defs";
        let mut builder = CogBuilder::new(16, 16, 1);
        builder.set_epsg(4148); // the last CRS setter wins
        builder.set_proj_string(lo29).unwrap();
        builder.set_origin(20_000.0, -2_800_000.0, 10.0);
        builder.set_overview_levels(Vec::new());
        let bytes = builder.write_f32(&[1.0; 16 * 16]).unwrap();

        let reader = GeoTiffReader::new(&bytes).unwrap();
        assert_eq!(reader.epsg(), None);
        assert_eq!(reader.proj_string().as_deref(), Some(lo29));
        let lonlat = reader.bounds_lonlat();
        assert!((lonlat[0] - 29.1986).abs() < 1e-3 && (lonlat[1] + 25.3077).abs() < 1e-3, "{lonlat:?}");
    }

    /// A file with a projected EPSG code reports that code and no PROJ string.
    #[test]
    fn epsg_file_has_no_proj_string() {
        let mut builder = CogBuilder::new(16, 16, 1);
        builder.set_proj_string("+proj=tmerc +lon_0=29 +datum=WGS84").unwrap();
        builder.set_epsg(32735);
        builder.set_origin(520_000.0, 7_200_000.0, 10.0);
        builder.set_overview_levels(Vec::new());
        let reader = GeoTiffReader::new(&builder.write_f32(&[1.0; 16 * 16]).unwrap()).unwrap();
        assert_eq!(reader.epsg(), Some(32735));
        assert_eq!(reader.proj_string(), None);
    }

    /// Integer imagery (e.g. 16-bit Landsat) keeps its sample type and values
    /// through `CogBuilder`, so a subset is not widened to float.
    #[test]
    fn integer_writers_preserve_sample_type() {
        let mut builder = CogBuilder::new(16, 16, 2);
        builder.set_epsg(32617);
        builder.set_origin(432_000.0, 4_605_000.0, 15.0);
        builder.set_overview_levels(Vec::new());
        let u16s: Vec<u16> = (0..16 * 16 * 2).map(|i| 7_000 + i as u16 * 97).collect();
        let reader = GeoTiffReader::new(&builder.write_u16(&u16s).unwrap()).unwrap();
        assert_eq!((reader.sample_format().as_str(), reader.bits_per_sample()), ("uint", 16));
        let band0: Vec<f64> = u16s.iter().step_by(2).map(|v| *v as f64).collect();
        assert_eq!(reader.read_band_f64(0).unwrap(), band0);

        fn check(bytes: Vec<u8>, format: &str, bits: u16, band0: Vec<f64>) {
            let reader = GeoTiffReader::new(&bytes).unwrap();
            assert_eq!((reader.sample_format().as_str(), reader.bits_per_sample()), (format, bits));
            assert_eq!(reader.read_band_f64(0).unwrap(), band0);
        }
        let n = 16 * 16 * 2;
        let i8s: Vec<i8> = (0..n).map(|i| (i % 256) as u8 as i8).collect();
        check(builder.write_i8(&i8s).unwrap(), "int", 8, i8s.iter().step_by(2).map(|v| *v as f64).collect());
        let i16s: Vec<i16> = (0..n).map(|i| i as i16 * -50).collect();
        check(builder.write_i16(&i16s).unwrap(), "int", 16, i16s.iter().step_by(2).map(|v| *v as f64).collect());
        let u32s: Vec<u32> = (0..n).map(|i| 4_000_000_000 + i as u32 * 1_000).collect();
        check(builder.write_u32(&u32s).unwrap(), "uint", 32, u32s.iter().step_by(2).map(|v| *v as f64).collect());
        let i32s: Vec<i32> = (0..n).map(|i| -2_000_000_000 + i * 1_000).collect();
        check(builder.write_i32(&i32s).unwrap(), "int", 32, i32s.iter().step_by(2).map(|v| *v as f64).collect());
    }

    #[test]
    fn bbox_from_gt_handles_rotation_and_shear() {
        let gt = GeoTransform {
            x_origin: 100.0,
            pixel_width: 0.0,
            row_rotation: 10.0,
            y_origin: 200.0,
            col_rotation: -5.0,
            pixel_height: 0.0,
        };
        let b = bbox_from_gt(&gt, 4, 2);
        // Corners: (100,200), (100,180), (120,200), (120,180)
        assert_eq!(b, [100.0, 180.0, 120.0, 200.0]);
    }

    #[test]
    fn band_stats_json_and_info_json_alignment() {
        let mut builder = CogBuilder::new(2, 2, 2);
        builder.set_epsg(4326);
        builder.set_origin(0.0, 2.0, 1.0);
        builder.set_overview_levels(Vec::new());
        // Band 0 = [1, 2, 3, 4], Band 1 = [10, 20, 30, 40]
        let pixels: Vec<f32> = vec![1.0, 10.0, 2.0, 20.0, 3.0, 30.0, 4.0, 40.0];
        let bytes = builder.write_f32(&pixels).unwrap();

        let reader = GeoTiffReader::new(&bytes).unwrap();
        assert_eq!(reader.info_json(), geotiff_info(&bytes));

        let s0 = reader.band_stats_json(0);
        let s1 = reader.band_stats_json(1);
        assert!(s0.contains("\"band\":0") && s0.contains("\"mean\":2.5"), "{s0}");
        assert!(s1.contains("\"band\":1") && s1.contains("\"mean\":25"), "{s1}");
        assert!(reader.band_stats_json(2).contains("\"ok\":false"));
    }

    #[test]
    fn cog_builder_check_len_rejects_overflow_and_zero_dims() {
        assert!(CogBuilder::new(u32::MAX, u32::MAX, 2).check_len_impl(0).is_err());
        assert!(CogBuilder::new(0, 16, 1).check_len_impl(0).is_err());
        assert!(CogBuilder::new(16, 0, 1).check_len_impl(0).is_err());
        assert!(CogBuilder::new(4, 4, 2).check_len_impl(32).is_ok());
    }

    #[test]
    fn tiles_for_window_guards_zero_tile_size_and_clamps_grid() {
        let mut builder = CogBuilder::new(16, 16, 1);
        builder.set_overview_levels(Vec::new());
        let bytes = builder.write_f32(&[1.0; 16 * 16]).unwrap();
        let layout = GeoTiff::parse_cog_layout(&bytes).unwrap();

        let mut zero_tw = layout.levels[0].clone();
        zero_tw.tile_width = 0;
        assert!(tiles_for_window_level(&zero_tw, 0, 0, 16, 16).is_err());

        let mut zero_th = layout.levels[0].clone();
        zero_th.tile_height = 0;
        assert!(tiles_for_window_level(&zero_th, 0, 0, 16, 16).is_err());

        let mut zero_grid = layout.levels[0].clone();
        zero_grid.tiles_x = 0;
        assert_eq!(tiles_for_window_level(&zero_grid, 0, 0, 16, 16).unwrap(), "[]");

        let mut huge = layout.levels[0].clone();
        huge.width = 1_000_000;
        huge.height = 1_000_000;
        huge.tile_width = 1;
        huge.tile_height = 1;
        huge.tiles_x = 1;
        huge.tiles_y = 1;
        // Clamping c1/r1 to tiles_x-1 / tiles_y-1 keeps this O(1) instead of 10^12 iterations.
        let one = tiles_for_window_level(&huge, 0, 0, 1_000_000, 1_000_000).unwrap();
        assert!(one.contains("\"col\":0,\"row\":0"), "{one}");
        assert_eq!(tiles_for_window_level(&huge, 50, 50, 10, 10).unwrap(), "[]");
    }

    #[test]
    fn stats_json_filters_non_finite_values() {
        let mut builder = CogBuilder::new(2, 2, 1);
        builder.set_overview_levels(Vec::new());
        let bytes = builder.write_f32(&[1.0, f32::INFINITY, f32::NEG_INFINITY, 3.0]).unwrap();
        let json = geotiff_stats(&bytes);
        assert!(json.contains("\"valid\":2"), "{json}");
        assert!(json.contains("\"min\":1"), "{json}");
        assert!(json.contains("\"max\":3"), "{json}");
        assert!(json.contains("\"mean\":2"), "{json}");
    }

    #[test]
    fn err_json_and_geotiff_info_emit_valid_json() {
        let msg = "bad \"quote\" \\slash\nline\t\x01end";
        let e = err_json(msg);
        assert!(e.contains("\\\"quote\\\""), "{e}");
        assert!(e.contains("\\\\slash"), "{e}");
        assert!(e.contains("\\nline\\t\\u0001end"), "{e}");
        #[cfg(feature = "geoparquet")]
        {
            let v: serde_json::Value = serde_json::from_str(&e).unwrap();
            assert_eq!(v["error"], msg);
        }

        let mut builder = CogBuilder::new(4, 4, 1);
        builder.set_overview_levels(Vec::new());
        builder.set_origin(f64::NAN, 10.0, 1.0);
        let bytes = builder.write_f32(&[1.0; 16]).unwrap();
        let info = geotiff_info(&bytes);
        assert!(!info.contains("NaN"), "{info}");
        assert!(!info.contains("inf"), "{info}");
        #[cfg(feature = "geoparquet")]
        {
            let v: serde_json::Value = serde_json::from_str(&info).unwrap();
            assert_eq!(v["ok"], true);
        }
    }
}
