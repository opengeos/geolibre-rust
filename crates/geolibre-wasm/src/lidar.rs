//! LiDAR point clouds: read LAS / LAZ / PLY from memory with pre-decode
//! header caps, direct streaming into typed output buffers, and a stateful
//! streaming / downsampling [`LidarReader`]. Backed by the pure-Rust `wblidar`
//! engine (native LAS reader + LASzip decoder, no C deps).

use std::io::Cursor;
use std::sync::Arc;
use wasm_bindgen::prelude::*;
use wblidar::las::reader::LasReader;
use wblidar::laz::reader::LazReader;
use wblidar::ply::reader::PlyReader;
use wblidar::{PointReader, PointRecord};

/// Maximum output buffer size for a single WASM array return (well below 4 GiB
/// 32-bit linear memory).
const MAX_OUTPUT_BYTES: u64 = 1_000_000_000;
/// Maximum number of points we will scan when header-scanning PLY bounds or
/// streaming uncounted formats.
const MAX_STREAM_POINTS: u64 = 100_000_000;

/// LiDAR formats this build can read from memory.
#[wasm_bindgen]
pub fn lidar_formats() -> String {
    "las,laz,ply".to_string()
}

struct LasMeta {
    points: u64,
    epsg: Option<u32>,
    point_format: String,
    bounds: [f64; 6],
    copc: bool,
}

/// Parse LAS/LAZ header + VLRs without triggering LAZ chunk-table decode.
fn las_meta(data: &[u8], ctx: &str) -> Result<LasMeta, String> {
    let r = LasReader::new(Cursor::new(data)).map_err(|e| format!("{ctx}: {e}"))?;
    let h = r.header();
    let points = h.point_count_64.unwrap_or(h.legacy_point_count as u64);
    let bounds = [h.min_x, h.min_y, h.min_z, h.max_x, h.max_y, h.max_z];
    let copc = r
        .vlrs()
        .iter()
        .any(|v| v.key.user_id.eq_ignore_ascii_case("copc"));
    Ok(LasMeta {
        points,
        epsg: r.crs().and_then(|c| c.epsg),
        point_format: format!("{:?}", h.point_data_format),
        bounds,
        copc,
    })
}

fn open_reader<'a>(data: &'a [u8], format: &str) -> Result<Box<dyn PointReader + 'a>, String> {
    match format.to_ascii_lowercase().as_str() {
        "las" => Ok(Box::new(
            LasReader::new(Cursor::new(data)).map_err(|e| format!("las: {e}"))?,
        )),
        "laz" => {
            let meta = las_meta(data, "laz")?;
            if meta.copc {
                return Err(
                    "COPC point clouds are not supported for full point reads yet; \
                     use lidar_info for header metadata"
                        .into(),
                );
            }
            Ok(Box::new(
                LazReader::new(Cursor::new(data)).map_err(|e| format!("laz: {e}"))?,
            ))
        }
        "ply" => Ok(Box::new(
            PlyReader::new(Cursor::new(data)).map_err(|e| format!("ply: {e}"))?,
        )),
        other => Err(format!(
            "unsupported LiDAR format '{other}' (las, laz, ply)"
        )),
    }
}

fn max_points_for_elem_bytes(elem_bytes: u64) -> u64 {
    MAX_OUTPUT_BYTES / elem_bytes.max(1)
}

fn check_point_budget(count: u64, elem_bytes: u64) -> Result<(), String> {
    let limit = max_points_for_elem_bytes(elem_bytes);
    if count > limit {
        return Err(format!(
            "{count} points too large to return as one array in 32-bit WASM \
             (limit {limit} points for {elem_bytes} B/point); stream or downsample with LidarReader"
        ));
    }
    Ok(())
}

/// Read a LiDAR file's metadata as JSON. For LAS/LAZ this is header-only (count,
/// bounds, CRS, point format, COPC flag) and never decodes points; for PLY it
/// streams bounds without holding all points in memory.
#[wasm_bindgen]
pub fn lidar_info(data: &[u8], format: &str) -> Result<String, JsValue> {
    lidar_info_impl(data, format).map_err(|e| JsValue::from_str(&e))
}

fn lidar_info_impl(data: &[u8], format: &str) -> Result<String, String> {
    let fmt = format.to_ascii_lowercase();
    let (points, epsg, pfmt, bounds, copc) = match fmt.as_str() {
        "las" | "laz" => {
            let m = las_meta(data, &fmt)?;
            (m.points, m.epsg, Some(m.point_format), Some(m.bounds), m.copc)
        }
        "ply" => {
            let mut r = PlyReader::new(Cursor::new(data)).map_err(|e| format!("ply: {e}"))?;
            if let Some(declared) = r.point_count() {
                if declared > MAX_STREAM_POINTS {
                    return Err(format!(
                        "PLY declares {declared} points, exceeding the {MAX_STREAM_POINTS}-point streaming cap"
                    ));
                }
            }
            let mut b = [
                f64::INFINITY,
                f64::INFINITY,
                f64::INFINITY,
                f64::NEG_INFINITY,
                f64::NEG_INFINITY,
                f64::NEG_INFINITY,
            ];
            let mut count = 0u64;
            let mut p = PointRecord::default();
            while r.read_point(&mut p).map_err(|e| format!("ply: {e}"))? {
                count += 1;
                if count > MAX_STREAM_POINTS {
                    return Err(format!(
                        "PLY exceeds the {MAX_STREAM_POINTS}-point streaming cap"
                    ));
                }
                b[0] = b[0].min(p.x);
                b[1] = b[1].min(p.y);
                b[2] = b[2].min(p.z);
                b[3] = b[3].max(p.x);
                b[4] = b[4].max(p.y);
                b[5] = b[5].max(p.z);
            }
            let bounds = if count > 0 { Some(b) } else { None };
            (count, None, None, bounds, false)
        }
        other => {
            return Err(format!(
                "unsupported LiDAR format '{other}' (las, laz, ply)"
            ))
        }
    };
    Ok(format_lidar_info(&fmt, points, epsg, pfmt, bounds, copc))
}

fn format_lidar_info(
    format: &str,
    points: u64,
    epsg: Option<u32>,
    pfmt: Option<String>,
    bounds: Option<[f64; 6]>,
    copc: bool,
) -> String {
    let epsg = epsg.map(|e| e.to_string()).unwrap_or_else(|| "null".into());
    let pfmt = pfmt
        .map(|s| format!("\"{}\"", crate::json_escape(&s)))
        .unwrap_or_else(|| "null".into());
    let bounds = bounds
        .map(|b| {
            format!(
                "[{},{},{},{},{},{}]",
                crate::json_f64(b[0]),
                crate::json_f64(b[1]),
                crate::json_f64(b[2]),
                crate::json_f64(b[3]),
                crate::json_f64(b[4]),
                crate::json_f64(b[5]),
            )
        })
        .unwrap_or_else(|| "null".into());
    format!(
        "{{\"ok\":true,\"format\":\"{}\",\"points\":{points},\"epsg\":{epsg},\"point_format\":{pfmt},\"bounds\":{bounds},\"copc\":{copc}}}",
        crate::json_escape(&format.to_ascii_lowercase())
    )
}

fn read_xyz_impl(data: &[u8], format: &str) -> Result<Vec<f64>, String> {
    let mut reader = open_reader(data, format)?;
    let limit = max_points_for_elem_bytes(24);
    let cap_hint = if let Some(n) = reader.point_count() {
        check_point_budget(n, 24)?;
        (n as usize).min(1_000_000)
    } else {
        0
    };
    let mut out = Vec::with_capacity(cap_hint.saturating_mul(3));
    let mut p = PointRecord::default();
    let mut read = 0u64;
    while reader
        .read_point(&mut p)
        .map_err(|e| format!("{format}: {e}"))?
    {
        read += 1;
        if read > limit {
            check_point_budget(read, 24)?;
        }
        out.push(p.x);
        out.push(p.y);
        out.push(p.z);
    }
    Ok(out)
}

fn read_classification_impl(data: &[u8], format: &str) -> Result<Vec<u8>, String> {
    let mut reader = open_reader(data, format)?;
    let limit = max_points_for_elem_bytes(1);
    let cap_hint = if let Some(n) = reader.point_count() {
        check_point_budget(n, 1)?;
        (n as usize).min(1_000_000)
    } else {
        0
    };
    let mut out = Vec::with_capacity(cap_hint);
    let mut p = PointRecord::default();
    let mut read = 0u64;
    while reader
        .read_point(&mut p)
        .map_err(|e| format!("{format}: {e}"))?
    {
        read += 1;
        if read > limit {
            check_point_budget(read, 1)?;
        }
        out.push(p.classification);
    }
    Ok(out)
}

fn read_intensity_impl(data: &[u8], format: &str) -> Result<Vec<u16>, String> {
    let mut reader = open_reader(data, format)?;
    let limit = max_points_for_elem_bytes(2);
    let cap_hint = if let Some(n) = reader.point_count() {
        check_point_budget(n, 2)?;
        (n as usize).min(1_000_000)
    } else {
        0
    };
    let mut out = Vec::with_capacity(cap_hint);
    let mut p = PointRecord::default();
    let mut read = 0u64;
    while reader
        .read_point(&mut p)
        .map_err(|e| format!("{format}: {e}"))?
    {
        read += 1;
        if read > limit {
            check_point_budget(read, 2)?;
        }
        out.push(p.intensity);
    }
    Ok(out)
}

/// Read all point coordinates as an interleaved `Float64Array`
/// `[x0,y0,z0, x1,y1,z1, ...]` (length `3 * point_count`).
///
/// Header point counts are checked before decoding, and points are streamed
/// directly into the output buffer without allocating an intermediate
/// `Vec<PointRecord>`.
#[wasm_bindgen]
pub fn lidar_read_xyz(data: &[u8], format: &str) -> Result<Vec<f64>, JsValue> {
    read_xyz_impl(data, format).map_err(|e| JsValue::from_str(&e))
}

/// Read per-point classification codes as a `Uint8Array` (length `point_count`).
#[wasm_bindgen]
pub fn lidar_read_classification(data: &[u8], format: &str) -> Result<Vec<u8>, JsValue> {
    read_classification_impl(data, format).map_err(|e| JsValue::from_str(&e))
}

/// Read per-point intensity as a `Uint16Array` (length `point_count`).
#[wasm_bindgen]
pub fn lidar_read_intensity(data: &[u8], format: &str) -> Result<Vec<u16>, JsValue> {
    read_intensity_impl(data, format).map_err(|e| JsValue::from_str(&e))
}

fn open_owned_reader(data: Arc<[u8]>, format: &str) -> Result<Box<dyn PointReader>, String> {
    match format.to_ascii_lowercase().as_str() {
        "las" => Ok(Box::new(
            LasReader::new(Cursor::new(data)).map_err(|e| format!("las: {e}"))?,
        )),
        "laz" => {
            let meta = las_meta(&data, "laz")?;
            if meta.copc {
                return Err(
                    "COPC point clouds are not supported for streaming reads yet; \
                     use lidar_info for header metadata"
                        .into(),
                );
            }
            Ok(Box::new(
                LazReader::new(Cursor::new(data)).map_err(|e| format!("laz: {e}"))?,
            ))
        }
        "ply" => Ok(Box::new(
            PlyReader::new(Cursor::new(data)).map_err(|e| format!("ply: {e}"))?,
        )),
        other => Err(format!(
            "unsupported LiDAR format '{other}' (las, laz, ply)"
        )),
    }
}

/// Streaming, downsampling LiDAR reader for LAS, LAZ, and PLY point clouds.
///
/// Holds an `Arc<[u8]>` of the raw input plus a persistent streaming decoder
/// (`Box<dyn PointReader>`) so successive `read_chunk_*` calls advance forward
/// in O(chunk) time (O(n) overall) without re-opening or re-decoding earlier
/// points. Call `reset()` to rewind back to point 0.
#[wasm_bindgen]
pub struct LidarReader {
    data: Arc<[u8]>,
    format: String,
    points: Option<u64>,
    epsg: Option<u32>,
    info_json_cache: String,
    reader: Option<Box<dyn PointReader>>,
    cursor: u64,
}

#[wasm_bindgen]
impl LidarReader {
    /// Construct a streaming reader from raw LAS, LAZ, or PLY bytes.
    #[wasm_bindgen(constructor)]
    pub fn new(data: Vec<u8>, format: &str) -> Result<LidarReader, JsValue> {
        LidarReader::new_impl(data, format).map_err(|e| JsValue::from_str(&e))
    }

    #[wasm_bindgen(getter)]
    pub fn format(&self) -> String {
        self.format.clone()
    }

    /// Declared point count (as `f64` for JS number compatibility), or `-1` if
    /// unknown.
    #[wasm_bindgen(getter)]
    pub fn point_count(&self) -> f64 {
        self.points.map(|n| n as f64).unwrap_or(-1.0)
    }

    #[wasm_bindgen(getter)]
    pub fn epsg(&self) -> Option<u32> {
        self.epsg
    }

    /// Header metadata JSON (same shape as `lidar_info`).
    pub fn info_json(&self) -> String {
        self.info_json_cache.clone()
    }

    /// Reset the streaming decoder cursor back to point 0.
    pub fn reset(&mut self) {
        self.reader = None;
        self.cursor = 0;
    }

    /// Stream the next chunk of up to `max_points` XYZ coordinates, taking
    /// every `stride`-th point (`stride >= 1`). Returns an empty array at EOF.
    pub fn read_chunk_xyz(&mut self, max_points: usize, stride: usize) -> Result<Vec<f64>, JsValue> {
        self.read_chunk_xyz_impl(max_points, stride)
            .map_err(|e| JsValue::from_str(&e))
    }

    /// Stream the next chunk of up to `max_points` classification bytes, taking
    /// every `stride`-th point (`stride >= 1`).
    pub fn read_chunk_classification(
        &mut self,
        max_points: usize,
        stride: usize,
    ) -> Result<Vec<u8>, JsValue> {
        self.read_chunk_classification_impl(max_points, stride)
            .map_err(|e| JsValue::from_str(&e))
    }

    /// Stream the next chunk of up to `max_points` intensity values, taking
    /// every `stride`-th point (`stride >= 1`).
    pub fn read_chunk_intensity(
        &mut self,
        max_points: usize,
        stride: usize,
    ) -> Result<Vec<u16>, JsValue> {
        self.read_chunk_intensity_impl(max_points, stride)
            .map_err(|e| JsValue::from_str(&e))
    }

    /// Read a uniform XYZ sample of at most `target_points` points across the
    /// entire cloud in bounded memory. Uses strided sampling when the total
    /// point count is known, and deterministic reservoir sampling otherwise.
    pub fn read_downsampled_xyz(&self, target_points: usize) -> Result<Vec<f64>, JsValue> {
        self.read_downsampled_xyz_impl(target_points)
            .map_err(|e| JsValue::from_str(&e))
    }
}

impl LidarReader {
    fn new_impl(data: Vec<u8>, format: &str) -> Result<Self, String> {
        let fmt = format.to_ascii_lowercase();
        let data: Arc<[u8]> = Arc::from(data);
        let (points, epsg, info_json_cache) = match fmt.as_str() {
            "las" | "laz" => {
                let m = las_meta(&data, &fmt)?;
                if fmt == "laz" && m.copc {
                    return Err(
                        "COPC point clouds are not supported for streaming reads yet; \
                         use lidar_info for header metadata"
                            .into(),
                    );
                }
                let info = format_lidar_info(
                    &fmt,
                    m.points,
                    m.epsg,
                    Some(m.point_format),
                    Some(m.bounds),
                    m.copc,
                );
                (Some(m.points), m.epsg, info)
            }
            "ply" => {
                let mut r =
                    PlyReader::new(Cursor::new(Arc::clone(&data))).map_err(|e| format!("ply: {e}"))?;
                let declared = r.point_count();
                if let Some(n) = declared {
                    if n > MAX_STREAM_POINTS {
                        return Err(format!(
                            "PLY declares {n} points, exceeding the {MAX_STREAM_POINTS}-point streaming cap"
                        ));
                    }
                }
                let mut b = [
                    f64::INFINITY,
                    f64::INFINITY,
                    f64::INFINITY,
                    f64::NEG_INFINITY,
                    f64::NEG_INFINITY,
                    f64::NEG_INFINITY,
                ];
                let mut count = 0u64;
                let mut p = PointRecord::default();
                while r.read_point(&mut p).map_err(|e| format!("ply: {e}"))? {
                    count += 1;
                    if count > MAX_STREAM_POINTS {
                        return Err(format!(
                            "PLY exceeds the {MAX_STREAM_POINTS}-point streaming cap"
                        ));
                    }
                    b[0] = b[0].min(p.x);
                    b[1] = b[1].min(p.y);
                    b[2] = b[2].min(p.z);
                    b[3] = b[3].max(p.x);
                    b[4] = b[4].max(p.y);
                    b[5] = b[5].max(p.z);
                }
                let bounds = if count > 0 { Some(b) } else { None };
                let info = format_lidar_info(&fmt, count, None, None, bounds, false);
                (Some(count), None, info)
            }
            other => {
                return Err(format!(
                    "unsupported LiDAR format '{other}' (las, laz, ply)"
                ))
            }
        };
        Ok(Self {
            data,
            format: fmt,
            points,
            epsg,
            info_json_cache,
            reader: None,
            cursor: 0,
        })
    }

    fn ensure_reader(&mut self) -> Result<&mut dyn PointReader, String> {
        if self.reader.is_none() {
            let reader = open_owned_reader(Arc::clone(&self.data), &self.format)?;
            self.reader = Some(reader);
            self.cursor = 0;
        }
        Ok(self.reader.as_deref_mut().expect("reader initialized"))
    }

    fn read_chunk_with<F>(
        &mut self,
        max_points: usize,
        stride: usize,
        elem_bytes: u64,
        mut emit: F,
    ) -> Result<(), String>
    where
        F: FnMut(&PointRecord),
    {
        if max_points == 0 {
            return Ok(());
        }
        check_point_budget(max_points as u64, elem_bytes)?;
        let stride = stride.max(1) as u64;
        let fmt = self.format.clone();
        let mut cursor = self.cursor;
        let reader = self.ensure_reader()?;
        let mut p = PointRecord::default();
        let mut emitted = 0usize;
        while emitted < max_points {
            let has_next = reader.read_point(&mut p).map_err(|e| format!("{fmt}: {e}"));
            match has_next {
                Ok(true) => {
                    let idx = cursor;
                    cursor += 1;
                    if idx.is_multiple_of(stride) {
                        emit(&p);
                        emitted += 1;
                    }
                }
                Ok(false) => break,
                Err(e) => {
                    self.cursor = cursor;
                    return Err(e);
                }
            }
        }
        self.cursor = cursor;
        Ok(())
    }

    fn read_chunk_xyz_impl(&mut self, max_points: usize, stride: usize) -> Result<Vec<f64>, String> {
        let mut out = Vec::with_capacity(max_points.min(1_000_000).saturating_mul(3));
        self.read_chunk_with(max_points, stride, 24, |p| {
            out.push(p.x);
            out.push(p.y);
            out.push(p.z);
        })?;
        Ok(out)
    }

    fn read_chunk_classification_impl(
        &mut self,
        max_points: usize,
        stride: usize,
    ) -> Result<Vec<u8>, String> {
        let mut out = Vec::with_capacity(max_points.min(1_000_000));
        self.read_chunk_with(max_points, stride, 1, |p| out.push(p.classification))?;
        Ok(out)
    }

    fn read_chunk_intensity_impl(
        &mut self,
        max_points: usize,
        stride: usize,
    ) -> Result<Vec<u16>, String> {
        let mut out = Vec::with_capacity(max_points.min(1_000_000));
        self.read_chunk_with(max_points, stride, 2, |p| out.push(p.intensity))?;
        Ok(out)
    }

    fn read_downsampled_xyz_impl(&self, target_points: usize) -> Result<Vec<f64>, String> {
        if target_points == 0 {
            return Ok(Vec::new());
        }
        check_point_budget(target_points as u64, 24)?;
        let mut reader = open_reader(&self.data, &self.format)?;
        let mut p = PointRecord::default();
        let mut out = Vec::with_capacity(target_points.min(1_000_000).saturating_mul(3));

        if let Some(total) = self.points {
            let stride = if total > target_points as u64 {
                total.div_ceil(target_points as u64)
            } else {
                1
            };
            let mut idx = 0u64;
            let mut emitted = 0usize;
            while emitted < target_points
                && reader
                    .read_point(&mut p)
                    .map_err(|e| format!("{}: {e}", self.format))?
            {
                if idx.is_multiple_of(stride) {
                    out.push(p.x);
                    out.push(p.y);
                    out.push(p.z);
                    emitted += 1;
                }
                idx += 1;
            }
            return Ok(out);
        }

        // Unknown point count: deterministic Algorithm R reservoir sampling so
        // every point in the stream has equal inclusion probability.
        let mut seen = 0u64;
        let mut rng_state: u64 = 0x9e37_79b9_7f4a_7c15;
        let next_u64 = |state: &mut u64| -> u64 {
            *state = state.wrapping_add(0x9e37_79b9_7f4a_7c15);
            let mut z = *state;
            z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
            z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
            z ^ (z >> 31)
        };
        while reader
            .read_point(&mut p)
            .map_err(|e| format!("{}: {e}", self.format))?
        {
            if (seen as usize) < target_points {
                out.push(p.x);
                out.push(p.y);
                out.push(p.z);
            } else {
                let slot = (next_u64(&mut rng_state) % (seen + 1)) as usize;
                if slot < target_points {
                    let base = slot * 3;
                    out[base] = p.x;
                    out[base + 1] = p.y;
                    out[base + 2] = p.z;
                }
            }
            seen += 1;
            if seen > MAX_STREAM_POINTS {
                break;
            }
        }
        Ok(out)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn sample_ply(n: usize) -> Vec<u8> {
        let mut s = format!(
            "ply\nformat ascii 1.0\nelement vertex {n}\n\
             property float x\nproperty float y\nproperty float z\nend_header\n"
        );
        for i in 0..n {
            s.push_str(&format!("{}.0 {}.0 {}.0\n", i, i * 2, i * 3));
        }
        s.into_bytes()
    }

    #[test]
    fn lidar_info_escapes_strings_and_non_finite_bounds() {
        let json = format_lidar_info(
            "las",
            10,
            None,
            Some("Format\"\\1\n".into()),
            Some([0.0, f64::NAN, f64::INFINITY, 1.0, 2.0, f64::NEG_INFINITY]),
            false,
        );
        assert!(json.contains("Format\\\"\\\\1\\n"), "{json}");
        assert!(!json.contains("NaN"), "{json}");
        assert!(!json.contains("inf"), "{json}");
    }

    #[test]
    fn check_point_budget_rejects_oversized_before_decode() {
        assert!(check_point_budget(100_000_000, 24).is_err());
        assert!(check_point_budget(1_000, 24).is_ok());
    }

    #[test]
    fn lidar_reader_streams_chunks_and_downsamples_ply() {
        let ply = sample_ply(20);
        let mut reader = LidarReader::new_impl(ply, "ply").unwrap();
        assert_eq!(reader.point_count(), 20.0);

        let chunk1 = reader.read_chunk_xyz_impl(4, 2).unwrap();
        assert_eq!(chunk1.len(), 12); // 4 points * 3 coords: indices 0, 2, 4, 6
        assert_eq!(chunk1[0], 0.0);
        assert_eq!(chunk1[3], 2.0);
        assert_eq!(chunk1[6], 4.0);
        assert_eq!(chunk1[9], 6.0);

        // Next chunk advances from the persistent reader without re-reading earlier points.
        let chunk2 = reader.read_chunk_xyz_impl(4, 2).unwrap();
        assert_eq!(chunk2.len(), 12); // indices 8, 10, 12, 14
        assert_eq!(chunk2[0], 8.0);
        assert_eq!(chunk2[9], 14.0);

        // Reset rewinds back to point 0.
        reader.reset();
        let after_reset = reader.read_chunk_xyz_impl(2, 1).unwrap();
        assert_eq!(after_reset[0], 0.0);
        assert_eq!(after_reset[3], 1.0);

        let sample = reader.read_downsampled_xyz_impl(5).unwrap();
        assert_eq!(sample.len(), 15); // stride 4 -> indices 0, 4, 8, 12, 16
        assert_eq!(sample[0], 0.0);
        assert_eq!(sample[3], 4.0);

        // Reservoir sampling path when point count is unknown spans beyond the prefix.
        reader.points = None;
        let reservoir = reader.read_downsampled_xyz_impl(5).unwrap();
        assert_eq!(reservoir.len(), 15);
        let xs: Vec<f64> = reservoir.as_chunks::<3>().0.iter().map(|c| c[0]).collect();
        assert!(xs.iter().any(|&x| x >= 5.0), "expected uniform sample past prefix: {xs:?}");
    }
}
