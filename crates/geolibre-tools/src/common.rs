//! Shared helpers for GeoLibre tools: raster input/output over file paths or
//! in-memory (`memory://`) handles, and small numeric utilities.
//!
//! These mirror the private helpers in `raster_normalize.rs` but are shared so
//! the LiDAR/DEM tools (filters, sink extraction, depression delineation) can
//! reuse one implementation.

use std::path::Path;
use std::sync::Arc;

use serde_json::Value;
use wbcore::{ToolArgs, ToolError};
use wbraster::{memory_store, DataType, Raster, RasterConfig, RasterFormat};

/// Returns `true` when raster value `v` represents no-data for a raster whose
/// declared sentinel is `nodata`. Handles `NaN` nodata (where IEEE-754
/// `NaN == NaN` is always false) as well as any non-finite cell value.
#[inline]
pub fn is_nodata(v: f64, nodata: f64) -> bool {
    !v.is_finite() || (if nodata.is_nan() { v.is_nan() } else { v == nodata })
}

/// Parses an optional string `output` parameter (absent / null / empty -> None).
pub fn parse_optional_output<'a>(
    args: &'a ToolArgs,
    key: &str,
) -> Result<Option<&'a str>, ToolError> {
    match args.get(key) {
        None | Some(Value::Null) => Ok(None),
        Some(Value::String(s)) if s.trim().is_empty() => Ok(None),
        Some(Value::String(s)) => Ok(Some(s.as_str())),
        Some(_) => Err(ToolError::Validation(format!(
            "parameter '{key}' must be a string when provided"
        ))),
    }
}

/// Loads a raster from a file path or an in-memory (`memory://`) handle.
pub fn load_input_raster(path: &str) -> Result<Raster, ToolError> {
    if memory_store::raster_is_memory_path(path) {
        let id = memory_store::raster_path_to_id(path)
            .ok_or_else(|| ToolError::Validation("malformed in-memory raster path".to_string()))?;
        let arc: Arc<Raster> = memory_store::get_raster_arc_by_id(id)
            .ok_or_else(|| ToolError::Validation(format!("unknown in-memory raster id '{id}'")))?;
        return Ok((*arc).clone());
    }

    Raster::read(path)
        .map_err(|e| ToolError::Execution(format!("failed reading input raster: {e}")))
}

/// Writes `raster` to `output_path`, or stores it in memory and returns a
/// `memory://` handle when no path is given.
pub fn write_or_store_output(
    raster: Raster,
    output_path: Option<&str>,
) -> Result<String, ToolError> {
    match output_path {
        Some(output_path) => {
            if let Some(parent) = Path::new(output_path).parent() {
                if !parent.as_os_str().is_empty() {
                    std::fs::create_dir_all(parent).map_err(|e| {
                        ToolError::Execution(format!("failed creating output directory: {e}"))
                    })?;
                }
            }
            let fmt = RasterFormat::for_output_path(output_path)
                .map_err(|e| ToolError::Validation(format!("unsupported output path: {e}")))?;
            raster
                .write(output_path, fmt)
                .map_err(|e| ToolError::Execution(format!("failed writing output raster: {e}")))?;
            Ok(output_path.to_string())
        }
        None => {
            let id = memory_store::put_raster(raster);
            Ok(memory_store::make_raster_memory_path(&id))
        }
    }
}

/// Writes a plain-text artifact (e.g. a CSV attribute table) to a file path,
/// creating parent directories as needed. In-memory output is not supported for
/// text artifacts, so a path is required.
pub fn write_text_output(text: &str, output_path: &str) -> Result<(), ToolError> {
    if let Some(parent) = Path::new(output_path).parent() {
        if !parent.as_os_str().is_empty() {
            std::fs::create_dir_all(parent).map_err(|e| {
                ToolError::Execution(format!("failed creating output directory: {e}"))
            })?;
        }
    }
    std::fs::write(output_path, text)
        .map_err(|e| ToolError::Execution(format!("failed writing text output: {e}")))
}

/// Reads one band of a raster into a dense, row-major `f64` buffer. No-data
/// cells are returned verbatim (the raster's `nodata` value), so callers should
/// compare against `raster.nodata`.
pub fn band_to_vec(raster: &Raster, band: isize) -> Vec<f64> {
    let rows = raster.rows;
    let cols = raster.cols;
    let mut out = vec![0.0_f64; rows * cols];
    for row in 0..rows {
        for col in 0..cols {
            out[row * cols + col] = raster.get(band, row as isize, col as isize);
        }
    }
    out
}

/// Builds a new single-band raster that copies `template`'s geometry and CRS but
/// uses the supplied data buffer, no-data value, and data type.
///
/// The backing store is allocated with `data_type` up front (a single band), so
/// float scores survive even when the template raster is integer-typed or
/// multi-band — `Raster::new_like` would otherwise inherit the template's type
/// and band count and quantize the values on write.
pub fn raster_like_with_data(
    template: &Raster,
    data: Vec<f64>,
    nodata: f64,
    data_type: DataType,
) -> Result<Raster, ToolError> {
    let mut out = Raster::new(RasterConfig {
        cols: template.cols,
        rows: template.rows,
        bands: 1,
        x_min: template.x_min,
        y_min: template.y_min,
        cell_size: template.cell_size_x,
        cell_size_y: Some(template.cell_size_y),
        nodata,
        data_type,
        crs: template.crs.clone(),
        metadata: template.metadata.clone(),
    });
    let rows = out.rows;
    let cols = out.cols;
    if data.len() != rows * cols {
        return Err(ToolError::Execution(format!(
            "output buffer length {} does not match {rows}x{cols}",
            data.len()
        )));
    }
    for row in 0..rows {
        for col in 0..cols {
            out.set(0, row as isize, col as isize, data[row * cols + col])
                .map_err(|e| ToolError::Execution(format!("failed writing cell: {e}")))?;
        }
    }
    Ok(out)
}

/// Writes raw bytes to a file path, creating parent directories as needed.
/// Shared by the tools that emit non-raster artifacts (PNGs, tiles, archives).
pub fn write_bytes(path: &str, bytes: &[u8]) -> Result<(), ToolError> {
    if let Some(parent) = std::path::Path::new(path).parent() {
        if !parent.as_os_str().is_empty() {
            std::fs::create_dir_all(parent).map_err(|e| {
                ToolError::Execution(format!("failed creating output directory: {e}"))
            })?;
        }
    }
    std::fs::write(path, bytes)
        .map_err(|e| ToolError::Execution(format!("failed writing output file: {e}")))
}

/// Mean spherical Earth radius in metres (IUGG).
pub const EARTH_RADIUS_M: f64 = 6_371_008.8;

/// Returns `(dx_scale, dy_scale)` to convert coordinate deltas in the given CRS
/// at reference latitude `lat_deg` into metres, or `(1.0, 1.0)` when the CRS is
/// not geographic WGS84 (EPSG:4326).
pub fn crs_metric_scales(epsg: Option<u32>, lat_deg: f64) -> (f64, f64) {
    if epsg == Some(4326) {
        let ky = EARTH_RADIUS_M * std::f64::consts::PI / 180.0;
        let kx = ky * lat_deg.clamp(-89.9999, 89.9999).to_radians().cos().max(1e-9);
        (kx, ky)
    } else {
        (1.0, 1.0)
    }
}

/// Returns `(dx_m, dy_m)` for a raster's cell spacing in metres when the raster
/// is in EPSG:4326 (evaluated at the raster's mid-latitude), or its raw
/// positive cell sizes otherwise.
pub fn raster_metric_cell_sizes(raster: &Raster) -> (f64, f64) {
    let raw_x = raster.cell_size_x.abs();
    let raw_y = raster.cell_size_y.abs();
    let mid_lat = raster.y_min + 0.5 * raster.rows as f64 * raw_y;
    let (kx, ky) = crs_metric_scales(raster.crs.epsg, mid_lat);
    (raw_x * kx, raw_y * ky)
}

/// Returns `(dx_m, dy_m)` for a specific raster row (0-based from north) in
/// metres when the raster is in EPSG:4326, or its raw positive cell sizes
/// otherwise.
pub fn raster_row_metric_cell_sizes(raster: &Raster, row: usize) -> (f64, f64) {
    let raw_x = raster.cell_size_x.abs();
    let raw_y = raster.cell_size_y.abs();
    let y_max = raster.y_min + raster.rows as f64 * raw_y;
    let lat = y_max - (row as f64 + 0.5) * raw_y;
    let (kx, ky) = crs_metric_scales(raster.crs.epsg, lat);
    (raw_x * kx, raw_y * ky)
}

/// Great-circle distance in metres between two WGS84 points `(lat1, lon1)` and
/// `(lat2, lon2)` (in degrees), clamping the haversine argument to `[0, 1]` so
/// antipodal rounding cannot yield `NaN`.
pub fn haversine_m(lat1: f64, lon1: f64, lat2: f64, lon2: f64) -> f64 {
    let dlat = (lat2 - lat1).to_radians();
    let dlon = (lon2 - lon1).to_radians();
    let lat1 = lat1.to_radians();
    let lat2 = lat2.to_radians();
    let a = (0.5 * dlat).sin().powi(2) + lat1.cos() * lat2.cos() * (0.5 * dlon).sin().powi(2);
    let a = a.clamp(0.0, 1.0);
    2.0 * EARTH_RADIUS_M * a.sqrt().atan2((1.0 - a).sqrt())
}

/// Dense LU factorization with partial pivoting for reusing one matrix
/// factorization across multiple right-hand sides (`beta`, hat-matrix row `z`,
/// matrix inverse columns).
pub struct LuFactor {
    lu: Vec<Vec<f64>>,
    perm: Vec<usize>,
    n: usize,
}

impl LuFactor {
    /// Factorizes `a` with pivot tolerance `tol`. Returns `None` if singular.
    pub fn factorize(a: &[Vec<f64>], tol: f64) -> Option<Self> {
        let n = a.len();
        if n == 0 || a.iter().any(|row| row.len() != n) {
            return None;
        }
        let mut lu = a.to_vec();
        let mut perm: Vec<usize> = (0..n).collect();
        for col in 0..n {
            let mut piv = col;
            let mut best = lu[col][col].abs();
            for (r, row) in lu.iter().enumerate().skip(col + 1) {
                let v = row[col].abs();
                if v > best {
                    best = v;
                    piv = r;
                }
            }
            if !best.is_finite() || best <= tol {
                return None;
            }
            if piv != col {
                lu.swap(col, piv);
                perm.swap(col, piv);
            }
            let diag = lu[col][col];
            for r in (col + 1)..n {
                let factor = lu[r][col] / diag;
                lu[r][col] = factor;
                if factor != 0.0 {
                    for c in (col + 1)..n {
                        lu[r][c] -= factor * lu[col][c];
                    }
                }
            }
        }
        Some(Self { lu, perm, n })
    }

    /// Solves `A x = b` using the precomputed LU factorization.
    pub fn solve(&self, b: &[f64]) -> Option<Vec<f64>> {
        if b.len() != self.n {
            return None;
        }
        let mut y = vec![0.0; self.n];
        for i in 0..self.n {
            let mut s = b[self.perm[i]];
            for (j, &yj) in y.iter().enumerate().take(i) {
                s -= self.lu[i][j] * yj;
            }
            y[i] = s;
        }
        let mut x = vec![0.0; self.n];
        for i in (0..self.n).rev() {
            let mut s = y[i];
            for (j, &xj) in x.iter().enumerate().skip(i + 1) {
                s -= self.lu[i][j] * xj;
            }
            let v = s / self.lu[i][i];
            if !v.is_finite() {
                return None;
            }
            x[i] = v;
        }
        Some(x)
    }
}

/// Solves a small dense linear system `A x = b` via Gaussian elimination with
/// partial pivoting. Returns `None` if `A` is singular (pivot magnitude
/// `<= tol`).
pub fn solve_linear_system_tol(a: &[Vec<f64>], b: &[f64], tol: f64) -> Option<Vec<f64>> {
    LuFactor::factorize(a, tol)?.solve(b)
}

/// Solves a small dense linear system `A x = b` with default pivot tolerance
/// `1e-12`.
pub fn solve_linear_system(a: &[Vec<f64>], b: &[f64]) -> Option<Vec<f64>> {
    solve_linear_system_tol(a, b, 1e-12)
}

/// Solves an `n x n` dense linear system `A x = b` where `a` is stored in
/// row-major flat layout (`a.len() == n * n`).
pub fn solve_flat_linear_system(a: &[f64], b: &[f64], n: usize) -> Option<Vec<f64>> {
    if n == 0 || a.len() != n * n || b.len() != n {
        return None;
    }
    let rows: Vec<Vec<f64>> = (0..n).map(|r| a[r * n..(r + 1) * n].to_vec()).collect();
    solve_linear_system(&rows, b)
}

/// Splits a list of input paths or layer names on `,` and `;`, trims each piece
/// and drops empty ones.
///
/// Hosts join a multiple-input parameter differently: RustGIS joins the files
/// of an `input_multiple` parameter with `;`, while command-line callers often
/// use `,`. Every tool that reads a list of paths goes through this helper, so
/// both work everywhere. Both characters are therefore reserved: a path that
/// contains `,` or `;` cannot be passed inside a list (a comma already could
/// not be before this helper).
pub fn split_path_list(list: &str) -> Vec<String> {
    list.split([',', ';'])
        .map(str::trim)
        .filter(|p| !p.is_empty())
        .map(str::to_string)
        .collect()
}

#[cfg(test)]
mod tests {
    use super::{crs_metric_scales, haversine_m, solve_linear_system, split_path_list};

    #[test]
    fn split_path_list_accepts_commas_and_semicolons() {
        assert_eq!(
            split_path_list(r"C:\data\a.tif;C:\data\b.tif"),
            vec![r"C:\data\a.tif", r"C:\data\b.tif"]
        );
        assert_eq!(
            split_path_list(" a.tif , b.tif ;c.tif"),
            vec!["a.tif", "b.tif", "c.tif"]
        );
        assert_eq!(split_path_list("a.tif;;, ;"), vec!["a.tif"]);
        assert!(split_path_list(" ; , ").is_empty());
    }

    #[test]
    fn haversine_clamps_antipodal_and_matches_equator() {
        // 1 degree along the equator is ~111.195 km.
        let d = haversine_m(0.0, 0.0, 0.0, 1.0);
        assert!((d - 111_195.0).abs() < 10.0, "got {d}");
        // Antipodal points must remain finite (no NaN from sqrt of negative).
        let anti = haversine_m(0.0, 0.0, 0.0, 180.0);
        assert!(anti.is_finite() && anti > 20_000_000.0);
    }

    #[test]
    fn crs_metric_scales_converts_4326_only() {
        assert_eq!(crs_metric_scales(Some(3857), 45.0), (1.0, 1.0));
        let (kx, ky) = crs_metric_scales(Some(4326), 60.0);
        assert!((ky - 111_195.0).abs() < 10.0);
        assert!((kx / ky - 0.5).abs() < 1e-6);
    }

    #[test]
    fn solve_linear_system_handles_nonsingular_and_singular() {
        let a = vec![vec![2.0, 1.0], vec![1.0, 3.0]];
        let b = vec![5.0, 10.0];
        let x = solve_linear_system(&a, &b).unwrap();
        assert!((x[0] - 1.0).abs() < 1e-9 && (x[1] - 3.0).abs() < 1e-9);
        let sing = vec![vec![1.0, 2.0], vec![2.0, 4.0]];
        assert!(solve_linear_system(&sing, &b).is_none());
    }
}
