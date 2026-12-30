//! GeoLibre tool: slope, aspect, and curvatures from a DEM via a local
//! quadratic/biquadratic surface fit over a chosen neighborhood distance.
//!
//! Pure-Rust counterpart of ArcGIS's *Surface Parameters* (Spatial Analyst /
//! 3D Analyst). The bundled whitebox suite ships fixed 3×3 slope, aspect, and
//! curvature tools; this one fits a least-squares polynomial surface over a
//! neighborhood of a user-chosen radius, so the parameters can be computed at a
//! coarser scale than a single cell — the distinguishing capability of the
//! ArcGIS tool.
//!
//! For each cell the tool gathers the valid cells within `neighborhood_distance`
//! (map units, converted to a cell radius), fits `z = ax² + by² + cxy + dx +
//! ey + f` (`quadratic`) or the 9-term `biquadratic` extension by ordinary
//! least squares, and reads the partial derivatives at the cell center
//! (`fx=d, fy=e, fxx=2a, fyy=2b, fxy=c`). The requested parameter is derived
//! from those with the standard second-order surface formulas. Cells with too
//! few valid neighbors to fit the model, and no-data cells, are left no-data.

use std::collections::BTreeMap;

use serde_json::{json, Value};
use wbcore::{
    LicenseTier, Tool, ToolArgs, ToolCategory, ToolContext, ToolError, ToolMetadata, ToolParamSpec,
    ToolRunResult,
};
use wbraster::DataType;

use crate::common::{
    load_input_raster, parse_optional_output, raster_like_with_data, write_or_store_output,
};

const NODATA_OUT: f64 = -9999.0;

pub struct SurfaceParametersTool;

impl Tool for SurfaceParametersTool {
    fn metadata(&self) -> ToolMetadata {
        ToolMetadata {
            id: "surface_parameters",
            display_name: "Surface Parameters",
            summary: "Slope, aspect, or curvature (mean/profile/tangential/plan/gaussian/casorati/contour_geodesic_torsion) from a DEM via a local quadratic/biquadratic least-squares surface fit over a chosen neighborhood distance, like ArcGIS Surface Parameters — the scale-adaptive counterpart to the bundled fixed 3×3 terrain tools.",
            category: ToolCategory::Raster,
            license_tier: LicenseTier::Open,
            params: vec![
                ToolParamSpec {
                    name: "input",
                    description: "Input elevation raster (DEM).",
                    required: true,
                },
                ToolParamSpec {
                    name: "output",
                    description: "Optional output raster path. If omitted, stored in memory.",
                    required: false,
                },
                ToolParamSpec {
                    name: "parameter",
                    description: "Which parameter to compute: slope (default), aspect, mean_curvature, profile_curvature, tangential_curvature, plan_curvature, gaussian_curvature, casorati_curvature, contour_geodesic_torsion.",
                    required: false,
                },
                ToolParamSpec {
                    name: "fit",
                    description: "Surface model: 'quadratic' (6-term, default) or 'biquadratic' (9-term).",
                    required: false,
                },
                ToolParamSpec {
                    name: "neighborhood_distance",
                    description: "Neighborhood radius in map units (default = one cell size, i.e. a 3×3 window).",
                    required: false,
                },
                ToolParamSpec {
                    name: "neighborhood_type",
                    description: "'fixed' (default) uses the full radius everywhere; 'adaptive' shrinks the window to 1 cell next to data gaps/edges.",
                    required: false,
                },
                ToolParamSpec {
                    name: "band",
                    description: "1-based band to read (default 1).",
                    required: false,
                },
            ],
        }
    }

    fn validate(&self, args: &ToolArgs) -> Result<(), ToolError> {
        require_str(args, "input")?;
        parse_parameter(args)?;
        parse_fit(args)?;
        parse_neighborhood_type(args)?;
        Ok(())
    }

    fn run(&self, args: &ToolArgs, ctx: &ToolContext) -> Result<ToolRunResult, ToolError> {
        let input = require_str(args, "input")?;
        let output = parse_optional_output(args, "output")?;
        let param = parse_parameter(args)?;
        let fit = parse_fit(args)?;
        let adaptive = matches!(parse_neighborhood_type(args)?, Neighborhood::Adaptive);
        let band_1 = parse_band(args)?;

        let raster = load_input_raster(input)?;
        if (band_1 as usize) > raster.bands {
            return Err(ToolError::Validation(format!(
                "band {band_1} out of range (raster has {} band(s))",
                raster.bands
            )));
        }
        let band = (band_1 - 1) as isize;
        let nodata = raster.nodata;
        let rows = raster.rows;
        let cols = raster.cols;
        let (dx, dy) = crate::common::raster_metric_cell_sizes(&raster);
        if dx <= 0.0 || dy <= 0.0 {
            return Err(ToolError::Execution(
                "raster has a non-positive cell size".to_string(),
            ));
        }

        let cell = 0.5 * (dx + dy);
        let dist = crate::args_common::opt_f64(args, "neighborhood_distance")?.unwrap_or(cell);
        let radius = ((dist / cell).round() as isize).max(1);
        let n_terms = if fit == Fit::Biquadratic { 9 } else { 6 };

        // Dense value buffer for fast neighbor access.
        let mut z = vec![f64::NAN; rows * cols];
        for r in 0..rows {
            for c in 0..cols {
                let v = raster.get(band, r as isize, c as isize);
                if v != nodata && v.is_finite() {
                    z[r * cols + c] = v;
                }
            }
        }

        ctx.progress
            .info(&format!("{} at radius {radius} cell(s)", param.label()));

        // Precompute the pseudoinverse kernel for complete interior windows of
        // the default radius so interior cells evaluate derivatives via a dot
        // product with zero per-cell allocations or linear solves.
        let cached_kernel = build_interior_kernel(radius, dx, dy, n_terms);
        let rad_u = radius as usize;
        let mut xs = Vec::with_capacity((2 * rad_u + 1) * (2 * rad_u + 1));
        let mut ys = Vec::with_capacity((2 * rad_u + 1) * (2 * rad_u + 1));
        let mut zs = Vec::with_capacity((2 * rad_u + 1) * (2 * rad_u + 1));

        let mut out = vec![NODATA_OUT; rows * cols];
        for r in 0..rows {
            for c in 0..cols {
                if z[r * cols + c].is_nan() {
                    continue;
                }
                // Fast path: full interior window with no NaN cells.
                if let Some(ref kern) = cached_kernel {
                    if r >= rad_u && r + rad_u < rows && c >= rad_u && c + rad_u < cols {
                        let mut all_valid = true;
                        let mut coef5 = [0.0_f64; 5];
                        let mut k = 0usize;
                        'fast: for dr in -radius..=radius {
                            let row_base = (r as isize + dr) as usize * cols;
                            for dc in -radius..=radius {
                                let val = z[row_base + (c as isize + dc) as usize];
                                if val.is_nan() {
                                    all_valid = false;
                                    break 'fast;
                                }
                                coef5[0] += kern[0][k] * val;
                                coef5[1] += kern[1][k] * val;
                                coef5[2] += kern[2][k] * val;
                                coef5[3] += kern[3][k] * val;
                                coef5[4] += kern[4][k] * val;
                                k += 1;
                            }
                        }
                        if all_valid {
                            let (fxx, fyy, fxy, fx, fy) = (
                                2.0 * coef5[0],
                                2.0 * coef5[1],
                                coef5[2],
                                coef5[3],
                                coef5[4],
                            );
                            out[r * cols + c] = param.value(fx, fy, fxx, fyy, fxy);
                            continue;
                        }
                    }
                }

                let rad = if adaptive {
                    adaptive_radius(&z, rows, cols, r, c, radius)
                } else {
                    radius
                };
                // Gather local (x, y, z) samples in map units, origin at the cell.
                xs.clear();
                ys.clear();
                zs.clear();
                for dr in -rad..=rad {
                    for dc in -rad..=rad {
                        let rr = r as isize + dr;
                        let cc = c as isize + dc;
                        if rr < 0 || cc < 0 || rr >= rows as isize || cc >= cols as isize {
                            continue;
                        }
                        let val = z[rr as usize * cols + cc as usize];
                        if val.is_nan() {
                            continue;
                        }
                        xs.push(dc as f64 * dx);
                        ys.push(-dr as f64 * dy); // raster row increases downward
                        zs.push(val);
                    }
                }
                if zs.len() < n_terms {
                    continue;
                }
                let Some(coef) = fit_surface(&xs, &ys, &zs, n_terms) else {
                    continue;
                };
                // Center derivatives: fx=d, fy=e, fxx=2a, fyy=2b, fxy=c.
                let (fxx, fyy, fxy, fx, fy) =
                    (2.0 * coef[0], 2.0 * coef[1], coef[2], coef[3], coef[4]);
                out[r * cols + c] = param.value(fx, fy, fxx, fyy, fxy);
            }
            ctx.progress.progress((r as f64 + 1.0) / rows as f64);
        }

        let out_r = raster_like_with_data(&raster, out, NODATA_OUT, DataType::F32)?;
        let out_path = write_or_store_output(out_r, output)?;
        let mut outputs = BTreeMap::new();
        outputs.insert("output".to_string(), json!(out_path));
        outputs.insert("parameter".to_string(), json!(param.label()));
        outputs.insert("radius_cells".to_string(), json!(radius));
        Ok(ToolRunResult { outputs })
    }
}

/// Shrinks the radius to the largest value (≤ `radius`) whose square window
/// contains only valid cells, so parameters stay defined next to data gaps and
/// the raster edge. Returns at least 1.
fn adaptive_radius(
    z: &[f64],
    rows: usize,
    cols: usize,
    r: usize,
    c: usize,
    radius: isize,
) -> isize {
    let mut rad = radius;
    while rad > 1 {
        let mut ok = true;
        'scan: for dr in -rad..=rad {
            for dc in -rad..=rad {
                let rr = r as isize + dr;
                let cc = c as isize + dc;
                if rr < 0
                    || cc < 0
                    || rr >= rows as isize
                    || cc >= cols as isize
                    || z[rr as usize * cols + cc as usize].is_nan()
                {
                    ok = false;
                    break 'scan;
                }
            }
        }
        if ok {
            break;
        }
        rad -= 1;
    }
    rad
}

#[inline]
fn poly_terms(u: f64, v: f64) -> [f64; 9] {
    [
        u * u,
        v * v,
        u * v,
        u,
        v,
        1.0,
        u * u * v,
        u * v * v,
        u * u * v * v,
    ]
}

/// Precomputes the first 5 rows (`[x^2, y^2, xy, x, y]`) of the map-unit
/// pseudoinverse `(A^T A)^{-1} A^T` for a complete `(2*rad+1) x (2*rad+1)`
/// interior window.
fn build_interior_kernel(
    radius: isize,
    dx: f64,
    dy: f64,
    n_terms: usize,
) -> Option<[Vec<f64>; 5]> {
    let side = (2 * radius + 1) as usize;
    let m = side * side;
    if m < n_terms {
        return None;
    }
    let sx = (radius as f64 * dx).max(f64::MIN_POSITIVE);
    let sy = (radius as f64 * dy).max(f64::MIN_POSITIVE);
    let inv_sx = 1.0 / sx;
    let inv_sy = 1.0 / sy;

    let mut design = Vec::with_capacity(m);
    let mut ata = [[0.0_f64; 9]; 9];
    for dr in -radius..=radius {
        let v = (-dr as f64 * dy) * inv_sy;
        for dc in -radius..=radius {
            let u = (dc as f64 * dx) * inv_sx;
            let t = poly_terms(u, v);
            for a in 0..n_terms {
                for b in 0..n_terms {
                    ata[a][b] += t[a] * t[b];
                }
            }
            design.push(t);
        }
    }
    // Solve (A^T A) inv_cols[j] = e_j for j = 0..5 to get the first 5 rows of
    // (A^T A)^{-1} (symmetric matrix).
    let scales = [
        1.0 / (sx * sx),
        1.0 / (sy * sy),
        1.0 / (sx * sy),
        1.0 / sx,
        1.0 / sy,
    ];
    let mut rows_out: [Vec<f64>; 5] = std::array::from_fn(|_| vec![0.0_f64; m]);
    for row_idx in 0..5 {
        let mut rhs = [0.0_f64; 9];
        rhs[row_idx] = 1.0;
        let inv_row = solve_small(ata, rhs, n_terms)?;
        let scale = scales[row_idx];
        for (k, t) in design.iter().enumerate() {
            let mut dot = 0.0;
            for a in 0..n_terms {
                dot += inv_row[a] * t[a];
            }
            rows_out[row_idx][k] = dot * scale;
        }
    }
    Some(rows_out)
}

/// Fits `z ≈ Σ coef_k · term_k(x, y)` by ordinary least squares using stack
/// arrays and returns the first 5 map-unit coefficients `[x², y², xy, x, y]`
/// (plus constant and higher terms in `[f64; 9]`). Returns `None` if singular.
fn fit_surface(xs: &[f64], ys: &[f64], zs: &[f64], n_terms: usize) -> Option<[f64; 9]> {
    // Normalize each local coordinate axis by its own max extent so A^T A stays
    // well-conditioned for geographic, large-cell, and strongly rectangular grids.
    let mut sx = 0.0_f64;
    let mut sy = 0.0_f64;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        sx = sx.max(x.abs());
        sy = sy.max(y.abs());
    }
    if !(sx.is_finite() && sx > 0.0) {
        sx = 1.0;
    }
    if !(sy.is_finite() && sy > 0.0) {
        sy = 1.0;
    }
    let inv_sx = 1.0 / sx;
    let inv_sy = 1.0 / sy;

    // Stack-allocated normal equations A^T A c = A^T z in dimensionless (u, v).
    let mut ata = [[0.0_f64; 9]; 9];
    let mut atz = [0.0_f64; 9];
    for i in 0..zs.len() {
        let t = poly_terms(xs[i] * inv_sx, ys[i] * inv_sy);
        let zi = zs[i];
        for a in 0..n_terms {
            atz[a] += t[a] * zi;
            for b in 0..n_terms {
                ata[a][b] += t[a] * t[b];
            }
        }
    }
    let mut coef = solve_small(ata, atz, n_terms)?;
    // Rescale coefficients from (u, v) back to map-unit (x, y) coordinates.
    let sx2 = sx * sx;
    let sy2 = sy * sy;
    coef[0] /= sx2; // x^2
    coef[1] /= sy2; // y^2
    coef[2] /= sx * sy; // xy
    coef[3] /= sx; // x
    coef[4] /= sy; // y
    // coef[5] is the constant term (1), unchanged.
    if n_terms > 6 {
        coef[6] /= sx2 * sy; // x^2 y
        coef[7] /= sx * sy2; // x y^2
        coef[8] /= sx2 * sy2; // x^2 y^2
    }
    Some(coef)
}

/// Stack-allocated Gaussian elimination with partial pivoting for `n <= 9`.
#[allow(clippy::needless_range_loop)]
fn solve_small(mut a: [[f64; 9]; 9], mut b: [f64; 9], n: usize) -> Option<[f64; 9]> {
    for col in 0..n {
        let mut piv = col;
        let mut best = a[col][col].abs();
        for r in (col + 1)..n {
            if a[r][col].abs() > best {
                best = a[r][col].abs();
                piv = r;
            }
        }
        if best < 1e-12 {
            return None;
        }
        a.swap(col, piv);
        b.swap(col, piv);
        for r in (col + 1)..n {
            let f = a[r][col] / a[col][col];
            if f != 0.0 {
                for k in col..n {
                    a[r][k] -= f * a[col][k];
                }
                b[r] -= f * b[col];
            }
        }
    }
    let mut x = [0.0_f64; 9];
    for row in (0..n).rev() {
        let mut s = b[row];
        for k in (row + 1)..n {
            s -= a[row][k] * x[k];
        }
        x[row] = s / a[row][row];
    }
    Some(x)
}

// ── Parameter derivation ────────────────────────────────────────────────────

#[derive(Clone, Copy, PartialEq, Eq)]
enum Parameter {
    Slope,
    Aspect,
    MeanCurvature,
    ProfileCurvature,
    TangentialCurvature,
    PlanCurvature,
    GaussianCurvature,
    CasoratiCurvature,
    ContourGeodesicTorsion,
}

impl Parameter {
    fn label(self) -> &'static str {
        match self {
            Parameter::Slope => "slope",
            Parameter::Aspect => "aspect",
            Parameter::MeanCurvature => "mean_curvature",
            Parameter::ProfileCurvature => "profile_curvature",
            Parameter::TangentialCurvature => "tangential_curvature",
            Parameter::PlanCurvature => "plan_curvature",
            Parameter::GaussianCurvature => "gaussian_curvature",
            Parameter::CasoratiCurvature => "casorati_curvature",
            Parameter::ContourGeodesicTorsion => "contour_geodesic_torsion",
        }
    }

    fn value(self, fx: f64, fy: f64, fxx: f64, fyy: f64, fxy: f64) -> f64 {
        let p = fx;
        let q = fy;
        let pq = p * p + q * q;
        let one_pq = 1.0 + pq;
        match self {
            Parameter::Slope => pq.sqrt().atan().to_degrees(),
            Parameter::Aspect => {
                if pq < 1e-18 {
                    -1.0
                } else {
                    // Downslope azimuth, degrees clockwise from north.
                    let mut a = (-p).atan2(-q).to_degrees();
                    if a < 0.0 {
                        a += 360.0;
                    }
                    a
                }
            }
            Parameter::GaussianCurvature => (fxx * fyy - fxy * fxy) / (one_pq * one_pq),
            Parameter::MeanCurvature => {
                -((1.0 + q * q) * fxx - 2.0 * p * q * fxy + (1.0 + p * p) * fyy)
                    / (2.0 * one_pq.powf(1.5))
            }
            Parameter::ProfileCurvature => {
                if pq < 1e-18 {
                    0.0
                } else {
                    -(fxx * p * p + 2.0 * fxy * p * q + fyy * q * q) / (pq * one_pq.powf(1.5))
                }
            }
            Parameter::PlanCurvature => {
                if pq < 1e-18 {
                    0.0
                } else {
                    -(fxx * q * q - 2.0 * fxy * p * q + fyy * p * p) / pq.powf(1.5)
                }
            }
            Parameter::TangentialCurvature => {
                if pq < 1e-18 {
                    0.0
                } else {
                    -(fxx * q * q - 2.0 * fxy * p * q + fyy * p * p) / (pq * one_pq.sqrt())
                }
            }
            Parameter::CasoratiCurvature => {
                // From principal curvatures via mean (H) and gaussian (K).
                let h = -((1.0 + q * q) * fxx - 2.0 * p * q * fxy + (1.0 + p * p) * fyy)
                    / (2.0 * one_pq.powf(1.5));
                let k = (fxx * fyy - fxy * fxy) / (one_pq * one_pq);
                let disc = (h * h - k).max(0.0).sqrt();
                let k1 = h + disc;
                let k2 = h - disc;
                ((k1 * k1 + k2 * k2) / 2.0).sqrt()
            }
            Parameter::ContourGeodesicTorsion => {
                if pq < 1e-18 {
                    0.0
                } else {
                    ((fyy - fxx) * p * q + fxy * (p * p - q * q)) / (pq * one_pq)
                }
            }
        }
    }
}

#[derive(PartialEq, Eq)]
enum Fit {
    Quadratic,
    Biquadratic,
}

enum Neighborhood {
    Fixed,
    Adaptive,
}

fn parse_parameter(args: &ToolArgs) -> Result<Parameter, ToolError> {
    Ok(
        match args.get("parameter").and_then(Value::as_str).map(str::trim) {
            None | Some("") | Some("slope") => Parameter::Slope,
            Some("aspect") => Parameter::Aspect,
            Some("mean_curvature") => Parameter::MeanCurvature,
            Some("profile_curvature") => Parameter::ProfileCurvature,
            Some("tangential_curvature") => Parameter::TangentialCurvature,
            Some("plan_curvature") => Parameter::PlanCurvature,
            Some("gaussian_curvature") => Parameter::GaussianCurvature,
            Some("casorati_curvature") => Parameter::CasoratiCurvature,
            Some("contour_geodesic_torsion") => Parameter::ContourGeodesicTorsion,
            Some(o) => {
                return Err(ToolError::Validation(format!(
                    "'parameter' must be one of slope|aspect|mean_curvature|profile_curvature|tangential_curvature|plan_curvature|gaussian_curvature|casorati_curvature|contour_geodesic_torsion, got '{o}'"
                )))
            }
        },
    )
}

fn parse_fit(args: &ToolArgs) -> Result<Fit, ToolError> {
    match args.get("fit").and_then(Value::as_str).map(str::trim) {
        None | Some("") | Some("quadratic") => Ok(Fit::Quadratic),
        Some("biquadratic") => Ok(Fit::Biquadratic),
        Some(o) => Err(ToolError::Validation(format!(
            "'fit' must be 'quadratic' or 'biquadratic', got '{o}'"
        ))),
    }
}

fn parse_neighborhood_type(args: &ToolArgs) -> Result<Neighborhood, ToolError> {
    match args
        .get("neighborhood_type")
        .and_then(Value::as_str)
        .map(str::trim)
    {
        None | Some("") | Some("fixed") => Ok(Neighborhood::Fixed),
        Some("adaptive") => Ok(Neighborhood::Adaptive),
        Some(o) => Err(ToolError::Validation(format!(
            "'neighborhood_type' must be 'fixed' or 'adaptive', got '{o}'"
        ))),
    }
}

fn parse_band(args: &ToolArgs) -> Result<u64, ToolError> {
    match crate::args_common::opt_f64(args, "band")? {
        None => Ok(1),
        Some(v) if v.fract() == 0.0 && v >= 1.0 => Ok(v as u64),
        Some(_) => Err(ToolError::Validation(
            "parameter 'band' must be a positive integer".to_string(),
        )),
    }
}

fn require_str<'a>(args: &'a ToolArgs, key: &str) -> Result<&'a str, ToolError> {
    args.get(key)
        .and_then(Value::as_str)
        .map(str::trim)
        .filter(|s| !s.is_empty())
        .ok_or_else(|| ToolError::Validation(format!("missing required string parameter '{key}'")))
}

#[cfg(test)]
mod tests {
    use super::*;
    use wbcore::{AllowAllCapabilities, ProgressSink};
    use wbraster::{Raster, RasterConfig};

    struct NullProgress;
    impl ProgressSink for NullProgress {}

    fn ctx() -> ToolContext<'static> {
        ToolContext {
            progress: &NullProgress,
            capabilities: &AllowAllCapabilities,
        }
    }

    fn raster_path(rows: usize, cols: usize, cell: f64, vals: &[f64]) -> String {
        let mut r = Raster::new(RasterConfig {
            cols,
            rows,
            bands: 1,
            x_min: 0.0,
            y_min: 0.0,
            cell_size: cell,
            cell_size_y: Some(cell),
            nodata: -9999.0,
            data_type: DataType::F32,
            crs: Default::default(),
            metadata: Default::default(),
        });
        for row in 0..rows {
            for col in 0..cols {
                r.set(0, row as isize, col as isize, vals[row * cols + col])
                    .unwrap();
            }
        }
        let id = wbraster::memory_store::put_raster(r);
        wbraster::memory_store::make_raster_memory_path(&id)
    }

    fn run(args: serde_json::Value) -> Raster {
        let args: ToolArgs = serde_json::from_value(args).unwrap();
        let out = SurfaceParametersTool.run(&args, &ctx()).unwrap();
        load_input_raster(out.outputs["output"].as_str().unwrap()).unwrap()
    }

    /// A planar surface tilted 1 unit per cell east-west has slope atan(1)=45°.
    #[test]
    fn slope_of_tilted_plane() {
        // z increases by 1 per column, unit cells.
        let vals: Vec<f64> = (0..25).map(|i| (i % 5) as f64).collect();
        let r = run(json!({ "input": raster_path(5, 5, 1.0, &vals), "parameter": "slope" }));
        // Interior cell (2,2): slope should be 45°.
        assert!(
            (r.get(0, 2, 2) - 45.0).abs() < 1e-6,
            "got {}",
            r.get(0, 2, 2)
        );
    }

    /// East-rising plane: steepest descent faces west -> aspect ~270°.
    #[test]
    fn aspect_of_east_rising_plane() {
        let vals: Vec<f64> = (0..25).map(|i| (i % 5) as f64).collect();
        let r = run(json!({ "input": raster_path(5, 5, 1.0, &vals), "parameter": "aspect" }));
        assert!(
            (r.get(0, 2, 2) - 270.0).abs() < 1e-4,
            "got {}",
            r.get(0, 2, 2)
        );
    }

    /// A bowl z = x² + y² is convex: gaussian curvature > 0 at the center.
    #[test]
    fn gaussian_curvature_of_bowl_is_positive() {
        let mut vals = vec![0.0; 25];
        for r in 0..5 {
            for c in 0..5 {
                let x = c as f64 - 2.0;
                let y = 2.0 - r as f64;
                vals[r * 5 + c] = x * x + y * y;
            }
        }
        let out = run(json!({
            "input": raster_path(5, 5, 1.0, &vals),
            "parameter": "gaussian_curvature"
        }));
        assert!(out.get(0, 2, 2) > 0.0, "got {}", out.get(0, 2, 2));
    }

    /// A perfectly flat surface has zero slope on every fully-supported (interior)
    /// cell; edge cells with too few neighbors to fit the quadratic are no-data.
    #[test]
    fn flat_surface_zero_slope() {
        let r = run(json!({ "input": raster_path(5, 5, 1.0, &[7.0; 25]), "parameter": "slope" }));
        for row in 1..4 {
            for col in 1..4 {
                assert!(
                    r.get(0, row, col).abs() < 1e-9,
                    "cell ({row},{col}) = {}",
                    r.get(0, row, col)
                );
            }
        }
    }

    #[test]
    fn rejects_bad_params() {
        let bad = |v: serde_json::Value| {
            let args: ToolArgs = serde_json::from_value(v).unwrap();
            SurfaceParametersTool.validate(&args)
        };
        assert!(bad(json!({})).is_err());
        assert!(bad(json!({ "input": "x.tif", "parameter": "bogus" })).is_err());
        assert!(bad(json!({ "input": "x.tif", "fit": "cubic" })).is_err());
        assert!(
            bad(json!({ "input": "x.tif", "parameter": "aspect", "fit": "biquadratic" })).is_ok()
        );
    }

    /// Geographic EPSG:4326 DEM (cell_size = 0.000277 deg, ~1 arc-second SRTM):
    /// without coordinate normalization, x^4 ~ 6e-15 drops below the pivot
    /// threshold and every cell becomes nodata.
    #[test]
    fn geographic_epsg4326_cell_size_produces_valid_slope() {
        let cell = 0.000277;
        // z = x => dz/dx = 1 => slope = 45 degrees.
        let mut vals = vec![0.0; 25];
        for r in 0..5 {
            for c in 0..5 {
                vals[r * 5 + c] = c as f64 * cell;
            }
        }
        let r = run(json!({
            "input": raster_path(5, 5, cell, &vals),
            "parameter": "slope",
            "fit": "quadratic"
        }));
        let slope = r.get(0, 2, 2);
        assert!(
            (slope - 45.0).abs() < 1e-3,
            "expected ~45 deg on EPSG:4326 cell size {cell}, got {slope}"
        );
    }

    /// Geographic EPSG:4326 raster automatically scales degree cell sizes to
    /// metres at mid-latitude, so a 45-degree slope in metres/metre produces 45 deg.
    #[test]
    fn epsg4326_raster_automatically_scales_to_metres() {
        let cell_deg = 0.001;
        let lat_mid = 45.0 + 2.5 * cell_deg;
        let (kx, _ky) = crate::common::crs_metric_scales(Some(4326), lat_mid);
        let dx_m = cell_deg * kx;
        let mut r = Raster::new(RasterConfig {
            cols: 5,
            rows: 5,
            bands: 1,
            x_min: 0.0,
            y_min: 45.0,
            cell_size: cell_deg,
            cell_size_y: Some(cell_deg),
            nodata: -9999.0,
            data_type: DataType::F32,
            crs: wbraster::CrsInfo {
                epsg: Some(4326),
                wkt: None,
                proj4: None,
            },
            metadata: Vec::new(),
        });
        for row in 0..5 {
            for col in 0..5 {
                r.set(0, row as isize, col as isize, col as f64 * dx_m)
                    .unwrap();
            }
        }
        let id = wbraster::memory_store::put_raster(r);
        let path = wbraster::memory_store::make_raster_memory_path(&id);
        let out = run(json!({
            "input": path,
            "parameter": "slope",
            "fit": "quadratic"
        }));
        let slope = out.get(0, 2, 2);
        assert!(
            (slope - 45.0).abs() < 1e-2,
            "expected ~45 deg on metric-scaled EPSG:4326 DEM, got {slope}"
        );
    }

    /// Large-cell projected DEM (cell_size = 1000 m) with biquadratic fit:
    /// without normalization, (x^2 y^2)^2 ~ 1e24 destroys conditioning.
    #[test]
    fn large_cell_projected_biquadratic_preserves_curvature() {
        let cell = 1000.0;
        let k = 1e-6; // z = k * (x^2 + y^2) => fxx = fyy = 2k, gaussian K = 4k^2 = 4e-12
        let mut vals = vec![0.0; 25];
        for r in 0..5 {
            for c in 0..5 {
                let x = (c as f64 - 2.0) * cell;
                let y = (2.0 - r as f64) * cell;
                vals[r * 5 + c] = k * (x * x + y * y);
            }
        }
        let r = run(json!({
            "input": raster_path(5, 5, cell, &vals),
            "parameter": "gaussian_curvature",
            "fit": "biquadratic"
        }));
        let expected = 4.0 * k * k;
        let got = r.get(0, 2, 2);
        assert!(
            got != NODATA_OUT && (got - expected).abs() < expected * 1e-3,
            "expected gaussian curvature ~{expected}, got {got}"
        );
    }

    #[test]
    fn strongly_rectangular_biquadratic_preserves_slope() {
        let mut xs = Vec::new();
        let mut ys = Vec::new();
        let mut zs = Vec::new();
        for dr in -1..=1 {
            for dc in -1..=1 {
                let x = dc as f64 * 1000.0;
                let y = -dr as f64 * 1.0;
                xs.push(x);
                ys.push(y);
                zs.push(x);
            }
        }
        let coef = fit_surface(&xs, &ys, &zs, 9).expect("rectangular biquadratic fit must succeed");
        let slope_deg = (coef[3].hypot(coef[4])).atan().to_degrees();
        assert!((slope_deg - 45.0).abs() < 1e-6, "got {slope_deg}");
    }
}
