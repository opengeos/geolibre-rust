//! GeoLibre tool: georeference a raster from ground control points (GCPs).
//!
//! Pure-Rust counterpart of ArcGIS Pro's *Warp* (Data Management). With no GDAL
//! in the stack there is currently no way to georeference scanned maps,
//! historical imagery, or drone frames. The bundled `thin_plate_spline` is a
//! point-interpolation tool, not an image warper, and the GeoLibre
//! `rubbersheet_features` is the vector twin of exactly this operation.
//!
//! GCPs pair a source pixel `(col,row)` with a target world coordinate
//! `(x,y)`. The tool fits an order-1/2/3 polynomial `world = P(col,row)` (to
//! size the output) and its inverse `(col,row) = Q(x,y)` (to resample), both by
//! least squares. Each output cell's world coordinate is mapped back to a source
//! pixel and sampled (`nearest` or `bilinear`). Per-GCP residuals and the total
//! RMS error (world units) are reported.
//!
//! Pixel coordinates count from the top-left corner of the image, so the centre
//! of the first pixel is `(0.5,0.5)` and the image spans `(0,0)`-`(cols,rows)`.

use std::collections::BTreeMap;

use serde_json::{json, Value};
use wbcore::{
    LicenseTier, Tool, ToolArgs, ToolCategory, ToolContext, ToolError, ToolMetadata, ToolParamSpec,
    ToolRunResult,
};
use wbraster::{CrsInfo, DataType, Raster, RasterConfig};

use crate::common::{load_input_raster, parse_optional_output};

pub struct WarpRasterTool;

impl Tool for WarpRasterTool {
    fn metadata(&self) -> ToolMetadata {
        ToolMetadata {
            id: "warp_raster",
            display_name: "Warp Raster",
            summary: "Georeference a raster from ground control points (like ArcGIS Warp): fit an order 1/2/3 polynomial from source-pixel → world-coordinate GCP pairs and resample into a new georeferenced grid (nearest/bilinear), reporting per-GCP residuals and RMS error. The raster half of the conflation story the vector rubbersheet_features already covers.",
            category: ToolCategory::Raster,
            license_tier: LicenseTier::Open,
            params: vec![
                ToolParamSpec {
                    name: "input",
                    description: "Input raster (its pixel grid is the source coordinate space).",
                    required: true,
                },
                ToolParamSpec {
                    name: "gcps",
                    description: "Ground control points as 'col,row,x,y' quads separated by ';' (>= 3 for order 1, 6 for order 2, 10 for order 3). 'col' and 'row' count from the top-left corner of the image, so the centre of the first pixel is 0.5,0.5.",
                    required: true,
                },
                ToolParamSpec {
                    name: "output",
                    description: "Output georeferenced raster. If omitted, stored in memory.",
                    required: false,
                },
                ToolParamSpec {
                    name: "transform",
                    description: "Polynomial order: 'poly1' (affine; default), 'poly2', or 'poly3'.",
                    required: false,
                },
                ToolParamSpec {
                    name: "resampling",
                    description: "'nearest' (default) or 'bilinear'.",
                    required: false,
                },
                ToolParamSpec {
                    name: "cell_size",
                    description: "Output cell size in world units (default: input width mapped to the target extent).",
                    required: false,
                },
                ToolParamSpec {
                    name: "epsg",
                    description: "EPSG code to tag the output CRS (optional).",
                    required: false,
                },
                ToolParamSpec {
                    name: "band",
                    description: "1-based band to warp (default 1).",
                    required: false,
                },
            ],
        }
    }

    fn validate(&self, args: &ToolArgs) -> Result<(), ToolError> {
        if args
            .get("input")
            .and_then(Value::as_str)
            .map(str::trim)
            .unwrap_or("")
            .is_empty()
        {
            return Err(ToolError::Validation(
                "missing required string parameter 'input'".to_string(),
            ));
        }
        let prm = parse_params(args)?;
        let need = prm.order.terms().len();
        if prm.gcps.len() < need {
            return Err(ToolError::Validation(format!(
                "{} GCPs given; order {} needs at least {}",
                prm.gcps.len(),
                prm.order.degree(),
                need
            )));
        }
        Ok(())
    }

    fn run(&self, args: &ToolArgs, ctx: &ToolContext) -> Result<ToolRunResult, ToolError> {
        let input = args
            .get("input")
            .and_then(Value::as_str)
            .filter(|s| !s.trim().is_empty())
            .ok_or_else(|| {
                ToolError::Validation("missing required parameter 'input'".to_string())
            })?;
        let output = parse_optional_output(args, "output")?;
        let prm = parse_params(args)?;

        let raster = load_input_raster(input)?;
        if prm.band < 0 || prm.band as usize >= raster.bands {
            return Err(ToolError::Validation(format!(
                "band {} out of range",
                prm.band + 1
            )));
        }
        let order = prm.order;

        // Fit forward P: (col,row) -> (x,y) for the output extent, and inverse
        // Q: (x,y) -> (col,row) for resampling.
        let fwd_x = fit(&prm.gcps, order, |g| (g.col, g.row, g.x))?;
        let fwd_y = fit(&prm.gcps, order, |g| (g.col, g.row, g.y))?;
        let inv_c = fit(&prm.gcps, order, |g| (g.x, g.y, g.col))?;
        let inv_r = fit(&prm.gcps, order, |g| (g.x, g.y, g.row))?;

        // RMS of forward residuals (world units).
        let mut sse = 0.0;
        let mut residuals = Vec::with_capacity(prm.gcps.len());
        for g in &prm.gcps {
            let px = fwd_x.eval(g.col, g.row);
            let py = fwd_y.eval(g.col, g.row);
            let r = (px - g.x).hypot(py - g.y);
            residuals.push(r);
            sse += r * r;
        }
        let rms = (sse / prm.gcps.len() as f64).sqrt();

        // Output extent from the forward-transformed image edges: with order 2
        // or 3 an edge can bow outward between its corners.
        let w = raster.cols as f64;
        let h = raster.rows as f64;
        let (xmin, xmax) = edge_range(&fwd_x, w, h);
        let (mut ymin, ymax) = edge_range(&fwd_y, w, h);
        let cell = prm.cell_size.unwrap_or(((xmax - xmin) / w).abs().max(1e-9));
        // The tolerance keeps rounding noise in the fit from adding a cell.
        let cells = |span: f64| ((span / cell - 1e-6).ceil() as usize).max(1);
        let out_cols = cells(xmax - xmin);
        let out_rows = cells(ymax - ymin);
        // Keep the top-left corner and let the last row reach past the extent.
        ymin = ymax - out_rows as f64 * cell;

        ctx.progress.info(&format!(
            "warp order {} -> {}x{} grid, RMS {:.4}",
            order.degree(),
            out_rows,
            out_cols,
            rms
        ));

        let nodata = raster.nodata;
        let mut out = Raster::new(RasterConfig {
            cols: out_cols,
            rows: out_rows,
            bands: 1,
            x_min: xmin,
            y_min: ymin,
            cell_size: cell,
            cell_size_y: Some(cell),
            nodata,
            data_type: DataType::F32,
            crs: match prm.epsg {
                Some(e) => CrsInfo {
                    epsg: Some(e),
                    wkt: None,
                    proj4: None,
                },
                None => raster.crs.clone(),
            },
            metadata: Vec::new(),
        });

        let src_cols = raster.cols as isize;
        let src_rows = raster.rows as isize;
        for or in 0..out_rows {
            for oc in 0..out_cols {
                // World coordinate of this output cell centre.
                let wx = xmin + (oc as f64 + 0.5) * cell;
                let wy = ymax - (or as f64 + 0.5) * cell;
                // Inverse map to source pixel.
                let sc = inv_c.eval(wx, wy);
                let sr = inv_r.eval(wx, wy);
                let v = sample(
                    &raster,
                    prm.band,
                    sc,
                    sr,
                    src_cols,
                    src_rows,
                    prm.bilinear,
                    nodata,
                );
                out.set(0, or as isize, oc as isize, v)
                    .map_err(|e| ToolError::Execution(format!("write failed: {e}")))?;
            }
            ctx.progress.progress((or as f64 + 1.0) / out_rows as f64);
        }

        let out_path = crate::common::write_or_store_output(out, output)?;
        let mut outputs = BTreeMap::new();
        outputs.insert("output".to_string(), json!(out_path));
        outputs.insert("rms_error".to_string(), json!(rms));
        outputs.insert("residuals".to_string(), json!(residuals));
        outputs.insert("out_cols".to_string(), json!(out_cols));
        outputs.insert("out_rows".to_string(), json!(out_rows));
        Ok(ToolRunResult { outputs })
    }
}

/// Samples the source raster at `(col,row)`, counted from its top-left corner.
#[allow(clippy::too_many_arguments)]
fn sample(
    raster: &Raster,
    band: isize,
    c: f64,
    r: f64,
    cols: isize,
    rows: isize,
    bilinear: bool,
    nodata: f64,
) -> f64 {
    if bilinear {
        // Values belong to pixel centres, half a pixel in from the corner.
        let c0 = (c - 0.5).floor();
        let r0 = (r - 0.5).floor();
        let fc = c - 0.5 - c0;
        let fr = r - 0.5 - r0;
        let (c0, r0) = (c0 as isize, r0 as isize);
        let g = |rr: isize, cc: isize| -> Option<f64> {
            if rr < 0 || cc < 0 || rr >= rows || cc >= cols {
                return None;
            }
            let v = raster.get(band, rr, cc);
            (v != nodata && v.is_finite()).then_some(v)
        };
        match (g(r0, c0), g(r0, c0 + 1), g(r0 + 1, c0), g(r0 + 1, c0 + 1)) {
            (Some(v00), Some(v01), Some(v10), Some(v11)) => {
                let top = v00 * (1.0 - fc) + v01 * fc;
                let bot = v10 * (1.0 - fc) + v11 * fc;
                top * (1.0 - fr) + bot * fr
            }
            _ => nearest(raster, band, c, r, cols, rows, nodata),
        }
    } else {
        nearest(raster, band, c, r, cols, rows, nodata)
    }
}

fn nearest(
    raster: &Raster,
    band: isize,
    c: f64,
    r: f64,
    cols: isize,
    rows: isize,
    nodata: f64,
) -> f64 {
    let cc = c.floor() as isize;
    let rr = r.floor() as isize;
    if rr < 0 || cc < 0 || rr >= rows || cc >= cols {
        nodata
    } else {
        raster.get(band, rr, cc)
    }
}

// ── Polynomial least squares ────────────────────────────────────────────────

/// A polynomial in inputs shifted and scaled to `[-1, 1]`. With powers of raw
/// projected coordinates the normal equations are so badly conditioned that an
/// order 2 fit can be most of a pixel off.
struct Poly {
    coeffs: Vec<f64>,
    terms: Vec<(u32, u32)>,
    x: Scale,
    y: Scale,
}

impl Poly {
    fn eval(&self, x: f64, y: f64) -> f64 {
        design(self.x.apply(x), self.y.apply(y), &self.terms)
            .iter()
            .zip(&self.coeffs)
            .map(|(d, c)| d * c)
            .sum()
    }
}

/// Smallest and largest value of `p` along the four edges of a `w` by `h` image.
///
/// Along an edge `p` is a polynomial of degree 3 at most, so its extremes are at
/// the corners or where its derivative, a quadratic, is zero.
fn edge_range(p: &Poly, w: f64, h: f64) -> (f64, f64) {
    let edges = [
        ((0.0, 0.0), (w, 0.0)),
        ((0.0, h), (w, h)),
        ((0.0, 0.0), (0.0, h)),
        ((w, 0.0), (w, h)),
    ];
    let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
    for ((c0, r0), (c1, r1)) in edges {
        let at = |t: f64| p.eval(c0 + (c1 - c0) * t, r0 + (r1 - r0) * t);
        // Forward differences at t = 0, 1/3, 2/3 and 1 give the cubic, and so
        // the derivative `a*t^2 + b*t + c`.
        let v = [at(0.0), at(1.0 / 3.0), at(2.0 / 3.0), at(1.0)];
        let d1 = v[1] - v[0];
        let d2 = v[2] - 2.0 * v[1] + v[0];
        let d3 = v[3] - 3.0 * v[2] + 3.0 * v[1] - v[0];
        let a = 13.5 * d3;
        let b = 9.0 * (d2 - d3);
        let c = 3.0 * d1 - 1.5 * d2 + d3;
        // This form of the quadratic formula still works when `a` is zero.
        let q = -0.5 * (b + (b * b - 4.0 * a * c).max(0.0).sqrt().copysign(b));
        for t in [0.0, 1.0, q / a, c / q] {
            if (0.0..=1.0).contains(&t) {
                lo = lo.min(at(t));
                hi = hi.max(at(t));
            }
        }
    }
    (lo, hi)
}

struct Scale {
    centre: f64,
    half: f64,
}

impl Scale {
    fn new(values: impl Iterator<Item = f64>) -> Self {
        let (lo, hi) = values.fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), v| {
            (lo.min(v), hi.max(v))
        });
        let half = (hi - lo) / 2.0;
        Scale {
            centre: (lo + hi) / 2.0,
            // Equal values make the fit singular, which `solve` reports.
            half: if half > 0.0 { half } else { 1.0 },
        }
    }

    fn apply(&self, v: f64) -> f64 {
        (v - self.centre) / self.half
    }
}

/// Fits `out = P(inx, iny)` of the given order via normal equations. `select`
/// pulls (inx, iny, out) from each GCP.
fn fit(
    gcps: &[Gcp],
    order: Order,
    select: impl Fn(&Gcp) -> (f64, f64, f64),
) -> Result<Poly, ToolError> {
    let terms = order.terms();
    let x = Scale::new(gcps.iter().map(|g| select(g).0));
    let y = Scale::new(gcps.iter().map(|g| select(g).1));
    let m = terms.len();
    // Normal matrix (m x m) and rhs (m).
    let mut ata = vec![vec![0.0f64; m]; m];
    let mut atb = vec![0.0f64; m];
    for g in gcps {
        let (ix, iy, out) = select(g);
        let d = design(x.apply(ix), y.apply(iy), &terms);
        for i in 0..m {
            atb[i] += d[i] * out;
            for j in 0..m {
                ata[i][j] += d[i] * d[j];
            }
        }
    }
    let coeffs = solve(&mut ata, &mut atb).ok_or_else(|| {
        ToolError::Execution("GCP configuration is degenerate (singular fit)".into())
    })?;
    Ok(Poly {
        coeffs,
        terms,
        x,
        y,
    })
}

fn design(x: f64, y: f64, terms: &[(u32, u32)]) -> Vec<f64> {
    terms
        .iter()
        .map(|&(px, py)| x.powi(px as i32) * y.powi(py as i32))
        .collect()
}

/// Gaussian elimination with partial pivoting; solves `a x = b` in place.
#[allow(clippy::needless_range_loop)]
fn solve(a: &mut [Vec<f64>], b: &mut [f64]) -> Option<Vec<f64>> {
    let n = b.len();
    for col in 0..n {
        // Pivot.
        let mut piv = col;
        for r in (col + 1)..n {
            if a[r][col].abs() > a[piv][col].abs() {
                piv = r;
            }
        }
        if a[piv][col].abs() < 1e-12 {
            return None;
        }
        a.swap(col, piv);
        b.swap(col, piv);
        // Eliminate.
        for r in (col + 1)..n {
            let f = a[r][col] / a[col][col];
            for c in col..n {
                a[r][c] -= f * a[col][c];
            }
            b[r] -= f * b[col];
        }
    }
    // Back-substitute.
    let mut x = vec![0.0; n];
    for r in (0..n).rev() {
        let mut s = b[r];
        for c in (r + 1)..n {
            s -= a[r][c] * x[c];
        }
        x[r] = s / a[r][r];
    }
    Some(x)
}

// ── Parameters ──────────────────────────────────────────────────────────────

#[derive(Clone, Copy, PartialEq, Eq)]
enum Order {
    Poly1,
    Poly2,
    Poly3,
}

impl Order {
    fn degree(&self) -> u32 {
        match self {
            Order::Poly1 => 1,
            Order::Poly2 => 2,
            Order::Poly3 => 3,
        }
    }
    /// Monomial exponent pairs (px, py) with px + py <= degree.
    fn terms(&self) -> Vec<(u32, u32)> {
        let d = self.degree();
        let mut t = Vec::new();
        for total in 0..=d {
            for px in 0..=total {
                t.push((px, total - px));
            }
        }
        t
    }
}

struct Gcp {
    col: f64,
    row: f64,
    x: f64,
    y: f64,
}

struct Params {
    gcps: Vec<Gcp>,
    order: Order,
    bilinear: bool,
    cell_size: Option<f64>,
    epsg: Option<u32>,
    band: isize,
}

fn parse_params(args: &ToolArgs) -> Result<Params, ToolError> {
    let gcp_str = args
        .get("gcps")
        .and_then(Value::as_str)
        .ok_or_else(|| ToolError::Validation("missing required parameter 'gcps'".to_string()))?;
    let gcps: Vec<Gcp> = gcp_str
        .split(';')
        .map(str::trim)
        .filter(|s| !s.is_empty())
        .map(|quad| {
            let nums: Vec<f64> = quad
                .split(',')
                .map(str::trim)
                .filter(|s| !s.is_empty())
                .map(|n| {
                    n.parse::<f64>()
                        .map_err(|_| format!("bad GCP number '{n}'"))
                })
                .collect::<Result<_, _>>()
                .map_err(ToolError::Validation)?;
            if nums.len() != 4 {
                return Err(ToolError::Validation(format!(
                    "each GCP needs 'col,row,x,y' (4 numbers), got {}",
                    nums.len()
                )));
            }
            Ok(Gcp {
                col: nums[0],
                row: nums[1],
                x: nums[2],
                y: nums[3],
            })
        })
        .collect::<Result<_, _>>()?;
    if gcps.len() < 3 {
        return Err(ToolError::Validation("need at least 3 GCPs".to_string()));
    }
    let order = match args.get("transform").and_then(Value::as_str).map(str::trim) {
        None | Some("") | Some("poly1") => Order::Poly1,
        Some("poly2") => Order::Poly2,
        Some("poly3") => Order::Poly3,
        Some(o) => {
            return Err(ToolError::Validation(format!(
                "'transform' must be poly1/poly2/poly3, got '{o}'"
            )))
        }
    };
    let bilinear = match args
        .get("resampling")
        .and_then(Value::as_str)
        .map(str::trim)
    {
        None | Some("") | Some("nearest") => false,
        Some("bilinear") => true,
        Some(o) => {
            return Err(ToolError::Validation(format!(
                "'resampling' must be nearest/bilinear, got '{o}'"
            )))
        }
    };
    let cell_size = match args.get("cell_size") {
        None | Some(Value::Null) => None,
        Some(Value::Number(n)) => n.as_f64().filter(|v| *v > 0.0),
        Some(Value::String(s)) if s.trim().is_empty() => None,
        Some(Value::String(s)) => Some(
            s.trim()
                .parse::<f64>()
                .map_err(|_| ToolError::Validation("'cell_size' must be a number".into()))?,
        ),
        _ => None,
    };
    let epsg = match args.get("epsg") {
        None | Some(Value::Null) => None,
        Some(Value::Number(n)) => n.as_u64().map(|v| v as u32),
        Some(Value::String(s)) if s.trim().is_empty() => None,
        Some(Value::String(s)) => Some(
            s.trim()
                .parse::<u32>()
                .map_err(|_| ToolError::Validation("'epsg' must be an integer".into()))?,
        ),
        _ => None,
    };
    let band_1based = args.get("band").and_then(Value::as_u64).unwrap_or(1).max(1);
    Ok(Params {
        gcps,
        order,
        bilinear,
        cell_size,
        epsg,
        band: (band_1based - 1) as isize,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use wbcore::{AllowAllCapabilities, ProgressSink};

    struct NullProgress;
    impl ProgressSink for NullProgress {}

    fn ctx() -> ToolContext<'static> {
        ToolContext {
            progress: &NullProgress,
            capabilities: &AllowAllCapabilities,
        }
    }

    fn ramp_raster(cols: usize, rows: usize) -> String {
        // value = col*1 + row*10, so we can check resampling picks the right pixel.
        let mut r = Raster::new(RasterConfig {
            cols,
            rows,
            bands: 1,
            x_min: 0.0,
            y_min: 0.0,
            cell_size: 1.0,
            cell_size_y: None,
            nodata: -9999.0,
            data_type: DataType::F32,
            crs: CrsInfo {
                epsg: None,
                wkt: None,
                proj4: None,
            },
            metadata: Vec::new(),
        });
        for row in 0..rows {
            for col in 0..cols {
                r.set(
                    0,
                    row as isize,
                    col as isize,
                    col as f64 + 10.0 * row as f64,
                )
                .unwrap();
            }
        }
        let id = wbraster::memory_store::put_raster(r);
        wbraster::memory_store::make_raster_memory_path(&id)
    }

    /// An affine GCP set (world = pixel scaled by 2, offset by 100/200) fits with
    /// ~0 RMS and produces a georeferenced grid at the right extent.
    #[test]
    fn affine_warp_fits_exactly() {
        let input = ramp_raster(10, 10);
        // world_x = 100 + 2*col ; world_y = 200 + 2*row
        let gcps = "0,0,100,200; 9,0,118,200; 0,9,100,218; 9,9,118,218";
        let args: ToolArgs = serde_json::from_value(json!({
            "input": input, "gcps": gcps, "transform": "poly1", "cell_size": 2.0,
        }))
        .unwrap();
        let out = WarpRasterTool.run(&args, &ctx()).unwrap();
        assert!(
            out.outputs["rms_error"].as_f64().unwrap() < 1e-6,
            "affine GCPs should fit exactly"
        );
        let r = load_input_raster(out.outputs["output"].as_str().unwrap()).unwrap();
        assert!(r.cols > 0 && r.rows > 0);
        assert!(
            (r.x_min - 100.0).abs() < 1.0,
            "output x origin near world min"
        );
    }

    /// A rotation-free scaling recovers source values at the mapped locations.
    #[test]
    fn warp_preserves_values() {
        let input = ramp_raster(8, 8);
        // Identity-ish: world == pixel (offset 0, scale 1).
        let gcps = "0,0,0,0; 7,0,7,0; 0,7,0,7; 7,7,7,7";
        let args: ToolArgs = serde_json::from_value(json!({
            "input": input, "gcps": gcps, "cell_size": 1.0, "resampling": "nearest",
        }))
        .unwrap();
        let out = WarpRasterTool.run(&args, &ctx()).unwrap();
        let r = load_input_raster(out.outputs["output"].as_str().unwrap()).unwrap();
        // Resampling must pull real source values (ramp spans 0..=7+70=77), so
        // the warped grid should reproduce most of that range.
        let mut lo = f64::INFINITY;
        let mut hi = f64::NEG_INFINITY;
        for row in 0..r.rows {
            for col in 0..r.cols {
                let v = r.get(0, row as isize, col as isize);
                if v != r.nodata {
                    lo = lo.min(v);
                    hi = hi.max(v);
                }
            }
        }
        assert!(
            lo <= 15.0,
            "min warped value should be near the source min, got {lo}"
        );
        assert!(
            hi >= 70.0,
            "max warped value should be near the source max, got {hi}"
        );
    }

    fn run(args: Value) -> (Raster, ToolRunResult) {
        let args: ToolArgs = serde_json::from_value(args).unwrap();
        let out = WarpRasterTool.run(&args, &ctx()).unwrap();
        let r = load_input_raster(out.outputs["output"].as_str().unwrap()).unwrap();
        (r, out)
    }

    /// GCPs that place the image north-up at its own size, given in pixel
    /// corners, must return the image itself.
    #[test]
    fn identity_warp_returns_the_input() {
        let input = ramp_raster(8, 8);
        for resampling in ["nearest", "bilinear"] {
            let (r, _) = run(json!({
                "input": input, "gcps": "0,0,0,8; 8,0,8,8; 0,8,0,0; 8,8,8,0",
                "resampling": resampling,
            }));
            assert_eq!((r.cols, r.rows), (8, 8));
            for row in 0..8 {
                for col in 0..8 {
                    let v = r.get(0, row, col);
                    let expected = col as f64 + 10.0 * row as f64;
                    assert!(
                        (v - expected).abs() < 1e-4,
                        "{resampling}: cell ({row},{col}) is {v}, expected {expected}"
                    );
                }
            }
        }
    }

    /// When the height is not a whole number of cells, the values must sit
    /// where the output raster says they are.
    #[test]
    fn partial_last_row_does_not_shift_the_output() {
        let input = ramp_raster(8, 8);
        let (r, _) = run(json!({
            "input": input, "gcps": "0,0,0,8; 8,0,8,8; 0,8,0,0; 8,8,8,0",
            "resampling": "bilinear", "cell_size": 3.0,
        }));
        assert_eq!((r.cols, r.rows), (3, 3));
        // Centre of the middle cell by the raster's own georeferencing.
        let x = r.x_min + 1.5 * r.cell_size_x;
        let y = r.y_min + 1.5 * r.cell_size_y;
        // The source pixel centres are at x = col + 0.5, y = 7.5 - row.
        let expected = (x - 0.5) + 10.0 * (7.5 - y);
        let v = r.get(0, 1, 1);
        assert!((v - expected).abs() < 1e-3, "got {v}, expected {expected}");
    }

    /// With order 2 the top edge can bow outward between the corners.
    #[test]
    fn extent_covers_a_curved_edge() {
        let input = ramp_raster(8, 8);
        let mut gcps = Vec::new();
        for i in 0..=4 {
            for j in 0..=4 {
                let (c, r) = (i as f64 * 2.0, j as f64 * 2.0);
                gcps.push(format!("{c},{r},{c},{}", 8.0 - r + 0.1 * c * (8.0 - c)));
            }
        }
        let (r, _) = run(json!({
            "input": input, "gcps": gcps.join(";"), "transform": "poly2",
        }));
        // The middle of the top edge is at y = 8 + 0.1 * 4 * 4.
        let top = r.y_min + r.rows as f64 * r.cell_size_y;
        assert!((top - 9.6).abs() < 1e-6, "top is {top}");
        let values: Vec<f64> = (0..r.rows as isize)
            .flat_map(|row| (0..r.cols as isize).map(move |col| (row, col)))
            .map(|(row, col)| r.get(0, row, col))
            .collect();
        assert!(values.contains(&3.0) && values.contains(&4.0));
    }

    /// The highest point of an edge can lie between two pixel corners.
    #[test]
    fn extent_covers_the_peak_of_an_edge() {
        let input = ramp_raster(3, 3);
        for (transform, peak_col, f) in [
            ("poly2", 1.5, (|u| 4.0 * u * (1.0 - u)) as fn(f64) -> f64),
            ("poly3", 1.25, |u| {
                // Zero slope at u = 5/12 and u = 1.
                u * u * u / 3.0 - 17.0 / 24.0 * u * u + 5.0 / 12.0 * u
            }),
        ] {
            let mut gcps = Vec::new();
            for i in 0..=6 {
                for j in 0..=6 {
                    let (c, r) = (i as f64 / 2.0, j as f64 / 2.0);
                    gcps.push(format!("{c},{r},{c},{}", 3.0 - r + f(c / 3.0)));
                }
            }
            let (r, _) = run(json!({
                "input": input, "gcps": gcps.join(";"),
                "transform": transform, "cell_size": 0.01,
            }));
            let top = r.y_min + r.rows as f64 * r.cell_size_y;
            let expected = 3.0 + f(peak_col / 3.0);
            assert!(
                (top - expected).abs() < 1e-6,
                "{transform}: top is {top}, expected {expected}"
            );
        }
    }

    /// The world-to-pixel fit must hold for UTM coordinates of a 1000 px scan.
    #[test]
    fn higher_orders_fit_projected_coordinates() {
        let mut gcps = Vec::new();
        for i in 0..5 {
            for j in 0..5 {
                let (col, row) = (i as f64 * 250.0, j as f64 * 250.0);
                gcps.push(Gcp {
                    col,
                    row,
                    x: 512_345.67 + col * 2.5,
                    y: 4_512_345.67 - row * 2.5,
                });
            }
        }
        for order in [Order::Poly1, Order::Poly2, Order::Poly3] {
            let col = fit(&gcps, order, |g| (g.x, g.y, g.col)).unwrap();
            let row = fit(&gcps, order, |g| (g.x, g.y, g.row)).unwrap();
            for g in &gcps {
                let off = (col.eval(g.x, g.y) - g.col).hypot(row.eval(g.x, g.y) - g.row);
                assert!(off < 1e-6, "order {}: {off} px off", order.degree());
            }
        }
    }

    #[test]
    fn rejects_bad_params() {
        let bad = |v: serde_json::Value| {
            let args: ToolArgs = serde_json::from_value(v).unwrap();
            WarpRasterTool.validate(&args)
        };
        assert!(bad(json!({})).is_err());
        assert!(bad(json!({ "input": "a.tif", "gcps": "0,0,1,1" })).is_err()); // <3 gcps
        assert!(bad(
            json!({ "input": "a.tif", "gcps": "0,0,1,1;1,0,2,1;0,1,1,2", "transform": "poly2" })
        )
        .is_err()); // needs 6
        assert!(bad(json!({ "input": "a.tif", "gcps": "0,0,1,1;1,0,2,1;0,1,1,2" })).is_ok());
    }
}
