//! Geometry + geostatistics helpers backed by the pure-Rust `wbtopology` and
//! `wbspatialstats` engines. Inputs/outputs are flat coordinate/value arrays
//! for easy interop with JavaScript typed arrays.
use wasm_bindgen::prelude::*;
use wbtopology::geom::{Coord, Geometry};
use wbspatialstats::{SpatialWeightsDiagnostics, SpatialWeightsGraph};

/// Convex hull of a 2D point set. Input is `[x0,y0,x1,y1,...]`; output is the
/// hull ring as `[x0,y0,...]` (closed). Needs at least 3 points.
#[wasm_bindgen]
pub fn convex_hull(points_xy: &[f64]) -> Result<Vec<f64>, JsValue> {
    convex_hull_impl(points_xy).map_err(|e| JsValue::from_str(&e))
}

fn convex_hull_impl(points_xy: &[f64]) -> Result<Vec<f64>, String> {
    if !points_xy.len().is_multiple_of(2) || points_xy.len() < 6 {
        return Err("need >= 3 points as a flat [x0,y0,x1,y1,...] array".into());
    }
    if points_xy.iter().any(|v| !v.is_finite()) {
        return Err("points_xy must contain only finite coordinates".into());
    }
    let coords: Vec<Coord> = points_xy
        .as_chunks::<2>()
        .0
        .iter()
        .map(|&[x, y]| Coord { x, y, z: None })
        .collect();
    let ring = match wbtopology::convex_hull(&coords, 0.0) {
        Geometry::Polygon(p) => p.exterior.coords,
        Geometry::LineString(l) => l.coords,
        Geometry::Point(c) => vec![c],
        Geometry::MultiPoint(v) => v,
        _ => return Err("unexpected hull geometry".into()),
    };
    let mut out = Vec::with_capacity(ring.len() * 2);
    for c in ring { out.push(c.x); out.push(c.y); }
    Ok(out)
}

/// Global Moran's I spatial autocorrelation for point data, using a binary
/// distance-band spatial weights matrix (neighbors within `distance_threshold`).
///
/// `points_xy` is `[x0,y0,...]`, `values` is one value per point. Returns JSON:
/// `{"ok":true,"morans_i","expected","variance","z_score","p_value","n"}`.
///
/// Builds neighbors in O(n^2); intended for up to a few thousand points.
#[wasm_bindgen]
pub fn morans_i(points_xy: &[f64], values: &[f64], distance_threshold: f64) -> Result<String, JsValue> {
    morans_i_impl(points_xy, values, distance_threshold).map_err(|e| JsValue::from_str(&e))
}

fn format_morans_i_json(
    statistic: f64,
    expected: f64,
    variance: f64,
    z_score: f64,
    p_value: f64,
    n_features: usize,
) -> String {
    format!(
        "{{\"ok\":true,\"morans_i\":{},\"expected\":{},\"variance\":{},\"z_score\":{},\"p_value\":{},\"n\":{}}}",
        crate::json_f64(statistic),
        crate::json_f64(expected),
        crate::json_f64(variance),
        crate::json_f64(z_score),
        crate::json_f64(p_value),
        n_features
    )
}

fn morans_i_impl(points_xy: &[f64], values: &[f64], distance_threshold: f64) -> Result<String, String> {
    let n = values.len();
    if points_xy.len() != n * 2 {
        return Err("points_xy length must be 2 * values length".into());
    }
    if n < 3 {
        return Err("need >= 3 features".into());
    }
    if !(distance_threshold.is_finite() && distance_threshold > 0.0) {
        return Err("distance_threshold must be finite and > 0".into());
    }
    if points_xy.iter().any(|v| !v.is_finite()) {
        return Err("points_xy must contain only finite coordinates".into());
    }
    if values.iter().any(|v| !v.is_finite()) {
        return Err("values must contain only finite numbers".into());
    }
    let pts: Vec<(f64, f64)> = points_xy.as_chunks::<2>().0.iter().map(|&[x, y]| (x, y)).collect();
    let t2 = distance_threshold * distance_threshold;
    let mut neighbors: Vec<Vec<(usize, f64)>> = vec![Vec::new(); n];
    for i in 0..n {
        for j in (i + 1)..n {
            let dx = pts[i].0 - pts[j].0;
            let dy = pts[i].1 - pts[j].1;
            if dx * dx + dy * dy <= t2 {
                neighbors[i].push((j, 1.0));
                neighbors[j].push((i, 1.0));
            }
        }
    }
    let counts: Vec<usize> = neighbors.iter().map(|v| v.len()).collect();
    let diagnostics = SpatialWeightsDiagnostics {
        n_features: n,
        n_islands: counts.iter().filter(|&&c| c == 0).count(),
        neighbor_count_min: *counts.iter().min().unwrap_or(&0),
        neighbor_count_mean: counts.iter().sum::<usize>() as f64 / n as f64,
        neighbor_count_max: *counts.iter().max().unwrap_or(&0),
        connected_component_count: wbspatialstats::weights::connected_components(&neighbors),
        row_standardized: false,
        dropped_feature_count: 0,
    };
    let weights = SpatialWeightsGraph { neighbors, diagnostics, warnings: Vec::new() };
    let r = wbspatialstats::autocorrelation::morans_i(values, &weights)
        .map_err(|e| format!("morans_i: {e}"))?;
    Ok(format_morans_i_json(
        r.statistic, r.expected_value, r.variance, r.z_score, r.p_value, r.n_features,
    ))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn convex_hull_rejects_non_finite_coordinates() {
        assert!(convex_hull_impl(&[0.0, 0.0, 1.0, f64::NAN, 0.0, 1.0]).is_err());
        assert!(convex_hull_impl(&[0.0, 0.0, 1.0, f64::INFINITY, 0.0, 1.0]).is_err());
    }

    #[test]
    fn morans_i_rejects_non_finite_inputs() {
        let pts = [0.0, 0.0, 1.0, 0.0, 0.0, 1.0];
        let vals = [1.0, 2.0, 3.0];
        assert!(morans_i_impl(&pts, &vals, f64::INFINITY).is_err());
        assert!(morans_i_impl(&pts, &vals, f64::NAN).is_err());
        assert!(morans_i_impl(&[0.0, f64::NAN, 1.0, 0.0, 0.0, 1.0], &vals, 2.0).is_err());
        assert!(morans_i_impl(&pts, &[1.0, f64::INFINITY, 3.0], 2.0).is_err());
    }

    #[test]
    fn morans_i_json_formats_non_finite_floats_as_null() {
        let json = format_morans_i_json(f64::NAN, -0.5, f64::INFINITY, f64::NEG_INFINITY, 0.5, 3);
        assert!(!json.contains("NaN"), "{json}");
        assert!(!json.contains("inf"), "{json}");
        #[cfg(feature = "geoparquet")]
        {
            let v: serde_json::Value = serde_json::from_str(&json).unwrap();
            assert!(v["morans_i"].is_null());
            assert!(v["variance"].is_null());
            assert!(v["z_score"].is_null());
        }
    }

    #[test]
    fn morans_i_symmetric_neighbors_match_full_scan() {
        let pts_xy = [0.0, 0.0, 1.0, 0.0, 0.0, 1.0, 1.0, 1.0, 5.0, 5.0, 5.5, 5.0];
        let vals = [10.0, 11.0, 9.5, 10.5, 1.0, 1.5];
        let threshold = 1.5;

        let got = morans_i(&pts_xy, &vals, threshold).unwrap();

        // Reference full O(n^2) neighbor construction.
        let n = vals.len();
        let pts: Vec<(f64, f64)> = (0..n).map(|i| (pts_xy[2 * i], pts_xy[2 * i + 1])).collect();
        let t2 = threshold * threshold;
        let mut neighbors: Vec<Vec<(usize, f64)>> = vec![Vec::new(); n];
        for i in 0..n {
            for j in 0..n {
                if i == j {
                    continue;
                }
                let dx = pts[i].0 - pts[j].0;
                let dy = pts[i].1 - pts[j].1;
                if dx * dx + dy * dy <= t2 {
                    neighbors[i].push((j, 1.0));
                }
            }
        }
        let counts: Vec<usize> = neighbors.iter().map(|v| v.len()).collect();
        let diagnostics = SpatialWeightsDiagnostics {
            n_features: n,
            n_islands: counts.iter().filter(|&&c| c == 0).count(),
            neighbor_count_min: *counts.iter().min().unwrap_or(&0),
            neighbor_count_mean: counts.iter().sum::<usize>() as f64 / n as f64,
            neighbor_count_max: *counts.iter().max().unwrap_or(&0),
            connected_component_count: wbspatialstats::weights::connected_components(&neighbors),
            row_standardized: false,
            dropped_feature_count: 0,
        };
        let weights = SpatialWeightsGraph { neighbors, diagnostics, warnings: Vec::new() };
        let r = wbspatialstats::autocorrelation::morans_i(&vals, &weights).unwrap();
        let expected = format!(
            "{{\"ok\":true,\"morans_i\":{},\"expected\":{},\"variance\":{},\"z_score\":{},\"p_value\":{},\"n\":{}}}",
            r.statistic, r.expected_value, r.variance, r.z_score, r.p_value, r.n_features
        );
        assert_eq!(got, expected);
    }
}
