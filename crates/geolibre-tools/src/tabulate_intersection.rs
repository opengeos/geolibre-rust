//! GeoLibre tool: vector-on-vector zonal summary (tabulate intersection).
//!
//! Pure-Rust counterpart of ArcGIS Pro's *Tabulate Intersection* and the core
//! of *Summarize Within* (Analysis): apportion one layer's features across
//! another layer's zones and report how much of each class falls in each zone.
//! Whitebox-wasm's `zonal_statistics` / `cross_tabulation` are raster-only, and
//! a plain spatial join transfers attributes without area-weighting — so "how
//! much of each land-cover class, or how many points, fall inside each district"
//! has had no vector-native answer.
//!
//! For polygon class features the measure is intersected **area** (via `geo`
//! `BooleanOps`); for line class features it is intersected **length** (via
//! `BooleanOps::clip`); for point class features it is the **count** of points
//! inside the zone. Results are grouped by zone × `class_field` value (or a single
//! "ALL" class when no field is given). Each output row carries:
//!
//! - `zone_id` — the zone identifier (`zone_field` value, or the zone's index);
//! - the class value (under the `class_field` name), when grouping;
//! - `area`, `length` or `count` — the intersected measure;
//! - `percentage` — the measure as a percent of the zone's total across all
//!   classes (so a zone's rows sum to 100);
//! - one column per `sum_fields` entry — the class attribute apportioned by the
//!   intersected fraction (`value x intersected_area / class_area` for polygons,
//!   `value x intersected_length / class_length` for lines; the plain sum over
//!   contained points for points).
//!
//! Output geometry is the intersection polygon per zone × class (polygon
//! classes), the clipped lines (line classes), or the zone polygon (point
//! classes), so the table is also mappable.

use std::collections::BTreeMap;

use geo::{
    Area, BooleanOps, BoundingRect, Contains, Coord as GeoCoord, Euclidean, Length, LineString,
    MultiLineString, MultiPolygon, Point, Polygon,
};
use rstar::RTree;
use serde_json::{json, Value};
use wbcore::{
    LicenseTier, Tool, ToolArgs, ToolCategory, ToolContext, ToolError, ToolMetadata, ToolParamSpec,
    ToolRunResult,
};
use wbvector::{Coord, FieldDef, FieldType, FieldValue, Geometry, GeometryType, Layer, Ring};

use crate::vector_common::{
    load_input_layer, multilinestring_to_geometry, parse_optional_str, rect_to_aabb,
    to_multilinestring, write_or_store_layer, IndexedFeature,
};

pub struct TabulateIntersectionTool;

impl Tool for TabulateIntersectionTool {
    fn metadata(&self) -> ToolMetadata {
        ToolMetadata {
            id: "tabulate_intersection",
            display_name: "Tabulate Intersection",
            summary: "Vector-on-vector zonal summary: apportion a class layer (polygons by area, lines by intersected length, or points by count) across zone polygons, reporting intersected measure, percentage of zone, and measure-weighted sum fields.",
            category: ToolCategory::Vector,
            license_tier: LicenseTier::Open,
            params: vec![
                ToolParamSpec {
                    name: "input",
                    description: "Zone polygon layer, format auto-detected (or in-memory handle).",
                    required: true,
                },
                ToolParamSpec {
                    name: "class_features",
                    description: "Class vector layer to apportion across the zones (polygons summarized by area, lines by intersected length, or points by count).",
                    required: true,
                },
                ToolParamSpec {
                    name: "output",
                    description: "Optional output vector path (driver from its extension). If omitted, stored in memory.",
                    required: false,
                },
                ToolParamSpec {
                    name: "class_field",
                    description: "Optional categorical field in the class layer; results are grouped by zone x this value. Omit to treat all class features as one class.",
                    required: false,
                },
                ToolParamSpec {
                    name: "sum_fields",
                    description: "Optional comma-separated numeric fields in the class layer to apportion into each zone (area-weighted for polygons, length-weighted for lines, summed for points).",
                    required: false,
                },
                ToolParamSpec {
                    name: "zone_field",
                    description: "Optional field identifying each zone in the output. Defaults to the zone feature index.",
                    required: false,
                },
            ],
        }
    }

    fn validate(&self, args: &ToolArgs) -> Result<(), ToolError> {
        for key in ["input", "class_features"] {
            if args
                .get(key)
                .and_then(Value::as_str)
                .map(str::trim)
                .unwrap_or("")
                .is_empty()
            {
                return Err(ToolError::Validation(format!(
                    "missing required string parameter '{key}'"
                )));
            }
        }
        Ok(())
    }

    fn run(&self, args: &ToolArgs, ctx: &ToolContext) -> Result<ToolRunResult, ToolError> {
        let input = require_str(args, "input")?;
        let class_path = require_str(args, "class_features")?;
        let output = parse_optional_str(args, "output")?;
        let class_field = parse_optional_str(args, "class_field")?.map(str::to_string);
        let zone_field = parse_optional_str(args, "zone_field")?.map(str::to_string);
        let sum_fields: Vec<String> = parse_optional_str(args, "sum_fields")?
            .map(|s| {
                s.split(',')
                    .map(str::trim)
                    .filter(|t| !t.is_empty())
                    .map(str::to_string)
                    .collect()
            })
            .unwrap_or_default();

        let zones = load_input_layer(input)?;
        let classes = load_input_layer(class_path)?;
        let class_kind = ClassKind::detect(&classes).ok_or_else(|| {
            ToolError::Validation("class layer has no polygon, line or point features".to_string())
        })?;

        // Pre-extract class features as (geo geometry, class value, sum values).
        let class_schema = classes.schema.clone();
        struct ClassFeat {
            poly: Option<MultiPolygon>,
            lines: Option<MultiLineString>,
            point: Option<Point>,
            /// Total measure of the whole class feature (area for polygons,
            /// length for lines), cached so apportionment is one division.
            total: f64,
            bbox: Option<geo::Rect<f64>>,
            value: String,
            sums: Vec<f64>,
        }
        let class_feats: Vec<ClassFeat> = classes
            .features
            .iter()
            .filter_map(|feat| {
                let geom = feat.geometry.as_ref()?;
                let value = match &class_field {
                    Some(f) => feat
                        .get(&class_schema, f)
                        .map(field_value_string)
                        .unwrap_or_default(),
                    None => "ALL".to_string(),
                };
                let sums = sum_fields
                    .iter()
                    .map(|f| {
                        feat.get(&class_schema, f)
                            .ok()
                            .and_then(FieldValue::as_f64)
                            .unwrap_or(0.0)
                    })
                    .collect();
                match class_kind {
                    ClassKind::Polygon => crate::vector_common::to_multipolygon(geom).map(|poly| {
                        let total = poly.unsigned_area();
                        let bbox = poly.bounding_rect();
                        ClassFeat {
                            poly: Some(poly),
                            lines: None,
                            point: None,
                            total,
                            bbox,
                            value,
                            sums,
                        }
                    }),
                    ClassKind::Line => to_multilinestring(geom).map(|lines| {
                        let total = Euclidean.length(&lines);
                        let bbox = lines.bounding_rect();
                        ClassFeat {
                            poly: None,
                            lines: Some(lines),
                            point: None,
                            total,
                            bbox,
                            value,
                            sums,
                        }
                    }),
                    ClassKind::Point => rep_point(geom).map(|(x, y)| ClassFeat {
                        poly: None,
                        lines: None,
                        point: Some(Point::new(x, y)),
                        total: 0.0,
                        bbox: Some(geo::Rect::new(GeoCoord { x, y }, GeoCoord { x, y })),
                        value,
                        sums,
                    }),
                }
            })
            .collect();

        let class_index = RTree::bulk_load(
            class_feats
                .iter()
                .enumerate()
                .filter_map(|(index, cf)| {
                    cf.bbox.and_then(rect_to_aabb).map(|envelope| IndexedFeature {
                        index,
                        envelope,
                    })
                })
                .collect(),
        );

        ctx.progress.info(&format!(
            "{} zone(s) x {} class feature(s) ({})",
            zones.len(),
            class_feats.len(),
            class_kind.as_str()
        ));

        // Accumulate per zone -> per class value.
        #[derive(Clone)]
        struct Accum {
            measure: f64,
            geom: MultiPolygon,
            pieces: Vec<MultiPolygon>,
            lines: MultiLineString,
            sums: Vec<f64>,
        }
        let new_accum = || Accum {
            measure: 0.0,
            geom: MultiPolygon::new(vec![]),
            pieces: Vec::new(),
            lines: MultiLineString(vec![]),
            sums: vec![0.0; sum_fields.len()],
        };
        let measure_field = class_kind.measure_field();

        let mut out_layer = Layer::new(zones.name.clone());
        out_layer.crs = zones.crs.clone();
        out_layer.add_field(FieldDef::new("zone_id", FieldType::Text));
        if let Some(cf) = &class_field {
            out_layer.add_field(FieldDef::new(cf, FieldType::Text));
        }
        out_layer.add_field(FieldDef::new(measure_field, FieldType::Float));
        out_layer.add_field(FieldDef::new("percentage", FieldType::Float));
        for sf in &sum_fields {
            out_layer.add_field(FieldDef::new(sf, FieldType::Float));
        }
        out_layer.geom_type = Some(match class_kind {
            ClassKind::Polygon => GeometryType::MultiPolygon,
            ClassKind::Line => GeometryType::MultiLineString,
            ClassKind::Point => GeometryType::Polygon,
        });

        let mut rows = 0usize;
        let mut candidates: Vec<usize> = Vec::new();
        for (zi, zone) in zones.features.iter().enumerate() {
            let Some(zone_mp) = zone.geometry.as_ref().and_then(crate::vector_common::to_multipolygon) else {
                continue;
            };
            let Some(zone_env) = zone_mp.bounding_rect().and_then(rect_to_aabb) else {
                continue;
            };
            let zone_area = if class_kind == ClassKind::Polygon {
                let a = zone_mp.unsigned_area();
                if a <= 0.0 {
                    continue;
                }
                a
            } else {
                0.0
            };
            let zone_id = match &zone_field {
                Some(f) => zone
                    .get(&zones.schema, f)
                    .map(field_value_string)
                    .unwrap_or_else(|_| zi.to_string()),
                None => zi.to_string(),
            };

            candidates.clear();
            candidates.extend(
                class_index
                    .locate_in_envelope_intersecting(zone_env)
                    .map(|item| item.index),
            );
            candidates.sort_unstable();

            let mut by_class: BTreeMap<String, Accum> = BTreeMap::new();
            for &ci in &candidates {
                let cf = &class_feats[ci];
                let acc = match class_kind {
                    ClassKind::Polygon => {
                        let cpoly = cf.poly.as_ref().unwrap();
                        let inter = zone_mp.intersection(cpoly);
                        let area = inter.unsigned_area();
                        if area <= 0.0 {
                            continue;
                        }
                        let frac = if cf.total > 0.0 { area / cf.total } else { 0.0 };
                        let entry = by_class.entry(cf.value.clone()).or_insert_with(new_accum);
                        entry.measure += area;
                        // Defer boolean union until all pieces for this class are
                        // collected (avoids O(k^2) incremental unions on dense zones).
                        entry.pieces.push(inter);
                        // Note: `sum_fields` remain additive per contributing feature
                        // (weighted by each feature's own intersected area fraction),
                        // while geometric `measure` / `percentage` below use the
                        // dissolved union area of the class within the zone.
                        for (s, v) in entry.sums.iter_mut().zip(&cf.sums) {
                            *s += v * frac;
                        }
                        continue;
                    }
                    ClassKind::Line => {
                        // `clip` keeps only the portions inside the zone; a line
                        // crossing the zone twice comes back as two parts and
                        // `length` sums them, which is the measure we want.
                        let clipped = zone_mp.clip(cf.lines.as_ref().unwrap(), false);
                        let len = Euclidean.length(&clipped);
                        if len <= 0.0 {
                            continue;
                        }
                        let frac = if cf.total > 0.0 { len / cf.total } else { 0.0 };
                        let entry = by_class.entry(cf.value.clone()).or_insert_with(new_accum);
                        entry.measure += len;
                        entry.lines.0.extend(clipped.0);
                        for (s, v) in entry.sums.iter_mut().zip(&cf.sums) {
                            *s += v * frac;
                        }
                        continue;
                    }
                    ClassKind::Point => {
                        let p = cf.point.as_ref().unwrap();
                        if !zone_mp.contains(p) {
                            continue;
                        }
                        by_class.entry(cf.value.clone()).or_insert_with(new_accum)
                    }
                };
                // Point branch accumulation.
                acc.measure += 1.0;
                for (s, v) in acc.sums.iter_mut().zip(&cf.sums) {
                    *s += v;
                }
            }

            if class_kind == ClassKind::Polygon {
                // Dissolve all pieces for each class using a balanced pairwise
                // tree union, then compute `measure` from the union area so
                // overlapping features within the same class are not double-counted.
                for acc in by_class.values_mut() {
                    let mut layer_pieces = std::mem::take(&mut acc.pieces);
                    while layer_pieces.len() > 1 {
                        let mut next = Vec::with_capacity(layer_pieces.len().div_ceil(2));
                        let mut it = layer_pieces.into_iter();
                        while let Some(a) = it.next() {
                            if let Some(b) = it.next() {
                                next.push(a.union(&b));
                            } else {
                                next.push(a);
                            }
                        }
                        layer_pieces = next;
                    }
                    acc.geom = layer_pieces
                        .into_iter()
                        .next()
                        .unwrap_or_else(|| MultiPolygon::new(vec![]));
                    acc.measure = acc.geom.unsigned_area();
                }
            }

            let denom: f64 = match class_kind {
                ClassKind::Polygon => zone_area,
                ClassKind::Line | ClassKind::Point => by_class.values().map(|a| a.measure).sum(),
            };
            if denom <= 0.0 || by_class.values().all(|a| a.measure <= 0.0) {
                continue;
            }
            for (value, acc) in &by_class {
                if acc.measure <= 0.0 {
                    continue;
                }
                let geom = match class_kind {
                    ClassKind::Polygon => multipolygon_to_geometry(&acc.geom),
                    ClassKind::Line => multilinestring_to_geometry(&acc.lines),
                    ClassKind::Point => zone.geometry.clone().unwrap(),
                };
                let mut fields: Vec<(&str, FieldValue)> =
                    vec![("zone_id", FieldValue::Text(zone_id.clone()))];
                if let Some(cf) = &class_field {
                    fields.push((cf.as_str(), FieldValue::Text(value.clone())));
                }
                fields.push((measure_field, FieldValue::Float(acc.measure)));
                fields.push(("percentage", FieldValue::Float(acc.measure / denom * 100.0)));
                for (sf, v) in sum_fields.iter().zip(&acc.sums) {
                    fields.push((sf.as_str(), FieldValue::Float(*v)));
                }
                out_layer
                    .add_feature(Some(geom), &fields)
                    .map_err(|e| ToolError::Execution(format!("failed writing row: {e}")))?;
                rows += 1;
            }
        }

        ctx.progress
            .info(&format!("wrote {rows} zone x class row(s)"));

        let feature_count = out_layer.len();
        let out_path = write_or_store_layer(out_layer, output)?;

        let mut outputs = BTreeMap::new();
        outputs.insert("output".to_string(), json!(out_path));
        outputs.insert("zone_count".to_string(), json!(zones.len()));
        outputs.insert("class_kind".to_string(), json!(class_kind.as_str()));
        outputs.insert("row_count".to_string(), json!(rows));
        outputs.insert("feature_count".to_string(), json!(feature_count));
        Ok(ToolRunResult { outputs })
    }
}

// ── Class kind ────────────────────────────────────────────────────────────────

#[derive(Clone, Copy, PartialEq, Eq)]
enum ClassKind {
    Polygon,
    Line,
    Point,
}

impl ClassKind {
    fn detect(layer: &Layer) -> Option<Self> {
        layer
            .features
            .iter()
            .find_map(|f| match f.geometry.as_ref()? {
                Geometry::Polygon { .. } | Geometry::MultiPolygon(_) => Some(ClassKind::Polygon),
                Geometry::LineString(_) | Geometry::MultiLineString(_) => Some(ClassKind::Line),
                Geometry::Point(_) | Geometry::MultiPoint(_) => Some(ClassKind::Point),
                _ => None,
            })
    }
    fn as_str(self) -> &'static str {
        match self {
            Self::Polygon => "polygon",
            Self::Line => "line",
            Self::Point => "point",
        }
    }
    /// Output column holding the intersected measure. Matches
    /// `summarize_within`'s naming so the vector-zonal family agrees.
    fn measure_field(self) -> &'static str {
        match self {
            Self::Polygon => "area",
            Self::Line => "length",
            Self::Point => "count",
        }
    }
}

// ── Helpers ───────────────────────────────────────────────────────────────────

fn require_str<'a>(args: &'a ToolArgs, key: &str) -> Result<&'a str, ToolError> {
    args.get(key)
        .and_then(Value::as_str)
        .filter(|s| !s.trim().is_empty())
        .ok_or_else(|| ToolError::Validation(format!("missing required parameter '{key}'")))
}

fn rep_point(geom: &Geometry) -> Option<(f64, f64)> {
    match geom {
        Geometry::Point(c) => Some((c.x, c.y)),
        Geometry::MultiPoint(cs) => cs.first().map(|c| (c.x, c.y)),
        _ => None,
    }
}

fn field_value_string(v: &FieldValue) -> String {
    match v {
        FieldValue::Text(s) | FieldValue::Date(s) | FieldValue::DateTime(s) => s.clone(),
        FieldValue::Integer(i) => i.to_string(),
        FieldValue::Float(x) => x.to_string(),
        FieldValue::Boolean(b) => b.to_string(),
        FieldValue::Null | FieldValue::Blob(_) => String::new(),
    }
}

fn multipolygon_to_geometry(mp: &MultiPolygon) -> Geometry {
    if mp.0.len() == 1 {
        let (exterior, interiors) = polygon_to_rings(&mp.0[0]);
        Geometry::Polygon {
            exterior,
            interiors,
        }
    } else {
        Geometry::MultiPolygon(mp.0.iter().map(polygon_to_rings).collect())
    }
}

fn polygon_to_rings(poly: &Polygon) -> (Ring, Vec<Ring>) {
    (
        linestring_to_ring(poly.exterior()),
        poly.interiors().iter().map(linestring_to_ring).collect(),
    )
}

fn linestring_to_ring(ls: &LineString) -> Ring {
    let mut coords: Vec<Coord> = ls.0.iter().map(|c| Coord::xy(c.x, c.y)).collect();
    if coords.len() >= 2 && coords.first() == coords.last() {
        coords.pop();
    }
    Ring::new(coords)
}

#[cfg(test)]
mod tests {
    use super::*;
    use wbcore::{AllowAllCapabilities, ProgressSink};
    use wbvector::{memory_store, FieldDef, FieldType, Layer};

    struct NullProgress;
    impl ProgressSink for NullProgress {}

    fn ctx() -> ToolContext<'static> {
        ToolContext {
            progress: &NullProgress,
            capabilities: &AllowAllCapabilities,
        }
    }

    fn rect(x0: f64, y0: f64, x1: f64, y1: f64) -> Geometry {
        Geometry::polygon(
            vec![
                Coord::xy(x0, y0),
                Coord::xy(x1, y0),
                Coord::xy(x1, y1),
                Coord::xy(x0, y1),
            ],
            vec![],
        )
    }

    fn store(layer: Layer) -> String {
        let id = memory_store::put_vector(layer);
        memory_store::make_vector_memory_path(&id)
    }

    fn run_tool(args: serde_json::Value) -> (ToolRunResult, Layer) {
        let args: ToolArgs = serde_json::from_value(args).unwrap();
        let out = TabulateIntersectionTool.run(&args, &ctx()).unwrap();
        let layer = load_input_layer(out.outputs["output"].as_str().unwrap()).unwrap();
        (out, layer)
    }

    fn fget(layer: &Layer, idx: usize, name: &str) -> FieldValue {
        layer.features[idx]
            .get(&layer.schema, name)
            .unwrap()
            .clone()
    }
    fn ffloat(layer: &Layer, idx: usize, name: &str) -> f64 {
        FieldValue::as_f64(&fget(layer, idx, name)).unwrap()
    }

    #[test]
    fn polygon_area_composition_sums_to_100() {
        // One zone (0..10 x 0..10, area 100). Two class polygons: class A covers
        // the left 0..4 (area 40), class B the right 4..10 (area 60).
        let mut zones = Layer::new("zones");
        zones
            .add_feature(Some(rect(0.0, 0.0, 10.0, 10.0)), &[])
            .unwrap();
        let zin = store(zones);

        let mut cls = Layer::new("lc");
        cls.add_field(FieldDef::new("class", FieldType::Text));
        cls.add_feature(
            Some(rect(0.0, 0.0, 4.0, 10.0)),
            &[("class", FieldValue::Text("A".into()))],
        )
        .unwrap();
        cls.add_feature(
            Some(rect(4.0, 0.0, 10.0, 10.0)),
            &[("class", FieldValue::Text("B".into()))],
        )
        .unwrap();
        let cin = store(cls);

        let (out, layer) = run_tool(json!({
            "input": zin, "class_features": cin, "class_field": "class"
        }));
        assert_eq!(out.outputs["class_kind"], json!("polygon"));
        assert_eq!(out.outputs["row_count"], json!(2));
        // Rows are (zone A) and (zone B); areas 40 and 60, percentages 40 and 60.
        let mut pairs: Vec<(String, f64, f64)> = (0..2)
            .map(|i| {
                let c = match fget(&layer, i, "class") {
                    FieldValue::Text(s) => s,
                    _ => unreachable!(),
                };
                (
                    c,
                    ffloat(&layer, i, "area"),
                    ffloat(&layer, i, "percentage"),
                )
            })
            .collect();
        pairs.sort_by(|a, b| a.0.cmp(&b.0));
        assert!((pairs[0].1 - 40.0).abs() < 1e-6 && (pairs[0].2 - 40.0).abs() < 1e-6);
        assert!((pairs[1].1 - 60.0).abs() < 1e-6 && (pairs[1].2 - 60.0).abs() < 1e-6);
        let pct_sum: f64 = pairs.iter().map(|p| p.2).sum();
        assert!((pct_sum - 100.0).abs() < 1e-6);
    }

    #[test]
    fn polygon_percentage_uses_total_zone_area_and_deduplicates_overlaps() {
        // Zone is 10x10 (area 100). Two overlapping class-A polygons cover
        // [0..4] x [0..10] (area 40) and [2..6] x [0..10] (area 40), whose
        // union has area 60 (60% of the zone, not 80% and not 100%).
        let mut zones = Layer::new("zones");
        zones
            .add_feature(Some(rect(0.0, 0.0, 10.0, 10.0)), &[])
            .unwrap();
        let zin = store(zones);

        let mut cls = Layer::new("lc");
        cls.add_field(FieldDef::new("class", FieldType::Text));
        cls.add_feature(
            Some(rect(0.0, 0.0, 4.0, 10.0)),
            &[("class", FieldValue::Text("A".into()))],
        )
        .unwrap();
        cls.add_feature(
            Some(rect(2.0, 0.0, 6.0, 10.0)),
            &[("class", FieldValue::Text("A".into()))],
        )
        .unwrap();
        let cin = store(cls);

        let (_out, layer) = run_tool(json!({
            "input": zin, "class_features": cin, "class_field": "class"
        }));
        assert_eq!(layer.len(), 1);
        let area = ffloat(&layer, 0, "area");
        let pct = ffloat(&layer, 0, "percentage");
        assert!((area - 60.0).abs() < 1e-6, "deduped area {area} != 60");
        assert!((pct - 60.0).abs() < 1e-6, "zone percentage {pct} != 60");
    }

    #[test]
    fn area_weighted_sum_field_apportionment() {
        // A class polygon of area 100 with population 1000 straddles two zones,
        // 30% in zone 0 and 70% in zone 1. Population apportions 300 / 700.
        let mut zones = Layer::new("zones");
        zones
            .add_feature(Some(rect(0.0, 0.0, 3.0, 10.0)), &[])
            .unwrap(); // 30
        zones
            .add_feature(Some(rect(3.0, 0.0, 10.0, 10.0)), &[])
            .unwrap(); // 70
        let zin = store(zones);
        let mut cls = Layer::new("tracts");
        cls.add_field(FieldDef::new("pop", FieldType::Float));
        cls.add_feature(
            Some(rect(0.0, 0.0, 10.0, 10.0)),
            &[("pop", FieldValue::Float(1000.0))],
        )
        .unwrap();
        let cin = store(cls);
        let (_, layer) = run_tool(json!({
            "input": zin, "class_features": cin, "sum_fields": "pop"
        }));
        let mut pops: Vec<f64> = (0..layer.len()).map(|i| ffloat(&layer, i, "pop")).collect();
        pops.sort_by(f64::total_cmp);
        assert!((pops[0] - 300.0).abs() < 1e-6, "zone0 pop {:?}", pops);
        assert!((pops[1] - 700.0).abs() < 1e-6, "zone1 pop {:?}", pops);
    }

    #[test]
    fn point_counts_and_summarize_within() {
        // 3 points, 2 in zone 0 and 1 in zone 1; sum a value field.
        let mut zones = Layer::new("zones");
        zones
            .add_feature(Some(rect(0.0, 0.0, 5.0, 5.0)), &[])
            .unwrap();
        zones
            .add_feature(Some(rect(5.0, 0.0, 10.0, 5.0)), &[])
            .unwrap();
        let zin = store(zones);
        let mut pts = Layer::new("pts");
        pts.add_field(FieldDef::new("val", FieldType::Float));
        for (x, y, v) in [(1.0, 1.0, 10.0), (2.0, 2.0, 20.0), (7.0, 1.0, 100.0)] {
            pts.add_feature(
                Some(Geometry::point(x, y)),
                &[("val", FieldValue::Float(v))],
            )
            .unwrap();
        }
        let cin = store(pts);
        let (out, layer) = run_tool(json!({
            "input": zin, "class_features": cin, "sum_fields": "val"
        }));
        assert_eq!(out.outputs["class_kind"], json!("point"));
        // zone 0: count 2, val 30; zone 1: count 1, val 100.
        let rows: Vec<(String, f64, f64)> = (0..layer.len())
            .map(|i| {
                let z = match fget(&layer, i, "zone_id") {
                    FieldValue::Text(s) => s,
                    _ => unreachable!(),
                };
                (z, ffloat(&layer, i, "count"), ffloat(&layer, i, "val"))
            })
            .collect();
        let z0 = rows.iter().find(|r| r.0 == "0").unwrap();
        let z1 = rows.iter().find(|r| r.0 == "1").unwrap();
        assert_eq!(z0.1, 2.0);
        assert!((z0.2 - 30.0).abs() < 1e-9);
        assert_eq!(z1.1, 1.0);
        assert!((z1.2 - 100.0).abs() < 1e-9);
    }

    #[test]
    fn zones_with_no_class_produce_no_rows() {
        let mut zones = Layer::new("zones");
        zones
            .add_feature(Some(rect(0.0, 0.0, 5.0, 5.0)), &[])
            .unwrap();
        zones
            .add_feature(Some(rect(100.0, 100.0, 105.0, 105.0)), &[])
            .unwrap(); // empty zone
        let zin = store(zones);
        let mut cls = Layer::new("lc");
        cls.add_feature(Some(rect(0.0, 0.0, 5.0, 5.0)), &[])
            .unwrap();
        let cin = store(cls);
        let (out, _) = run_tool(json!({ "input": zin, "class_features": cin }));
        assert_eq!(
            out.outputs["row_count"],
            json!(1),
            "only the overlapping zone yields a row"
        );
    }

    /// A `Geometry::MultiPolygon` built from axis-aligned rectangles.
    fn multi_rect(boxes: &[(f64, f64, f64, f64)]) -> Geometry {
        Geometry::MultiPolygon(
            boxes
                .iter()
                .map(|&(x0, y0, x1, y1)| {
                    (
                        Ring::new(vec![
                            Coord::xy(x0, y0),
                            Coord::xy(x1, y0),
                            Coord::xy(x1, y1),
                            Coord::xy(x0, y1),
                        ]),
                        vec![],
                    )
                })
                .collect(),
        )
    }

    fn line(pts: &[(f64, f64)]) -> Geometry {
        Geometry::LineString(pts.iter().map(|&(x, y)| Coord::xy(x, y)).collect())
    }

    #[test]
    fn line_length_composition_sums_to_100() {
        // One 10x10 zone. Class A runs x=0..4 along y=5 (length 4), class B
        // x=4..10 (length 6). Total 10 -> 40% / 60%.
        let mut zones = Layer::new("zones");
        zones
            .add_feature(Some(rect(0.0, 0.0, 10.0, 10.0)), &[])
            .unwrap();
        let zin = store(zones);

        let mut cls = Layer::new("roads");
        cls.add_field(FieldDef::new("class", FieldType::Text));
        cls.add_feature(
            Some(line(&[(0.0, 5.0), (4.0, 5.0)])),
            &[("class", FieldValue::Text("A".into()))],
        )
        .unwrap();
        cls.add_feature(
            Some(line(&[(4.0, 5.0), (10.0, 5.0)])),
            &[("class", FieldValue::Text("B".into()))],
        )
        .unwrap();
        let cin = store(cls);

        let (out, layer) = run_tool(json!({
            "input": zin, "class_features": cin, "class_field": "class"
        }));
        assert_eq!(out.outputs["class_kind"], json!("line"));
        assert_eq!(out.outputs["row_count"], json!(2));
        let mut pairs: Vec<(String, f64, f64)> = (0..2)
            .map(|i| {
                let c = match fget(&layer, i, "class") {
                    FieldValue::Text(s) => s,
                    _ => unreachable!(),
                };
                (
                    c,
                    ffloat(&layer, i, "length"),
                    ffloat(&layer, i, "percentage"),
                )
            })
            .collect();
        pairs.sort_by(|a, b| a.0.cmp(&b.0));
        assert!((pairs[0].1 - 4.0).abs() < 1e-9, "A length {:?}", pairs);
        assert!((pairs[1].1 - 6.0).abs() < 1e-9, "B length {:?}", pairs);
        assert!((pairs[0].2 - 40.0).abs() < 1e-9 && (pairs[1].2 - 60.0).abs() < 1e-9);
    }

    #[test]
    fn line_sum_field_apportioned_by_clipped_length() {
        // A length-10 line half inside the zone carries 50% of its attribute.
        let mut zones = Layer::new("zones");
        zones
            .add_feature(Some(rect(0.0, 0.0, 10.0, 10.0)), &[])
            .unwrap();
        let zin = store(zones);
        let mut cls = Layer::new("roads");
        cls.add_field(FieldDef::new("aadt", FieldType::Float));
        cls.add_feature(
            Some(line(&[(-5.0, 5.0), (5.0, 5.0)])),
            &[("aadt", FieldValue::Float(1000.0))],
        )
        .unwrap();
        let cin = store(cls);
        let (_, layer) = run_tool(json!({
            "input": zin, "class_features": cin, "sum_fields": "aadt"
        }));
        assert_eq!(layer.len(), 1);
        assert!((ffloat(&layer, 0, "length") - 5.0).abs() < 1e-9);
        assert!((ffloat(&layer, 0, "aadt") - 500.0).abs() < 1e-9);
    }

    #[test]
    fn line_clipped_into_multiple_parts_sums_all_parts() {
        // A two-part zone; one straight line crosses both parts. The measure
        // must be the sum of both clipped runs (2 + 2), not just the first.
        let mut zones = Layer::new("zones");
        zones
            .add_feature(
                Some(multi_rect(&[(0.0, 0.0, 2.0, 10.0), (5.0, 0.0, 7.0, 10.0)])),
                &[],
            )
            .unwrap();
        let zin = store(zones);
        let mut cls = Layer::new("roads");
        cls.add_feature(Some(line(&[(0.0, 5.0), (10.0, 5.0)])), &[])
            .unwrap();
        let cin = store(cls);
        let (_, layer) = run_tool(json!({ "input": zin, "class_features": cin }));
        assert_eq!(layer.len(), 1);
        assert!(
            (ffloat(&layer, 0, "length") - 4.0).abs() < 1e-9,
            "expected 2 + 2, got {}",
            ffloat(&layer, 0, "length")
        );
        // Both runs must survive into the output geometry, not just one.
        match layer.features[0].geometry.as_ref().unwrap() {
            Geometry::MultiLineString(parts) => assert_eq!(parts.len(), 2),
            g => panic!("expected a two-part MultiLineString, got {g:?}"),
        }
    }

    #[test]
    fn line_entirely_outside_yields_no_row() {
        let mut zones = Layer::new("zones");
        zones
            .add_feature(Some(rect(0.0, 0.0, 5.0, 5.0)), &[])
            .unwrap();
        let zin = store(zones);
        let mut cls = Layer::new("roads");
        cls.add_feature(Some(line(&[(100.0, 100.0), (110.0, 100.0)])), &[])
            .unwrap();
        let cin = store(cls);
        let (out, _) = run_tool(json!({ "input": zin, "class_features": cin }));
        assert_eq!(
            out.outputs["row_count"],
            json!(0),
            "a line outside every zone must produce no row, not a zero row"
        );
    }

    #[test]
    fn line_length_agrees_with_summarize_within() {
        // Cross-tool contract: the intersected length this tool reports must
        // equal what `summarize_within` reports for the same lines and zone.
        // If either tool's clip convention drifts, this fails.
        use crate::summarize_within::SummarizeWithinTool;

        let zone_geom = rect(0.0, 0.0, 10.0, 10.0);
        let lines: Vec<Geometry> = vec![
            line(&[(-5.0, 2.0), (5.0, 2.0)]),    // half in -> 5
            line(&[(1.0, 1.0), (1.0, 9.0)]),     // fully in -> 8
            line(&[(8.0, -2.0), (8.0, 12.0)]),   // crosses -> 10
            line(&[(20.0, 20.0), (30.0, 20.0)]), // outside -> 0
        ];

        let mut zones = Layer::new("zones");
        zones.add_feature(Some(zone_geom.clone()), &[]).unwrap();
        let zin = store(zones);
        let mut zones2 = Layer::new("zones");
        zones2.add_feature(Some(zone_geom), &[]).unwrap();
        let zin2 = store(zones2);

        let mk = || {
            let mut l = Layer::new("roads");
            for g in &lines {
                l.add_feature(Some(g.clone()), &[]).unwrap();
            }
            store(l)
        };
        let (cin, cin2) = (mk(), mk());

        let (_, ti) = run_tool(json!({ "input": zin, "class_features": cin }));
        let ti_len = ffloat(&ti, 0, "length");

        let args: ToolArgs =
            serde_json::from_value(json!({ "polygons": zin2, "input": cin2 })).unwrap();
        let sw_out = SummarizeWithinTool.run(&args, &ctx()).unwrap();
        let sw = load_input_layer(sw_out.outputs["output"].as_str().unwrap()).unwrap();
        let sw_len = FieldValue::as_f64(
            sw.features[0]
                .get(&sw.schema, "length_within")
                .expect("summarize_within emits length_within for line inputs"),
        )
        .unwrap();

        assert!(
            (ti_len - 23.0).abs() < 1e-9,
            "expected 5+8+10, got {ti_len}"
        );
        assert!(
            (ti_len - sw_len).abs() < 1e-9,
            "tabulate_intersection {ti_len} != summarize_within {sw_len}"
        );
    }

    #[test]
    fn rejects_missing_inputs() {
        let tool = TabulateIntersectionTool;
        let bad = |v: serde_json::Value| {
            let args: ToolArgs = serde_json::from_value(v).unwrap();
            tool.validate(&args)
        };
        assert!(bad(json!({})).is_err());
        assert!(
            bad(json!({ "input": "z.geojson" })).is_err(),
            "missing class_features"
        );
        assert!(bad(json!({ "input": "z.geojson", "class_features": "c.geojson" })).is_ok());
    }
}
