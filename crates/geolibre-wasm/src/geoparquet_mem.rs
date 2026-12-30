//! In-memory GeoParquet reader (WKB and GeoParquet 1.1 native geometry,
//! plus optional `bbox` row-group pruning).
//!
//! `wbvector::geoparquet::read` takes a `Path`, which is unusable in the
//! browser: the wasm32-unknown-unknown build has no filesystem at all. This
//! module reads the same format straight from a byte buffer, so a fetched or
//! drag-and-dropped `.parquet` can be decoded client-side and fed to every
//! other vector entry point (GeoJSON, binary attributes, Arrow IPC).

use std::collections::HashMap;

use parquet::basic::{ConvertedType, LogicalType, TimeUnit, Type as PhysicalType};
use parquet::file::metadata::{FileMetaData, KeyValue, RowGroupMetaData};
use parquet::file::reader::{FileReader, SerializedFileReader};
use parquet::file::statistics::Statistics;
use parquet::data_type::Decimal;
use parquet::record::{Field, List, Map, Row};
use parquet::schema::types::Type as SchemaType;
use serde_json::{Map as JsonMap, Number as JsonNumber, Value};
use wbvector::feature::{FieldDef, FieldType, FieldValue, Layer};
use wbvector::geometry::{Coord, Geometry, Ring};

/// Key under which the upstream writer records exact wbvector field types.
const WBVECTOR_FIELD_TYPES_KEY: &str = "wbvector_field_types";
/// Hard cap on rows materialized into a single in-memory `Layer` in 32-bit WASM.
const MAX_ROWS: usize = 2_000_000;

/// Read a GeoParquet dataset from bytes into a [`Layer`].
pub fn from_bytes(data: &[u8]) -> Result<Layer, String> {
    from_bytes_inner(data, None)
}

/// Read a GeoParquet dataset from bytes, pruning row groups using GeoParquet 1.1
/// `bbox` column statistics and filtering rows to features intersecting
/// `[min_x, min_y, max_x, max_y]`.
pub fn from_bytes_bbox(
    data: &[u8],
    min_x: f64,
    min_y: f64,
    max_x: f64,
    max_y: f64,
) -> Result<Layer, String> {
    if !(min_x.is_finite() && min_y.is_finite() && max_x.is_finite() && max_y.is_finite())
        || min_x > max_x
        || min_y > max_y
    {
        return Err("bbox must be finite and ordered min <= max".to_string());
    }
    from_bytes_inner(data, Some([min_x, min_y, max_x, max_y]))
}

fn from_bytes_inner(data: &[u8], query_bbox: Option<[f64; 4]>) -> Result<Layer, String> {
    let reader = SerializedFileReader::new(bytes::Bytes::from(data.to_vec()))
        .map_err(|e| format!("failed opening parquet bytes: {e}"))?;

    let parquet_meta = reader.metadata();
    let file_meta = parquet_meta.file_metadata();
    if query_bbox.is_none() {
        let total_rows = file_meta.num_rows();
        if total_rows > MAX_ROWS as i64 {
            return Err(format!(
                "GeoParquet file has {total_rows} rows, exceeding the {MAX_ROWS}-row in-memory limit; \
                 filter with a spatial bbox"
            ));
        }
    }

    let kv_meta = file_meta.key_value_metadata().map(|v| v.as_slice());
    let geo_meta = parse_geo_metadata(kv_meta)?;
    let declared_types = parse_wbvector_field_types(kv_meta);
    let geom_col = geo_meta
        .primary_column
        .clone()
        .unwrap_or_else(|| "geometry".to_owned());
    // Use only explicitly declared GeoParquet 1.1 bbox covering metadata for
    // row-group pruning, row filtering, and attribute skipping so an unrelated
    // user column (or a geometry column) named `bbox` is never misinterpreted.
    let bbox_paths = geo_meta.bbox_covering.clone();
    let bbox_root_col = bbox_paths.as_ref().map(|p| p.root_column());
    let bbox_leaf_indices = bbox_paths
        .as_ref()
        .and_then(|p| resolve_bbox_leaf_indices(file_meta, p));

    // Iterate top-level schema fields (not leaf columns) so nested struct/list
    // columns (such as Overture Maps `names`/`sources`) map 1:1 with
    // `row.get_column_iter()` without leaking leaf names.
    let top_fields = file_meta.schema_descr().root_schema().get_fields();
    let mut ordered_attr_names: Vec<String> = Vec::new();
    let mut schema_types: HashMap<String, FieldType> = HashMap::new();
    let mut timestamp_hints: HashMap<String, TimestampHint> = HashMap::new();
    for field in top_fields {
        let name = field.name();
        if name == geom_col.as_str() {
            continue;
        }
        let is_covering_group = bbox_root_col == Some(name) && field.is_group();
        if is_covering_group {
            continue;
        }
        ordered_attr_names.push(name.to_owned());
        let ty = declared_types
            .get(name)
            .copied()
            .unwrap_or_else(|| infer_schema_field_type(field));
        schema_types.insert(name.to_owned(), ty);
        if let Some(ts_hint) = extract_timestamp_hint(field) {
            timestamp_hints.insert(name.to_owned(), ts_hint);
        }
    }

    let mut layer = Layer::new("layer");
    if let Some(epsg) = geo_meta.epsg {
        layer = layer.with_crs_epsg(epsg);
    }
    if let Some(wkt) = geo_meta.wkt {
        layer = layer.with_crs_wkt(wkt);
    }
    for name in &ordered_attr_names {
        let ty = schema_types.get(name).copied().unwrap_or(FieldType::Text);
        layer.add_field(FieldDef::new(name, ty));
    }

    let encoding = geo_meta.encoding;
    let mut kept_rows = 0usize;

    // Stream row group by row group, pruning disjoint row groups using bbox
    // column statistics before decoding any rows from them.
    for rg_idx in 0..reader.num_row_groups() {
        let rg_meta = parquet_meta.row_group(rg_idx);
        if let (Some(qbbox), Some(ref leaves)) = (query_bbox, &bbox_leaf_indices) {
            if row_group_disjoint(rg_meta, leaves, qbbox) {
                continue;
            }
        }
        let rg_reader = reader
            .get_row_group(rg_idx)
            .map_err(|e| format!("failed opening row group {rg_idx}: {e}"))?;
        let row_iter = rg_reader
            .get_row_iter(None)
            .map_err(|e| format!("failed iterating row group {rg_idx}: {e}"))?;

        for row_res in row_iter {
            let row = row_res.map_err(|e| format!("failed reading parquet row: {e}"))?;
            let row_bbox = match (query_bbox, bbox_paths.as_ref()) {
                (Some(_), Some(paths)) => extract_row_bbox(&row, paths),
                _ => None,
            };
            if let (Some(qbbox), Some(rb)) = (query_bbox, row_bbox) {
                if !bboxes_intersect(rb, qbbox) {
                    continue;
                }
            }

            let mut geom = None;
            let mut attrs = vec![FieldValue::Null; layer.schema.len()];

            for (name, field) in row.get_column_iter() {
                if name.as_str() == geom_col.as_str() {
                    geom = geometry_from_field(field, encoding)?;
                } else if bbox_root_col == Some(name.as_str()) && matches!(field, Field::Group(_)) {
                    continue;
                } else if let Some(i) = layer.schema.field_index(name) {
                    let hinted = layer.schema.fields()[i].field_type;
                    let ts_hint = timestamp_hints.get(name).copied();
                    attrs[i] = field_to_value_with_hint(field, hinted, ts_hint);
                } else {
                    let ty = declared_types
                        .get(name)
                        .copied()
                        .unwrap_or_else(|| infer_field_type(field));
                    layer.add_field(FieldDef::new(name, ty));
                    let ts_hint = timestamp_hints.get(name).copied();
                    let val = field_to_value_with_hint(field, ty, ts_hint);
                    for existing in &mut layer.features {
                        existing.attributes.push(FieldValue::Null);
                    }
                    attrs.push(val);
                }
            }

            if let Some(qbbox) = query_bbox {
                // If the row had no covering bbox, require a spatial extent on
                // the geometry that intersects `qbbox` (skip null/empty geoms).
                if row_bbox.is_none() {
                    let Some(gb) = geom.as_ref().and_then(Geometry::bbox) else {
                        continue;
                    };
                    if !bboxes_intersect([gb.min_x, gb.min_y, gb.max_x, gb.max_y], qbbox) {
                        continue;
                    }
                }
            }

            if kept_rows >= MAX_ROWS {
                return Err(format!(
                    "GeoParquet read exceeded the {MAX_ROWS}-row in-memory limit"
                ));
            }
            if layer.geom_type.is_none() {
                if let Some(g) = &geom {
                    layer.geom_type = Some(g.geom_type());
                }
            }
            layer
                .add_feature(geom, &[])
                .map_err(|e| format!("failed adding feature: {e}"))?;
            if let Some(f) = layer.features.get_mut(kept_rows) {
                f.fid = kept_rows as u64;
                f.attributes = attrs;
            }
            kept_rows += 1;
        }
    }

    Ok(layer)
}

// ── Bbox covering & row-group pruning ────────────────────────────────────────

#[derive(Clone, Debug)]
struct BboxCoveringPaths {
    xmin: Vec<String>,
    ymin: Vec<String>,
    xmax: Vec<String>,
    ymax: Vec<String>,
}

impl BboxCoveringPaths {
    fn root_column(&self) -> &str {
        self.xmin.first().map(String::as_str).unwrap_or("")
    }
}

struct BboxLeafIndices {
    xmin: usize,
    ymin: usize,
    xmax: usize,
    ymax: usize,
}

fn resolve_bbox_leaf_indices(
    file_meta: &FileMetaData,
    paths: &BboxCoveringPaths,
) -> Option<BboxLeafIndices> {
    let find = |target: &[String]| -> Option<usize> {
        file_meta
            .schema_descr()
            .columns()
            .iter()
            .position(|c| c.path().parts() == target)
    };
    Some(BboxLeafIndices {
        xmin: find(&paths.xmin)?,
        ymin: find(&paths.ymin)?,
        xmax: find(&paths.xmax)?,
        ymax: find(&paths.ymax)?,
    })
}

fn stat_min_f64(stats: &Statistics) -> Option<f64> {
    match stats {
        Statistics::Float(s) => s.min_opt().map(|&v| f64::from(v)),
        Statistics::Double(s) => s.min_opt().copied(),
        _ => None,
    }
}

fn stat_max_f64(stats: &Statistics) -> Option<f64> {
    match stats {
        Statistics::Float(s) => s.max_opt().map(|&v| f64::from(v)),
        Statistics::Double(s) => s.max_opt().copied(),
        _ => None,
    }
}

/// Returns `true` when Parquet row-group statistics prove that every feature in
/// the row group lies strictly outside `qbbox = [qx0, qy0, qx1, qy1]`.
fn row_group_disjoint(
    rg: &RowGroupMetaData,
    leaves: &BboxLeafIndices,
    qbbox: [f64; 4],
) -> bool {
    let [qx0, qy0, qx1, qy1] = qbbox;
    let xmin_min = rg.column(leaves.xmin).statistics().and_then(stat_min_f64);
    let xmax_max = rg.column(leaves.xmax).statistics().and_then(stat_max_f64);
    let ymin_min = rg.column(leaves.ymin).statistics().and_then(stat_min_f64);
    let ymax_max = rg.column(leaves.ymax).statistics().and_then(stat_max_f64);
    if xmin_min.is_some_and(|v| v.is_finite() && v > qx1) {
        return true;
    }
    if xmax_max.is_some_and(|v| v.is_finite() && v < qx0) {
        return true;
    }
    if ymin_min.is_some_and(|v| v.is_finite() && v > qy1) {
        return true;
    }
    if ymax_max.is_some_and(|v| v.is_finite() && v < qy0) {
        return true;
    }
    false
}

fn bboxes_intersect(a: [f64; 4], b: [f64; 4]) -> bool {
    a[0] <= b[2] && a[2] >= b[0] && a[1] <= b[3] && a[3] >= b[1]
}

fn field_as_f64(field: &Field) -> Option<f64> {
    match field {
        Field::Float(v) => Some(f64::from(*v)),
        Field::Double(v) => Some(*v),
        Field::Int(v) => Some(f64::from(*v)),
        Field::Long(v) => Some(*v as f64),
        Field::Float16(v) => Some(v.to_f64()),
        _ => None,
    }
}

fn extract_row_bbox(row: &Row, paths: &BboxCoveringPaths) -> Option<[f64; 4]> {
    let root = paths.root_column();
    let group = row.get_column_iter().find_map(|(n, f)| {
        if n == root {
            if let Field::Group(g) = f {
                return Some(g);
            }
        }
        None
    })?;
    let xmin_k = paths.xmin.last()?.as_str();
    let ymin_k = paths.ymin.last()?.as_str();
    let xmax_k = paths.xmax.last()?.as_str();
    let ymax_k = paths.ymax.last()?.as_str();
    let (mut xmin, mut ymin, mut xmax, mut ymax) = (None, None, None, None);
    for (k, v) in group.get_column_iter() {
        if k == xmin_k {
            xmin = field_as_f64(v);
        } else if k == ymin_k {
            ymin = field_as_f64(v);
        } else if k == xmax_k {
            xmax = field_as_f64(v);
        } else if k == ymax_k {
            ymax = field_as_f64(v);
        }
    }
    Some([xmin?, ymin?, xmax?, ymax?])
}

// ── Geometry decoding (WKB + GeoParquet 1.1 native encodings) ───────────────

#[derive(Clone, Copy, Debug, PartialEq, Eq, Default)]
enum GeomEncoding {
    #[default]
    Wkb,
    Point,
    LineString,
    Polygon,
    MultiPoint,
    MultiLineString,
    MultiPolygon,
}

fn geometry_from_field(field: &Field, encoding: GeomEncoding) -> Result<Option<Geometry>, String> {
    match field {
        Field::Null => Ok(None),
        Field::Bytes(bytes) => Geometry::from_wkb(bytes.data())
            .map(Some)
            .map_err(|e| format!("invalid WKB geometry: {e}")),
        Field::Group(row) if encoding == GeomEncoding::Point || encoding == GeomEncoding::Wkb => {
            decode_native_coord(row).map(|c| Some(Geometry::Point(c)))
        }
        Field::ListInternal(list) => match encoding {
            GeomEncoding::LineString => {
                let coords = decode_coord_list(list)?;
                Ok(Some(Geometry::LineString(coords)))
            }
            GeomEncoding::MultiPoint => {
                let coords = decode_coord_list(list)?;
                Ok(Some(Geometry::MultiPoint(coords)))
            }
            GeomEncoding::Polygon => {
                let (ext, holes) = decode_polygon_rings(list)?;
                Ok(Some(Geometry::Polygon {
                    exterior: ext,
                    interiors: holes,
                }))
            }
            GeomEncoding::MultiLineString => {
                let mut lines = Vec::with_capacity(list.elements().len());
                for elem in list.elements() {
                    match elem {
                        Field::ListInternal(inner) => lines.push(decode_coord_list(inner)?),
                        Field::Null => {}
                        other => {
                            return Err(format!("expected native linestring list, found {other:?}"))
                        }
                    }
                }
                Ok(Some(Geometry::MultiLineString(lines)))
            }
            GeomEncoding::MultiPolygon => {
                let mut polys = Vec::with_capacity(list.elements().len());
                for elem in list.elements() {
                    match elem {
                        Field::ListInternal(inner) => polys.push(decode_polygon_rings(inner)?),
                        Field::Null => {}
                        other => {
                            return Err(format!("expected native polygon list, found {other:?}"))
                        }
                    }
                }
                Ok(Some(Geometry::MultiPolygon(polys)))
            }
            _ => Err(format!(
                "unexpected list geometry column for encoding {encoding:?}"
            )),
        },
        other => Err(format!(
            "unsupported geometry column value for encoding {encoding:?}: {other:?}"
        )),
    }
}

fn decode_native_coord(row: &Row) -> Result<Coord, String> {
    let (mut x, mut y, mut z, mut m) = (None, None, None, None);
    for (name, field) in row.get_column_iter() {
        let Some(v) = field_as_f64(field) else {
            continue;
        };
        match name.as_str() {
            "x" | "X" => x = Some(v),
            "y" | "Y" => y = Some(v),
            "z" | "Z" => z = Some(v),
            "m" | "M" => m = Some(v),
            _ => {}
        }
    }
    let x = x.ok_or_else(|| "native point struct missing 'x'".to_string())?;
    let y = y.ok_or_else(|| "native point struct missing 'y'".to_string())?;
    Ok(Coord { x, y, z, m })
}

fn decode_coord_list(list: &List) -> Result<Vec<Coord>, String> {
    let mut coords = Vec::with_capacity(list.elements().len());
    for elem in list.elements() {
        match elem {
            Field::Group(row) => coords.push(decode_native_coord(row)?),
            Field::Null => {}
            other => return Err(format!("expected native point struct, found {other:?}")),
        }
    }
    Ok(coords)
}

fn decode_polygon_rings(list: &List) -> Result<(Ring, Vec<Ring>), String> {
    let mut rings = Vec::with_capacity(list.elements().len());
    for elem in list.elements() {
        match elem {
            Field::ListInternal(ring_list) => {
                rings.push(Ring::new(decode_coord_list(ring_list)?));
            }
            Field::Null => {}
            other => return Err(format!("expected native ring list, found {other:?}")),
        }
    }
    if rings.is_empty() {
        Ok((Ring::new(Vec::new()), Vec::new()))
    } else {
        let exterior = rings.remove(0);
        Ok((exterior, rings))
    }
}

// ── Attribute schema inference and value decoding ───────────────────────────

#[derive(Clone, Copy, Debug)]
struct TimestampHint {
    unit: TimeUnit,
    is_utc: bool,
}

fn extract_timestamp_hint(field: &SchemaType) -> Option<TimestampHint> {
    let info = field.get_basic_info();
    if let Some(LogicalType::Timestamp(ts)) = info.logical_type_ref() {
        return Some(TimestampHint {
            unit: ts.unit,
            is_utc: ts.is_adjusted_to_u_t_c,
        });
    }
    match info.converted_type() {
        ConvertedType::TIMESTAMP_MILLIS => Some(TimestampHint {
            unit: TimeUnit::MILLIS,
            is_utc: true,
        }),
        ConvertedType::TIMESTAMP_MICROS => Some(TimestampHint {
            unit: TimeUnit::MICROS,
            is_utc: true,
        }),
        _ => None,
    }
}

fn infer_schema_field_type(field: &SchemaType) -> FieldType {
    if field.is_group() {
        return FieldType::Json;
    }
    let info = field.get_basic_info();
    if let Some(lt) = info.logical_type_ref() {
        match lt {
            LogicalType::String | LogicalType::Time { .. } => return FieldType::Text,
            LogicalType::Json => return FieldType::Json,
            LogicalType::Date => return FieldType::Date,
            LogicalType::Timestamp { .. } => return FieldType::DateTime,
            LogicalType::Decimal { .. } | LogicalType::Float16 => return FieldType::Float,
            LogicalType::Integer { .. } => return FieldType::Integer,
            _ => {}
        }
    }
    match info.converted_type() {
        ConvertedType::JSON => return FieldType::Json,
        ConvertedType::UTF8 | ConvertedType::TIME_MILLIS | ConvertedType::TIME_MICROS => {
            return FieldType::Text
        }
        ConvertedType::DATE => return FieldType::Date,
        ConvertedType::TIMESTAMP_MILLIS | ConvertedType::TIMESTAMP_MICROS => {
            return FieldType::DateTime
        }
        ConvertedType::DECIMAL => return FieldType::Float,
        _ => {}
    }
    if let SchemaType::PrimitiveType { physical_type, .. } = field {
        match physical_type {
            PhysicalType::BOOLEAN => FieldType::Boolean,
            PhysicalType::INT32 | PhysicalType::INT64 => FieldType::Integer,
            PhysicalType::FLOAT | PhysicalType::DOUBLE => FieldType::Float,
            PhysicalType::BYTE_ARRAY | PhysicalType::FIXED_LEN_BYTE_ARRAY => FieldType::Blob,
            _ => FieldType::Text,
        }
    } else {
        FieldType::Text
    }
}

fn infer_field_type(field: &Field) -> FieldType {
    match field {
        Field::Bool(_) => FieldType::Boolean,
        Field::Byte(_)
        | Field::Short(_)
        | Field::Int(_)
        | Field::Long(_)
        | Field::UByte(_)
        | Field::UShort(_)
        | Field::UInt(_)
        | Field::ULong(_) => FieldType::Integer,
        Field::Float(_) | Field::Double(_) | Field::Float16(_) | Field::Decimal(_) => {
            FieldType::Float
        }
        Field::Date(_) => FieldType::Date,
        Field::TimestampMillis(_) | Field::TimestampMicros(_) => FieldType::DateTime,
        Field::Bytes(_) => FieldType::Blob,
        Field::Group(_) | Field::ListInternal(_) | Field::MapInternal(_) => FieldType::Json,
        _ => FieldType::Text,
    }
}

/// Converts days since 1970-01-01 to ISO-8601 `YYYY-MM-DD` (Howard Hinnant's
/// civil-from-days algorithm).
fn format_civil_date(days_since_epoch: i64) -> String {
    let z = days_since_epoch + 719_468;
    let era = if z >= 0 { z } else { z - 146_096 } / 146_097;
    let doe = (z - era * 146_097) as u64; // [0, 146096]
    let yoe = (doe - doe / 1460 + doe / 36524 - doe / 146_096) / 365; // [0, 399]
    let y = yoe as i64 + era * 400;
    let doy = doe - (365 * yoe + yoe / 4 - yoe / 100); // [0, 365]
    let mp = (5 * doy + 2) / 153; // [0, 11]
    let d = doy - (153 * mp + 2) / 5 + 1; // [1, 31]
    let m = if mp < 10 { mp + 3 } else { mp - 9 }; // [1, 12]
    let year = if m <= 2 { y + 1 } else { y };
    format!("{year:04}-{m:02}-{d:02}")
}

fn format_datetime(secs: i64, subsec_nanos: u32, is_utc: bool) -> String {
    let days = secs.div_euclid(86_400);
    let rem = secs.rem_euclid(86_400);
    let hh = rem / 3600;
    let mm = (rem % 3600) / 60;
    let ss = rem % 60;
    let date = format_civil_date(days);
    let suffix = if is_utc { "Z" } else { "" };
    if subsec_nanos == 0 {
        format!("{date}T{hh:02}:{mm:02}:{ss:02}{suffix}")
    } else if subsec_nanos.is_multiple_of(1_000_000) {
        format!(
            "{date}T{hh:02}:{mm:02}:{ss:02}.{:03}{suffix}",
            subsec_nanos / 1_000_000
        )
    } else if subsec_nanos.is_multiple_of(1_000) {
        format!(
            "{date}T{hh:02}:{mm:02}:{ss:02}.{:06}{suffix}",
            subsec_nanos / 1_000
        )
    } else {
        format!("{date}T{hh:02}:{mm:02}:{ss:02}.{subsec_nanos:09}{suffix}")
    }
}

fn format_time_millis(ms: i32) -> String {
    let total_ms = i64::from(ms).rem_euclid(86_400_000);
    let secs = total_ms / 1_000;
    let rem_ms = total_ms % 1_000;
    let hh = secs / 3600;
    let mm = (secs % 3600) / 60;
    let ss = secs % 60;
    if rem_ms == 0 {
        format!("{hh:02}:{mm:02}:{ss:02}")
    } else {
        format!("{hh:02}:{mm:02}:{ss:02}.{rem_ms:03}")
    }
}

fn format_time_micros(us: i64) -> String {
    let total_us = us.rem_euclid(86_400_000_000);
    let secs = total_us / 1_000_000;
    let rem_us = total_us % 1_000_000;
    let hh = secs / 3600;
    let mm = (secs % 3600) / 60;
    let ss = secs % 60;
    if rem_us == 0 {
        format!("{hh:02}:{mm:02}:{ss:02}")
    } else {
        format!("{hh:02}:{mm:02}:{ss:02}.{rem_us:06}")
    }
}

fn format_timestamp_millis(ms: i64, is_utc: bool) -> String {
    let secs = ms.div_euclid(1_000);
    let rem_ms = ms.rem_euclid(1_000) as u32;
    format_datetime(secs, rem_ms * 1_000_000, is_utc)
}

fn format_timestamp_micros(us: i64, is_utc: bool) -> String {
    let secs = us.div_euclid(1_000_000);
    let rem_us = us.rem_euclid(1_000_000) as u32;
    format_datetime(secs, rem_us * 1_000, is_utc)
}

fn format_timestamp_nanos(ns: i64, is_utc: bool) -> String {
    let secs = ns.div_euclid(1_000_000_000);
    let rem_ns = ns.rem_euclid(1_000_000_000) as u32;
    format_datetime(secs, rem_ns, is_utc)
}

fn decimal_to_f64(d: &Decimal) -> f64 {
    let scale = d.scale();
    let mut bytes = d.data();
    // Strip redundant leading two's-complement sign-extension bytes so wide
    // fixed-length decimals (e.g. 32-byte Decimal256) holding values that fit
    // in i128 still decode accurately.
    let neg = bytes.first().is_some_and(|b| b & 0x80 != 0);
    while bytes.len() > 1 {
        let sign_byte = if neg { 0xFF } else { 0x00 };
        let next_sign_bit = (bytes[1] & 0x80) != 0;
        if bytes[0] == sign_byte && next_sign_bit == neg {
            bytes = &bytes[1..];
        } else {
            break;
        }
    }
    if bytes.len() > 16 {
        return f64::NAN;
    }
    let mut unscaled: i128 = if neg { -1 } else { 0 };
    for &b in bytes {
        unscaled = (unscaled << 8) | i128::from(b);
    }
    let val = unscaled as f64;
    if scale >= 0 {
        val / 10_f64.powi(scale)
    } else {
        val * 10_f64.powi(-scale)
    }
}

fn field_to_json_value(field: &Field) -> Value {
    match field {
        Field::Null => Value::Null,
        Field::Bool(v) => Value::Bool(*v),
        Field::Byte(v) => Value::from(*v),
        Field::Short(v) => Value::from(*v),
        Field::Int(v) => Value::from(*v),
        Field::Long(v) => Value::from(*v),
        Field::UByte(v) => Value::from(*v),
        Field::UShort(v) => Value::from(*v),
        Field::UInt(v) => Value::from(*v),
        Field::ULong(v) => Value::from(*v),
        Field::Float(v) => JsonNumber::from_f64(f64::from(*v))
            .map(Value::Number)
            .unwrap_or(Value::Null),
        Field::Double(v) => JsonNumber::from_f64(*v)
            .map(Value::Number)
            .unwrap_or(Value::Null),
        Field::Float16(v) => JsonNumber::from_f64(v.to_f64())
            .map(Value::Number)
            .unwrap_or(Value::Null),
        Field::Decimal(d) => JsonNumber::from_f64(decimal_to_f64(d))
            .map(Value::Number)
            .unwrap_or(Value::Null),
        Field::Str(s) => Value::String(s.clone()),
        Field::Date(days) => Value::String(format_civil_date(i64::from(*days))),
        Field::TimeMillis(ms) => Value::String(format_time_millis(*ms)),
        Field::TimeMicros(us) => Value::String(format_time_micros(*us)),
        Field::TimestampMillis(ms) => Value::String(format_timestamp_millis(*ms, true)),
        Field::TimestampMicros(us) => Value::String(format_timestamp_micros(*us, true)),
        Field::Bytes(b) => {
            let mut hex = String::with_capacity(b.data().len() * 2);
            for &byte in b.data() {
                use std::fmt::Write;
                let _ = write!(hex, "{byte:02x}");
            }
            Value::String(hex)
        }
        Field::Group(row) => {
            let mut obj = JsonMap::new();
            for (k, v) in row.get_column_iter() {
                obj.insert(k.clone(), field_to_json_value(v));
            }
            Value::Object(obj)
        }
        Field::ListInternal(list) => {
            Value::Array(list.elements().iter().map(field_to_json_value).collect())
        }
        Field::MapInternal(map) => map_to_json(map),
    }
}

fn map_to_json(map: &Map) -> Value {
    let mut obj = JsonMap::new();
    for (k, v) in map.entries() {
        let key = match k {
            Field::Str(s) => s.clone(),
            other => field_to_json_value(other).to_string(),
        };
        obj.insert(key, field_to_json_value(v));
    }
    Value::Object(obj)
}

fn field_to_value(field: &Field) -> FieldValue {
    match field {
        Field::Null => FieldValue::Null,
        Field::Bool(v) => FieldValue::Boolean(*v),
        Field::Byte(v) => FieldValue::Integer(*v as i64),
        Field::Short(v) => FieldValue::Integer(*v as i64),
        Field::Int(v) => FieldValue::Integer(*v as i64),
        Field::Long(v) => FieldValue::Integer(*v),
        Field::UByte(v) => FieldValue::Integer(*v as i64),
        Field::UShort(v) => FieldValue::Integer(*v as i64),
        Field::UInt(v) => FieldValue::Integer(*v as i64),
        Field::ULong(v) => FieldValue::Integer(*v as i64),
        Field::Float(v) => FieldValue::Float(*v as f64),
        Field::Double(v) => FieldValue::Float(*v),
        Field::Float16(v) => FieldValue::Float(v.to_f64()),
        Field::Decimal(d) => FieldValue::Float(decimal_to_f64(d)),
        Field::Str(v) => FieldValue::Text(v.clone()),
        Field::Date(days) => FieldValue::Date(format_civil_date(i64::from(*days))),
        Field::TimeMillis(ms) => FieldValue::Text(format_time_millis(*ms)),
        Field::TimeMicros(us) => FieldValue::Text(format_time_micros(*us)),
        Field::TimestampMillis(ms) => FieldValue::DateTime(format_timestamp_millis(*ms, true)),
        Field::TimestampMicros(us) => FieldValue::DateTime(format_timestamp_micros(*us, true)),
        Field::Bytes(v) => FieldValue::Blob(v.data().to_vec()),
        Field::Group(_) | Field::ListInternal(_) | Field::MapInternal(_) => {
            FieldValue::Text(field_to_json_value(field).to_string())
        }
    }
}

fn field_to_value_with_hint(
    field: &Field,
    hint: FieldType,
    ts_hint: Option<TimestampHint>,
) -> FieldValue {
    if let Some(ts) = ts_hint {
        match (ts.unit, field) {
            (TimeUnit::MILLIS, Field::TimestampMillis(ms)) => {
                return FieldValue::DateTime(format_timestamp_millis(*ms, ts.is_utc));
            }
            (TimeUnit::MICROS, Field::TimestampMicros(us)) => {
                return FieldValue::DateTime(format_timestamp_micros(*us, ts.is_utc));
            }
            (TimeUnit::NANOS, Field::Long(ns)) => {
                return FieldValue::DateTime(format_timestamp_nanos(*ns, ts.is_utc));
            }
            _ => {}
        }
    }
    match (hint, field_to_value(field)) {
        (FieldType::Date, FieldValue::Text(s)) => FieldValue::Date(s),
        (FieldType::DateTime, FieldValue::Text(s)) => FieldValue::DateTime(s),
        (_, v) => v,
    }
}

fn parse_wbvector_field_types(kv: Option<&[KeyValue]>) -> HashMap<String, FieldType> {
    let mut out = HashMap::new();
    let Some(raw) = kv.and_then(|pairs| {
        pairs
            .iter()
            .find(|p| p.key == WBVECTOR_FIELD_TYPES_KEY)
            .and_then(|p| p.value.clone())
    }) else {
        return out;
    };
    let Ok(Value::Object(obj)) = serde_json::from_str::<Value>(&raw) else {
        return out;
    };
    for (name, value) in obj {
        if let Some(t) = value.as_str().and_then(parse_field_type_name) {
            out.insert(name, t);
        }
    }
    out
}

fn parse_field_type_name(s: &str) -> Option<FieldType> {
    Some(match s {
        "Integer" => FieldType::Integer,
        "Float" => FieldType::Float,
        "Text" => FieldType::Text,
        "Boolean" => FieldType::Boolean,
        "Blob" => FieldType::Blob,
        "Date" => FieldType::Date,
        "DateTime" => FieldType::DateTime,
        "Json" => FieldType::Json,
        _ => return None,
    })
}

// ── GeoParquet `geo` metadata & CRS extraction ───────────────────────────────

#[derive(Debug, Default)]
struct GeoMeta {
    primary_column: Option<String>,
    encoding: GeomEncoding,
    bbox_covering: Option<BboxCoveringPaths>,
    epsg: Option<u32>,
    wkt: Option<String>,
}

fn parse_geo_metadata(kv: Option<&[KeyValue]>) -> Result<GeoMeta, String> {
    let mut meta = GeoMeta::default();
    let Some(raw) = kv.and_then(|pairs| {
        pairs
            .iter()
            .find(|p| p.key == "geo")
            .and_then(|p| p.value.clone())
    }) else {
        return Ok(meta);
    };

    let v: Value =
        serde_json::from_str(&raw).map_err(|e| format!("invalid 'geo' metadata JSON: {e}"))?;
    meta.primary_column = v
        .get("primary_column")
        .and_then(|x| x.as_str())
        .map(ToOwned::to_owned);

    let pc = meta
        .primary_column
        .clone()
        .unwrap_or_else(|| "geometry".to_owned());
    if let Some(col) = v.get("columns").and_then(|c| c.get(&pc)) {
        if let Some(enc) = col.get("encoding").and_then(|e| e.as_str()) {
            meta.encoding = match enc.to_ascii_lowercase().as_str() {
                "wkb" => GeomEncoding::Wkb,
                "point" => GeomEncoding::Point,
                "linestring" => GeomEncoding::LineString,
                "polygon" => GeomEncoding::Polygon,
                "multipoint" => GeomEncoding::MultiPoint,
                "multilinestring" => GeomEncoding::MultiLineString,
                "multipolygon" => GeomEncoding::MultiPolygon,
                _ => GeomEncoding::Wkb,
            };
        }
        if let Some(bbox_obj) = col.get("covering").and_then(|c| c.get("bbox")) {
            let path_of = |key: &str| -> Option<Vec<String>> {
                let arr = bbox_obj.get(key)?.as_array()?;
                let parts: Option<Vec<String>> = arr
                    .iter()
                    .map(|v| v.as_str().map(ToOwned::to_owned))
                    .collect();
                parts.filter(|p| !p.is_empty())
            };
            if let (Some(xmin), Some(ymin), Some(xmax), Some(ymax)) = (
                path_of("xmin"),
                path_of("ymin"),
                path_of("xmax"),
                path_of("ymax"),
            ) {
                meta.bbox_covering = Some(BboxCoveringPaths {
                    xmin,
                    ymin,
                    xmax,
                    ymax,
                });
            }
        }
        parse_crs_hint(col, &mut meta);
    }
    Ok(meta)
}

/// Resolve the column's `crs` entry to an EPSG code where possible. Handles SRS
/// reference strings, PROJJSON objects (both numeric and string `id.code`), and
/// WKT strings.
fn parse_crs_hint(col_meta: &Value, out: &mut GeoMeta) {
    let Some(crs_v) = col_meta.get("crs") else {
        return;
    };

    if let Some(s) = crs_v.as_str() {
        match epsg_from_srs_reference(s) {
            Some(epsg) => out.epsg = Some(epsg),
            None => match epsg_from_wkt_lenient(s) {
                Some(epsg) => out.epsg = Some(epsg),
                None => out.wkt = Some(s.to_owned()),
            },
        }
        return;
    }

    if let Some(obj) = crs_v.as_object() {
        if let Some(wkt) = obj.get("wkt").and_then(|x| x.as_str()) {
            out.wkt = Some(wkt.to_owned());
            out.epsg = epsg_from_wkt_lenient(wkt);
            return;
        }
        if let Some(id) = obj.get("id") {
            let authority = id
                .get("authority")
                .and_then(|a| a.as_str())
                .unwrap_or_default();
            if authority.eq_ignore_ascii_case("EPSG") {
                out.epsg = id.get("code").and_then(|c| {
                    c.as_u64()
                        .and_then(|n| u32::try_from(n).ok())
                        .or_else(|| c.as_str().and_then(|s| s.trim().parse::<u32>().ok()))
                });
            }
        }
    }
}

/// `"EPSG:4326"` / `"urn:ogc:def:crs:EPSG::4326"` / `"OGC:CRS84"` -> EPSG code.
fn epsg_from_srs_reference(s: &str) -> Option<u32> {
    let t = s.trim();
    if t.eq_ignore_ascii_case("OGC:CRS84")
        || t.eq_ignore_ascii_case("urn:ogc:def:crs:OGC:1.3:CRS84")
    {
        return Some(4326);
    }
    let upper = t.to_ascii_uppercase();
    let code = upper.rsplit_once("EPSG:")?.1.trim_start_matches(':');
    code.parse().ok()
}

/// Pull the EPSG code from a **root-level** `AUTHORITY["EPSG","4326"]` (WKT1)
/// or `ID["EPSG",4326]` (WKT2) node only (bracket depth 1), ignoring nested
/// `UNIT`/`DATUM`/`AXIS` authority nodes such as `EPSG:9001`.
fn epsg_from_wkt_lenient(wkt: &str) -> Option<u32> {
    let bytes = wkt.as_bytes();
    let mut depth = 0usize;
    let mut in_quotes = false;
    let mut last_root_epsg: Option<u32> = None;
    let mut i = 0usize;

    while i < bytes.len() {
        let b = bytes[i];
        if in_quotes {
            if b == b'"' {
                in_quotes = false;
            }
            i += 1;
            continue;
        }
        if b == b'"' {
            in_quotes = true;
            i += 1;
            continue;
        }
        if b == b'[' {
            depth += 1;
            i += 1;
            continue;
        }
        if b == b']' {
            depth = depth.saturating_sub(1);
            i += 1;
            continue;
        }
        // Only inspect AUTHORITY[...] / ID[...] nodes that are direct children
        // of the root CRS node (bracket depth == 1). Compare raw byte slices so
        // multibyte UTF-8 characters at depth 1 never cause a char-boundary panic.
        if depth == 1 {
            let matched = if bytes
                .get(i..i + 10)
                .is_some_and(|p| p.eq_ignore_ascii_case(b"AUTHORITY["))
            {
                Some(10)
            } else if bytes
                .get(i..i + 3)
                .is_some_and(|p| p.eq_ignore_ascii_case(b"ID["))
                && (i == 0 || !bytes[i - 1].is_ascii_alphanumeric())
            {
                Some(3)
            } else {
                None
            };
            if let Some(prefix_len) = matched {
                let tail = &bytes[i + prefix_len..];
                if let Some(end) = tail.iter().position(|&c| c == b']') {
                    if let Ok(inner) = std::str::from_utf8(&tail[..end]) {
                        let mut parts = inner.split(',');
                        if let (Some(auth), Some(code)) = (parts.next(), parts.next()) {
                            if auth.trim().trim_matches('"').eq_ignore_ascii_case("EPSG") {
                                if let Ok(epsg) = code.trim().trim_matches('"').parse::<u32>() {
                                    last_root_epsg = Some(epsg);
                                }
                            }
                        }
                    }
                }
            }
        }
        i += 1;
    }

    last_root_epsg
}


#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn epsg_from_wkt_ignores_nested_unit_authority_and_reads_root_id() {
        // WKT1 with UNIT[..., AUTHORITY["EPSG","9001"]] and NO root authority:
        let no_root = r#"PROJCS["Custom",GEOGCS["WGS 84",DATUM["WGS_1984",AUTHORITY["EPSG","6326"]]],UNIT["metre",1,AUTHORITY["EPSG","9001"]]]"#;
        assert_eq!(epsg_from_wkt_lenient(no_root), None);

        // WKT1 with root EPSG:3857:
        let with_root = r#"PROJCS["WGS 84 / Pseudo-Mercator",UNIT["metre",1,AUTHORITY["EPSG","9001"]],AUTHORITY["EPSG","3857"]]"#;
        assert_eq!(epsg_from_wkt_lenient(with_root), Some(3857));

        // WKT2 with root ID["EPSG",4326]:
        let wkt2 = r#"GEOGCRS["WGS 84",CS[ellipsoidal,2],AXIS["lat",north,ANGLEUNIT["deg",0.017,ID["EPSG",9122]]],ID["EPSG",4326]]"#;
        assert_eq!(epsg_from_wkt_lenient(wkt2), Some(4326));

        // Multibyte UTF-8 characters outside quotes at depth 1 must not panic.
        let wkt_utf8 = "GEOGCRS[\"WGS 84\",\u{00A0}ID[\"EPSG\",4326]]";
        assert_eq!(epsg_from_wkt_lenient(wkt_utf8), Some(4326));
    }

    #[test]
    fn decimal_to_f64_handles_sign_extended_32_byte_decimal() {
        let mut raw = [0u8; 32];
        raw[31] = 123;
        let dec = Decimal::from_bytes(parquet::data_type::ByteArray::from(raw.to_vec()), 38, 2);
        assert!((decimal_to_f64(&dec) - 1.23).abs() < 1e-12);

        let mut neg = [0xFFu8; 32];
        neg[31] = (-123i8) as u8;
        let dec_neg = Decimal::from_bytes(parquet::data_type::ByteArray::from(neg.to_vec()), 38, 2);
        assert!((decimal_to_f64(&dec_neg) + 1.23).abs() < 1e-12);
    }

    #[test]
    fn formats_local_and_nanosecond_timestamps() {
        assert_eq!(
            format_timestamp_millis(1_704_067_200_000, false),
            "2024-01-01T00:00:00"
        );
        assert_eq!(
            format_timestamp_nanos(1_704_067_200_000_000_123, true),
            "2024-01-01T00:00:00.000000123Z"
        );
    }

    #[test]
    fn projjson_parses_both_numeric_and_string_epsg_codes() {
        let mut m1 = GeoMeta::default();
        parse_crs_hint(
            &serde_json::json!({ "crs": { "id": { "authority": "EPSG", "code": 4326 } } }),
            &mut m1,
        );
        assert_eq!(m1.epsg, Some(4326));

        let mut m2 = GeoMeta::default();
        parse_crs_hint(
            &serde_json::json!({ "crs": { "id": { "authority": "EPSG", "code": "32617" } } }),
            &mut m2,
        );
        assert_eq!(m2.epsg, Some(32617));
    }

    #[cfg(feature = "arrow")]
    #[test]
    fn decodes_nested_struct_date_timestamp_native_point_and_prunes_bbox_row_groups() {
        use std::sync::Arc;
        use arrow_array::{
            Date32Array, Float64Array, Int64Array, RecordBatch, StringArray, StructArray,
            TimestampMillisecondArray,
        };
        use arrow_schema::{
            DataType, Field as ArrowField, Schema as ArrowSchema, TimeUnit as ArrowTU,
        };
        use parquet::arrow::ArrowWriter;
        // Build a 2-row-group GeoParquet 1.1 file with:
        // - native point geometry struct {x, y}
        // - bbox covering struct {xmin, ymin, xmax, ymax}
        // - nested struct attribute `names { primary }` (like Overture Maps)
        // - Date32 and TimestampMillisecond columns
        let geom_fields = arrow_schema::Fields::from(vec![
            ArrowField::new("x", DataType::Float64, false),
            ArrowField::new("y", DataType::Float64, false),
        ]);
        let bbox_fields = arrow_schema::Fields::from(vec![
            ArrowField::new("xmin", DataType::Float64, false),
            ArrowField::new("ymin", DataType::Float64, false),
            ArrowField::new("xmax", DataType::Float64, false),
            ArrowField::new("ymax", DataType::Float64, false),
        ]);
        let names_fields = arrow_schema::Fields::from(vec![
            ArrowField::new("primary", DataType::Utf8, true),
        ]);

        let schema = Arc::new(ArrowSchema::new(vec![
            ArrowField::new("id", DataType::Int64, false),
            ArrowField::new("names", DataType::Struct(names_fields.clone()), true),
            ArrowField::new("day", DataType::Date32, true),
            ArrowField::new(
                "ts",
                DataType::Timestamp(ArrowTU::Millisecond, Some("UTC".into())),
                true,
            ),
            ArrowField::new("bbox", DataType::Struct(bbox_fields.clone()), true),
            ArrowField::new("geometry", DataType::Struct(geom_fields.clone()), true),
        ]));
        let geo_json = serde_json::json!({
            "version": "1.1.0",
            "primary_column": "geometry",
            "columns": {
                "geometry": {
                    "encoding": "point",
                    "geometry_types": ["Point"],
                    "crs": { "id": { "authority": "EPSG", "code": "4326" } },
                    "covering": {
                        "bbox": {
                            "xmin": ["bbox", "xmin"],
                            "ymin": ["bbox", "ymin"],
                            "xmax": ["bbox", "xmax"],
                            "ymax": ["bbox", "ymax"]
                        }
                    }
                }
            }
        })
        .to_string();
        let props = parquet::file::properties::WriterProperties::builder()
            .set_key_value_metadata(Some(vec![KeyValue::new("geo".to_string(), Some(geo_json))]))
            .build();

        let make_batch = |id: i64, name: &str, x: f64, y: f64| -> RecordBatch {
            let geom = StructArray::new(
                geom_fields.clone(),
                vec![
                    Arc::new(Float64Array::from(vec![x])),
                    Arc::new(Float64Array::from(vec![y])),
                ],
                None,
            );
            let bbox = StructArray::new(
                bbox_fields.clone(),
                vec![
                    Arc::new(Float64Array::from(vec![x])),
                    Arc::new(Float64Array::from(vec![y])),
                    Arc::new(Float64Array::from(vec![x])),
                    Arc::new(Float64Array::from(vec![y])),
                ],
                None,
            );
            let names = StructArray::new(
                names_fields.clone(),
                vec![Arc::new(StringArray::from(vec![Some(name)]))],
                None,
            );
            RecordBatch::try_new(
                schema.clone(),
                vec![
                    Arc::new(Int64Array::from(vec![id])),
                    Arc::new(names),
                    Arc::new(Date32Array::from(vec![Some(19723)])), // 2024-01-01
                    Arc::new(TimestampMillisecondArray::from(vec![Some(1_704_067_200_000)])
                        .with_timezone("UTC")), // 2024-01-01T00:00:00Z
                    Arc::new(bbox),
                    Arc::new(geom),
                ],
            )
            .unwrap()
        };

        let mut buf = Vec::new();
        let mut writer = ArrowWriter::try_new(&mut buf, schema.clone(), Some(props)).unwrap();
        writer.write(&make_batch(1, "West", -120.0, 35.0)).unwrap();
        writer.flush().unwrap();
        writer.write(&make_batch(2, "East", -75.0, 40.0)).unwrap();
        writer.close().unwrap();

        // Full read: top-level schema has 4 attributes (`id`, `names`, `day`, `ts`),
        // NOT leaked leaf names (`primary`, `x`, `y`).
        let full = from_bytes(&buf).unwrap();
        assert_eq!(full.crs_epsg(), Some(4326));
        assert_eq!(full.features.len(), 2);
        let col_names: Vec<&str> = full.schema.fields().iter().map(|f| f.name.as_str()).collect();
        assert_eq!(col_names, vec!["id", "names", "day", "ts"]);
        assert_eq!(
            full.features[0].get(&full.schema, "day").unwrap(),
            &FieldValue::Date("2024-01-01".to_string())
        );
        assert_eq!(
            full.features[0].get(&full.schema, "ts").unwrap(),
            &FieldValue::DateTime("2024-01-01T00:00:00Z".to_string())
        );
        assert_eq!(
            full.features[0].get(&full.schema, "names").unwrap(),
            &FieldValue::Text("{\"primary\":\"West\"}".to_string())
        );
        assert_eq!(
            full.features[0].geometry,
            Some(Geometry::point(-120.0, 35.0))
        );

        // Bbox-pruned read selecting only the East row group:
        let east = from_bytes_bbox(&buf, -80.0, 38.0, -70.0, 42.0).unwrap();
        assert_eq!(east.features.len(), 1);
        assert_eq!(
            east.features[0].get(&east.schema, "id").unwrap(),
            &FieldValue::Integer(2)
        );
    }
}
