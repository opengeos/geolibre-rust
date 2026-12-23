//! GeoLibre tool: read KML/KMZ Placemarks into point/line/polygon layers.
//!
//! Pure-Rust counterpart of ArcGIS Pro's *KML To Layer* (Conversion): parse a
//! `.kml` file (or a `.kmz`, which is just a zipped KML) and split its
//! `<Placemark>` geometry into up to three `wbvector` layers — points, lines,
//! and polygons — each attributed with the placemark's `name` and
//! `description`, plus a text column for each `<ExtendedData>` attribute
//! (`<Data name><value>` or `<SchemaData><SimpleData name>`), so attributes
//! written by `features_to_kml` read back.
//!
//! KML is a top-tier public GIS interchange format and is plain XML, so the work
//! (XML pull-parsing + zip unpacking for KMZ) is squarely in the pure-Rust/WASM
//! stack. Neither the repo nor the bundled whitebox-wasm suite reads KML.
//!
//! KML coordinates are always WGS84 and written `lon,lat[,alt]`, so output is
//! EPSG:4326 and the tool honours the KML axis order (longitude first).
//!
//! Geometry inside a `<MultiGeometry>` is flattened: each primitive becomes its
//! own feature carrying the parent placemark's attributes. `<Point>`,
//! `<LineString>`, and `<Polygon>` (with `<innerBoundaryIs>` holes) are read;
//! other overlays (GroundOverlay, Model, …) are ignored.

use std::collections::BTreeMap;
use std::io::Read;

use serde_json::{json, Value};
use wbcore::{
    LicenseTier, Tool, ToolArgs, ToolCategory, ToolContext, ToolError, ToolMetadata, ToolParamSpec,
    ToolRunResult,
};
use wbvector::{Coord, FieldDef, FieldType, FieldValue, Geometry, GeometryType, Layer};

use crate::vector_common::{parse_optional_str, write_or_store_layer};

/// Maximum uncompressed KML payload accepted from a KMZ archive (128 MiB).
const MAX_KML_BYTES: u64 = 128 * 1024 * 1024;

/// Most `<ExtendedData>` attribute columns made; names past this are skipped.
const MAX_EXTENDED_FIELDS: usize = 1024;

pub struct KmlToFeaturesTool;

impl Tool for KmlToFeaturesTool {
    fn metadata(&self) -> ToolMetadata {
        ToolMetadata {
            id: "kml_to_features",
            display_name: "KML To Features",
            summary: "Read .kml/.kmz Placemarks into point, line, and polygon layers with name/description attributes and a text column for each ExtendedData attribute.",
            category: ToolCategory::Conversion,
            license_tier: LicenseTier::Open,
            params: vec![
                ToolParamSpec {
                    name: "input",
                    description: "Path to a .kml file or a .kmz archive (a zipped KML).",
                    required: true,
                },
                ToolParamSpec {
                    name: "points_output",
                    description: "Optional output point vector path (driver from its extension). Written only if the KML has point placemarks.",
                    required: false,
                },
                ToolParamSpec {
                    name: "lines_output",
                    description: "Optional output line vector path (driver from its extension). Written only if the KML has line placemarks.",
                    required: false,
                },
                ToolParamSpec {
                    name: "polygons_output",
                    description: "Optional output polygon vector path (driver from its extension). Written only if the KML has polygon placemarks.",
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
        let points_output = parse_optional_str(args, "points_output")?;
        let lines_output = parse_optional_str(args, "lines_output")?;
        let polygons_output = parse_optional_str(args, "polygons_output")?;

        let kml = read_kml_text(input)?;
        let placemarks = parse_placemarks(&kml)?;
        ctx.progress
            .info(&format!("parsed {} placemark(s)", placemarks.len()));

        let (fields, skipped) = extended_field_names(&placemarks);
        if skipped > 0 {
            ctx.progress.info(&format!(
                "kept the first {MAX_EXTENDED_FIELDS} ExtendedData attribute names; {skipped} more were skipped"
            ));
        }

        let columns = column_names(&fields);

        // Build one layer per OGC geometry class the KML produced.
        let mut points = new_layer("kml_points", GeometryType::Point, &columns);
        let mut lines = new_layer("kml_lines", GeometryType::LineString, &columns);
        let mut polygons = new_layer("kml_polygons", GeometryType::Polygon, &columns);

        let column_of: std::collections::HashMap<&str, &str> = fields
            .iter()
            .map(String::as_str)
            .zip(columns.iter().map(String::as_str))
            .collect();
        for pm in &placemarks {
            let attrs = placemark_attrs(pm, &column_of);
            for geom in &pm.geoms {
                let layer = match geom.geom_type() {
                    GeometryType::Point => &mut points,
                    GeometryType::LineString => &mut lines,
                    GeometryType::Polygon => &mut polygons,
                    _ => continue,
                };
                layer
                    .add_feature(Some(geom.clone()), &attrs)
                    .map_err(|e| ToolError::Execution(format!("failed adding feature: {e}")))?;
            }
        }

        let point_count = points.len();
        let line_count = lines.len();
        let polygon_count = polygons.len();

        // Write each non-empty layer to its path (always, if a path was given) or
        // stash it in memory when the caller passed no path at all.
        let points_path = emit(points, points_output, point_count)?;
        let lines_path = emit(lines, lines_output, line_count)?;
        let polygons_path = emit(polygons, polygons_output, polygon_count)?;

        let mut outputs = BTreeMap::new();
        // "output" points at the first layer that materialised, for convenience.
        if let Some(p) = points_path
            .as_ref()
            .or(lines_path.as_ref())
            .or(polygons_path.as_ref())
        {
            outputs.insert("output".to_string(), json!(p));
        }
        if let Some(p) = points_path {
            outputs.insert("points_output".to_string(), json!(p));
        }
        if let Some(p) = lines_path {
            outputs.insert("lines_output".to_string(), json!(p));
        }
        if let Some(p) = polygons_path {
            outputs.insert("polygons_output".to_string(), json!(p));
        }
        outputs.insert("placemark_count".to_string(), json!(placemarks.len()));
        outputs.insert("point_count".to_string(), json!(point_count));
        outputs.insert("line_count".to_string(), json!(line_count));
        outputs.insert("polygon_count".to_string(), json!(polygon_count));
        Ok(ToolRunResult { outputs })
    }
}

/// Creates a WGS84 layer of the given geometry type with `name`, `description`
/// and the `<ExtendedData>` columns.
fn new_layer(name: &str, geom: GeometryType, extended: &[String]) -> Layer {
    let mut layer = Layer::new(name).with_geom_type(geom).with_crs_epsg(4326);
    layer.add_field(FieldDef::new("name", FieldType::Text));
    layer.add_field(FieldDef::new("description", FieldType::Text));
    for field in extended {
        layer.add_field(FieldDef::new(field, FieldType::Text));
    }
    layer
}

/// The `<ExtendedData>` attribute names in the order first seen, without
/// `name` and `description`, which fill those columns instead. Returns them and
/// how many more names were skipped past [`MAX_EXTENDED_FIELDS`].
fn extended_field_names(placemarks: &[Placemark]) -> (Vec<String>, usize) {
    let mut seen = std::collections::HashSet::new();
    let mut fields = Vec::new();
    let mut skipped = 0;
    for (key, _) in placemarks.iter().flat_map(|pm| &pm.extended) {
        if key == "name" || key == "description" || !seen.insert(key.as_str()) {
            continue;
        }
        if fields.len() < MAX_EXTENDED_FIELDS {
            fields.push(key.clone());
        } else {
            skipped += 1;
        }
    }
    (fields, skipped)
}

/// The output column for each `<ExtendedData>` attribute name. SQL-backed formats
/// compare column names without case, so a name that matches an earlier column
/// (`Name` after `name`) or GeoPackage's own `geom` and `fid` columns gets a
/// `_2`, `_3`, ... suffix; written as is, it makes a GeoPackage that can't be
/// opened, or in the case of `fid` one without the attribute.
fn column_names(fields: &[String]) -> Vec<String> {
    let mut used: std::collections::HashSet<String> = ["name", "description", "geom", "fid"]
        .into_iter()
        .map(String::from)
        .collect();
    // Names that need no suffix keep it that way, whatever order they come in.
    let keeps: Vec<bool> = fields
        .iter()
        .map(|f| used.insert(f.to_ascii_lowercase()))
        .collect();
    fields
        .iter()
        .zip(keeps)
        .map(|(field, keep)| {
            if keep {
                return field.clone();
            }
            (2..)
                .map(|n| format!("{field}_{n}"))
                .find(|c| used.insert(c.to_ascii_lowercase()))
                .expect("an unused suffix exists")
        })
        .collect()
}

/// One placemark's attribute values, keyed by output column. Its `<name>`/`<description>` elements win;
/// an ExtendedData `name`/`description` is used only when the element is empty.
fn placemark_attrs<'a>(
    pm: &'a Placemark,
    column_of: &std::collections::HashMap<&str, &'a str>,
) -> Vec<(&'a str, FieldValue)> {
    let mut name = pm.name.as_str();
    let mut description = pm.description.as_str();
    let mut attrs = Vec::new();
    for (key, value) in &pm.extended {
        match key.as_str() {
            "name" if pm.name.is_empty() => name = value,
            "description" if pm.description.is_empty() => description = value,
            "name" | "description" => {}
            k => {
                if let Some(column) = column_of.get(k) {
                    attrs.push((*column, FieldValue::Text(value.clone())));
                }
            }
        }
    }
    attrs.push(("name", FieldValue::Text(name.to_string())));
    attrs.push(("description", FieldValue::Text(description.to_string())));
    attrs
}

/// Writes `layer` when it has features (to `path`, or to memory when `path` is
/// `None`); returns the resulting path/handle, or `None` when the layer is empty.
fn emit(layer: Layer, path: Option<&str>, count: usize) -> Result<Option<String>, ToolError> {
    if count == 0 && path.is_none() {
        return Ok(None);
    }
    Ok(Some(write_or_store_layer(layer, path)?))
}

/// Reads the KML text from a `.kml` file, or the primary KML entry of a `.kmz`.
fn read_kml_text(path: &str) -> Result<String, ToolError> {
    if path.to_ascii_lowercase().ends_with(".kmz") {
        let file = std::fs::File::open(path)
            .map_err(|e| ToolError::Execution(format!("failed opening {path}: {e}")))?;
        let mut zip = zip::ZipArchive::new(file)
            .map_err(|e| ToolError::Execution(format!("failed reading KMZ archive: {e}")))?;
        // The OGC KMZ convention is a root `doc.kml`; prefer exact root
        // `doc.kml`, then a nested `*/doc.kml`, then the first `.kml` entry.
        let mut root_doc: Option<usize> = None;
        let mut nested_doc: Option<usize> = None;
        let mut first_kml: Option<usize> = None;
        for i in 0..zip.len() {
            let name = zip
                .by_index(i)
                .map_err(|e| ToolError::Execution(format!("failed reading KMZ entry: {e}")))?
                .name()
                .map_err(|e| ToolError::Execution(format!("failed reading KMZ entry name: {e}")))?
                .to_string();
            let lower = name.to_ascii_lowercase();
            if lower == "doc.kml" {
                root_doc = Some(i);
                break;
            } else if lower.ends_with("/doc.kml") {
                nested_doc.get_or_insert(i);
            } else if lower.ends_with(".kml") {
                first_kml.get_or_insert(i);
            }
        }
        let idx = root_doc.or(nested_doc).or(first_kml).ok_or_else(|| {
            ToolError::Execution("KMZ archive contains no .kml entry".to_string())
        })?;
        let entry = zip
            .by_index(idx)
            .map_err(|e| ToolError::Execution(format!("failed reading KMZ entry: {e}")))?;
        if entry.size() > MAX_KML_BYTES {
            return Err(ToolError::Execution(format!(
                "KMZ KML entry size ({} bytes) exceeds maximum allowed {MAX_KML_BYTES} bytes",
                entry.size()
            )));
        }
        let mut buf = Vec::new();
        entry
            .take(MAX_KML_BYTES.saturating_add(1))
            .read_to_end(&mut buf)
            .map_err(|e| ToolError::Execution(format!("failed reading KML from KMZ: {e}")))?;
        if buf.len() as u64 > MAX_KML_BYTES {
            return Err(ToolError::Execution(format!(
                "KMZ KML entry exceeds maximum allowed {MAX_KML_BYTES} bytes"
            )));
        }
        String::from_utf8(buf)
            .map_err(|e| ToolError::Execution(format!("failed decoding KML from KMZ: {e}")))
    } else {
        std::fs::read_to_string(path)
            .map_err(|e| ToolError::Execution(format!("failed reading {path}: {e}")))
    }
}

// ── KML parsing ──────────────────────────────────────────────────────────────

/// One parsed `<Placemark>`: its label, description, `<ExtendedData>`
/// attributes (in document order), and flattened geometry.
struct Placemark {
    name: String,
    description: String,
    extended: Vec<(String, String)>,
    geoms: Vec<Geometry>,
}

/// A geometry currently being assembled from nested KML elements.
enum GBuild {
    Point(Option<Coord>),
    Line(Vec<Coord>),
    Poly {
        exterior: Vec<Coord>,
        interiors: Vec<Vec<Coord>>,
        in_inner: bool,
    },
}

impl GBuild {
    /// Finalises the in-progress geometry, dropping degenerate shapes.
    fn finish(self) -> Option<Geometry> {
        match self {
            GBuild::Point(c) => c.map(Geometry::Point),
            GBuild::Line(v) if v.len() >= 2 => Some(Geometry::LineString(v)),
            GBuild::Poly {
                exterior,
                interiors,
                ..
            } if exterior.len() >= 3 => Some(Geometry::polygon(exterior, interiors)),
            _ => None,
        }
    }
}

/// Walks the KML with a streaming pull parser, returning every `<Placemark>`.
fn parse_placemarks(xml: &str) -> Result<Vec<Placemark>, ToolError> {
    use quick_xml::events::Event;
    use quick_xml::Reader;

    let mut reader = Reader::from_str(xml);
    let mut stack: Vec<Vec<u8>> = Vec::new();
    let mut text = String::new();
    let mut pm: Option<Placemark> = None;
    let mut geom: Option<GBuild> = None;
    let mut out: Vec<Placemark> = Vec::new();
    // The `name` of the `<Data>` or `<SimpleData>` being read, and a `<Data>`'s value.
    let mut data_name: Option<String> = None;
    let mut data_value = String::new();

    loop {
        let ev = reader
            .read_event()
            .map_err(|e| ToolError::Execution(format!("invalid KML XML: {e}")))?;
        match ev {
            Event::Eof => break,
            Event::Start(e) => {
                let local = e.local_name().as_ref().as_bytes().to_vec();
                match local.as_slice() {
                    b"Placemark" => {
                        pm = Some(Placemark {
                            name: String::new(),
                            description: String::new(),
                            extended: Vec::new(),
                            geoms: Vec::new(),
                        });
                        geom = None;
                    }
                    b"Point" if pm.is_some() => geom = Some(GBuild::Point(None)),
                    b"LineString" if pm.is_some() => geom = Some(GBuild::Line(Vec::new())),
                    b"Polygon" if pm.is_some() => {
                        geom = Some(GBuild::Poly {
                            exterior: Vec::new(),
                            interiors: Vec::new(),
                            in_inner: false,
                        })
                    }
                    b"innerBoundaryIs" => {
                        if let Some(GBuild::Poly { in_inner, .. }) = geom.as_mut() {
                            *in_inner = true;
                        }
                    }
                    b"Data" | b"SimpleData"
                        if pm.is_some() && is_attribute_parent(&local, stack.last()) =>
                    {
                        data_name = attribute_name(&e);
                        data_value.clear();
                    }
                    _ => {}
                }
                stack.push(local);
                text.clear();
            }
            Event::Text(e) => {
                // The reader hands entity references as separate GeneralRef
                // events, so text spans carry no escapes to expand here.
                text.push_str(&e);
            }
            Event::GeneralRef(e) => {
                // Resolve `&amp;`/`&lt;`/`&#48;` etc. into their character(s).
                if let Ok(Some(ch)) = e.resolve_char_ref() {
                    text.push(ch);
                } else if let Some(rep) = quick_xml::escape::resolve_predefined_entity(&e) {
                    text.push_str(rep);
                }
            }
            Event::CData(e) => {
                text.push_str(&e);
            }
            Event::Empty(e) => {
                // `<Data name="k"/>` or `<SimpleData name="k"/>`: an empty value.
                let local = e.local_name();
                let local = local.as_ref().as_bytes();
                if matches!(local, b"Data" | b"SimpleData")
                    && is_attribute_parent(local, stack.last())
                {
                    if let (Some(pm), Some(key)) = (pm.as_mut(), attribute_name(&e)) {
                        pm.extended.push((key, String::new()));
                    }
                }
            }
            Event::End(e) => {
                let local = e.local_name().as_ref().as_bytes().to_vec();
                stack.pop();
                let parent = stack.last().map(Vec::as_slice);
                match local.as_slice() {
                    b"coordinates" => {
                        let coords = parse_coords(&text);
                        match geom.as_mut() {
                            Some(GBuild::Point(p)) => *p = coords.into_iter().next(),
                            Some(GBuild::Line(v)) => *v = coords,
                            Some(GBuild::Poly {
                                exterior,
                                interiors,
                                in_inner,
                            }) => {
                                if *in_inner {
                                    if coords.len() >= 3 {
                                        interiors.push(coords);
                                    }
                                } else {
                                    *exterior = coords;
                                }
                            }
                            None => {}
                        }
                    }
                    b"name" if parent == Some(b"Placemark") => {
                        if let Some(pm) = pm.as_mut() {
                            pm.name = text.trim().to_string();
                        }
                    }
                    b"description" if parent == Some(b"Placemark") => {
                        if let Some(pm) = pm.as_mut() {
                            pm.description = text.trim().to_string();
                        }
                    }
                    b"innerBoundaryIs" => {
                        if let Some(GBuild::Poly { in_inner, .. }) = geom.as_mut() {
                            *in_inner = false;
                        }
                    }
                    b"value" if parent == Some(b"Data") => {
                        data_value = text.clone();
                    }
                    b"Data" | b"SimpleData" => {
                        let value = if local.as_slice() == b"Data" {
                            std::mem::take(&mut data_value)
                        } else {
                            text.clone()
                        };
                        if let (Some(pm), Some(key)) = (pm.as_mut(), data_name.take()) {
                            pm.extended.push((key, value));
                        }
                    }
                    b"Point" | b"LineString" | b"Polygon" => {
                        if let (Some(pm), Some(g)) = (pm.as_mut(), geom.take()) {
                            if let Some(finished) = g.finish() {
                                pm.geoms.push(finished);
                            }
                        }
                    }
                    b"Placemark" => {
                        if let Some(done) = pm.take() {
                            out.push(done);
                        }
                        geom = None;
                    }
                    _ => {}
                }
                text.clear();
            }
            _ => {}
        }
    }
    Ok(out)
}

/// The `name` attribute of a `<Data>` or `<SimpleData>`, kept as written, unless
/// it's blank.
fn attribute_name(e: &quick_xml::events::BytesStart) -> Option<String> {
    e.attributes()
        .flatten()
        .find(|a| a.key.local_name().as_ref().as_bytes() == b"name")
        .and_then(|a| a.normalized_value(quick_xml::XmlVersion::default()).ok())
        .map(|v| v.into_owned())
        .filter(|v| !v.trim().is_empty())
}

/// Whether a `<Data>` or `<SimpleData>` sits where KML puts attributes: `<Data>`
/// under `<ExtendedData>`, `<SimpleData>` under `<SchemaData>` or `<ExtendedData>`.
fn is_attribute_parent(element: &[u8], parent: Option<&Vec<u8>>) -> bool {
    match (element, parent.map(Vec::as_slice)) {
        (b"Data", Some(b"ExtendedData")) => true,
        (b"SimpleData", Some(b"SchemaData" | b"ExtendedData")) => true,
        _ => false,
    }
}

/// Parses a KML `<coordinates>` string: whitespace-separated `lon,lat[,alt]`
/// tuples (longitude first, per the KML spec).
fn parse_coords(s: &str) -> Vec<Coord> {
    s.split_whitespace()
        .filter_map(|tok| {
            let mut it = tok.split(',');
            let lon: f64 = it.next()?.trim().parse().ok()?;
            let lat: f64 = it.next()?.trim().parse().ok()?;
            if !lon.is_finite() || !lat.is_finite() {
                return None;
            }
            let alt = it
                .next()
                .and_then(|a| a.trim().parse::<f64>().ok())
                .filter(|z| z.is_finite());
            Some(match alt {
                Some(z) => Coord::xyz(lon, lat, z),
                None => Coord::xy(lon, lat),
            })
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use wbcore::{AllowAllCapabilities, ProgressSink};
    use wbvector::Layer as VLayer;

    struct NullProgress;
    impl ProgressSink for NullProgress {}

    fn ctx() -> ToolContext<'static> {
        ToolContext {
            progress: &NullProgress,
            capabilities: &AllowAllCapabilities,
        }
    }

    const SAMPLE: &str = r#"<?xml version="1.0" encoding="UTF-8"?>
<kml xmlns="http://www.opengis.net/kml/2.2">
  <Document>
    <name>Doc name (ignored)</name>
    <Placemark>
      <name>Alpha</name>
      <description>a point</description>
      <Point><coordinates>-74.0,40.0,12</coordinates></Point>
    </Placemark>
    <Placemark>
      <name>Beta &amp; Co</name>
      <LineString><coordinates>-74.0,40.0 -73.9,40.1 -73.8,40.2</coordinates></LineString>
    </Placemark>
    <Placemark>
      <name>Gamma</name>
      <description><![CDATA[<b>rich</b>]]></description>
      <Polygon>
        <outerBoundaryIs><LinearRing><coordinates>
          -74.0,40.0 -73.9,40.0 -73.9,40.1 -74.0,40.1 -74.0,40.0
        </coordinates></LinearRing></outerBoundaryIs>
        <innerBoundaryIs><LinearRing><coordinates>
          -73.97,40.02 -73.93,40.02 -73.93,40.06 -73.97,40.06 -73.97,40.02
        </coordinates></LinearRing></innerBoundaryIs>
      </Polygon>
    </Placemark>
  </Document>
</kml>"#;

    fn write_tmp(name: &str, body: &str) -> std::path::PathBuf {
        use std::sync::atomic::{AtomicU64, Ordering};
        static SEQ: AtomicU64 = AtomicU64::new(0);
        let n = SEQ.fetch_add(1, Ordering::Relaxed);
        let dir = std::env::temp_dir().join(format!("kml_test_{}_{n}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let path = dir.join(name);
        std::fs::write(&path, body).unwrap();
        path
    }

    fn run(args: serde_json::Value) -> ToolRunResult {
        let args: ToolArgs = serde_json::from_value(args).unwrap();
        KmlToFeaturesTool.run(&args, &ctx()).unwrap()
    }

    fn load(path: &str) -> VLayer {
        crate::vector_common::load_input_layer(path).unwrap()
    }

    #[test]
    fn reads_extended_data_and_simple_data_as_fields() {
        let kml = r##"<kml xmlns="http://www.opengis.net/kml/2.2"><Document>
          <ExtendedData><Data name="doc_only"><value>not a column</value></Data></ExtendedData>
          <Placemark><name>A</name>
            <ExtendedData>
              <Data name="pop"><displayName>Population</displayName><value>120</value></Data>
              <Data name="kind"><value>town</value></Data>
            </ExtendedData>
            <Point><coordinates>1,2</coordinates></Point></Placemark>
          <Placemark><name>B</name>
            <ExtendedData><SchemaData schemaUrl="#s">
              <SimpleData name="kind">city</SimpleData>
              <SimpleData name="code">X &amp; Y</SimpleData>
            </SchemaData></ExtendedData>
            <Point><coordinates>3,4</coordinates></Point></Placemark>
        </Document></kml>"##;
        let path = write_tmp("ext.kml", kml);
        let out = run(json!({ "input": path.to_str().unwrap() }));
        let pts = load(out.outputs["points_output"].as_str().unwrap());
        let names: Vec<&str> = pts
            .schema
            .fields()
            .iter()
            .map(|f| f.name.as_str())
            .collect();
        assert_eq!(names, ["name", "description", "pop", "kind", "code"]);
        let (a, b) = (&pts.features[0], &pts.features[1]);
        assert_eq!(
            a.get(&pts.schema, "pop").unwrap(),
            &FieldValue::Text("120".into())
        );
        assert_eq!(
            a.get(&pts.schema, "kind").unwrap(),
            &FieldValue::Text("town".into())
        );
        assert_eq!(a.get(&pts.schema, "code").unwrap(), &FieldValue::Null);
        assert_eq!(b.get(&pts.schema, "pop").unwrap(), &FieldValue::Null);
        assert_eq!(
            b.get(&pts.schema, "kind").unwrap(),
            &FieldValue::Text("city".into())
        );
        assert_eq!(
            b.get(&pts.schema, "code").unwrap(),
            &FieldValue::Text("X & Y".into())
        );
    }

    #[test]
    fn attribute_values_and_names_keep_their_spaces() {
        let kml = r#"<kml><Document><Placemark><name>P</name><ExtendedData>
            <Data name="code"><value>  padded </value></Data>
            <Data name=" code"><value>other</value></Data>
            <SchemaData><SimpleData name="note"> spaced</SimpleData></SchemaData>
            </ExtendedData><Point><coordinates>1,2</coordinates></Point></Placemark>
            </Document></kml>"#;
        let pms = parse_placemarks(kml).unwrap();
        assert_eq!(
            pms[0].extended,
            [
                ("code".to_string(), "  padded ".to_string()),
                (" code".to_string(), "other".to_string()),
                ("note".to_string(), " spaced".to_string()),
            ]
        );
        let (fields, _) = extended_field_names(&pms);
        assert_eq!(fields, ["code", " code", "note"]);
    }

    #[test]
    fn data_outside_extended_data_is_ignored() {
        let kml = r#"<kml><Document><Placemark><name>P</name>
            <Data name="stray"><value>1</value></Data>
            <Other><SimpleData name="stray2">2</SimpleData></Other>
            <ExtendedData><Data name="kept"><value>3</value></Data>
              <SimpleData name="direct">4</SimpleData></ExtendedData>
            <Point><coordinates>1,2</coordinates></Point></Placemark></Document></kml>"#;
        let pms = parse_placemarks(kml).unwrap();
        let keys: Vec<&str> = pms[0].extended.iter().map(|(k, _)| k.as_str()).collect();
        assert_eq!(keys, ["kept", "direct"]);
    }

    #[test]
    fn an_empty_attribute_is_kept_and_columns_stop_at_the_cap() {
        let mut data = String::from(r#"<SimpleData name="empty"/>"#);
        for i in 0..MAX_EXTENDED_FIELDS + 5 {
            data.push_str(&format!(r#"<SimpleData name="f{i}">{i}</SimpleData>"#));
        }
        let kml = format!(
            "<kml><Document><Placemark><name>P</name><ExtendedData><SchemaData>{data}\
             </SchemaData></ExtendedData><Point><coordinates>1,2</coordinates></Point>\
             </Placemark></Document></kml>"
        );
        let pms = parse_placemarks(&kml).unwrap();
        assert_eq!(pms[0].extended[0], ("empty".to_string(), String::new()));
        let (fields, skipped) = extended_field_names(&pms);
        assert_eq!(fields.len(), MAX_EXTENDED_FIELDS);
        assert_eq!(skipped, 6);
        assert_eq!(fields[0], "empty");
    }

    #[test]
    fn attribute_names_that_differ_only_in_case_get_separate_columns() {
        let kml = r#"<kml><Document><Placemark><name>P</name><ExtendedData>
            <Data name="Name"><value>Alpha</value></Data>
            <Data name="POP"><value>1</value></Data>
            <Data name="pop"><value>2</value></Data>
            <Data name="pop_2"><value>3</value></Data>
            <Data name="geom"><value>g</value></Data>
            <Data name="FID"><value>7</value></Data>
            <Data name="fid_2"><value>8</value></Data>
            </ExtendedData><Point><coordinates>1,2</coordinates></Point></Placemark>
            </Document></kml>"#;
        let path = write_tmp("case.kml", kml);
        let out = run(json!({ "input": path.to_str().unwrap() }));
        let pts = load(out.outputs["points_output"].as_str().unwrap());
        let got: Vec<(&str, &FieldValue)> = pts
            .schema
            .fields()
            .iter()
            .map(|f| f.name.as_str())
            .zip(&pts.features[0].attributes)
            .collect();
        let text = |s: &str| FieldValue::Text(s.into());
        assert_eq!(
            got,
            [
                ("name", &text("P")),
                ("description", &text("")),
                ("Name_2", &text("Alpha")),
                ("POP", &text("1")),
                ("pop_3", &text("2")),
                ("pop_2", &text("3")),
                ("geom_2", &text("g")),
                ("FID_3", &text("7")),
                ("fid_2", &text("8")),
            ]
        );
    }

    #[test]
    fn the_last_value_of_a_repeated_attribute_wins() {
        let kml = r#"<kml><Document><Placemark><name>P</name><ExtendedData>
            <Data name="a"><value>1</value></Data>
            <SchemaData><SimpleData name="a">2</SimpleData></SchemaData>
            </ExtendedData><Point><coordinates>1,2</coordinates></Point></Placemark>
            </Document></kml>"#;
        let path = write_tmp("repeat.kml", kml);
        let out = run(json!({ "input": path.to_str().unwrap() }));
        let pts = load(out.outputs["points_output"].as_str().unwrap());
        assert_eq!(pts.schema.fields().len(), 3);
        assert_eq!(
            pts.features[0].get(&pts.schema, "a").unwrap(),
            &FieldValue::Text("2".into())
        );
    }

    #[test]
    fn a_name_element_wins_over_a_name_attribute() {
        let kml = r#"<kml><Document>
          <Placemark><name>Element</name>
            <ExtendedData><Data name="name"><value>Data</value></Data>
              <Data name="description"><value>from data</value></Data></ExtendedData>
            <Point><coordinates>1,2</coordinates></Point></Placemark>
        </Document></kml>"#;
        let path = write_tmp("names.kml", kml);
        let out = run(json!({ "input": path.to_str().unwrap() }));
        let pts = load(out.outputs["points_output"].as_str().unwrap());
        assert_eq!(
            pts.schema.fields().len(),
            2,
            "name/description aren't added twice"
        );
        let f = &pts.features[0];
        assert_eq!(
            f.get(&pts.schema, "name").unwrap(),
            &FieldValue::Text("Element".into())
        );
        assert_eq!(
            f.get(&pts.schema, "description").unwrap(),
            &FieldValue::Text("from data".into())
        );
    }

    #[test]
    fn attributes_written_by_features_to_kml_read_back() {
        let mut l = Layer::new("sites")
            .with_geom_type(GeometryType::Point)
            .with_crs_epsg(4326);
        l.add_field(FieldDef::new("name", FieldType::Text));
        l.add_field(FieldDef::new("id", FieldType::Integer));
        l.add_field(FieldDef::new("label", FieldType::Text));
        l.add_feature(
            Some(Geometry::point(-122.5, 37.7)),
            &[
                ("name", "Ferry".into()),
                ("id", FieldValue::Integer(7)),
                ("label", "Dock & Pier".into()),
            ],
        )
        .unwrap();
        let id = wbvector::memory_store::put_vector(l);
        let input = wbvector::memory_store::make_vector_memory_path(&id);
        let kml = write_tmp("rt.kml", "");
        let args: ToolArgs =
            serde_json::from_value(json!({ "input": input, "output": kml.to_str().unwrap() }))
                .unwrap();
        crate::features_to_kml::FeaturesToKmlTool
            .run(&args, &ctx())
            .unwrap();

        let out = run(json!({ "input": kml.to_str().unwrap() }));
        let pts = load(out.outputs["points_output"].as_str().unwrap());
        let f = &pts.features[0];
        assert_eq!(
            f.get(&pts.schema, "name").unwrap(),
            &FieldValue::Text("Ferry".into())
        );
        assert_eq!(
            f.get(&pts.schema, "id").unwrap(),
            &FieldValue::Text("7".into())
        );
        assert_eq!(
            f.get(&pts.schema, "label").unwrap(),
            &FieldValue::Text("Dock & Pier".into())
        );
    }

    #[test]
    fn splits_placemarks_by_geometry_type() {
        let kml = write_tmp("s.kml", SAMPLE);
        let out = run(json!({ "input": kml.to_str().unwrap() }));
        assert_eq!(out.outputs["placemark_count"], json!(3));
        assert_eq!(out.outputs["point_count"], json!(1));
        assert_eq!(out.outputs["line_count"], json!(1));
        assert_eq!(out.outputs["polygon_count"], json!(1));
    }

    #[test]
    fn parses_coordinates_lon_lat_order() {
        let kml = write_tmp("s.kml", SAMPLE);
        let out = run(json!({ "input": kml.to_str().unwrap() }));
        let pts = load(out.outputs["points_output"].as_str().unwrap());
        let f = &pts.features[0];
        // KML is lon,lat[,alt]; x must be the longitude (-74), y the latitude (40).
        if let Some(Geometry::Point(c)) = &f.geometry {
            assert!((c.x - (-74.0)).abs() < 1e-9, "x should be longitude");
            assert!((c.y - 40.0).abs() < 1e-9, "y should be latitude");
            assert_eq!(c.z, Some(12.0), "altitude preserved");
        } else {
            panic!("expected a Point");
        }
        assert_eq!(
            f.get(&pts.schema, "name").unwrap(),
            &FieldValue::Text("Alpha".into())
        );
    }

    #[test]
    fn unescapes_name_and_reads_cdata_description() {
        let kml = write_tmp("s.kml", SAMPLE);
        let out = run(json!({ "input": kml.to_str().unwrap() }));
        let lines = load(out.outputs["lines_output"].as_str().unwrap());
        assert_eq!(
            lines.features[0].get(&lines.schema, "name").unwrap(),
            &FieldValue::Text("Beta & Co".into())
        );
        let polys = load(out.outputs["polygons_output"].as_str().unwrap());
        assert_eq!(
            polys.features[0].get(&polys.schema, "description").unwrap(),
            &FieldValue::Text("<b>rich</b>".into())
        );
    }

    #[test]
    fn polygon_keeps_hole() {
        let kml = write_tmp("s.kml", SAMPLE);
        let out = run(json!({ "input": kml.to_str().unwrap() }));
        let polys = load(out.outputs["polygons_output"].as_str().unwrap());
        if let Some(Geometry::Polygon { interiors, .. }) = &polys.features[0].geometry {
            assert_eq!(interiors.len(), 1, "the inner boundary should be a hole");
        } else {
            panic!("expected a Polygon");
        }
    }

    #[test]
    fn line_vertices_ordered_and_counted() {
        let kml = write_tmp("s.kml", SAMPLE);
        let out = run(json!({ "input": kml.to_str().unwrap() }));
        let lines = load(out.outputs["lines_output"].as_str().unwrap());
        if let Some(Geometry::LineString(cs)) = &lines.features[0].geometry {
            assert_eq!(cs.len(), 3);
            assert!((cs[2].x - (-73.8)).abs() < 1e-9);
        } else {
            panic!("expected a LineString");
        }
    }

    #[test]
    fn rejects_missing_input() {
        let tool = KmlToFeaturesTool;
        let bad = |v: serde_json::Value| {
            let args: ToolArgs = serde_json::from_value(v).unwrap();
            tool.validate(&args)
        };
        assert!(bad(json!({})).is_err());
        assert!(bad(json!({ "input": "" })).is_err());
        assert!(bad(json!({ "input": "/some/file.kml" })).is_ok());
    }

    #[test]
    fn kmz_prefers_root_doc_kml_over_nested() {
        use std::io::Write;
        let dir = std::env::temp_dir().join(format!("kmz_root_pref_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let path = dir.join("nested_first.kmz");
        {
            let file = std::fs::File::create(&path).unwrap();
            let mut zw = zip::ZipWriter::new(file);
            let opts = zip::write::SimpleFileOptions::default();
            zw.start_file("sub/doc.kml", opts).unwrap();
            zw.write_all(b"<kml><Document><Placemark><name>Nested</name><Point><coordinates>1,2</coordinates></Point></Placemark></Document></kml>").unwrap();
            zw.start_file("doc.kml", opts).unwrap();
            zw.write_all(b"<kml><Document><Placemark><name>Root</name><Point><coordinates>3,4</coordinates></Point></Placemark></Document></kml>").unwrap();
            zw.finish().unwrap();
        }
        let text = read_kml_text(path.to_str().unwrap()).unwrap();
        let pms = parse_placemarks(&text).unwrap();
        assert_eq!(pms.len(), 1);
        assert_eq!(pms[0].name, "Root");
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn kmz_rejects_oversized_entry() {
        use std::io::Write;
        let dir = std::env::temp_dir().join(format!("kmz_cap_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let path = dir.join("oversized.kmz");
        {
            let file = std::fs::File::create(&path).unwrap();
            let mut zw = zip::ZipWriter::new(file);
            let opts = zip::write::SimpleFileOptions::default()
                .compression_method(zip::CompressionMethod::Deflated)
                .compression_level(Some(1));
            zw.start_file("doc.kml", opts).unwrap();
            // Write 128 MiB + 1024 bytes of spaces (compresses tightly).
            let chunk = vec![b' '; 1024 * 1024];
            for _ in 0..128 {
                zw.write_all(&chunk).unwrap();
            }
            zw.write_all(&[b' '; 1024]).unwrap();
            zw.finish().unwrap();
        }
        match read_kml_text(path.to_str().unwrap()) {
            Err(err) => assert!(format!("{err}").contains("exceeds maximum"), "{err}"),
            Ok(s) => panic!("expected oversized KMZ to fail, got {} bytes", s.len()),
        }
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn parse_coords_rejects_non_finite_lon_lat_and_drops_non_finite_alt() {
        let coords = parse_coords("NaN,40.0 inf,40.0 -74.0,NaN -74.0,40.0,inf -73.0,41.0,5.0");
        assert_eq!(coords.len(), 2);
        assert!((coords[0].x - (-74.0)).abs() < 1e-9);
        assert!((coords[0].y - 40.0).abs() < 1e-9);
        assert_eq!(coords[0].z, None);
        assert_eq!(coords[1].z, Some(5.0));
    }

    #[test]
    fn polygon_filters_degenerate_inner_holes() {
        let kml = r#"<kml><Document><Placemark><name>P</name><Polygon>
            <outerBoundaryIs><LinearRing><coordinates>0,0 4,0 4,4 0,4 0,0</coordinates></LinearRing></outerBoundaryIs>
            <innerBoundaryIs><LinearRing><coordinates>1,1 2,2</coordinates></LinearRing></innerBoundaryIs>
            <innerBoundaryIs><LinearRing><coordinates>1,1 2,1 2,2 1,2 1,1</coordinates></LinearRing></innerBoundaryIs>
        </Polygon></Placemark></Document></kml>"#;
        let pms = parse_placemarks(kml).unwrap();
        assert_eq!(pms.len(), 1);
        if let Geometry::Polygon { interiors, .. } = &pms[0].geoms[0] {
            assert_eq!(
                interiors.len(),
                1,
                "degenerate 2-vertex hole must be filtered"
            );
        } else {
            panic!("expected Polygon");
        }
    }
}
