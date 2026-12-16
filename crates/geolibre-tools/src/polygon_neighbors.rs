//! GeoLibre tool: polygon adjacency (contiguity) table with shared borders.
//!
//! Pure-Rust counterpart of ArcGIS Pro's *Polygon Neighbors* (Analysis). The
//! bundled suite tests topology rules but never exports adjacency as data.
//! Contiguity tables feed spatial-weights construction, redistricting QA, and
//! region-merge heuristics — and the shared-edge machinery already exists inside
//! `eliminate_polygons` / `simplify_shared_edges`; this exposes it as a table.
//!
//! Every polygon boundary is decomposed into segments indexed in an R-tree.
//! Collinear overlapping segments between two features accumulate shared border
//! length (including T-junctions where one side carries an extra intermediate
//! vertex), and boundary touch points contribute to their distinct node count.
//! The result is one row per neighbouring pair (`src_id, nbr_id, length,
//! node_count`) where `length > 0` marks edge (rook) neighbours and
//! `length == 0, node_count > 0` marks node-only (corner) neighbours.
//! `both_sides` emits each pair once or in both directions (ArcGIS-compatible).
//! Output is a geometry-less attribute table (or a CSV when the path ends in
//! `.csv`).

use std::collections::BTreeMap;

use serde_json::{json, Value};
use wbcore::{
    LicenseTier, Tool, ToolArgs, ToolCategory, ToolContext, ToolError, ToolMetadata, ToolParamSpec,
    ToolRunResult,
};
use wbvector::{Feature, FieldDef, FieldType, FieldValue, Layer};

use crate::common::write_text_output;
use crate::polygon_adjacency::compute_polygon_neighbors;
use crate::vector_common::{load_input_layer, parse_optional_str, write_or_store_layer};

pub struct PolygonNeighborsTool;

impl Tool for PolygonNeighborsTool {
    fn metadata(&self) -> ToolMetadata {
        ToolMetadata {
            id: "polygon_neighbors",
            display_name: "Polygon Neighbors",
            summary: "Build a polygon adjacency (contiguity) table: neighbouring pairs with the length of their shared border and a count of point-touches, like ArcGIS Polygon Neighbors.",
            category: ToolCategory::Vector,
            license_tier: LicenseTier::Open,
            params: vec![
                ToolParamSpec {
                    name: "input",
                    description: "Input polygon vector layer.",
                    required: true,
                },
                ToolParamSpec {
                    name: "output",
                    description: "Output table path — a CSV (extension .csv) or a geometry-less vector table. If omitted, stored in memory.",
                    required: false,
                },
                ToolParamSpec {
                    name: "id_field",
                    description: "Field identifying each polygon in the table. Default: the feature index.",
                    required: false,
                },
                ToolParamSpec {
                    name: "both_sides",
                    description: "Emit each neighbour pair twice (src→nbr and nbr→src). Default false (once per pair).",
                    required: false,
                },
                ToolParamSpec {
                    name: "snap_tolerance",
                    description: "Distance tolerance (CRS units) for matching near-coincident borders and vertices. Default 0 (automatic scale-aware epsilon).",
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
        parse_params(args)?;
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
        let output = parse_optional_str(args, "output")?;
        let prm = parse_params(args)?;

        let layer = load_input_layer(input)?;
        let id_idx = match &prm.id_field {
            Some(f) => Some(
                layer
                    .schema
                    .field_index(f)
                    .ok_or_else(|| ToolError::Validation(format!("id_field '{f}' not found")))?,
            ),
            None => None,
        };

        let ids: Vec<String> = layer
            .features
            .iter()
            .enumerate()
            .map(|(fidx, feature)| match id_idx {
                Some(i) => field_key(&feature.attributes[i]),
                None => fidx.to_string(),
            })
            .collect();

        let (poly_count, pairs) = compute_polygon_neighbors(&layer.features, prm.snap_tolerance);

        ctx.progress.info(&format!(
            "{poly_count} polygon(s); {} neighbour pair(s)",
            pairs.len()
        ));

        // Emit the adjacency table.
        let mut table = Layer::new("polygon_neighbors");
        table.add_field(FieldDef::new("src_id", FieldType::Text));
        table.add_field(FieldDef::new("nbr_id", FieldType::Text));
        table.add_field(FieldDef::new("length", FieldType::Float));
        table.add_field(FieldDef::new("node_count", FieldType::Integer));

        let mut csv = String::from("src_id,nbr_id,length,node_count\n");
        let mut rows = 0usize;
        let mut edge_neighbors = 0usize;
        let push_row =
            |src: &str, nbr: &str, len: f64, nodes: i64, table: &mut Layer, csv: &mut String| {
                table.push(Feature {
                    fid: 0,
                    geometry: None,
                    attributes: vec![
                        FieldValue::Text(src.to_string()),
                        FieldValue::Text(nbr.to_string()),
                        FieldValue::Float(len),
                        FieldValue::Integer(nodes),
                    ],
                });
                csv.push_str(&format!("{src},{nbr},{len},{nodes}\n"));
            };

        for ((a, b), stats) in &pairs {
            let nodes = stats.node_count as i64;
            if stats.length > 0.0 {
                edge_neighbors += 1;
            }
            push_row(
                &ids[*a],
                &ids[*b],
                stats.length,
                nodes,
                &mut table,
                &mut csv,
            );
            rows += 1;
            if prm.both_sides {
                push_row(
                    &ids[*b],
                    &ids[*a],
                    stats.length,
                    nodes,
                    &mut table,
                    &mut csv,
                );
                rows += 1;
            }
        }

        // ── Write (CSV if the path ends in .csv, else a table layer) ──────────
        let out_path = match output {
            Some(path) if path.to_ascii_lowercase().ends_with(".csv") => {
                write_text_output(&csv, path)?;
                path.to_string()
            }
            other => write_or_store_layer(table, other)?,
        };

        let mut outputs = BTreeMap::new();
        outputs.insert("output".to_string(), json!(out_path));
        outputs.insert("polygon_count".to_string(), json!(poly_count));
        outputs.insert("pair_count".to_string(), json!(pairs.len()));
        outputs.insert("edge_neighbor_pairs".to_string(), json!(edge_neighbors));
        outputs.insert("row_count".to_string(), json!(rows));
        Ok(ToolRunResult { outputs })
    }
}

fn field_key(fv: &FieldValue) -> String {
    if let Some(i) = fv.as_i64() {
        i.to_string()
    } else if let Some(f) = fv.as_f64() {
        format!("{f}")
    } else {
        fv.as_str().unwrap_or("").to_string()
    }
}

// ── Parameters ────────────────────────────────────────────────────────────────

struct Params {
    id_field: Option<String>,
    both_sides: bool,
    snap_tolerance: f64,
}

fn parse_params(args: &ToolArgs) -> Result<Params, ToolError> {
    let id_field = parse_optional_str(args, "id_field")?.map(str::to_string);
    let both_sides = parse_optional_bool(args, "both_sides")?.unwrap_or(false);
    let snap_tolerance = match args.get("snap_tolerance") {
        None | Some(Value::Null) => 0.0,
        Some(Value::Number(n)) => n.as_f64().unwrap_or(0.0),
        Some(Value::String(s)) if s.trim().is_empty() => 0.0,
        Some(Value::String(s)) => s
            .trim()
            .parse::<f64>()
            .map_err(|_| ToolError::Validation("'snap_tolerance' must be a number".into()))?,
        Some(_) => {
            return Err(ToolError::Validation(
                "'snap_tolerance' must be a number".into(),
            ))
        }
    };
    if !(snap_tolerance >= 0.0 && snap_tolerance.is_finite()) {
        return Err(ToolError::Validation(
            "'snap_tolerance' must be a non-negative number".to_string(),
        ));
    }
    Ok(Params {
        id_field,
        both_sides,
        snap_tolerance,
    })
}

fn parse_optional_bool(args: &ToolArgs, key: &str) -> Result<Option<bool>, ToolError> {
    match args.get(key) {
        None | Some(Value::Null) => Ok(None),
        Some(Value::Bool(b)) => Ok(Some(*b)),
        Some(Value::String(s)) => match s.trim().to_ascii_lowercase().as_str() {
            "" => Ok(None),
            "true" | "1" | "yes" => Ok(Some(true)),
            "false" | "0" | "no" => Ok(Some(false)),
            _ => Err(ToolError::Validation(format!(
                "parameter '{key}' must be a boolean"
            ))),
        },
        Some(_) => Err(ToolError::Validation(format!(
            "parameter '{key}' must be a boolean"
        ))),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use wbcore::{AllowAllCapabilities, ProgressSink};
    use wbvector::{memory_store, Coord, Geometry, GeometryType};

    struct NullProgress;
    impl ProgressSink for NullProgress {}

    fn ctx() -> ToolContext<'static> {
        ToolContext {
            progress: &NullProgress,
            capabilities: &AllowAllCapabilities,
        }
    }

    fn square(x0: f64, y0: f64, s: f64) -> Geometry {
        Geometry::polygon(
            vec![
                Coord::xy(x0, y0),
                Coord::xy(x0 + s, y0),
                Coord::xy(x0 + s, y0 + s),
                Coord::xy(x0, y0 + s),
            ],
            vec![],
        )
    }

    fn layer_of(named: &[(&str, Geometry)]) -> String {
        let mut l = Layer::new("polys")
            .with_geom_type(GeometryType::Polygon)
            .with_crs_epsg(3857);
        l.add_field(FieldDef::new("name", FieldType::Text));
        for (n, g) in named {
            l.add_feature(Some(g.clone()), &[("name", (*n).into())])
                .unwrap();
        }
        let id = memory_store::put_vector(l);
        memory_store::make_vector_memory_path(&id)
    }

    fn run(args: serde_json::Value) -> (ToolRunResult, Layer) {
        let args: ToolArgs = serde_json::from_value(args).unwrap();
        let out = PolygonNeighborsTool.run(&args, &ctx()).unwrap();
        let table = load_input_layer(out.outputs["output"].as_str().unwrap()).unwrap();
        (out, table)
    }

    fn rows(table: &Layer) -> Vec<(String, String, f64, i64)> {
        let si = table.schema.field_index("src_id").unwrap();
        let ni = table.schema.field_index("nbr_id").unwrap();
        let li = table.schema.field_index("length").unwrap();
        let ci = table.schema.field_index("node_count").unwrap();
        table
            .iter()
            .map(|f| {
                (
                    f.attributes[si].as_str().unwrap().to_string(),
                    f.attributes[ni].as_str().unwrap().to_string(),
                    f.attributes[li].as_f64().unwrap(),
                    f.attributes[ci].as_i64().unwrap(),
                )
            })
            .collect()
    }

    /// Two squares sharing a full edge -> one pair with that border length.
    #[test]
    fn edge_neighbors_share_border_length() {
        // A [0,10]^2, B [10,20]x[0,10]: shared vertical edge x=10, length 10.
        let input = layer_of(&[
            ("A", square(0.0, 0.0, 10.0)),
            ("B", square(10.0, 0.0, 10.0)),
        ]);
        let (out, table) = run(json!({ "input": input, "id_field": "name" }));
        assert_eq!(out.outputs["pair_count"], json!(1));
        let r = rows(&table);
        assert_eq!(r.len(), 1);
        assert_eq!((r[0].0.as_str(), r[0].1.as_str()), ("A", "B"));
        assert!(
            (r[0].2 - 10.0).abs() < 1e-9,
            "shared length {} != 10",
            r[0].2
        );
    }

    /// both_sides emits each pair in both directions.
    #[test]
    fn both_sides_doubles_rows() {
        let input = layer_of(&[
            ("A", square(0.0, 0.0, 10.0)),
            ("B", square(10.0, 0.0, 10.0)),
        ]);
        let (out, table) = run(json!({ "input": input, "id_field": "name", "both_sides": true }));
        assert_eq!(out.outputs["row_count"], json!(2));
        let mut pairs: Vec<(String, String)> =
            rows(&table).into_iter().map(|r| (r.0, r.1)).collect();
        pairs.sort();
        assert_eq!(
            pairs,
            vec![("A".into(), "B".into()), ("B".into(), "A".into())]
        );
    }

    /// Squares touching only at a corner are node-only neighbours (length 0).
    #[test]
    fn corner_touch_is_node_neighbor() {
        // A [0,10]^2 and C [10,20]x[10,20] touch only at (10,10).
        let input = layer_of(&[
            ("A", square(0.0, 0.0, 10.0)),
            ("C", square(10.0, 10.0, 10.0)),
        ]);
        let (_o, table) = run(json!({ "input": input, "id_field": "name" }));
        let r = rows(&table);
        assert_eq!(r.len(), 1, "one node-only pair");
        assert_eq!(r[0].2, 0.0, "corner touch has zero shared length");
        assert!(r[0].3 >= 1, "node_count should be >= 1");
    }

    /// Disjoint squares have no neighbours.
    #[test]
    fn disjoint_squares_have_no_neighbors() {
        let input = layer_of(&[
            ("A", square(0.0, 0.0, 5.0)),
            ("B", square(100.0, 100.0, 5.0)),
        ]);
        let (out, _t) = run(json!({ "input": input, "id_field": "name" }));
        assert_eq!(out.outputs["pair_count"], json!(0));
    }

    #[test]
    fn rejects_missing_input() {
        let args: ToolArgs = serde_json::from_value(json!({})).unwrap();
        assert!(PolygonNeighborsTool.validate(&args).is_err());
    }

    /// T-junction pair from issue #682: B has an extra vertex along the shared
    /// vertical border, so endpoint-keyed matching previously missed it.
    #[test]
    fn t_junction_neighbors_measure_exact_shared_length() {
        let poly_a = Geometry::polygon(
            vec![
                Coord::xy(-50.0, -10.0),
                Coord::xy(-49.9708333, -10.0),
                Coord::xy(-49.9708333, -9.9708333),
                Coord::xy(-50.0, -9.9708333),
            ],
            vec![],
        );
        let poly_b = Geometry::polygon(
            vec![
                Coord::xy(-49.9708333, -10.0),
                Coord::xy(-49.9416667, -10.0),
                Coord::xy(-49.9416667, -9.9708333),
                Coord::xy(-49.9708333, -9.9708333),
                Coord::xy(-49.9708333, -9.9875),
            ],
            vec![],
        );
        let input = layer_of(&[("A", poly_a), ("B", poly_b)]);
        let (out, table) = run(json!({ "input": input, "id_field": "name" }));
        assert_eq!(out.outputs["pair_count"], json!(1));
        assert_eq!(out.outputs["edge_neighbor_pairs"], json!(1));
        let r = rows(&table);
        assert_eq!(r.len(), 1);
        assert_eq!((r[0].0.as_str(), r[0].1.as_str()), ("A", "B"));
        let expected_len = -9.9708333 - (-10.0);
        assert!(
            (r[0].2 - expected_len).abs() < 1e-9,
            "shared length {} != {}",
            r[0].2,
            expected_len
        );
        assert_eq!(r[0].3, 3, "three distinct shared vertices along T-junction");
    }

    /// Staggered bricks sharing only half an edge still accumulate the exact
    /// partial overlap length.
    #[test]
    fn staggered_partial_overlap_measures_shared_length() {
        let input = layer_of(&[
            ("A", square(0.0, 0.0, 10.0)),
            ("B", square(5.0, 10.0, 10.0)),
        ]);
        let (out, table) = run(json!({ "input": input, "id_field": "name" }));
        assert_eq!(out.outputs["pair_count"], json!(1));
        assert_eq!(out.outputs["edge_neighbor_pairs"], json!(1));
        let r = rows(&table);
        assert!((r[0].2 - 5.0).abs() < 1e-9, "overlap {} != 5.0", r[0].2);
        assert_eq!(r[0].3, 2);
    }
}
