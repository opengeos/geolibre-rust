//! Shared H3 spatial index helpers used across the H3 conversion and space-time
//! analysis tools (`h3_polyfill`, `h3_to_vector`, `raster_to_h3`, `vector_to_h3`,
//! and H3 binning tools).

use h3o::CellIndex;
use serde_json::Value;
use wbcore::{ToolArgs, ToolError};
use wbvector::Coord;

/// Parses the optional `resolution` parameter (0..=15, JSON number or numeric
/// string).
pub(crate) fn parse_optional_resolution(args: &ToolArgs) -> Result<Option<u8>, ToolError> {
    match args.get("resolution") {
        None | Some(Value::Null) => Ok(None),
        Some(Value::String(s)) if s.trim().is_empty() => Ok(None),
        Some(Value::String(s)) => s.trim().parse::<u8>().map(Some).map_err(|_| {
            ToolError::Validation(format!("'resolution' must be an integer, got '{s}'"))
        }),
        Some(Value::Number(n)) => n
            .as_u64()
            .filter(|v| *v <= u8::MAX as u64)
            .map(|v| Some(v as u8))
            .ok_or_else(|| {
                ToolError::Validation("'resolution' must be an integer 0-15".to_string())
            }),
        Some(_) => Err(ToolError::Validation(
            "'resolution' must be a number when provided".to_string(),
        )),
    }
}

/// Builds the exterior ring (lon/lat coordinates) of an H3 cell's boundary,
/// without the closing duplicate vertex (matching `wbvector::Ring`).
pub(crate) fn cell_polygon_ring(cell: CellIndex) -> Vec<Coord> {
    cell.boundary()
        .iter()
        .map(|ll| Coord::xy(ll.lng(), ll.lat()))
        .collect()
}
