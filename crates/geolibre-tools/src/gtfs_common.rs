//! Shared GTFS feed reader (extracted directory or `.zip` archive), CSV parser,
//! and GTFS timestamp parser used by `gtfs_to_features` and
//! `calculate_transit_service_frequency`.

use std::collections::HashMap;
use std::fs::File;
use std::io::Read;
use std::path::{Path, PathBuf};

use wbcore::ToolError;

/// Maximum uncompressed size of a single GTFS `*.txt` table (128 MiB).
pub(crate) const MAX_GTFS_ENTRY_BYTES: u64 = 128 * 1024 * 1024;
/// Maximum cumulative uncompressed bytes read from one GTFS archive (256 MiB).
const MAX_GTFS_TOTAL_BYTES: u64 = 256 * 1024 * 1024;

/// A parsed GTFS CSV table: header column names + rows of string cells.
pub(crate) struct Table {
    pub(crate) header: HashMap<String, usize>,
    pub(crate) rows: Vec<Vec<String>>,
}

impl Table {
    /// Column index for `name`, or a validation error if absent.
    pub(crate) fn col(&self, name: &str) -> Result<usize, ToolError> {
        self.header
            .get(name)
            .copied()
            .ok_or_else(|| ToolError::Validation(format!("GTFS column '{name}' not found")))
    }
}

/// Source for reading GTFS `*.txt` tables: either an extracted directory or a
/// `.zip` archive (with bounded decompression).
pub(crate) enum GtfsFeed {
    Dir(PathBuf),
    Zip {
        archive: zip::ZipArchive<File>,
        /// Lowercased basename (`stops.txt`) -> exact archive entry name.
        entries: HashMap<String, String>,
        bytes_read: u64,
    },
}

impl GtfsFeed {
    /// Opens `input` as either an extracted GTFS directory or a `.zip` archive.
    pub(crate) fn open(input: &str) -> Result<Self, ToolError> {
        let path = Path::new(input);
        let meta = std::fs::metadata(path).map_err(|e| {
            ToolError::Execution(format!(
                "cannot access GTFS input '{}': {e}",
                path.display()
            ))
        })?;
        if meta.is_dir() {
            return Ok(Self::Dir(path.to_path_buf()));
        }
        if meta.is_file() {
            let file = File::open(path).map_err(|e| {
                ToolError::Execution(format!("failed opening GTFS archive '{}': {e}", path.display()))
            })?;
            let mut archive = zip::ZipArchive::new(file).map_err(|e| {
                ToolError::Execution(format!(
                    "failed reading GTFS zip archive '{}': {e}",
                    path.display()
                ))
            })?;
            let mut entries = HashMap::new();
            for i in 0..archive.len() {
                let entry = archive.by_index(i).map_err(|e| {
                    ToolError::Execution(format!("failed inspecting zip entry {i}: {e}"))
                })?;
                if entry.is_dir() {
                    continue;
                }
                let entry_name = entry.name().map_err(|e| {
                    ToolError::Execution(format!("invalid UTF-8 name in zip entry {i}: {e}"))
                })?;
                let raw_name = entry_name.replace('\\', "/");
                if raw_name.starts_with("__MACOSX/") || raw_name.contains("/__MACOSX/") {
                    continue;
                }
                let base = raw_name
                    .rsplit('/')
                    .next()
                    .unwrap_or(&raw_name)
                    .to_ascii_lowercase();
                // Prefer root-level files over nested files with the same name.
                let is_root = !raw_name.contains('/');
                if is_root || !entries.contains_key(&base) {
                    entries.insert(base, entry_name.into_owned());
                }
            }
            return Ok(Self::Zip {
                archive,
                entries,
                bytes_read: 0,
            });
        }
        Err(ToolError::Execution(format!(
            "GTFS input '{}' is neither a directory nor a regular .zip file",
            path.display()
        )))
    }

    /// Reads and parses one GTFS `*.txt` CSV file from the feed.
    pub(crate) fn read_table(&mut self, file: &str) -> Result<Table, ToolError> {
        let text = self.read_text_bounded(file, MAX_GTFS_ENTRY_BYTES)?;
        parse_table(&text, file)
    }

    fn read_text_bounded(&mut self, file: &str, max_bytes: u64) -> Result<String, ToolError> {
        match self {
            Self::Dir(dir) => {
                let path = dir.join(file);
                let f = File::open(&path).map_err(|e| {
                    ToolError::Execution(format!("failed reading {}: {e}", path.display()))
                })?;
                if let Ok(meta) = f.metadata() {
                    if meta.len() > max_bytes {
                        return Err(ToolError::Execution(format!(
                            "{} exceeds the {max_bytes}-byte GTFS table limit",
                            path.display()
                        )));
                    }
                }
                let mut buf = Vec::new();
                f.take(max_bytes + 1).read_to_end(&mut buf).map_err(|e| {
                    ToolError::Execution(format!("failed reading {}: {e}", path.display()))
                })?;
                if buf.len() as u64 > max_bytes {
                    return Err(ToolError::Execution(format!(
                        "{} exceeds the {max_bytes}-byte GTFS table limit",
                        path.display()
                    )));
                }
                String::from_utf8(buf).map_err(|e| {
                    ToolError::Execution(format!("{} is not valid UTF-8: {e}", path.display()))
                })
            }
            Self::Zip {
                archive,
                entries,
                bytes_read,
            } => {
                let key = file.to_ascii_lowercase();
                let entry_name = entries.get(&key).cloned().ok_or_else(|| {
                    ToolError::Execution(format!("GTFS file '{file}' not found in zip archive"))
                })?;
                let entry = archive.by_name(&entry_name).map_err(|e| {
                    ToolError::Execution(format!("failed opening '{entry_name}' in zip archive: {e}"))
                })?;
                let remaining = MAX_GTFS_TOTAL_BYTES.saturating_sub(*bytes_read);
                let cap = max_bytes.min(remaining);
                if entry.size() > cap {
                    return Err(ToolError::Execution(format!(
                        "GTFS archive entry '{entry_name}' ({} bytes) exceeds decompression limit ({cap} bytes)",
                        entry.size()
                    )));
                }
                let mut buf = Vec::new();
                entry
                    .take(cap.saturating_add(1))
                    .read_to_end(&mut buf)
                    .map_err(|e| {
                        ToolError::Execution(format!(
                            "failed decompressing '{entry_name}' from zip archive: {e}"
                        ))
                    })?;
                if buf.len() as u64 > cap {
                    return Err(ToolError::Execution(format!(
                        "GTFS archive entry '{entry_name}' exceeds decompression limit ({cap} bytes)"
                    )));
                }
                *bytes_read = bytes_read.saturating_add(buf.len() as u64);
                String::from_utf8(buf).map_err(|e| {
                    ToolError::Execution(format!(
                        "GTFS archive entry '{entry_name}' is not valid UTF-8: {e}"
                    ))
                })
            }
        }
    }
}

fn parse_table(text: &str, file: &str) -> Result<Table, ToolError> {
    // Strip a UTF-8 BOM if present.
    let text = text.strip_prefix('\u{feff}').unwrap_or(text);
    let mut lines = text.lines();
    let header_line = lines
        .next()
        .ok_or_else(|| ToolError::Execution(format!("{file} is empty")))?;
    let header: HashMap<String, usize> = split_csv(header_line)
        .into_iter()
        .enumerate()
        .map(|(i, name)| (name.trim().to_string(), i))
        .collect();
    let rows: Vec<Vec<String>> = lines
        .filter(|l| !l.trim().is_empty())
        .map(split_csv)
        .collect();
    Ok(Table { header, rows })
}

/// Splits one CSV line, honouring double-quoted fields (with `""` escapes) and
/// a trailing carriage return.
pub(crate) fn split_csv(line: &str) -> Vec<String> {
    let line = line.strip_suffix('\r').unwrap_or(line);
    let mut out = Vec::new();
    let mut cur = String::new();
    let mut in_quotes = false;
    let mut chars = line.chars().peekable();
    while let Some(c) = chars.next() {
        if in_quotes {
            if c == '"' {
                if chars.peek() == Some(&'"') {
                    cur.push('"');
                    chars.next();
                } else {
                    in_quotes = false;
                }
            } else {
                cur.push(c);
            }
        } else {
            match c {
                '"' => in_quotes = true,
                ',' => out.push(std::mem::take(&mut cur)),
                _ => cur.push(c),
            }
        }
    }
    out.push(cur);
    out
}

/// Parses a GTFS `HH:MM:SS` or `HH:MM` time to seconds since midnight (hours
/// may exceed 24, as GTFS allows post-midnight service times such as `25:30:00`).
pub(crate) fn parse_gtfs_time(s: &str) -> Result<i64, ToolError> {
    let parts: Vec<&str> = s.trim().split(':').collect();
    if parts.len() < 2 || parts.len() > 3 {
        return Err(bad_time(s));
    }
    let h: i64 = parts[0].parse().map_err(|_| bad_time(s))?;
    let m: i64 = parts[1].parse().map_err(|_| bad_time(s))?;
    let sec: i64 = match parts.get(2) {
        Some(p) => p.parse().map_err(|_| bad_time(s))?,
        None => 0,
    };
    if h < 0 || !(0..60).contains(&m) || !(0..60).contains(&sec) {
        return Err(bad_time(s));
    }
    Ok(h * 3600 + m * 60 + sec)
}

fn bad_time(s: &str) -> ToolError {
    ToolError::Validation(format!("time '{s}' must be HH:MM[:SS]"))
}
