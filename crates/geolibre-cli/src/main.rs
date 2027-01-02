//! GeoLibre WASI tool runner.
//!
//! A thin command-line adapter over the `whitebox_next_gen` tool registry,
//! compiled to `wasm32-wasip1` and executed in the browser through a WASI shim
//! ([`@bjorn3/browser_wasi_shim`]) with an in-memory filesystem. The JS glue
//! (`npm/tools.mjs`) preopens `/work`, writes input files there, invokes this
//! binary, and reads back any files the tool wrote.
//!
//! Invocation contract (argv after the program name):
//!
//! ```text
//! list                 -> print every tool id, one per line
//! manifests            -> print a JSON array of every tool manifest
//! manifest <id>        -> print one tool manifest as JSON
//! version              -> print the runner version
//! help, --help, -h     -> print the usage
//! <tool> [--k=v ...]   -> run a tool; reads/writes files under /work via std::fs
//! ```
//!
//! Examples:
//!
//! ```text
//! geolibre list
//! geolibre slope --input=/work/dem.tif --output=/work/slope.tif --units=degrees
//! ```
//!
//! Exit codes: `0` success, `1` tool/execution error, `2` usage error.

use std::collections::{BTreeMap, HashSet};
use std::ffi::OsString;
use std::process::ExitCode;

use geolibre_cli::wbcore::{AllowAllCapabilities, ProgressSink, ToolArgs, ToolContext};
use geolibre_cli::{build_registry, manifest_json, manifests_json, ToolRegistry};
use serde_json::Value;

/// The usage line printed for `help` and for a missing command.
const USAGE: &str =
    "usage: geolibre <list|manifests|manifest <id>|version|help|<tool> [--k=v ...]>";

/// Stack for the command on native targets. Windows gives the main thread only
/// 1 MB, which a debug build can overflow while building the manifests, and some
/// tools recurse deeply on large rasters; Linux and macOS default to 8 MB.
#[cfg(not(target_family = "wasm"))]
const STACK_BYTES: usize = 64 * 1024 * 1024;

fn main() -> ExitCode {
    // WASI has no threads: run directly there.
    #[cfg(target_family = "wasm")]
    {
        run_command()
    }
    #[cfg(not(target_family = "wasm"))]
    {
        match std::thread::Builder::new()
            .stack_size(STACK_BYTES)
            .spawn(run_command)
        {
            // A panic has already printed its message (and release builds abort
            // instead of unwinding); exit like any other failure.
            Ok(handle) => handle.join().unwrap_or_else(|_| ExitCode::from(1)),
            // No thread available: fall back to the main thread's stack.
            Err(_) => run_command(),
        }
    }
}

fn decode_os_args(raw: impl IntoIterator<Item = OsString>) -> Result<Vec<String>, String> {
    raw.into_iter()
        .map(|arg| {
            arg.into_string()
                .map_err(|bad| format!("invalid UTF-8 argument: {}", bad.to_string_lossy()))
        })
        .collect()
}

fn run_command() -> ExitCode {
    let argv = match decode_os_args(std::env::args_os().skip(1)) {
        Ok(argv) => argv,
        Err(msg) => {
            eprintln!("{msg}");
            return ExitCode::from(2);
        }
    };
    run(&argv)
}

/// Runs the command in `argv` (the arguments after the program name).
fn run(argv: &[String]) -> ExitCode {
    let Some(command) = argv.first() else {
        eprintln!("{USAGE}");
        return ExitCode::from(2);
    };

    match command.as_str() {
        "list" => {
            let registry = build_registry();
            for meta in registry.list() {
                println!("{}", meta.id);
            }
            ExitCode::SUCCESS
        }
        "manifests" => {
            // The I/O-enriched manifests (each param's `schema`, `io_role` and
            // `data_kind`), so host UIs can route raster/vector/lidar inputs and
            // render widgets without a separate catalog.
            let registry = build_registry();
            println!("{}", Value::Array(manifests_json(&registry)));
            ExitCode::SUCCESS
        }
        "manifest" => {
            let Some(id) = argv.get(1) else {
                eprintln!("usage: geolibre manifest <tool-id>");
                return ExitCode::from(2);
            };
            match manifest_json(&build_registry(), id) {
                Some(value) => {
                    println!("{value}");
                    ExitCode::SUCCESS
                }
                None => {
                    eprintln!("tool not found: {id}");
                    ExitCode::from(1)
                }
            }
        }
        // Answered before any tool is looked up, so the registry isn't built.
        "help" | "--help" | "-h" => {
            println!("{USAGE}");
            ExitCode::SUCCESS
        }
        "version" | "--version" | "-V" => {
            println!("geolibre-cli {}", env!("CARGO_PKG_VERSION"));
            ExitCode::SUCCESS
        }
        tool_id => run_tool(tool_id, &argv[1..]),
    }
}

/// Runs a single tool, mapping `--key=value` CLI flags onto the JSON [`ToolArgs`]
/// the registry expects.
fn run_tool(tool_id: &str, flags: &[String]) -> ExitCode {
    let mut args = match parse_args(flags) {
        Ok(args) => args,
        Err(msg) => {
            eprintln!("{msg}");
            return ExitCode::from(2);
        }
    };
    let registry = build_registry();
    infer_args(&mut args, || text_keys(&registry, tool_id));
    decode_json_args(&mut args, || json_keys(&registry, tool_id));

    let progress = StdoutProgress;
    let capabilities = AllowAllCapabilities;
    let ctx = ToolContext {
        progress: &progress,
        capabilities: &capabilities,
    };

    match registry.run(tool_id, &args, &ctx) {
        Ok(result) => {
            // The JS side reads results from new files under /work; emit the
            // structured outputs to stdout too so callers can inspect them.
            if let Ok(json) = serde_json::to_string(&result.outputs) {
                println!("{json}");
            }
            ExitCode::SUCCESS
        }
        Err(e) => {
            eprintln!("{e}");
            ExitCode::from(1)
        }
    }
}

/// Parses `--key=value`, `--key value`, and bare `--flag` tokens into
/// [`ToolArgs`].
///
/// Rejects stray positional tokens, single-dash flags, and empty flag names
/// (`--` or `--=value`). Values are kept as text; a bare `--flag` with no
/// value is treated as `true`. [`infer_args`] and [`decode_json_args`] then
/// type them, which needs the tool's manifest.
fn parse_args(flags: &[String]) -> Result<ToolArgs, String> {
    let mut args: BTreeMap<String, Value> = BTreeMap::new();
    let mut i = 0;
    while i < flags.len() {
        let token = &flags[i];
        let Some(stripped) = token.strip_prefix("--") else {
            return Err(format!(
                "unexpected argument (expected --key=value): {token}"
            ));
        };
        if stripped.is_empty() {
            return Err("empty flag name '--' is not allowed".to_string());
        }

        if let Some((key, value)) = stripped.split_once('=') {
            if key.is_empty() {
                return Err(format!("missing flag name in argument: {token}"));
            }
            args.insert(key.to_string(), Value::from(value));
            i += 1;
        } else if i + 1 < flags.len() && !flags[i + 1].starts_with("--") {
            args.insert(stripped.to_string(), Value::from(flags[i + 1].as_str()));
            i += 2;
        } else {
            // Bare flag, e.g. `--zero-background`.
            args.insert(stripped.to_string(), Value::Bool(true));
            i += 1;
        }
    }
    Ok(args)
}

/// Types the values in `args` to match the JSON shapes tools expect: `true`/`false`
/// become booleans, integers and floats become numbers, and everything else
/// (including file paths) stays a string.
///
/// Parameters that take text keep it as typed, so a column named `2020` or `001`
/// reaches the tool by its name. `text_keys` runs only when some value looks like a
/// boolean or a number.
///
/// Args:
///     args: Parsed CLI arguments, updated in place.
///     text_keys: Returns the names of parameters that take text.
fn infer_args(args: &mut ToolArgs, text_keys: impl FnOnce() -> HashSet<String>) {
    let candidates: Vec<(String, Value)> = args
        .iter()
        .filter_map(|(key, value)| Some((key.clone(), infer_value(value.as_str()?))))
        .filter(|(_, inferred)| !inferred.is_string())
        .collect();
    if candidates.is_empty() {
        return;
    }
    let text_keys = text_keys();
    for (key, inferred) in candidates {
        if !text_keys.contains(&key) {
            args.insert(key, inferred);
        }
    }
}

/// Infers a JSON value from a raw CLI string.
fn infer_value(raw: &str) -> Value {
    match raw {
        "true" => return Value::Bool(true),
        "false" => return Value::Bool(false),
        _ => {}
    }
    if let Ok(n) = raw.parse::<i64>() {
        return Value::from(n);
    }
    if let Ok(f) = raw.parse::<f64>() {
        if f.is_finite() {
            return Value::from(f);
        }
    }
    Value::String(raw.to_string())
}

/// Decodes `[...]` and `{...}` values into JSON for the parameters that take a
/// list or an object, so `--scales=[8,16]` and `--background_clr=[0,0,0,255]`
/// reach the tool as arrays rather than strings.
///
/// Decode only the parameters identified by [`json_keys`].
/// Every other parameter keeps its text, since some tools read JSON as a string
/// and parse it themselves (`fit_variogram --lags_json`, `inverse_pca
/// --pca_report`). `json_keys` runs only when some value looks like JSON, so
/// ordinary runs don't build the manifests.
///
/// Args:
///     args: Parsed CLI arguments, updated in place.
///     json_keys: Returns the names of parameters that accept structured JSON.
fn decode_json_args(args: &mut ToolArgs, json_keys: impl FnOnce() -> HashSet<String>) {
    let candidates: Vec<(String, Value)> = args
        .iter()
        .filter_map(|(key, value)| Some((key.clone(), parse_json_text(value.as_str()?)?)))
        .collect();
    if candidates.is_empty() {
        return;
    }
    let json_keys = json_keys();
    for (key, parsed) in candidates {
        if json_keys.contains(&key) {
            args.insert(key, parsed);
        }
    }
}

/// Parses `raw` as a JSON array or object, or returns `None` when it is not
/// one (paths, expressions and other free text).
fn parse_json_text(raw: &str) -> Option<Value> {
    let trimmed = raw.trim_start();
    if !(trimmed.starts_with('[') || trimmed.starts_with('{')) {
        return None;
    }
    match serde_json::from_str::<Value>(raw) {
        Ok(v @ (Value::Array(_) | Value::Object(_))) => Some(v),
        _ => None,
    }
}

/// Parameters with an array or object default, plus known lists without a default.
fn json_keys(registry: &ToolRegistry, tool_id: &str) -> HashSet<String> {
    let mut keys: HashSet<_> = registry
        .manifests()
        .into_iter()
        .find(|m| m.id == tool_id)
        .map(|m| {
            m.defaults
                .into_iter()
                .filter(|(_, v)| v.is_array() || v.is_object())
                .map(|(k, _)| k)
                .collect()
        })
        .unwrap_or_default();
    // Whitebox requires an array of paths under either name. The manifest
    // describes `inputs` as a string and supplies no default for it.
    if tool_id == "ascii_to_las" {
        keys.extend(["inputs", "input_ascii_files"].map(str::to_owned));
    }
    keys
}

/// Last words of the names of parameters that take text whatever it looks like.
const TEXT_NAMES: [&str; 9] = [
    "field",
    "fields",
    "attribute",
    "attributes",
    "expression",
    "statement",
    "name",
    "prefix",
    "suffix",
];

/// Names of `tool_id`'s parameters that take text.
///
/// A `string` schema alone doesn't say so: it is also what a parameter gets when
/// nothing more specific could be inferred, and some of those are numbers. The name
/// has to end in one of [`TEXT_NAMES`], or the manifest's defaults and examples for
/// it have to be strings.
fn text_keys(registry: &ToolRegistry, tool_id: &str) -> HashSet<String> {
    let Some(manifest) = manifest_json(registry, tool_id) else {
        return HashSet::new();
    };
    let examples = manifest["examples"].as_array().into_iter().flatten();
    let documented: Vec<&Value> = std::iter::once(&manifest["defaults"])
        .chain(examples.map(|example| &example["args"]))
        .collect();
    let has_text_values = |name: &str| {
        let mut values = documented.iter().filter_map(|v| v.get(name)).peekable();
        values.peek().is_some() && values.all(Value::is_string)
    };
    manifest["params"]
        .as_array()
        .into_iter()
        .flatten()
        .filter_map(|param| {
            let name = param["name"].as_str()?;
            let kind = param["schema"]["kind"].as_str()?;
            // `field1` and `field2` are fields too.
            let last_word = name
                .trim_end_matches(|c: char| c.is_ascii_digit())
                .rsplit('_')
                .next()?;
            let is_text = match kind {
                "bool" | "scalar" => false,
                _ if TEXT_NAMES.contains(&last_word) => true,
                "string" => has_text_values(name),
                _ => false,
            };
            is_text.then(|| name.to_string())
        })
        .collect()
}

/// Progress sink that forwards tool messages to stdout (captured by the WASI
/// shim and surfaced to JS). Per-percent progress is dropped to keep stdout
/// quiet; flip `EMIT_PROGRESS` if you want it.
struct StdoutProgress;

const EMIT_PROGRESS: bool = false;

impl ProgressSink for StdoutProgress {
    fn info(&self, msg: &str) {
        println!("{msg}");
    }

    fn progress(&self, pct: f64) {
        if EMIT_PROGRESS {
            println!("progress: {:.0}%", (pct.clamp(0.0, 1.0) * 100.0));
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn help_prints_the_usage_and_succeeds() {
        for flag in ["help", "--help", "-h"] {
            assert_eq!(run(&[flag.to_string()]), ExitCode::SUCCESS, "{flag}");
        }
    }

    #[test]
    fn infers_value_types() {
        assert_eq!(infer_value("true"), Value::Bool(true));
        assert_eq!(infer_value("42"), Value::from(42i64));
        assert_eq!(infer_value("3.5"), Value::from(3.5f64));
        assert_eq!(
            infer_value("/work/dem.tif"),
            Value::String("/work/dem.tif".to_string())
        );
    }

    #[test]
    fn text_parameters_keep_numeric_looking_values() {
        let mut args = parse_args(&[
            "--value_field=2020".to_string(),
            "--prefix".to_string(),
            "001".to_string(),
            "--grid_size=64".to_string(),
            "--sea=true".to_string(),
            "--flag".to_string(),
        ])
        .unwrap();
        infer_args(&mut args, || keys(&["value_field", "prefix"]));
        assert_eq!(args["value_field"], Value::from("2020"));
        assert_eq!(args["prefix"], Value::from("001"));
        assert_eq!(args["grid_size"], Value::from(64));
        assert_eq!(args["sea"], Value::Bool(true));
        assert_eq!(args["flag"], Value::Bool(true));
    }

    #[test]
    fn text_keys_come_from_the_manifest() {
        let registry = build_registry();
        for (tool, name) in [
            ("dissolve", "dissolve_field"),
            ("contiguous_cartogram", "value_field"),
            ("transfer_attributes", "prefix"),
            ("local_bivariate_relationships", "field1"),
            ("vector_to_pmtiles", "layer_name"),
            ("obia_pipeline_basic", "output_prefix"),
        ] {
            assert!(text_keys(&registry, tool).contains(name), "{tool} {name}");
        }
        for (tool, name) in [
            ("dissolve", "snap_tolerance"),
            ("contiguous_cartogram", "grid_size"),
            // Its schema is `string`, but it is a number.
            ("anisotropic_diffusion_filter", "lambda"),
            // Flags, in spite of their names.
            ("feature_to_line", "attributes"),
            ("minimum_bounding_volume", "mbv_fields"),
        ] {
            assert!(!text_keys(&registry, tool).contains(name), "{tool} {name}");
        }
        assert!(text_keys(&registry, "no_such_tool").is_empty());
    }

    fn keys(names: &[&str]) -> HashSet<String> {
        names.iter().map(|n| n.to_string()).collect()
    }

    #[test]
    fn decodes_json_lists_and_objects() {
        let flags = vec![
            "--scales=[8,16]".to_string(),
            "--background_clr=[0,0,0,255]".to_string(),
            "--library".to_string(),
            r#"{"name":"water"}"#.to_string(),
            "--input=/work/[dem].tif".to_string(),
            "--expression={dem} * 2".to_string(),
        ];
        let mut args = parse_args(&flags).unwrap();
        let json = keys(&["scales", "background_clr", "library", "input", "expression"]);
        decode_json_args(&mut args, || json);
        assert_eq!(args["scales"], serde_json::json!([8, 16]));
        assert_eq!(args["background_clr"], serde_json::json!([0, 0, 0, 255]));
        assert_eq!(args["library"], serde_json::json!({"name": "water"}));
        // Not JSON: left as text.
        assert_eq!(args["input"], Value::from("/work/[dem].tif"));
        assert_eq!(args["expression"], Value::from("{dem} * 2"));
    }

    #[test]
    fn keeps_json_text_for_other_parameters() {
        let mut args = parse_args(&[
            r#"--lags_json=[{"lag":1}]"#.to_string(),
            r#"--pca_report={"eigenvalues":[1]}"#.to_string(),
        ])
        .unwrap();
        decode_json_args(&mut args, || keys(&["scales"]));
        assert_eq!(args["lags_json"], Value::from(r#"[{"lag":1}]"#));
        assert_eq!(args["pca_report"], Value::from(r#"{"eigenvalues":[1]}"#));
    }

    #[test]
    fn skips_manifest_lookup_without_json_values() {
        let mut args = parse_args(&["--input=dem.tif".to_string(), "--z=2".to_string()]).unwrap();
        decode_json_args(&mut args, || panic!("manifests built for plain args"));
        assert_eq!(args["input"], Value::from("dem.tif"));
    }

    #[test]
    fn ascii_to_las_decodes_its_input_paths_without_a_default() {
        let registry = build_registry();
        let paths = r#"["one.txt","two, three.txt"]"#;
        for key in ["inputs", "input_ascii_files"] {
            let mut args =
                parse_args(&[format!("--{key}={paths}"), "--pattern=x,y,z".into()]).unwrap();
            decode_json_args(&mut args, || json_keys(&registry, "ascii_to_las"));
            assert_eq!(args[key], serde_json::json!(["one.txt", "two, three.txt"]));
            assert_eq!(args["pattern"], "x,y,z");
        }

        // Other tools take text under the same name, even without a default.
        let mut args = parse_args(&[format!("--inputs={paths}")]).unwrap();
        decode_json_args(&mut args, || json_keys(&registry, "combine"));
        assert_eq!(args["inputs"], paths);
    }

    #[test]
    fn json_default_keys_come_from_the_manifest() {
        let registry = build_registry();
        let frangi = json_keys(&registry, "frangi_filter");
        assert!(frangi.contains("scales"), "{frangi:?}");
        let topo = json_keys(&registry, "topo_render");
        assert!(topo.contains("background_clr"), "{topo:?}");
        // String defaults holding JSON text stay text.
        let variogram = json_keys(&registry, "fit_variogram");
        assert!(!variogram.contains("lags_json"), "{variogram:?}");
    }

    #[test]
    fn parses_equals_space_and_bare_flags() {
        let flags = vec![
            "--input=/work/dem.tif".to_string(),
            "--units".to_string(),
            "degrees".to_string(),
            "--zero-background".to_string(),
        ];
        let args = parse_args(&flags).unwrap();
        assert_eq!(args["input"], Value::String("/work/dem.tif".to_string()));
        assert_eq!(args["units"], Value::String("degrees".to_string()));
        assert_eq!(args["zero-background"], Value::Bool(true));
    }

    #[test]
    fn rejects_stray_tokens_and_empty_flag_names() {
        for bad in [
            vec!["stray".to_string()],
            vec!["-x".to_string()],
            vec!["--input=a.tif".to_string(), "extra".to_string()],
            vec!["--".to_string()],
            vec!["--=value".to_string()],
        ] {
            assert!(parse_args(&bad).is_err(), "expected error for {bad:?}");
        }
        assert_eq!(
            run(&["slope".to_string(), "stray".to_string()]),
            ExitCode::from(2)
        );
    }

    #[test]
    fn decode_os_args_accepts_utf8_and_rejects_invalid_bytes() {
        let ok = decode_os_args([OsString::from("list"), OsString::from("--flag")]).unwrap();
        assert_eq!(ok, vec!["list".to_string(), "--flag".to_string()]);

        #[cfg(unix)]
        {
            use std::os::unix::ffi::OsStringExt;
            let bad = OsString::from_vec(vec![b'a', 0xff, b'b']);
            let err = decode_os_args([bad]).unwrap_err();
            assert!(err.contains("UTF-8"), "{err}");
        }
    }
}
