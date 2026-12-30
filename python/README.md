# geolibre-wasm (Python)

Run the [`geolibre-rust`](https://github.com/opengeos/geolibre-rust) geospatial
tool suite (the `whitebox_next_gen` tools plus GeoLibre's own) from Python. The
tools are a single WebAssembly (WASI) module executed in-process via
[`wasmtime`](https://github.com/bytecodealliance/wasmtime-py), so there is **no
native install, no GDAL, and no server** — just `pip install`.

This mirrors the JavaScript `geolibre-wasm/tools` API (`list_tools`,
`list_manifests`, `run_tool`), so the two stay in sync.

> The import package is `geolibre_wasm` (the distribution is `geolibre-wasm`),
> matching the npm package name and avoiding a clash with the separate
> `geolibre` application package.

## Install

```bash
pip install geolibre-wasm
```

On first use the runtime (`geolibre-cli.wasm`, ~20 MB) is downloaded from the
matching GitHub release, checked against the release's `SHA256SUMS.txt` (to
detect download corruption or truncation; cached runtimes are not re-hashed on
later runs), and stored under `~/.cache/geolibre/`. To use a local copy
instead, set `GEOLIBRE_WASM=/path/to/geolibre-cli.wasm` or pass `wasm_path=` to
any call.

## Usage

Inputs are placed under `/work`; the tool reads/writes there and any new files
come back as `bytes`. Each `input` value may be **`bytes`**, an **`http(s)` URL**
to download, or a **local file path** -- the same for raster and vector inputs:

```python
res = gl.run_tool(
    "write_geoparquet",
    args=["--input=/work/in.geojson", "--output=/work/out.parquet"],
    input={"in.geojson": "https://example.com/data/cities.geojson"},  # fetched for you
)
```

This downloads the whole file (no HTTP range reads). Works for `cog.tif`,
`data.parquet`, `data.fgb`, `data.geojson`, etc.

> **Paths are sandboxed.** Every path inside `args` refers to the tool's `/work`
> filesystem, **not** your host disk. `input` files are placed at `/work/<name>`,
> and `res.files` keys are paths relative to `/work`. Do your own `open()` /
> `write()` against host paths (e.g. `/content/...` on Colab) on the Python side,
> never inside `args`.

```python
import geolibre_wasm as gl

# Discover tools (each manifest carries a "source": "geolibre" | "whitebox")
tools = gl.list_tools()
manifests = gl.list_manifests()

# Raster: compute slope from a DEM
dem = open("dem.tif", "rb").read()                     # read from host disk
res = gl.run_tool(
    "slope",
    args=["--input=/work/dem.tif", "--output=/work/slope.tif", "--units=degrees"],
    input={"dem.tif": dem},                            # -> /work/dem.tif
)
assert res.exit_code == 0, res.stdout                  # surfaces tool errors
open("slope.tif", "wb").write(res.files["slope.tif"])  # key is relative to /work

# Reproject (warp) to a target EPSG
res = gl.run_tool(
    "reproject_raster",
    args=["--input=/work/dem.tif", "--output=/work/wgs84.tif", "--epsg=4326"],
    input={"dem.tif": dem},
)

# Vector: GeoJSON -> GeoParquet (Hilbert-sorted, bbox covering, ZSTD by default)
gj = open("cities.geojson", "rb").read()
res = gl.run_tool(
    "write_geoparquet",
    args=["--input=/work/in.geojson", "--output=/work/out.parquet"],
    input={"in.geojson": gj},
)
open("cities.parquet", "wb").write(res.files["out.parquet"])
```

Tools that write a directory tree (e.g. `raster_to_tiles`) return nested keys:

```python
res = gl.run_tool(
    "raster_to_tiles",
    args=["--input=/work/dem.tif", "--output_dir=/work/tiles", "--min_zoom=16", "--max_zoom=18"],
    input={"dem.tif": dem},
)
for path, data in res.files.items():
    # e.g. "tiles/16/9559/32767.png"
    ...
```

### Network-backed tools (`download_osm_vector` and `pmtiles_extract --url`)

Two tools perform host-side HTTP requests directly from Python so they work
without downloading full archives or manually pre-fetching Overpass responses:

```python
# Fetch OpenStreetMap features via Overpass (with automatic AOI chunking and retries)
res = gl.run_tool(
    "download_osm_vector",
    args=[
        "--west=-77.05",
        "--south=38.88",
        "--east=-77.02",
        "--north=38.90",
        "--filter_preset=buildings",
        "--output=/work/buildings.geojson",
    ],
)
assert res.exit_code == 0, res.stdout
open("buildings.geojson", "wb").write(res.files["buildings.geojson"])

# Extract a bbox/zoom subset from a remote PMTiles v3 archive via HTTP Range reads
res = gl.run_tool(
    "pmtiles_extract",
    args=[
        "--url=https://build.protomaps.com/20250101.pmtiles",
        "--bbox=-77.05,38.88,-77.02,38.90",
        "--min_zoom=0",
        "--max_zoom=14",
        "--output=/work/dc.pmtiles",
    ],
)
assert res.exit_code == 0, res.stdout
open("dc.pmtiles", "wb").write(res.files["dc.pmtiles"])
```

## API

- `list_tools(wasm_path=None) -> list[str]`
- `list_manifests(wasm_path=None) -> list[dict]`
- `run_tool(tool, args=None, input=None, wasm_path=None) -> ToolResult`
- `ToolResult(exit_code: int, stdout: list[str], files: dict[str, bytes])`
- `runtime_path(wasm_path=None) -> str`: resolve the runtime (explicit > `GEOLIBRE_WASM` > cached download)
- `download_runtime(dest=None) -> str`: fetch and SHA-256 verify the runtime ahead of time

## License

MIT
