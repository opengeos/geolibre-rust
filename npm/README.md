# geolibre-wasm

[![npm version](https://img.shields.io/npm/v/geolibre-wasm.svg)](https://www.npmjs.com/package/geolibre-wasm)
[![npm downloads](https://img.shields.io/npm/dm/geolibre-wasm.svg)](https://www.npmjs.com/package/geolibre-wasm)
[![license](https://img.shields.io/npm/l/geolibre-wasm.svg)](https://github.com/opengeos/geolibre-rust#license)

A pure-Rust geospatial toolkit compiled to WebAssembly, runnable entirely in the
browser, Node, Deno, or any bundler. No server, no Python, no native install.

It is a **superset of [`whitebox-wasm`](https://www.npmjs.com/package/whitebox-wasm)**:
everything that package offers, plus new
[GeoLibre](https://github.com/opengeos/GeoLibre) tools. Built on
[`opengeos/whitebox-wasm`](https://github.com/opengeos/whitebox-wasm), the
WASM-ready fork of [`whitebox_next_gen`](https://github.com/jblindsay/whitebox_next_gen).

Source repo: [opengeos/geolibre-rust](https://github.com/opengeos/geolibre-rust).

Two layers, two entry points:

- **`geolibre-wasm`** (the `.` export) -- a `wasm-bindgen` browser library with
  typed in-memory APIs for GeoTIFF/COG read+write, projections, vector, and LiDAR.
- **`geolibre-wasm/tools`** (the `./tools` export) -- a WASI tool runner exposing
  the whitebox tool suite plus GeoLibre's own tools.

## Install

```bash
npm install geolibre-wasm
```

`geolibre-wasm/tools` uses [`@bjorn3/browser_wasi_shim`](https://github.com/bjorn3/browser_wasi_shim)
(a runtime dependency) to run the WASI binary over an in-memory filesystem.

## Library usage (`.`)

```js
import init, { GeoTiffReader, CogBuilder, geotiff_info, version } from "geolibre-wasm";

await init(); // load the wasm-bindgen module (browsers/bundlers)

const r = new GeoTiffReader(tiffBytes); // Uint8Array
console.log(r.width, r.height, r.bands, r.epsg);
const band0 = r.read_band_f64(0);        // Float64Array

// header-only metadata (works on multi-GB files)
const meta = JSON.parse(geotiff_info(tiffBytes));
```

Classes include `GeoTiffReader` (parse once, read many), `CogBuilder` (encode
Cloud Optimized GeoTIFFs), and `CogStream` (range-request tiled COG reading).

### Vector data as binary, not GeoJSON

`vector_to_geojson` returns a string, so the consumer pays for `JSON.parse` plus
a re-encode into typed arrays before anything reaches the GPU. Two binary paths
skip both steps, reading the same formats through the same reader
(`geojson`, `topojson`, `gml`, `gpx`, `kml`, `flatgeobuf`, `geopackage`,
`geoparquet`, `kmz` -- see `vector_formats()`):

```js
import init, { vector_to_binary, vector_to_arrow_ipc } from "geolibre-wasm";
await init();

// deck.gl binary attributes: Float64Array positions + Uint32Array indices.
const b = vector_to_binary(bytes, "geoparquet");
b.point_positions();          // Float64Array, position_size values per vertex
b.numeric_column(0);          // Float64Array, one value per feature
JSON.parse(b.schema_json);    // [{name, type}, ...]
b.free();

// GeoArrow record batch for apache-arrow, DuckDB-WASM, @geoarrow/deck.gl-layers.
const ipc = vector_to_arrow_ipc(bytes, "flatgeobuf"); // Uint8Array
```

Reprojecting variants (`vector_to_binary_reproject`,
`vector_to_arrow_ipc_reproject`) take `dst_epsg` and `src_epsg`, where `0`
means "use the layer's own CRS".

### Network routing over typed arrays

`RoutingGraph` runs Dijkstra and A* (a haversine heuristic scaled by the
cheapest cost per metre, so A* returns the Dijkstra optimum) over a network you
pass as typed arrays: node `lon`/`lat`, per-edge end nodes, a cost each way
(`Infinity` closes a direction) and a source feature id, and the node adjacency
in CSR form. `set_turn_rules` switches to a directed-edge search with a turn
table between features, left/right turn costs and a U-turn policy. A search
runs in bounded chunks, so a caller can yield and cancel between them:

```js
import init, { RoutingGraph } from "geolibre-wasm";
await init();

const graph = new RoutingGraph(lon, lat, edgeA, edgeB, costAB, costBA, feature, adjOffsets, adjEdges);
// sources, target (-1 for none), astar, maxCost, reverse, sphere radius (m),
// min cost per metre, stop weights per node (or undefined), stop count, budget
const search = graph.start_search(sources, target, true, Infinity, false, 6371008.8, minCostPerMeter, undefined, 0, 5e7);
while (!search.run(250_000)) await new Promise((r) => setTimeout(r, 0));
search.dist();      // Float64Array cost per node
search.prev_node(); // Int32Array predecessor per node (-1 for none)
search.free();
```

It backs GeoLibre's local network tools (shortest path, closest facility,
service area), which build and snap the graph in JavaScript.

## Tools usage (`./tools`)

```js
import { runTool, listTools, listManifests } from "geolibre-wasm/tools";

// every available tool id
const tools = await listTools();

// run a tool: inputs go into an in-memory /work dir; new files come back out
const { exitCode, stdout, files } = await runTool("slope", {
  args: ["--input=/work/dem.tif", "--output=/work/slope.tif", "--units=degrees"],
  input: { "dem.tif": demBytes }, // Uint8Array
});
const slopeCog = files["slope.tif"]; // Uint8Array (Cloud Optimized GeoTIFF)
```

COG subsets can be extracted from a local file or an HTTP source. HTTP sources
use byte-range requests and do not download the full object:

```js
const { files } = await runTool("extract_cog_subset", {
  args: [
    "--url=https://example.com/scene.cog.tif",
    "--bbox=-122.55,37.70,-122.35,37.84",
    "--bbox_crs=4326",
    "--output_crs=3857",
    "--resolution=10",
    "--nodata=-9999",
    "--output=/work/subset.tif",
  ],
});
const subsetCog = files["subset.tif"];
```

Add `--bands=4,3,2` (1-based, in output order) to write only some of the bands.

WMS subsets can be requested from a GetMap endpoint that supports GeoTIFF
responses:

```js
const { files } = await runTool("extract_wms_subset", {
  args: [
    "--url=https://example.com/geoserver/wms",
    "--layers=workspace:layer",
    "--bbox=-122.55,37.70,-122.35,37.84",
    "--bbox_crs=4326",
    "--resolution=0.0001",
    "--format=image/geotiff",
    "--output=/work/wms_subset.tif",
  ],
});
```

XYZ tile subsets can be mosaicked from raster tiles and written as an RGB COG:

```js
const { files } = await runTool("extract_xyz_tile_subset", {
  args: [
    "--url=https://tile.openstreetmap.org/{z}/{x}/{y}.png",
    "--zoom=10",
    "--bbox=-122.55,37.70,-122.35,37.84",
    "--bbox_crs=4326",
    "--width=512",
    "--height=512",
    "--output=/work/xyz_subset.tif",
  ],
});
```

For a local COG, upload/provide bytes through `input` and point `--input` at
the `/work` path:

```js
const { files } = await runTool("extract_cog_subset", {
  args: [
    "--input=/work/local.cog.tif",
    "--bbox=-122.55,37.70,-122.35,37.84",
    "--bbox_crs=4326",
    "--output=/work/subset.tif",
  ],
  input: { "local.cog.tif": localCogBytes },
});
```

Inputs are placed under `/work` (keyed by filename); any file a tool writes is
returned in `files`. Raster outputs are Cloud Optimized GeoTIFFs; vector outputs
are GeoJSON.

When `output_crs` is set, `resolution` is interpreted in output CRS units and
the subset is reprojected with nearest-neighbor resampling. Without
`output_crs`, the output usually stays on the source COG grid. Sources with
user-defined projection strings that cannot be written as EPSG metadata, such as
the NLCD sample, default to `bbox_crs` output so GIS viewers can place the
result. Outputs are Deflate-compressed by default. `nodata` overrides the output
nodata metadata and is used to fill pixels introduced during reprojection.
The subset writer preserves the source sample type for 8-, 16-, and 32-bit
integers (signed and unsigned), `float32`, and `float64`, so 16-bit imagery such
as Landsat and Sentinel-2 stays 16-bit. If `nodata` does not fit an integer
source type (e.g. `-9999` on `uint16`), the output is widened to `float32` (or
`float64` for 32-bit integers) so the nodata value is stored as given. Any other
type is written as `float64`.
Palette-indexed `uint8` rasters retain their source ColorMap.

## API

| Export | Description |
|---|---|
| `initTools(source?)` | Compile the WASI runner once. Omit `source` in browsers/bundlers; pass wasm bytes or a URL/Response in Node. |
| `listTools(): Promise<string[]>` | Every available tool id. |
| `listManifests(): Promise<ToolManifest[]>` | All tool manifests (parameter schemas), for building UIs offline. |
| `runTool(tool, { args?, input? }): Promise<ToolResult>` | Run one tool over the in-memory filesystem. |
| `extractCogSubset(source, opts): Promise<Uint8Array>` | Extract a local or HTTP COG subset directly. |
| `extractWmsSubset(url, opts): Promise<Uint8Array>` | Request a WMS GeoTIFF subset and encode it as a COG. |
| `extractXyzTileSubset(url, opts): Promise<Uint8Array>` | Mosaic XYZ raster tiles and encode them as an RGB COG. |

`ToolResult` is `{ exitCode: number, stdout: string[], files: Record<string, Uint8Array> }`.

## Notes

- Bundler users (Vite, etc.): exclude this package from dependency pre-bundling
  so the `new URL("./geolibre-cli.wasm", import.meta.url)` reference is preserved
  (e.g. Vite's `optimizeDeps.exclude`).
- Bounded by WebAssembly's ~4 GiB memory and single-threaded execution; use a
  server-side path for very large data.

## License

MIT
