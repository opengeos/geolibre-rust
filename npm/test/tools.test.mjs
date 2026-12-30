import test from "node:test";
import assert from "node:assert/strict";
import * as nodeModule from "node:module";

// Register an ESM loader hook so npm/tools.mjs can be tested directly in Node
// without running build.sh or npm install. The virtual modules execute on the
// main thread and read hooks from globalThis.__geolibreToolsMock.
const MOCK_WASI_URL = "mock:browser_wasi_shim";
const MOCK_WASM_URL = "mock:geolibre_wasm";

const mockWasiSource = `
  const getMock = () => globalThis.__geolibreToolsMock;
  export class File {
    constructor(data) { this.data = new Uint8Array(data); }
  }
  export class Directory {
    constructor(contents) {
      this.parent = null;
      this.contents = contents instanceof Map ? contents : new Map(contents);
      for (const entry of this.contents.values()) {
        if (entry instanceof Directory) entry.parent = this;
      }
    }
  }
  export class OpenFile {
    constructor(file) { this.file = file; }
  }
  export class PreopenDirectory {
    constructor(name, contents) {
      this.prestat_name = name;
      this.dir = new Directory(contents);
    }
  }
  export class ConsoleStdout {
    static lineBuffered(cb) { return { writeLine: cb }; }
  }
  export class WASI {
    constructor(args, env, fds, opts) {
      this.args = args;
      this.env = env;
      this.fds = fds;
      this.opts = opts;
      this.wasiImport = {};
    }
    start(inst) {
      const handler = getMock().onWasiStart;
      if (!handler) return 0;
      return handler({
        args: this.args,
        fds: this.fds,
        inst,
        work: this.fds[3],
        stdout: this.fds[1],
        stderr: this.fds[2],
        File,
        Directory,
      });
    }
  }
`;

const mockWasmSource = `
  const getMock = () => globalThis.__geolibreToolsMock;
  export default function initGeoLibre(source) {
    const mock = getMock();
    mock.initGeoLibreCalls += 1;
    mock.initGeoLibreArgs.push(source);
    if (mock.onInitGeoLibre) return mock.onInitGeoLibre(source);
    return Promise.resolve();
  }
  export class CogBuilder {
    constructor(width, height, bands) {
      this.width = width;
      this.height = height;
      this.bands = bands;
      this.freed = false;
      getMock().cogBuilders.push(this);
    }
    set_geo_transform(gt) { this.geoTransform = gt; }
    set_compression(c) { this.compression = c; }
    set_epsg(epsg) { this.epsg = epsg; }
    set_nodata(nodata) { this.nodata = nodata; }
    _write(kind, data) {
      if (getMock().cogBuilderWriteError) throw getMock().cogBuilderWriteError;
      this.writeKind = kind;
      this.writtenData = data;
      return new Uint8Array([0x49, 0x49, 42, 0]);
    }
    write_u8(data) { return this._write("u8", data); }
    write_i8(data) { return this._write("i8", data); }
    write_u16(data) { return this._write("u16", data); }
    write_i16(data) { return this._write("i16", data); }
    write_u32(data) { return this._write("u32", data); }
    write_i32(data) { return this._write("i32", data); }
    write_f32(data) { return this._write("f32", data); }
    write_f64(data) { return this._write("f64", data); }
    free() { this.freed = true; }
  }
  export class GeoTiffReader {
    constructor(bytes) {
      this.bytes = bytes;
      this.width = 2;
      this.height = 2;
      this.bands = 1;
      this.sample_format = "uint";
      this.bits_per_sample = 8;
      this.nodata = undefined;
      this.freed = false;
      getMock().geoTiffReaders.push(this);
    }
    read_band_f64() {
      if (getMock().geoTiffReadError) throw getMock().geoTiffReadError;
      return new Float64Array([1, 2, 3, 4]);
    }
    free() { this.freed = true; }
  }
  export class CogStream {
    constructor(prefix) {
      this.prefix = prefix;
      this.has_projection_string = false;
      this.epsg = 4326;
      this.nodata = undefined;
      this.freed = false;
      getMock().cogStreams.push(this);
    }
    levels_json() {
      if (getMock().cogStreamError) throw getMock().cogStreamError;
      return JSON.stringify([{
        width: 4,
        height: 4,
        tile_width: 4,
        tile_height: 4,
        bands: getMock().cogStreamBands,
        sample_format: "uint",
        bits_per_sample: 8,
      }]);
    }
    bbox_to_dataset_crs(_crs, bbox) { return Float64Array.from(bbox); }
    geo_transform() { return Float64Array.from([0, 1, 0, 4, 0, -1]); }
    tiles_for_window() {
      const custom = getMock().cogStreamTiles;
      return JSON.stringify(custom ?? [{ col: 0, row: 0, offset: 0, length: 16 }]);
    }
    decode_tile_f64() {
      if (getMock().cogStreamDecodeError) throw getMock().cogStreamDecodeError;
      const bands = getMock().cogStreamBands;
      // One band keeps the constant fill; more hold band * 10 + pixel index.
      if (bands === 1) return new Float64Array(16).fill(42);
      return Float64Array.from({ length: 16 * bands }, (_, i) => ((i % bands) + 1) * 10 + Math.floor(i / bands));
    }
    points_to_dataset_crs(_crs, coords) { return Float64Array.from(coords); }
    free() { this.freed = true; }
  }
  export class PmtilesExtractor {
    constructor() {
      this.done = true;
      this.freed = false;
      getMock().pmtilesExtractors.push(this);
    }
    set_max_tiles() {}
    wanted_json() { return "[]"; }
    feed() {}
    finish() { return new Uint8Array([1, 2, 3]); }
    free() { this.freed = true; }
  }
  export function transform_bbox_epsg(_src, _dst, bbox) {
    return Float64Array.from(bbox);
  }
  export function transform_points_epsg(_src, _dst, coords) {
    return Float64Array.from(coords);
  }
`;

if (typeof nodeModule.registerHooks === "function") {
  nodeModule.registerHooks({
    resolve(specifier, context, nextResolve) {
      if (specifier === "@bjorn3/browser_wasi_shim") {
        return { shortCircuit: true, url: MOCK_WASI_URL };
      }
      if (specifier === "./geolibre_wasm.js" || specifier.endsWith("/geolibre_wasm.js")) {
        return { shortCircuit: true, url: MOCK_WASM_URL };
      }
      return nextResolve(specifier, context);
    },
    load(url, context, nextLoad) {
      if (url === MOCK_WASI_URL) {
        return { shortCircuit: true, format: "module", source: mockWasiSource };
      }
      if (url === MOCK_WASM_URL) {
        return { shortCircuit: true, format: "module", source: mockWasmSource };
      }
      return nextLoad(url, context);
    },
  });
} else {
  const loaderSource = `
    export async function resolve(specifier, context, nextResolve) {
      if (specifier === "@bjorn3/browser_wasi_shim") {
        return { shortCircuit: true, url: ${JSON.stringify(MOCK_WASI_URL)} };
      }
      if (specifier === "./geolibre_wasm.js" || specifier.endsWith("/geolibre_wasm.js")) {
        return { shortCircuit: true, url: ${JSON.stringify(MOCK_WASM_URL)} };
      }
      return nextResolve(specifier, context);
    }
    export async function load(url, context, nextLoad) {
      if (url === ${JSON.stringify(MOCK_WASI_URL)}) {
        return { shortCircuit: true, format: "module", source: ${JSON.stringify(mockWasiSource)} };
      }
      if (url === ${JSON.stringify(MOCK_WASM_URL)}) {
        return { shortCircuit: true, format: "module", source: ${JSON.stringify(mockWasmSource)} };
      }
      return nextLoad(url, context);
    }
  `;
  nodeModule.register(`data:text/javascript;base64,${Buffer.from(loaderSource).toString("base64")}`);
}

let importSeq = 0;
async function loadFreshTools() {
  importSeq += 1;
  return import(`../tools.mjs?case=${importSeq}`);
}

const origFetch = globalThis.fetch;
const origWasmCompile = WebAssembly.compile;
const origWasmCompileStreaming = WebAssembly.compileStreaming;
const origWasmInstantiate = WebAssembly.instantiate;
const origCreateImageBitmap = globalThis.createImageBitmap;
const origOffscreenCanvas = globalThis.OffscreenCanvas;

function resetMocks() {
  globalThis.__geolibreToolsMock = {
    initGeoLibreCalls: 0,
    initGeoLibreArgs: [],
    onInitGeoLibre: null,
    onWasiStart: null,
    cogBuilders: [],
    geoTiffReaders: [],
    cogStreams: [],
    pmtilesExtractors: [],
    cogBuilderWriteError: null,
    geoTiffReadError: null,
    cogStreamError: null,
    cogStreamDecodeError: null,
    cogStreamBands: 1,
    cogStreamTiles: null,
  };
  globalThis.fetch = origFetch;
  WebAssembly.compile = origWasmCompile;
  WebAssembly.compileStreaming = origWasmCompileStreaming;
  WebAssembly.instantiate = origWasmInstantiate;
  globalThis.createImageBitmap = origCreateImageBitmap;
  globalThis.OffscreenCanvas = origOffscreenCanvas;
}

function installFakeWasmRuntime() {
  let compileCalls = 0;
  let compileStreamingCalls = 0;
  WebAssembly.compile = async (src) => {
    compileCalls += 1;
    return { fakeModule: true, src };
  };
  WebAssembly.compileStreaming = async (src) => {
    compileStreamingCalls += 1;
    return { fakeModule: true, src };
  };
  WebAssembly.instantiate = async (mod, imports) => ({ mod, imports });
  return {
    get compileCalls() { return compileCalls; },
    get compileStreamingCalls() { return compileStreamingCalls; },
  };
}

function installFakeTileDecoder(tileWidth = 256, tileHeight = 256) {
  globalThis.createImageBitmap = async () => ({
    width: tileWidth,
    height: tileHeight,
    close() {},
  });
  globalThis.OffscreenCanvas = class {
    constructor(w, h) { this.width = w; this.height = h; }
    getContext() {
      const w = this.width;
      const h = this.height;
      return {
        drawImage() {},
        getImageData() {
          const data = new Uint8ClampedArray(w * h * 4);
          for (let i = 0; i < data.length; i += 4) {
            data[i] = 10; data[i + 1] = 20; data[i + 2] = 30; data[i + 3] = 255;
          }
          return { width: w, height: h, data };
        },
      };
    }
  };
}

test.beforeEach(resetMocks);
test.afterEach(resetMocks);

// 1. extractXyzTileSubset respects width/height when resolution is omitted
test("extractXyzTileSubset honors explicit width and height when resolution is omitted", async () => {
  const { extractXyzTileSubset } = await loadFreshTools();
  installFakeTileDecoder(256, 256);
  globalThis.fetch = async () => new Response(new Uint8Array([1, 2, 3]), { status: 200 });

  await extractXyzTileSubset("https://tiles.example/{z}/{x}/{y}.png", {
    zoom: 2,
    bbox: [-10, -10, 10, 10],
    bboxCrs: 3857,
    width: 64,
    height: 32,
  });

  const builder = globalThis.__geolibreToolsMock.cogBuilders.at(-1);
  assert.ok(builder, "expected CogBuilder to be constructed");
  assert.equal(builder.width, 64);
  assert.equal(builder.height, 32);
  assert.equal(builder.bands, 3);
});

// 2. runXyzTileSubsetTool allows --zoom=0 and rejects negative/non-integer zoom
test("runXyzTileSubsetTool allows --zoom=0 and returns exitCode 1 for invalid zoom", async () => {
  const { runTool } = await loadFreshTools();
  installFakeTileDecoder(256, 256);
  const fetchedUrls = [];
  globalThis.fetch = async (url) => {
    fetchedUrls.push(String(url));
    return new Response(new Uint8Array([1, 2, 3]), { status: 200 });
  };

  const ok = await runTool("extract_xyz_tile_subset", {
    args: [
      "--url=https://tiles.example/{z}/{x}/{y}.png",
      "--zoom=0",
      "--bbox=-10,-10,10,10",
      "--bbox_crs=4326",
      "--width=16",
      "--height=16",
    ],
  });
  assert.equal(ok.exitCode, 0, `expected exitCode 0, got stdout: ${ok.stdout.join("\n")}`);
  assert.ok(fetchedUrls.includes("https://tiles.example/0/0/0.png"));

  const neg = await runTool("extract_xyz_tile_subset", {
    args: [
      "--url=https://tiles.example/{z}/{x}/{y}.png",
      "--zoom=-1",
      "--bbox=-10,-10,10,10",
      "--bbox_crs=4326",
    ],
  });
  assert.equal(neg.exitCode, 1);
  assert.match(neg.stdout.join("\n"), /zoom/i);
  assert.deepEqual(neg.files, {});

  const frac = await runTool("extract_xyz_tile_subset", {
    args: [
      "--url=https://tiles.example/{z}/{x}/{y}.png",
      "--zoom=1.5",
      "--bbox=-10,-10,10,10",
      "--bbox_crs=4326",
    ],
  });
  assert.equal(frac.exitCode, 1);
  assert.match(frac.stdout.join("\n"), /zoom/i);
  assert.deepEqual(frac.files, {});
});

// 3. Intercepted tools return { exitCode: 1 } on invalid flags instead of rejecting
test("intercepted tools return { exitCode: 1 } consistently on flag validation errors", async () => {
  const { runTool } = await loadFreshTools();

  const cases = [
    ["extract_cog_subset", ["--bbox=invalid"]],
    ["extract_cog_subset", ["--bbox=0,0,1,1", "--output_crs=abc"]],
    ["extract_wms_subset", ["--bbox=invalid"]],
    ["extract_wms_subset", ["--bbox=0,0,1,1", "--width=0"]],
    ["extract_xyz_tile_subset", ["--bbox=invalid"]],
    ["extract_xyz_tile_subset", ["--bbox=0,0,1,1", "--height=-5"]],
    ["pmtiles_extract", ["--bbox=invalid"]],
    ["pmtiles_extract", ["--bbox=0,0,1,1", "--min_zoom=99"]],
  ];

  for (const [tool, args] of cases) {
    const res = await runTool(tool, { args });
    assert.equal(res.exitCode, 1, `${tool} ${args.join(" ")} should return exitCode 1`);
    assert.ok(res.stdout.length > 0 && res.stdout[0].length > 0, `${tool} should report error message`);
    assert.deepEqual(res.files, {}, `${tool} should return empty files on error`);
  }
});

// 4. materializeInput checks resp.ok, passes timeout signal, and handles BufferSource views
test("materializeInput checks HTTP status, passes AbortSignal, and slices ArrayBufferView inputs", async () => {
  const { initTools, runTool } = await loadFreshTools();
  installFakeWasmRuntime();
  await initTools(new Uint8Array([0, 97, 115, 109]));

  let seenSignal = null;
  globalThis.fetch = async (_url, opts) => {
    seenSignal = opts?.signal ?? null;
    return new Response("Not Found", { status: 404 });
  };

  await assert.rejects(
    () => runTool("slope", { input: { "dem.tif": "https://example.com/missing.tif" } }),
    /HTTP 404 fetching https:\/\/example\.com\/missing\.tif/,
  );
  assert.ok(seenSignal instanceof AbortSignal, "expected AbortSignal timeout on input fetch");

  // Sub-views (DataView, Int16Array, Uint8Array subarray) must preserve exact byte slices
  const backing = new Uint8Array([10, 20, 30, 40, 50, 60, 70, 80]);
  const dv = new DataView(backing.buffer, 2, 4);        // [30, 40, 50, 60]
  const i16 = new Int16Array(backing.buffer, 2, 2);     // raw bytes [30, 40, 50, 60]
  const sub = backing.subarray(2, 6);                   // [30, 40, 50, 60]

  const captured = {};
  globalThis.__geolibreToolsMock.onWasiStart = ({ work }) => {
    for (const [name, entry] of work.dir.contents) {
      captured[name] = Array.from(entry.data);
    }
    return 0;
  };

  const res = await runTool("slope", {
    input: { "dv.bin": dv, "i16.bin": i16, "sub.bin": sub },
  });
  assert.equal(res.exitCode, 0);
  assert.deepEqual(captured["dv.bin"], [30, 40, 50, 60]);
  assert.deepEqual(captured["i16.bin"], [30, 40, 50, 60]);
  assert.deepEqual(captured["sub.bin"], [30, 40, 50, 60]);
});

// 5. exec() nested input paths, path validation, nested exclusion, Object.hasOwn, and __proto__ safety
test("exec() builds nested Directory trees, excludes nested inputs, rejects unsafe paths, and guards __proto__", async () => {
  const { initTools, runTool } = await loadFreshTools();
  installFakeWasmRuntime();
  await initTools(new Uint8Array([0, 97, 115, 109]));

  let sawNestedDir = false;
  let sawNestedBytes = null;
  globalThis.__geolibreToolsMock.onWasiStart = ({ work, File, Directory }) => {
    const sub = work.dir.contents.get("sub");
    const nested = sub instanceof Directory ? sub.contents.get("nested") : null;
    const dem = nested instanceof Directory ? nested.contents.get("dem.tif") : null;
    if (dem instanceof File) {
      sawNestedDir = true;
      sawNestedBytes = Array.from(dem.data);
      // Write a sibling output inside the nested directory and a __proto__ file at root
      nested.contents.set("out.tif", new File(new Uint8Array([9, 8, 7])));
      work.dir.contents.set("__proto__", new File(new Uint8Array([1, 2])));
    }
    return 0;
  };

  const res = await runTool("slope", {
    input: { "sub/nested/dem.tif": new Uint8Array([1, 2, 3, 4]) },
  });
  assert.equal(res.exitCode, 0);
  assert.equal(sawNestedDir, true, "expected nested Directory entries under /work");
  assert.deepEqual(sawNestedBytes, [1, 2, 3, 4]);
  assert.equal(Object.hasOwn(res.files, "sub/nested/dem.tif"), false, "nested input must be excluded from output files");
  assert.deepEqual(Array.from(res.files["sub/nested/out.tif"]), [9, 8, 7]);

  // Prototype safety for __proto__ output filename
  assert.equal(Object.getPrototypeOf(res.files), Object.prototype);
  assert.equal(Object.hasOwn(res.files, "__proto__"), true);
  assert.deepEqual(Array.from(res.files["__proto__"]), [1, 2]);
  assert.equal(({}).polluted, undefined);

  // Invalid input paths must be rejected
  for (const badPath of ["", "/abs.tif", "../escape.tif", "a/../b.tif", "sub//dem.tif", "sub/", "."]) {
    await assert.rejects(
      () => runTool("slope", { input: { [badPath]: new Uint8Array([1]) } }),
      /invalid input file path/,
      `expected path ${JSON.stringify(badPath)} to be rejected`,
    );
  }
});

test("resolveCogSubsetSource and resolvePmtilesSource use Object.hasOwn and reject empty inputPath", async () => {
  const { runTool } = await loadFreshTools();

  // Inherited prototype keys like "toString" must not match inputFiles
  const cogProto = await runTool("extract_cog_subset", {
    args: ["--input=/work/toString", "--bbox=0,0,1,1", "--bbox_crs=4326"],
    input: {},
  });
  assert.equal(cogProto.exitCode, 1);
  assert.match(cogProto.stdout.join("\n"), /not found/i);

  const pmtilesProto = await runTool("pmtiles_extract", {
    args: ["--input=/work/toString", "--bbox=0,0,1,1"],
    input: {},
  });
  assert.equal(pmtilesProto.exitCode, 1);
  assert.match(pmtilesProto.stdout.join("\n"), /not found/i);

  // Empty or bare --input=/work/ must NOT silently resolve to "subset.tif"
  const cogEmptyWork = await runTool("extract_cog_subset", {
    args: ["--input=/work/", "--bbox=0,0,1,1", "--bbox_crs=4326"],
    input: { "subset.tif": new Uint8Array([1, 2, 3, 4]) },
  });
  assert.equal(cogEmptyWork.exitCode, 1);
  assert.match(cogEmptyWork.stdout.join("\n"), /not found/i);

  const cogBareInput = await runTool("extract_cog_subset", {
    args: ["--input", "--bbox=0,0,1,1", "--bbox_crs=4326"],
    input: { "subset.tif": new Uint8Array([1, 2, 3, 4]) },
  });
  assert.equal(cogBareInput.exitCode, 1);
  assert.match(cogBareInput.stdout.join("\n"), /provide either/i);
});

// 6. WMS 1.3.x BBOX axis order for lat-first geographic CRSs
test("extractWmsSubset uses [ymin,xmin,ymax,xmax] BBOX for WMS 1.3.x lat-first geographic CRSs", async () => {
  const { extractWmsSubset } = await loadFreshTools();
  const requested = [];
  globalThis.fetch = async (url) => {
    requested.push(new URL(String(url)));
    return new Response(new Uint8Array([0x49, 0x49, 42, 0]), {
      status: 200,
      headers: { "content-type": "image/tiff" },
    });
  };

  for (const epsg of [4326, 4269, 4258]) {
    await extractWmsSubset("https://wms.example/ows", {
      layers: "dem",
      bbox: [10, 45, 11, 46],
      bboxCrs: epsg,
      version: "1.3.0",
      width: 8,
      height: 8,
    });
    const url = requested.at(-1);
    assert.equal(url.searchParams.get("CRS"), `EPSG:${epsg}`);
    assert.equal(url.searchParams.get("BBOX"), "45,10,46,11", `WMS 1.3.0 EPSG:${epsg} must swap BBOX axes`);
  }

  // WMS 1.1.1 keeps lon,lat order
  await extractWmsSubset("https://wms.example/ows", {
    layers: "dem",
    bbox: [10, 45, 11, 46],
    bboxCrs: 4326,
    version: "1.1.1",
    width: 8,
    height: 8,
  });
  assert.equal(requested.at(-1).searchParams.get("SRS"), "EPSG:4326");
  assert.equal(requested.at(-1).searchParams.get("BBOX"), "10,45,11,46");

  // WMS 1.3.0 with projected CRS (3857) keeps x,y order
  await extractWmsSubset("https://wms.example/ows", {
    layers: "dem",
    bbox: [1000, 2000, 3000, 4000],
    bboxCrs: 3857,
    version: "1.3.0",
    width: 8,
    height: 8,
  });
  assert.equal(requested.at(-1).searchParams.get("CRS"), "EPSG:3857");
  assert.equal(requested.at(-1).searchParams.get("BBOX"), "1000,2000,3000,4000");
});

// 7. initTools() deduplication + BufferSource + rejection reset, initLibrary() reset, and .free() cleanup
test("initTools deduplicates concurrent calls, accepts any BufferSource, and resets on rejection", async () => {
  const { initTools } = await loadFreshTools();
  let compileCount = 0;
  let failNext = false;

  WebAssembly.compile = async (src) => {
    compileCount += 1;
    if (failNext) {
      failNext = false;
      throw new Error("compile boom");
    }
    return { modId: compileCount, src };
  };

  // Failure resets _modulePromise so a retry succeeds
  failNext = true;
  await assert.rejects(() => initTools(new Uint8Array([1, 2, 3])), /compile boom/);

  // Concurrent calls share a single compile invocation and accept DataView BufferSource
  compileCount = 0;
  let unblock;
  WebAssembly.compile = async (src) => {
    compileCount += 1;
    await new Promise((resolve) => { unblock = resolve; });
    return { modId: compileCount, src };
  };
  const dv = new DataView(new ArrayBuffer(8), 0, 8);
  const p1 = initTools(dv);
  const p2 = initTools(dv);
  assert.equal(compileCount, 1, "concurrent initTools calls must share a single WebAssembly.compile");
  unblock();
  const [m1, m2] = await Promise.all([p1, p2]);
  assert.equal(m1, m2);
  assert.equal(m1.src, dv);
});

test("initLibrary resets cached promise on rejection so subsequent calls retry", async () => {
  const { extractWmsSubset } = await loadFreshTools();
  let shouldFail = true;
  globalThis.__geolibreToolsMock.onInitGeoLibre = async () => {
    if (shouldFail) {
      shouldFail = false;
      throw new Error("wasm init failed");
    }
  };
  globalThis.fetch = async () => new Response(new Uint8Array([0x49, 0x49, 42, 0]), {
    status: 200,
    headers: { "content-type": "image/tiff" },
  });

  await assert.rejects(
    () => extractWmsSubset("https://wms.example/ows", {
      layers: "dem", bbox: [0, 0, 1, 1], bboxCrs: 4326, width: 2, height: 2,
    }),
    /wasm init failed/,
  );

  // Second call must retry initGeoLibre() instead of replaying the rejected promise
  const out = await extractWmsSubset("https://wms.example/ows", {
    layers: "dem", bbox: [0, 0, 1, 1], bboxCrs: 4326, width: 2, height: 2,
  });
  assert.ok(out instanceof Uint8Array);
  assert.equal(globalThis.__geolibreToolsMock.initGeoLibreCalls, 2);
});

test("CogStream, GeoTiffReader, and CogBuilder are freed on both success and error", async () => {
  const { extractWmsSubset, extractCogSubset } = await loadFreshTools();
  globalThis.fetch = async () => new Response(new Uint8Array([0x49, 0x49, 42, 0]), {
    status: 200,
    headers: { "content-type": "image/tiff" },
  });

  // WMS success frees GeoTiffReader and CogBuilder
  await extractWmsSubset("https://wms.example/ows", {
    layers: "dem", bbox: [0, 0, 1, 1], bboxCrs: 4326, width: 2, height: 2,
  });
  assert.equal(globalThis.__geolibreToolsMock.geoTiffReaders.at(-1).freed, true);
  assert.equal(globalThis.__geolibreToolsMock.cogBuilders.at(-1).freed, true);

  // WMS reader error still frees GeoTiffReader
  globalThis.__geolibreToolsMock.geoTiffReadError = new Error("read failed");
  await assert.rejects(
    () => extractWmsSubset("https://wms.example/ows", {
      layers: "dem", bbox: [0, 0, 1, 1], bboxCrs: 4326, width: 2, height: 2,
    }),
    /read failed/,
  );
  assert.equal(globalThis.__geolibreToolsMock.geoTiffReaders.at(-1).freed, true);
  globalThis.__geolibreToolsMock.geoTiffReadError = null;

  // CogBuilder error still frees CogBuilder
  globalThis.__geolibreToolsMock.cogBuilderWriteError = new Error("write failed");
  await assert.rejects(
    () => extractWmsSubset("https://wms.example/ows", {
      layers: "dem", bbox: [0, 0, 1, 1], bboxCrs: 4326, width: 2, height: 2,
    }),
    /write failed/,
  );
  assert.equal(globalThis.__geolibreToolsMock.cogBuilders.at(-1).freed, true);
  globalThis.__geolibreToolsMock.cogBuilderWriteError = null;

  // COG subset success frees CogStream and CogBuilder
  await extractCogSubset(new Uint8Array(64), { bbox: [0, 0, 2, 2], bboxCrs: 4326 });
  assert.equal(globalThis.__geolibreToolsMock.cogStreams.at(-1).freed, true);
  assert.equal(globalThis.__geolibreToolsMock.cogBuilders.at(-1).freed, true);

  // COG subset error still frees CogStream
  globalThis.__geolibreToolsMock.cogStreamDecodeError = new Error("decode failed");
  await assert.rejects(
    () => extractCogSubset(new Uint8Array(64), { bbox: [0, 0, 2, 2], bboxCrs: 4326 }),
    /decode failed/,
  );
  assert.equal(globalThis.__geolibreToolsMock.cogStreams.at(-1).freed, true);
});

test("extractCogSubset writes only the requested bands, in order", async () => {
  const { extractCogSubset, runTool } = await loadFreshTools();
  const mock = globalThis.__geolibreToolsMock;
  mock.cogStreamBands = 3;
  const source = new Uint8Array(64);
  // Pixels 8, 9, 12 and 13 of the 4x4 tile: the lower left 2x2 corner.
  const opts = { bbox: [0, 0, 2, 2], bboxCrs: 4326 };
  const written = () => [mock.cogBuilders.at(-1).bands, Array.from(mock.cogBuilders.at(-1).writtenData)];

  await extractCogSubset(source, { ...opts, bands: [2] });
  assert.deepEqual(written(), [1, [28, 29, 32, 33]]);

  await extractCogSubset(source, { ...opts, bands: [3, 1] });
  assert.deepEqual(written(), [2, [38, 18, 39, 19, 42, 22, 43, 23]]);

  await extractCogSubset(source, { ...opts, bands: [2], outputCrs: 3857 });
  assert.deepEqual(written(), [1, [28, 29, 32, 33]]);

  await extractCogSubset(source, opts);
  assert.equal(written()[0], 3);

  const tool = await runTool("extract_cog_subset", {
    args: ["--input=/work/a.tif", "--bbox=0,0,2,2", "--bbox_crs=4326", "--bands=3, 1"],
    input: { "a.tif": source },
  });
  assert.equal(tool.exitCode, 0);
  assert.equal(written()[0], 2);

  for (const flag of ["--bands=0", "--bands=1,,2", "--bands=1.5", "--bands=x", "--bands"]) {
    const res = await runTool("extract_cog_subset", {
      args: ["--input=/work/a.tif", "--bbox=0,0,2,2", "--bbox_crs=4326", flag],
      input: { "a.tif": source },
    });
    assert.equal(res.exitCode, 1, flag);
    assert.match(res.stdout.join("\n"), /--bands must be 1-based/, flag);
    assert.deepEqual(res.files, {}, flag);
  }

  await assert.rejects(() => extractCogSubset(source, { ...opts, bands: [4] }), /band 4 out of range: the COG has 3/);
  await assert.rejects(() => extractCogSubset(source, { ...opts, bands: [] }), /opts\.bands/);
  await assert.rejects(() => extractCogSubset(source, { ...opts, bands: Array(1) }), /opts\.bands/);
  await assert.rejects(() => extractCogSubset(source, { ...opts, bands: "2" }), /opts\.bands/);
});

// 8. listTools() and listManifests() check exitCode !== 0
test("listTools and listManifests throw on non-zero WASI exitCode", async () => {
  const { initTools, listTools, listManifests } = await loadFreshTools();
  installFakeWasmRuntime();
  await initTools(new Uint8Array([0, 97, 115, 109]));

  globalThis.__geolibreToolsMock.onWasiStart = ({ stderr }) => {
    stderr.writeLine("fatal: corrupted wasm state");
    return 2;
  };

  await assert.rejects(
    () => listTools(),
    (err) => {
      assert.ok(err instanceof Error);
      assert.match(err.message, /exit 2/);
      assert.match(err.message, /fatal: corrupted wasm state/);
      return true;
    },
  );

  await assert.rejects(
    () => listManifests(),
    (err) => {
      assert.ok(err instanceof Error);
      assert.notEqual(err.name, "SyntaxError", "must not leak raw JSON SyntaxError");
      assert.match(err.message, /exit 2/);
      assert.match(err.message, /fatal: corrupted wasm state/);
      return true;
    },
  );
});

// 9. JS-injected manifests carry taxonomy, io_role, data_kind, and schema.kind
test("JS-injected manifests include taxonomy, io_role, data_kind, and schema.kind", async () => {
  const { initTools, listManifests } = await loadFreshTools();
  installFakeWasmRuntime();
  await initTools(new Uint8Array([0, 97, 115, 109]));

  globalThis.__geolibreToolsMock.onWasiStart = ({ stdout }) => {
    stdout.writeLine(JSON.stringify([
      {
        id: "pmtiles_extract",
        display_name: "PMTiles Extract",
        summary: "Extract PMTiles",
        params: [
          { name: "input", required: true, io_role: "input", data_kind: "vector", schema: { kind: "input" } },
          { name: "output", required: true, io_role: "output", data_kind: "vector", schema: { kind: "output" } },
        ],
      },
    ]));
    return 0;
  };

  const manifests = await listManifests();
  for (const id of ["extract_cog_subset", "extract_wms_subset", "extract_xyz_tile_subset"]) {
    const m = manifests.find((item) => item.id === id);
    assert.ok(m, `missing manifest for ${id}`);
    assert.deepEqual(m.taxonomy, { category: "Raster", subcategory: "General" });
    const outParam = m.params.find((p) => p.name === "output");
    assert.equal(outParam?.io_role, "output");
    assert.equal(outParam?.data_kind, "raster");
    assert.equal(outParam?.schema?.kind, "output");
    for (const p of m.params) {
      assert.ok(p.data_kind, `${id}.${p.name} should declare data_kind`);
      assert.ok(p.schema?.kind, `${id}.${p.name} should declare schema.kind`);
      assert.equal(p.schema.type, undefined, `${id}.${p.name} must not use schema.type`);
    }
  }

  const cogInput = manifests.find((m) => m.id === "extract_cog_subset").params.find((p) => p.name === "input");
  assert.equal(cogInput.io_role, "input");
  assert.equal(cogInput.data_kind, "raster");

  const pmtiles = manifests.find((m) => m.id === "pmtiles_extract");
  const urlParam = pmtiles.params.find((p) => p.name === "url");
  assert.equal(urlParam.data_kind, "string");
  assert.equal(urlParam.schema.kind, "string");
  assert.equal(urlParam.schema.type, undefined);
});

// 10. download_osm_vector validates overpass_profile explicitly
test("download_osm_vector rejects unknown and prototype-inherited overpass_profile", async () => {
  const { runTool } = await loadFreshTools();
  for (const bad of ["typo", "toString", "constructor", "__proto__"]) {
    const res = await runTool("download_osm_vector", {
      args: [
        "--west=-1", "--south=-1", "--east=1", "--north=1",
        "--output=/work/out.geojson",
        `--overpass_profile=${bad}`,
      ],
    });
    assert.equal(res.exitCode, 1, `expected failure for profile ${bad}`);
    assert.match(res.stdout.join("\n"), /unsupported overpass_profile/i);
  }
});

// 11. initLibrary forwards wasm bytes to initGeoLibre for Node.js usage
test("initLibrary forwards source argument to initGeoLibre and caches the result", async () => {
  const { initLibrary } = await loadFreshTools();
  const fakeBytes = new Uint8Array([0, 97, 115, 109, 1, 0, 0, 0]);
  await initLibrary(fakeBytes);
  await initLibrary(new Uint8Array([9, 9, 9]));
  assert.equal(globalThis.__geolibreToolsMock.initGeoLibreCalls, 1);
  assert.equal(globalThis.__geolibreToolsMock.initGeoLibreArgs[0], fakeBytes);
});

// 12. extractXyzTileSubset and extractCogSubset fetch tiles with bounded concurrency
test("extractXyzTileSubset and extractCogSubset fetch tiles concurrently within concurrency cap", async () => {
  const { extractXyzTileSubset, extractCogSubset } = await loadFreshTools();
  installFakeTileDecoder(256, 256);

  let inFlight = 0;
  let peak = 0;
  globalThis.fetch = async () => {
    inFlight += 1;
    peak = Math.max(peak, inFlight);
    await new Promise((resolve) => setTimeout(resolve, 15));
    inFlight -= 1;
    return new Response(new Uint8Array([1, 2, 3]), { status: 200 });
  };

  // Zoom 3 over [-170, -70, 170, 70] covers > 10 tiles.
  await extractXyzTileSubset("https://tiles.example/{z}/{x}/{y}.png", {
    zoom: 3,
    bbox: [-170, -70, 170, 70],
    bboxCrs: 4326,
    width: 16,
    height: 16,
    concurrency: 4,
  });
  assert.ok(peak > 1, `expected concurrent XYZ tile fetches, saw peak=${peak}`);
  assert.ok(peak <= 4, `expected XYZ concurrency <= 4, saw peak=${peak}`);

  // COG concurrent range fetches
  inFlight = 0;
  peak = 0;
  globalThis.__geolibreToolsMock.cogStreamTiles = Array.from({ length: 8 }, (_, i) => ({
    col: 0,
    row: 0,
    offset: 100 + i * 16,
    length: 16,
  }));
  globalThis.fetch = async (_url, opts) => {
    const range = opts?.headers?.get?.("Range") ?? "";
    if (range.startsWith("bytes=0-")) {
      return new Response(new Uint8Array(64), { status: 206 });
    }
    inFlight += 1;
    peak = Math.max(peak, inFlight);
    await new Promise((resolve) => setTimeout(resolve, 15));
    inFlight -= 1;
    return new Response(new Uint8Array(16), { status: 206 });
  };

  await extractCogSubset("https://cog.example/test.tif", {
    bbox: [0, 0, 2, 2],
    bboxCrs: 4326,
    concurrency: 3,
  });
  assert.ok(peak > 1, `expected concurrent COG range fetches, saw peak=${peak}`);
  assert.ok(peak <= 3, `expected COG concurrency <= 3, saw peak=${peak}`);
});
