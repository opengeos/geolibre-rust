"""Offline hardening and regression tests for ``geolibre_wasm._core``.

These tests compile tiny WASI modules from WAT via ``wasmtime.wat2wasm`` so
they run deterministically without downloading ``geolibre-cli.wasm``.
"""

from __future__ import annotations

import gzip
import hashlib
import json
import os
import tempfile
from pathlib import Path

import pytest
import wasmtime

import geolibre_wasm
from geolibre_wasm import _core, _pmtiles


def _compile_wat(tmp_path: Path, name: str, wat: str) -> Path:
    wasm_path = tmp_path / f"{name}.wasm"
    wasm_path.write_bytes(wasmtime.wat2wasm(wat))
    return wasm_path


_NOOP_WAT = """
(module
  (func (export "_start"))
)
"""

_EXIT_CODE_WAT_TEMPLATE = """
(module
  (import "wasi_snapshot_preview1" "proc_exit"
    (func $proc_exit (param i32)))
  (import "wasi_snapshot_preview1" "fd_write"
    (func $fd_write (param i32 i32 i32 i32) (result i32)))
  (memory (export "memory") 1)
  (data (i32.const 64) "boom error\\n")
  (func (export "_start")
    (i32.store (i32.const 0) (i32.const 64))
    (i32.store (i32.const 4) (i32.const 11))
    (drop (call $fd_write (i32.const 2) (i32.const 0) (i32.const 1) (i32.const 32)))
    (call $proc_exit (i32.const {code}))
  )
)
"""

_STDOUT_STDERR_AND_CAPTURE_CHECK_WAT = """
(module
  (import "wasi_snapshot_preview1" "fd_write"
    (func $fd_write (param i32 i32 i32 i32) (result i32)))
  (import "wasi_snapshot_preview1" "path_open"
    (func $path_open
      (param i32 i32 i32 i32 i32 i64 i64 i32 i32) (result i32)))
  (import "wasi_snapshot_preview1" "fd_close"
    (func $fd_close (param i32) (result i32)))
  (memory (export "memory") 1)
  ;; stdout payload (28 bytes)
  (data (i32.const 64) "stdout-line-1\\nstdout-line-2\\n")
  ;; stderr payload (14 bytes)
  (data (i32.const 128) "stderr-line-1\\n")
  ;; capture filename inside old /work layout (16 bytes)
  (data (i32.const 192) ".geolibre-stdout")
  ;; marker filename if guest could see .geolibre-stdout (15 bytes)
  (data (i32.const 224) "saw_capture.txt")
  (func (export "_start")
    (local $err i32)
    ;; write stdout
    (i32.store (i32.const 0) (i32.const 64))
    (i32.store (i32.const 4) (i32.const 28))
    (drop (call $fd_write (i32.const 1) (i32.const 0) (i32.const 1) (i32.const 32)))
    ;; write stderr
    (i32.store (i32.const 16) (i32.const 128))
    (i32.store (i32.const 20) (i32.const 14))
    (drop (call $fd_write (i32.const 2) (i32.const 16) (i32.const 1) (i32.const 36)))
    ;; try to open .geolibre-stdout inside /work (fd=3)
    (local.set $err
      (call $path_open
        (i32.const 3)
        (i32.const 0)
        (i32.const 192) (i32.const 16)
        (i32.const 0)
        (i64.const 2)
        (i64.const 0)
        (i32.const 0)
        (i32.const 40)))
    (if (i32.eqz (local.get $err))
      (then
        (drop (call $fd_close (i32.load (i32.const 40))))
        ;; create saw_capture.txt to signal the leak
        (local.set $err
          (call $path_open
            (i32.const 3)
            (i32.const 0)
            (i32.const 224) (i32.const 15)
            (i32.const 1)
            (i64.const 64)
            (i64.const 0)
            (i32.const 0)
            (i32.const 44)))
        (if (i32.eqz (local.get $err))
          (then
            (drop (call $fd_close (i32.load (i32.const 44))))))))
  )
)
"""

_SYMLINK_AND_OUTPUT_WAT = """
(module
  (import "wasi_snapshot_preview1" "path_symlink"
    (func $path_symlink (param i32 i32 i32 i32 i32) (result i32)))
  (import "wasi_snapshot_preview1" "path_open"
    (func $path_open
      (param i32 i32 i32 i32 i32 i64 i64 i32 i32) (result i32)))
  (import "wasi_snapshot_preview1" "fd_write"
    (func $fd_write (param i32 i32 i32 i32) (result i32)))
  (import "wasi_snapshot_preview1" "fd_close"
    (func $fd_close (param i32) (result i32)))
  (memory (export "memory") 1)
  (data (i32.const 64) "../secret.txt")
  (data (i32.const 96) "leak1.txt")
  (data (i32.const 128) "../../secret.txt")
  (data (i32.const 160) "leak2.txt")
  (data (i32.const 192) "in.txt")
  (data (i32.const 224) "inner_sym.txt")
  (data (i32.const 256) "real_out.txt")
  (data (i32.const 288) "ok")
  (func (export "_start")
    (local $err i32)
    ;; create symlinks pointing outside and inside /work
    (drop (call $path_symlink
      (i32.const 64) (i32.const 13) (i32.const 3) (i32.const 96) (i32.const 9)))
    (drop (call $path_symlink
      (i32.const 128) (i32.const 16) (i32.const 3) (i32.const 160) (i32.const 9)))
    (drop (call $path_symlink
      (i32.const 192) (i32.const 6) (i32.const 3) (i32.const 224) (i32.const 13)))
    ;; create a legitimate regular output file
    (local.set $err
      (call $path_open
        (i32.const 3)
        (i32.const 0)
        (i32.const 256) (i32.const 12)
        (i32.const 1)
        (i64.const 64)
        (i64.const 0)
        (i32.const 0)
        (i32.const 40)))
    (if (i32.eqz (local.get $err))
      (then
        (i32.store (i32.const 0) (i32.const 288))
        (i32.store (i32.const 4) (i32.const 2))
        (drop (call $fd_write
          (i32.load (i32.const 40)) (i32.const 0) (i32.const 1) (i32.const 32)))
        (drop (call $fd_close (i32.load (i32.const 40))))))
  )
)
"""

_TRAP_LINES = (
    "".join(f"line-{i:02d}\n" for i in range(1, 16))
    + "\n\n"
)

_TRAP_WAT = f"""
(module
  (import "wasi_snapshot_preview1" "fd_write"
    (func $fd_write (param i32 i32 i32 i32) (result i32)))
  (memory (export "memory") 1)
  (data (i32.const 64) "{_TRAP_LINES.replace(chr(10), chr(92) + 'n')}")
  (func (export "_start")
    (i32.store (i32.const 0) (i32.const 64))
    (i32.store (i32.const 4) (i32.const {len(_TRAP_LINES)}))
    (drop (call $fd_write (i32.const 2) (i32.const 0) (i32.const 1) (i32.const 32)))
    unreachable
  )
)
"""


@pytest.mark.parametrize(
    "bad_key",
    [
        "",
        ".",
        "./",
        "./.",
        "..",
        "../escape.tif",
        "sub/../../escape.tif",
        "sub\\..\\escape.tif",
        "/etc/passwd",
        "\\etc\\passwd",
        "C:dem.tif",
        "C:/dem.tif",
        "c:\\dem.tif",
        "sub/",
        "bad\x00name.tif",
    ],
)
def test_input_path_traversal_rejected(tmp_path: Path, bad_key: str) -> None:
    wasm = _compile_wat(tmp_path, "noop", _NOOP_WAT)
    with pytest.raises(ValueError):
        geolibre_wasm.run_tool("noop", input={bad_key: b"data"}, wasm_path=wasm)


def test_input_path_normalization_excludes_inputs_from_outputs(tmp_path: Path) -> None:
    wasm = _compile_wat(tmp_path, "noop_norm", _NOOP_WAT)
    res = geolibre_wasm.run_tool(
        "noop",
        input={
            "./dem.tif": b"dem-bytes",
            "sub/./nested.tif": b"nested-bytes",
            "dir\\win.tif": b"win-bytes",
        },
        wasm_path=wasm,
    )
    assert res.exit_code == 0
    assert res.files == {}


def test_symlink_escape_skipped_on_output_collection(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    wasm = _compile_wat(tmp_path, "symlink_out", _SYMLINK_AND_OUTPUT_WAT)
    secret = tmp_path / "secret.txt"
    secret.write_bytes(b"TOP_SECRET")

    run_dir = tmp_path / "run"

    def fake_mkdtemp(prefix: str = "") -> str:
        run_dir.mkdir(parents=True, exist_ok=True)
        return str(run_dir)

    monkeypatch.setattr(tempfile, "mkdtemp", fake_mkdtemp)

    res = geolibre_wasm.run_tool("sym", input={"in.txt": b"input"}, wasm_path=wasm)
    assert res.exit_code == 0
    assert res.files == {"real_out.txt": b"ok"}
    assert not run_dir.exists()


def test_stdout_and_stderr_captured_separately_outside_work(tmp_path: Path) -> None:
    wasm = _compile_wat(tmp_path, "stdio", _STDOUT_STDERR_AND_CAPTURE_CHECK_WAT)
    res = geolibre_wasm.run_tool("stdio", wasm_path=wasm)
    assert res.exit_code == 0
    assert res.stdout == ["stdout-line-1", "stdout-line-2", "stderr-line-1"]
    assert "saw_capture.txt" not in res.files


def test_wasm_trap_raises_runtime_error_with_tail(tmp_path: Path) -> None:
    wasm = _compile_wat(tmp_path, "trap", _TRAP_WAT)
    with pytest.raises(RuntimeError) as exc_info:
        geolibre_wasm.run_tool("crashing_tool", wasm_path=wasm)

    msg = str(exc_info.value)
    assert msg.startswith("crashing_tool crashed:")
    assert isinstance(exc_info.value.__cause__, wasmtime.Trap)
    # Last 12 non-empty lines (line-04..line-15) are included; earlier lines are not.
    assert "line-03" not in msg
    assert "line-04" in msg
    assert "line-15" in msg


def test_nonzero_proc_exit_returns_exit_code(tmp_path: Path) -> None:
    wasm = _compile_wat(tmp_path, "exit7", _EXIT_CODE_WAT_TEMPLATE.format(code=7))
    res = geolibre_wasm.run_tool("exit7", wasm_path=wasm)
    assert res.exit_code == 7
    assert "boom error" in res.stdout


def test_list_tools_and_manifests_raise_on_nonzero_exit(tmp_path: Path) -> None:
    wasm = _compile_wat(tmp_path, "fail_meta", _EXIT_CODE_WAT_TEMPLATE.format(code=2))
    with pytest.raises(RuntimeError, match="exit code 2"):
        geolibre_wasm.list_tools(wasm_path=wasm)
    with pytest.raises(RuntimeError, match="exit code 2"):
        geolibre_wasm.list_manifests(wasm_path=wasm)


def test_download_runtime_rejects_corrupt_wasm_and_uses_unique_temp(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    target = tmp_path / "runtime.wasm"

    def serve_with_checksum(payload: bytes):
        digest = hashlib.sha256(payload).hexdigest()
        sums = f"{digest}  {_core._ASSET}\n".encode("utf-8")

        def _fake(url: str, timeout: int) -> bytes:
            return sums if url.endswith("SHA256SUMS.txt") else payload

        return _fake

    # 1. Invalid magic rejected (even if checksum matched).
    monkeypatch.setattr(_core, "_http_get", serve_with_checksum(b"<html>404</html>"))
    with pytest.raises(RuntimeError, match="not a valid WASM module"):
        geolibre_wasm.download_runtime(target)
    assert not target.exists()
    assert list(tmp_path.iterdir()) == []

    # 2. Valid magic but truncated/corrupt module rejected by Module.validate.
    monkeypatch.setattr(
        _core, "_http_get", serve_with_checksum(b"\x00asm\x01\x00\x00\x00\xff")
    )
    with pytest.raises(RuntimeError, match="not a valid WASM module"):
        geolibre_wasm.download_runtime(target)
    assert not target.exists()
    assert list(tmp_path.iterdir()) == []

    # 3. Valid module written via unique temp file (not fixed ".download").
    valid_wasm = wasmtime.wat2wasm("(module)")
    monkeypatch.setattr(_core, "_http_get", serve_with_checksum(valid_wasm))
    replaced: list[tuple[str, Path]] = []
    real_replace = os.replace

    def spy_replace(src, dst):
        replaced.append((str(src), Path(dst)))
        return real_replace(src, dst)

    monkeypatch.setattr(os, "replace", spy_replace)
    out = geolibre_wasm.download_runtime(target)
    assert out == str(target)
    assert target.read_bytes() == valid_wasm
    assert len(replaced) == 1
    tmp_name = Path(replaced[0][0]).name
    assert tmp_name.startswith("runtime.wasm.")
    assert tmp_name.endswith(".tmp")
    assert tmp_name != "runtime.wasm.download"
    assert list(tmp_path.iterdir()) == [target]

    # 4. Failed replace cleans up the temp file.
    target2 = tmp_path / "runtime2.wasm"

    def fail_replace(src, dst):
        raise OSError("simulated replace failure")

    monkeypatch.setattr(os, "replace", fail_replace)
    with pytest.raises(OSError, match="simulated replace failure"):
        geolibre_wasm.download_runtime(target2)
    assert not target2.exists()
    assert list(tmp_path.iterdir()) == [target]


def test_runtime_version_matches_package_version() -> None:
    assert geolibre_wasm.RUNTIME_VERSION == f"v{geolibre_wasm.__version__}"


def test_materialize_input_case_insensitive_url_and_missing_path(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    fetched: list[str] = []

    def fake_get(url: str, timeout: int) -> bytes:
        fetched.append(url)
        return b"remote-bytes"

    monkeypatch.setattr(_core, "_http_get", fake_get)
    assert _core._materialize_input("HTTPS://example.com/dem.tif") == b"remote-bytes"
    assert _core._materialize_input("HTTP://example.com/a.tif") == b"remote-bytes"
    assert fetched == ["HTTPS://example.com/dem.tif", "HTTP://example.com/a.tif"]

    missing = tmp_path / "does-not-exist.tif"
    with pytest.raises(FileNotFoundError, match="does-not-exist.tif"):
        _core._materialize_input(missing)


def test_list_metadata_ignores_stderr_warnings_on_success(tmp_path: Path) -> None:
    # A WASI module that writes valid JSON to stdout and a warning to stderr,
    # then exits 0: list_manifests must parse stdout without stderr corruption.
    manifests_wat = """
(module
  (import "wasi_snapshot_preview1" "fd_write"
    (func $fd_write (param i32 i32 i32 i32) (result i32)))
  (memory (export "memory") 1)
  (data (i32.const 64) "[{\\"id\\":\\"slope\\"}]\\n")
  (data (i32.const 128) "warning: benign diagnostic\\n")
  (func (export "_start")
    (i32.store (i32.const 0) (i32.const 64))
    (i32.store (i32.const 4) (i32.const 17))
    (drop (call $fd_write (i32.const 1) (i32.const 0) (i32.const 1) (i32.const 32)))
    (i32.store (i32.const 16) (i32.const 128))
    (i32.store (i32.const 20) (i32.const 27))
    (drop (call $fd_write (i32.const 2) (i32.const 16) (i32.const 1) (i32.const 36)))
  )
)
"""
    wasm_path = _compile_wat(tmp_path, "manifests_with_stderr", manifests_wat)
    assert geolibre_wasm.list_manifests(wasm_path=wasm_path) == [{"id": "slope"}]

    list_wat = """
(module
  (import "wasi_snapshot_preview1" "fd_write"
    (func $fd_write (param i32 i32 i32 i32) (result i32)))
  (memory (export "memory") 1)
  (data (i32.const 64) "slope\\naspect\\n")
  (data (i32.const 128) "warning: ignore me\\n")
  (func (export "_start")
    (i32.store (i32.const 0) (i32.const 64))
    (i32.store (i32.const 4) (i32.const 13))
    (drop (call $fd_write (i32.const 1) (i32.const 0) (i32.const 1) (i32.const 32)))
    (i32.store (i32.const 16) (i32.const 128))
    (i32.store (i32.const 20) (i32.const 19))
    (drop (call $fd_write (i32.const 2) (i32.const 16) (i32.const 1) (i32.const 36)))
  )
)
"""
    list_wasm = _compile_wat(tmp_path, "list_with_stderr", list_wat)
    assert geolibre_wasm.list_tools(wasm_path=list_wasm) == ["slope", "aspect"]


def test_download_runtime_verifies_sha256_against_checksums(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    valid_wasm = wasmtime.wat2wasm("(module)")
    good_digest = hashlib.sha256(valid_wasm).hexdigest()

    # 1. Checksum mismatch rejected before writing.
    target_bad = tmp_path / "bad.wasm"
    wrong_sums = f"{'0' * 64}  {_core._ASSET}\n".encode("utf-8")
    monkeypatch.setattr(
        _core,
        "_http_get",
        lambda url, timeout: wrong_sums if url.endswith("SHA256SUMS.txt") else valid_wasm,
    )
    with pytest.raises(RuntimeError, match="SHA-256 mismatch"):
        geolibre_wasm.download_runtime(target_bad)
    assert not target_bad.exists()

    # 2. Missing asset entry in SHA256SUMS.txt rejected.
    missing_sums = f"{good_digest}  other-file.wasm\n".encode("utf-8")
    monkeypatch.setattr(
        _core,
        "_http_get",
        lambda url, timeout: missing_sums if url.endswith("SHA256SUMS.txt") else valid_wasm,
    )
    with pytest.raises(RuntimeError, match="checksum entry"):
        geolibre_wasm.download_runtime(target_bad)
    assert not target_bad.exists()

    # 3. Binary-mode "*filename" checksum entry succeeds.
    target_ok = tmp_path / "ok.wasm"
    star_sums = f"{good_digest} *{_core._ASSET}\n".encode("utf-8")
    monkeypatch.setattr(
        _core,
        "_http_get",
        lambda url, timeout: star_sums if url.endswith("SHA256SUMS.txt") else valid_wasm,
    )
    assert geolibre_wasm.download_runtime(target_ok) == str(target_ok)
    assert target_ok.read_bytes() == valid_wasm


def test_download_osm_vector_fetches_chunks_and_validates_profile(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    # 1. Rejects unknown overpass_profile cleanly with exit_code=1.
    bad = geolibre_wasm.run_tool(
        "download_osm_vector",
        args=[
            "--west=-1",
            "--south=-1",
            "--east=1",
            "--north=1",
            "--overpass_profile=invalid",
            "--output=/work/out.geojson",
        ],
    )
    assert bad.exit_code == 1
    assert any("unsupported overpass_profile" in line for line in bad.stdout)

    # 1b. Rejects stray positional tokens cleanly (matching Rust CLI).
    stray = geolibre_wasm.run_tool(
        "download_osm_vector",
        args=["--west=-1", "--south=-1", "--east=1", "--north=1", "stray"],
    )
    assert stray.exit_code == 1
    assert any("unexpected argument" in line for line in stray.stdout)

    # 1c. Preserves non-ASCII OSM tag filters verbatim (no \uXXXX escaping).
    assert _core._osm_filters({"include_key_values": "name=Café"}) == ['["name"="Café"]']

    # 2. Rejects non-HTTPS or credentialed endpoint.
    bad_url = geolibre_wasm.run_tool(
        "download_osm_vector",
        args=[
            "--west=-1",
            "--south=-1",
            "--east=1",
            "--north=1",
            "--overpass_url=http://overpass.example/api",
            "--output=/work/out.geojson",
        ],
    )
    assert bad_url.exit_code == 1
    assert any("HTTPS" in line for line in bad_url.stdout)

    # 3. Splits large AOI into chunks, fetches via Overpass, injects chunks into /work,
    #    and passes --overpass_response_prefix=/work/overpass_chunk_ to WASI.
    posted: list[tuple[str, str]] = []

    def fake_post(endpoint: str, query: str, timeout: float) -> bytes:
        posted.append((endpoint, query))
        return json.dumps({"elements": [{"type": "node", "id": len(posted)}]}).encode()

    captured_exec: dict[str, object] = {}

    def fake_exec(argv, inputs=None, wasm_path=None, **kwargs):
        captured_exec["argv"] = list(argv)
        captured_exec["inputs"] = dict(inputs or {})
        return _core.ToolResult(exit_code=0, stdout=["ok"], files={"out.geojson": b"{}"})

    monkeypatch.setattr(_core, "_http_post_overpass", fake_post)
    monkeypatch.setattr(_core, "_exec", fake_exec)

    res = geolibre_wasm.run_tool(
        "download_osm_vector",
        args=[
            "--west=-2",
            "--south=-2",
            "--east=2",
            "--north=2",
            "--chunk_max_area_deg2=4",
            "--chunk_parallel_requests=2",
            "--overpass_profile=kumi",
            "--filter_preset=buildings",
            "--output=/work/out.geojson",
        ],
    )
    assert res.exit_code == 0
    assert len(posted) == 4
    assert all(ep == "https://overpass.kumi.systems/api/interpreter" for ep, _ in posted)
    assert all("[building]" in q for _, q in posted)
    assert "--overpass_response_prefix=/work/overpass_chunk_" in captured_exec["argv"]
    chunk_inputs = captured_exec["inputs"]
    assert sorted(chunk_inputs.keys()) == [
        "overpass_chunk_0.json",
        "overpass_chunk_1.json",
        "overpass_chunk_2.json",
        "overpass_chunk_3.json",
    ]


def _build_synthetic_pmtiles(
    tiles: dict[tuple[int, int, int], bytes],
    metadata: bytes = b'{"name":"demo"}',
    *,
    use_leaf_dir: bool = False,
) -> bytes:
    """Build a valid PMTiles v3 archive for offline Range-extraction tests."""
    sorted_items = sorted(
        ((_pmtiles.zxy_to_tile_id(z, x, y), data) for (z, x, y), data in tiles.items()),
        key=lambda item: item[0],
    )
    tile_data = bytearray()
    entries: list[_pmtiles.DirEntry] = []
    for tid, payload in sorted_items:
        entries.append(_pmtiles.DirEntry(tid, len(tile_data), len(payload), 1))
        tile_data.extend(payload)

    if use_leaf_dir:
        leaf_gz = gzip.compress(_pmtiles.serialize_directory(entries))
        root_entries = [_pmtiles.DirEntry(entries[0].tile_id, 0, len(leaf_gz), 0)]
        root_gz = gzip.compress(_pmtiles.serialize_directory(root_entries))
    else:
        leaf_gz = b""
        root_gz = gzip.compress(_pmtiles.serialize_directory(entries))

    meta_gz = gzip.compress(metadata)
    root_off = _pmtiles.HEADER_LEN
    meta_off = root_off + len(root_gz)
    leaf_off = meta_off + len(meta_gz)
    tile_off = leaf_off + len(leaf_gz)
    zooms = [z for z, _, _ in tiles]
    hdr = _pmtiles.PmtilesHeader(
        root_dir_offset=root_off,
        root_dir_length=len(root_gz),
        metadata_offset=meta_off,
        metadata_length=len(meta_gz),
        leaf_dirs_offset=leaf_off,
        leaf_dirs_length=len(leaf_gz),
        tile_data_offset=tile_off,
        tile_data_length=len(tile_data),
        num_addressed_tiles=len(entries),
        num_tile_entries=len(entries),
        num_tile_contents=len(entries),
        clustered=True,
        internal_compression=_pmtiles.COMPRESSION_GZIP,
        tile_compression=_pmtiles.COMPRESSION_NONE,
        tile_type=1,
        min_zoom=min(zooms),
        max_zoom=max(zooms),
        min_lon_e7=-180_0000000,
        min_lat_e7=-85_0000000,
        max_lon_e7=180_0000000,
        max_lat_e7=85_0000000,
        center_zoom=0,
        center_lon_e7=0,
        center_lat_e7=0,
    )
    return hdr.to_bytes() + root_gz + meta_gz + leaf_gz + bytes(tile_data)


def test_pmtiles_extract_url_reads_via_byte_ranges_and_handles_leaves(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    # Build a synthetic archive with z=0 (1 tile) and z=1 (4 tiles) stored in a leaf dir.
    archive = _build_synthetic_pmtiles(
        {
            (0, 0, 0): b"tile-0-0-0",
            (1, 0, 0): b"tile-1-0-0-nw",
            (1, 1, 0): b"tile-1-1-0-ne",
            (1, 0, 1): b"tile-1-0-1-sw",
            (1, 1, 1): b"tile-1-1-1-se",
        },
        use_leaf_dir=True,
    )
    requested_ranges: list[tuple[int, int]] = []

    def fake_range(url: str, offset: int, length: int, timeout: int = 120) -> bytes:
        requested_ranges.append((offset, length))
        return archive[offset : offset + length]

    monkeypatch.setattr(_pmtiles, "_http_range", fake_range)

    # Extract only the NE quadrant (lon > 0, lat > 0) at zooms 0..1 -> tiles (0,0,0) and (1,1,0).
    res = geolibre_wasm.run_tool(
        "pmtiles_extract",
        args=[
            "--url=https://example.com/world.pmtiles",
            "--bbox=10,10,50,50",
            "--min_zoom=0",
            "--max_zoom=1",
            "--output=/work/ne.pmtiles",
        ],
    )
    assert res.exit_code == 0, res.stdout
    assert "ne.pmtiles" in res.files
    assert len(requested_ranges) >= 1

    out_bytes = res.files["ne.pmtiles"]
    out_hdr = _pmtiles.PmtilesHeader.parse(out_bytes)
    assert out_hdr.num_addressed_tiles == 2
    root_raw = gzip.decompress(
        out_bytes[out_hdr.root_dir_offset : out_hdr.root_dir_offset + out_hdr.root_dir_length]
    )
    entries = _pmtiles.parse_directory(root_raw)
    tids = [e.tile_id for e in entries]
    assert tids == sorted(
        [_pmtiles.zxy_to_tile_id(0, 0, 0), _pmtiles.zxy_to_tile_id(1, 1, 0)]
    )
    payloads = {
        e.tile_id: out_bytes[
            out_hdr.tile_data_offset + e.offset : out_hdr.tile_data_offset + e.offset + e.length
        ]
        for e in entries
    }
    assert payloads[_pmtiles.zxy_to_tile_id(0, 0, 0)] == b"tile-0-0-0"
    assert payloads[_pmtiles.zxy_to_tile_id(1, 1, 0)] == b"tile-1-1-0-ne"

    # Rejects both --url and --input together.
    both = geolibre_wasm.run_tool(
        "pmtiles_extract",
        args=[
            "--url=https://example.com/world.pmtiles",
            "--input=/work/local.pmtiles",
            "--bbox=10,10,50,50",
        ],
    )
    assert both.exit_code == 1
    assert any("only one source" in line for line in both.stdout)

    # Supports --bbox_crs=3857 and rejects unsupported CRSs cleanly.
    res_3857 = geolibre_wasm.run_tool(
        "pmtiles_extract",
        args=[
            "--url=https://example.com/world.pmtiles",
            "--bbox=1113194,1118889,5565974,6446275",
            "--bbox_crs=3857",
            "--min_zoom=0",
            "--max_zoom=1",
            "--output=/work/ne_3857.pmtiles",
        ],
    )
    assert res_3857.exit_code == 0, res_3857.stdout
    out_3857 = _pmtiles.PmtilesHeader.parse(res_3857.files["ne_3857.pmtiles"])
    assert out_3857.num_addressed_tiles == 2

    bad_crs = geolibre_wasm.run_tool(
        "pmtiles_extract",
        args=[
            "--url=https://example.com/world.pmtiles",
            "--bbox=0,0,1,1",
            "--bbox_crs=32617",
        ],
    )
    assert bad_crs.exit_code == 1
    assert any("unsupported bbox_crs" in line for line in bad_crs.stdout)


def test_pmtiles_http_range_enforces_size_limit() -> None:
    with pytest.raises(ValueError, match="exceeds maximum"):
        _pmtiles._http_range(
            "https://example.com/big.pmtiles",
            0,
            _pmtiles.MAX_DECOMPRESSED_BYTES + 1,
        )


def test_pmtiles_extract_recompresses_uncompressed_metadata() -> None:
    # Build a synthetic archive with internal_compression=COMPRESSION_NONE.
    tid = _pmtiles.zxy_to_tile_id(0, 0, 0)
    payload = b"z0-tile"
    root_raw = _pmtiles.serialize_directory([_pmtiles.DirEntry(tid, 0, len(payload), 1)])
    meta_plain = b'{"name":"uncompressed"}'
    root_off = _pmtiles.HEADER_LEN
    meta_off = root_off + len(root_raw)
    tile_off = meta_off + len(meta_plain)
    hdr = _pmtiles.PmtilesHeader(
        root_dir_offset=root_off,
        root_dir_length=len(root_raw),
        metadata_offset=meta_off,
        metadata_length=len(meta_plain),
        leaf_dirs_offset=tile_off,
        leaf_dirs_length=0,
        tile_data_offset=tile_off,
        tile_data_length=len(payload),
        num_addressed_tiles=1,
        num_tile_entries=1,
        num_tile_contents=1,
        clustered=True,
        internal_compression=_pmtiles.COMPRESSION_NONE,
        tile_compression=_pmtiles.COMPRESSION_NONE,
        tile_type=1,
        min_zoom=0,
        max_zoom=0,
        min_lon_e7=-180_0000000,
        min_lat_e7=-85_0000000,
        max_lon_e7=180_0000000,
        max_lat_e7=85_0000000,
        center_zoom=0,
        center_lon_e7=0,
        center_lat_e7=0,
    )
    archive = hdr.to_bytes() + root_raw + meta_plain + payload
    out = _pmtiles.extract_pmtiles_url(
        "https://example.com/plain.pmtiles",
        (-10.0, -10.0, 10.0, 10.0),
        min_zoom=0,
        max_zoom=0,
        fetch_range=lambda _u, off, length, _t: archive[off : off + length],
    )
    out_hdr = _pmtiles.PmtilesHeader.parse(out)
    assert out_hdr.internal_compression == _pmtiles.COMPRESSION_GZIP
    out_meta = gzip.decompress(
        out[out_hdr.metadata_offset : out_hdr.metadata_offset + out_hdr.metadata_length]
    )
    assert out_meta == meta_plain
