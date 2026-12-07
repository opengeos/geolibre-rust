"""Offline hardening and regression tests for ``geolibre_wasm._core``.

These tests compile tiny WASI modules from WAT via ``wasmtime.wat2wasm`` so
they run deterministically without downloading ``geolibre-cli.wasm``.
"""

from __future__ import annotations

import os
import tempfile
from pathlib import Path

import pytest
import wasmtime

import geolibre_wasm
from geolibre_wasm import _core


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

    # 1. Invalid magic rejected.
    monkeypatch.setattr(_core, "_http_get", lambda url, timeout: b"<html>404</html>")
    with pytest.raises(RuntimeError, match="not a valid WASM module"):
        geolibre_wasm.download_runtime(target)
    assert not target.exists()
    assert list(tmp_path.iterdir()) == []

    # 2. Valid magic but truncated/corrupt module rejected by Module.validate.
    monkeypatch.setattr(
        _core, "_http_get", lambda url, timeout: b"\x00asm\x01\x00\x00\x00\xff"
    )
    with pytest.raises(RuntimeError, match="not a valid WASM module"):
        geolibre_wasm.download_runtime(target)
    assert not target.exists()
    assert list(tmp_path.iterdir()) == []

    # 3. Valid module written via unique temp file (not fixed ".download").
    valid_wasm = wasmtime.wat2wasm("(module)")
    monkeypatch.setattr(_core, "_http_get", lambda url, timeout: valid_wasm)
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
