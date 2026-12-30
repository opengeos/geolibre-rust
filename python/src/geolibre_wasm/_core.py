"""Run the GeoLibre WASI tool runner from Python via an in-process wasmtime.

The tools are the single ``geolibre-cli.wasm`` (a ``wasm32-wasip1`` module). Each
call runs it over a private temporary directory preopened as ``/work``: input
files are written there, the tool reads/writes via ordinary ``std::fs``, and any
new files are returned as ``bytes``. This mirrors the JavaScript ``tools.mjs``
API (``list_tools`` / ``list_manifests`` / ``run_tool``) so the two stay in sync.
"""

from __future__ import annotations

from concurrent.futures import ThreadPoolExecutor
import hashlib
import hmac
import json
import math
import os
import shutil
import tempfile
import time
import urllib.error
import urllib.parse
import urllib.request
from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from pathlib import Path, PurePosixPath, PureWindowsPath
from typing import Any, Optional, Union

import wasmtime

from ._pmtiles import DEFAULT_MAX_TILES, _RANGE_OPENER, extract_pmtiles_url

#: Maximum uncompressed Overpass JSON bytes read per chunk (64 MiB).
_MAX_OVERPASS_RESPONSE_BYTES = 64 * 1024 * 1024
#: Maximum aggregate Overpass JSON bytes held across all chunks in one run (256 MiB).
_MAX_OVERPASS_TOTAL_BYTES = 256 * 1024 * 1024

#: Magic header of every WebAssembly module ("\0asm").
_WASM_MAGIC = b"\x00asm"
#: Network timeout (seconds) for the one-time runtime download.
_DOWNLOAD_TIMEOUT = 120
#: Sent on HTTP fetches; some CDNs reject the default ``Python-urllib`` agent.
_USER_AGENT = "Mozilla/5.0 (geolibre-wasm)"


def _http_get(url: str, timeout: int) -> bytes:
    """GET a URL to bytes with a browser-like User-Agent and a timeout."""
    request = urllib.request.Request(url, headers={"User-Agent": _USER_AGENT})
    with urllib.request.urlopen(request, timeout=timeout) as response:  # noqa: S310
        return response.read()


#: Release whose ``geolibre-cli.wasm`` asset this wrapper downloads by default.
#: Kept in sync with the package version's ``vMAJOR.MINOR.PATCH`` tag.
RUNTIME_VERSION = "v1.12.1"
_ASSET = f"geolibre-cli-{RUNTIME_VERSION}.wasm"
_RELEASE_BASE = (
    "https://github.com/opengeos/geolibre-rust/releases/download/"
    f"{RUNTIME_VERSION}"
)
_RELEASE_URL = f"{_RELEASE_BASE}/{_ASSET}"
_CHECKSUMS_URL = f"{_RELEASE_BASE}/SHA256SUMS.txt"
#: Network timeout (seconds) for fetching http(s) input files.
_INPUT_TIMEOUT = 120

_OVERPASS_PROFILES: dict[str, str] = {
    "main": "https://overpass-api.de/api/interpreter",
    "kumi": "https://overpass.kumi.systems/api/interpreter",
    "fr": "https://overpass.openstreetmap.fr/api/interpreter",
}

_OSM_FILTER_PRESETS: dict[str, list[str]] = {
    "all": [],
    "roads": ["[highway]"],
    "buildings": ["[building]"],
    "water": ["[waterway]", "[natural=water]"],
    "landuse": ["[landuse]"],
    "trails": [
        "[highway=path]",
        "[highway=footway]",
        "[highway=cycleway]",
        "[highway=bridleway]",
    ],
    "parks": [
        "[leisure=park]",
        "[boundary=national_park]",
        "[landuse=recreation_ground]",
        "[leisure=nature_reserve]",
    ],
    "rail": ["[railway]"],
    "amenities": ["[amenity]"],
    "boundaries": ["[boundary]"],
    "transit": ["[public_transport]", "[railway=station]", "[highway=bus_stop]"],
    "poi": ["[amenity]", "[tourism]", "[shop]", "[leisure]"],
}

_PMTILES_EXTRACT_EXTRA_PARAMS: list[dict[str, Any]] = [
    {
        "name": "url",
        "description": (
            "HTTP(S) PMTiles URL. Provide either url or input; HTTP sources "
            "use byte-range requests without downloading the full archive."
        ),
        "required": False,
        "data_kind": "string",
        "schema": {"kind": "string"},
    },
]

PathLike = Union[str, os.PathLike]
#: An input file's contents: raw bytes, an http(s) URL to fetch, or a path to a
#: local file to read. Works the same for raster and vector inputs.
InputSource = Union[bytes, bytearray, memoryview, str, os.PathLike]


def _materialize_input(value: InputSource) -> bytes:
    """Resolves an input value to the bytes written under ``/work``.

    Args:
        value: Raw bytes, an ``http(s)`` URL to download, or a path to a local
            file to read.

    Returns:
        The file contents as ``bytes``.
    """
    if isinstance(value, (bytes, bytearray, memoryview)):
        return bytes(value)
    if isinstance(value, str) and value.lower().startswith(("http://", "https://")):
        return _http_get(value, _INPUT_TIMEOUT)
    if isinstance(value, os.PathLike):
        path = Path(value)
        if path.is_file():
            return path.read_bytes()
        if not path.exists():
            raise FileNotFoundError(str(value))
    elif isinstance(value, str):
        path = Path(value)
        if path.is_file():
            return path.read_bytes()
    raise TypeError(
        "input values must be bytes, an http(s) URL, or a path to an existing "
        f"file; got {value!r}"
    )


def _validate_work_relpath(name: str) -> PurePosixPath:
    """Validate and normalize an input key to a safe relative POSIX path."""
    if not isinstance(name, str) or not name or "\x00" in name:
        raise ValueError(f"invalid input path: {name!r}")
    if name.startswith(("/", "\\")) or name.endswith(("/", "\\")):
        raise ValueError(f"input path must be a relative file path: {name!r}")
    if PureWindowsPath(name).drive:
        raise ValueError(f"input path must not have a drive prefix: {name!r}")
    raw_parts = name.replace("\\", "/").split("/")
    if ".." in raw_parts:
        raise ValueError(f"input path must not contain '..': {name!r}")
    clean_parts = [part for part in raw_parts if part and part != "."]
    if not clean_parts:
        raise ValueError(f"invalid input path: {name!r}")
    return PurePosixPath(*clean_parts)


def _read_captured_output(stdout_file: Path, stderr_file: Path) -> list[str]:
    """Read captured stdout and stderr lines from separate host files."""
    lines: list[str] = []
    for capture in (stdout_file, stderr_file):
        if capture.exists():
            lines.extend(capture.read_text(errors="replace").splitlines())
    return lines


@dataclass
class ToolResult:
    """Result of running a tool.

    Attributes:
        exit_code: Process exit code (0 = success).
        stdout: Captured stdout/stderr lines.
        files: New files the tool wrote, keyed by path relative to ``/work``.
            Tools that write a tree (e.g. ``raster_to_tiles``) use nested keys
            such as ``"tiles/15/4779/16383.png"``.
    """

    exit_code: int
    stdout: list[str]
    files: dict[str, bytes]


_engine: Optional[wasmtime.Engine] = None
_module_cache: dict[str, "wasmtime.Module"] = {}


def _get_engine() -> "wasmtime.Engine":
    global _engine
    if _engine is None:
        _engine = wasmtime.Engine()
    return _engine


def _cache_path() -> Path:
    base = os.environ.get("XDG_CACHE_HOME") or (Path.home() / ".cache")
    return Path(base) / "geolibre" / _ASSET


def _parse_sha256sums(text: str, filename: str) -> Optional[str]:
    """Extract the expected lowercase 64-hex SHA-256 digest for ``filename``."""
    found: Optional[str] = None
    for raw_line in text.splitlines():
        line = raw_line.strip()
        if not line or line.startswith("#"):
            continue
        parts = line.split(None, 1)
        if len(parts) != 2:
            continue
        digest, raw_name = parts[0].lower(), parts[1].strip()
        if raw_name.startswith("*"):
            raw_name = raw_name[1:]
        if raw_name.startswith("./"):
            raw_name = raw_name[2:]
        if raw_name == filename:
            if not (len(digest) == 64 and all(c in "0123456789abcdef" for c in digest)):
                raise RuntimeError(
                    f"malformed SHA-256 digest for {filename} in {_CHECKSUMS_URL}"
                )
            if found is not None and found != digest:
                raise RuntimeError(
                    f"conflicting SHA-256 entries for {filename} in {_CHECKSUMS_URL}"
                )
            found = digest
    return found


def _verify_runtime_checksum(data: bytes, checksums_text: str) -> None:
    """Verify ``data`` against the release's ``SHA256SUMS.txt`` manifest."""
    expected = _parse_sha256sums(checksums_text, _ASSET)
    if expected is None:
        raise RuntimeError(
            f"checksum entry for {_ASSET} not found in {_CHECKSUMS_URL}"
        )
    actual = hashlib.sha256(data).hexdigest().lower()
    if not hmac.compare_digest(actual, expected):
        raise RuntimeError(
            f"SHA-256 mismatch for {_ASSET}: expected {expected}, got {actual}"
        )


def download_runtime(dest: Optional[PathLike] = None) -> str:
    """Download and SHA-256 verify ``geolibre-cli.wasm`` from the GitHub release.

    Args:
        dest: Where to write the file. Defaults to the per-user cache
            (``$XDG_CACHE_HOME/geolibre/`` or ``~/.cache/geolibre/``).

    Returns:
        The path to the downloaded runtime.
    """
    target = Path(dest) if dest is not None else _cache_path()
    target.parent.mkdir(parents=True, exist_ok=True)
    checksums_text = _http_get(_CHECKSUMS_URL, _DOWNLOAD_TIMEOUT).decode(
        "utf-8", errors="replace"
    )
    data = _http_get(_RELEASE_URL, _DOWNLOAD_TIMEOUT)
    _verify_runtime_checksum(data, checksums_text)
    # Guard against truncated or error-page downloads: every wasm module starts
    # with the "\0asm" magic and must pass wasmtime module validation.
    if not data.startswith(_WASM_MAGIC):
        raise RuntimeError(
            f"downloaded runtime from {_RELEASE_URL} is not a valid WASM module"
        )
    try:
        wasmtime.Module.validate(_get_engine(), data)
    except wasmtime.WasmtimeError as exc:
        raise RuntimeError(
            f"downloaded runtime from {_RELEASE_URL} is not a valid WASM module: {exc}"
        ) from exc
    tmp_path: Optional[str] = None
    try:
        with tempfile.NamedTemporaryFile(
            dir=target.parent,
            prefix=target.name + ".",
            suffix=".tmp",
            delete=False,
        ) as handle:
            tmp_path = handle.name
            handle.write(data)
        os.replace(tmp_path, target)
    except BaseException:
        if tmp_path is not None:
            try:
                os.unlink(tmp_path)
            except OSError:
                pass
        raise
    return str(target)


def runtime_path(wasm_path: Optional[PathLike] = None) -> str:
    """Resolve the runtime ``.wasm`` to use.

    Resolution order: the explicit ``wasm_path`` argument, the ``GEOLIBRE_WASM``
    environment variable, then the cached download (fetched on first use).

    Args:
        wasm_path: Explicit path to a ``geolibre-cli.wasm``; takes precedence.

    Returns:
        Filesystem path to the runtime module.
    """
    if wasm_path is not None:
        return str(wasm_path)
    env = os.environ.get("GEOLIBRE_WASM")
    if env:
        return env
    cache = _cache_path()
    if not cache.exists():
        download_runtime(cache)
    return str(cache)


def _load_module(path: str) -> "wasmtime.Module":
    module = _module_cache.get(path)
    if module is None:
        module = wasmtime.Module.from_file(_get_engine(), path)
        _module_cache[path] = module
    return module


def _exec(
    argv: Sequence[str],
    inputs: Optional[Mapping[str, InputSource]] = None,
    wasm_path: Optional[PathLike] = None,
    *,
    merge_stderr: bool = True,
) -> ToolResult:
    inputs = inputs or {}
    module = _load_module(runtime_path(wasm_path))
    engine = _get_engine()
    tmp_root = Path(tempfile.mkdtemp(prefix="geolibre-"))
    try:
        work = tmp_root / "work"
        work.mkdir()
        work_resolved = work.resolve()

        input_names: set[str] = set()
        for name, value in inputs.items():
            rel = _validate_work_relpath(name)
            dest = (work / rel).resolve()
            if not dest.is_relative_to(work_resolved) or dest == work_resolved:
                raise ValueError(f"input path escapes /work: {name!r}")
            dest.parent.mkdir(parents=True, exist_ok=True)
            dest.write_bytes(_materialize_input(value))
            input_names.add(rel.as_posix())

        stdout_file = tmp_root / "stdout"
        stderr_file = tmp_root / "stderr"
        store = wasmtime.Store(engine)
        wasi = wasmtime.WasiConfig()
        wasi.argv = ["geolibre", *argv]
        wasi.preopen_dir(str(work), "/work")
        # Keep stdout and stderr separate and outside /work so stderr cannot
        # overwrite stdout at offset 0 and guests cannot inspect capture files.
        wasi.stdout_file = str(stdout_file)
        wasi.stderr_file = str(stderr_file)
        store.set_wasi(wasi)

        linker = wasmtime.Linker(engine)
        linker.define_wasi()
        instance = linker.instantiate(store, module)
        start = instance.exports(store)["_start"]

        exit_code = 0
        try:
            start(store)  # WASI returns by calling proc_exit -> ExitTrap
        except wasmtime.ExitTrap as exit_trap:
            exit_code = exit_trap.code
        except (wasmtime.Trap, wasmtime.WasmtimeError) as trap:
            captured = _read_captured_output(stdout_file, stderr_file)
            tail = "\n".join([line for line in captured if line.strip()][-12:])
            tool = argv[0] if argv else "geolibre"
            msg = f"{tool} crashed: {trap}"
            if tail:
                msg = f"{msg}\n{tail}"
            raise RuntimeError(msg) from trap

        if merge_stderr or exit_code != 0:
            stdout = _read_captured_output(stdout_file, stderr_file)
        else:
            stdout = (
                stdout_file.read_text(errors="replace").splitlines()
                if stdout_file.exists()
                else []
            )

        files: dict[str, bytes] = {}
        for path in sorted(work.rglob("*")):
            if path.is_symlink() or not path.is_file():
                continue
            resolved = path.resolve()
            if not resolved.is_relative_to(work_resolved):
                continue
            rel_posix = path.relative_to(work).as_posix()
            if rel_posix in input_names:
                continue
            files[rel_posix] = resolved.read_bytes()

        return ToolResult(exit_code=exit_code, stdout=stdout, files=files)
    finally:
        shutil.rmtree(tmp_root, ignore_errors=True)


def list_tools(wasm_path: Optional[PathLike] = None) -> list[str]:
    """List every available tool id.

    Args:
        wasm_path: Optional explicit runtime path (see :func:`runtime_path`).

    Returns:
        The tool ids, one per registered tool.
    """
    result = _exec(["list"], wasm_path=wasm_path, merge_stderr=False)
    if result.exit_code != 0:
        detail = "\n".join(result.stdout[-12:]).strip()
        msg = f"list failed with exit code {result.exit_code}"
        if detail:
            msg = f"{msg}: {detail}"
        raise RuntimeError(msg)
    return [line.strip() for line in result.stdout if line.strip()]


def list_manifests(wasm_path: Optional[PathLike] = None) -> list[dict]:
    """Fetch every tool manifest (id, parameters, category, provenance, ...).

    Args:
        wasm_path: Optional explicit runtime path (see :func:`runtime_path`).

    Returns:
        A list of manifest dicts, each including a ``"source"`` field of
        ``"geolibre"`` or ``"whitebox"`` and a ``"taxonomy"`` field
        (``{"category": "Terrain", "subcategory": "Derivatives"}``).
    """
    result = _exec(["manifests"], wasm_path=wasm_path, merge_stderr=False)
    if result.exit_code != 0:
        detail = "\n".join(result.stdout[-12:]).strip()
        msg = f"manifests failed with exit code {result.exit_code}"
        if detail:
            msg = f"{msg}: {detail}"
        raise RuntimeError(msg)
    manifests = json.loads("".join(result.stdout))
    for manifest in manifests:
        if (
            isinstance(manifest, dict)
            and manifest.get("id") == "pmtiles_extract"
            and isinstance(manifest.get("params"), list)
        ):
            params = manifest["params"]
            for extra in _PMTILES_EXTRACT_EXTRA_PARAMS:
                if not any(p.get("name") == extra["name"] for p in params if isinstance(p, dict)):
                    params.append(dict(extra))
            for p in params:
                if isinstance(p, dict) and p.get("name") == "input":
                    p["required"] = False
    return manifests


def _parse_flag_args(args: Sequence[str]) -> dict[str, Union[str, bool]]:
    out: dict[str, Union[str, bool]] = {}
    i = 0
    n = len(args)
    while i < n:
        token = args[i]
        if not token.startswith("--"):
            raise ValueError(f"unexpected argument (expected --key=value): {token}")
        stripped = token[2:]
        if not stripped:
            raise ValueError("empty flag name '--' is not allowed")
        if "=" in stripped:
            key, val = stripped.split("=", 1)
            if not key:
                raise ValueError(f"missing flag name in argument: {token}")
            out[key] = val
            i += 1
        elif i + 1 < n and not args[i + 1].startswith("--"):
            out[stripped] = args[i + 1]
            i += 2
        else:
            out[stripped] = True
            i += 1
    return out


def _flag_bool(value: Any, default: bool) -> bool:
    if value is None:
        return default
    if isinstance(value, bool):
        return value
    return str(value).strip().lower() == "true"


def _positive_float(raw: Any, default: float, name: str) -> float:
    if raw is None or raw == "":
        val = default
    elif isinstance(raw, bool):
        raise ValueError(f"--{name} must be a positive number")
    else:
        val = float(raw)
    if not math.isfinite(val) or val <= 0:
        raise ValueError(f"--{name} must be a positive number")
    return val


def _positive_int(raw: Any, default: int, name: str, maximum: int) -> int:
    val = _positive_float(raw, float(default), name)
    if not val.is_integer():
        raise ValueError(f"--{name} must be a positive integer")
    ival = int(val)
    if ival > maximum:
        raise ValueError(f"--{name} must not exceed {maximum}")
    return ival


def _mercator_to_wgs84(x: float, y: float) -> tuple[float, float]:
    lon = (x / 20_037_508.342_789_244) * 180.0
    lat = math.degrees(
        2.0 * math.atan(math.exp((y / 20_037_508.342_789_244) * math.pi))
        - math.pi / 2.0
    )
    return lon, lat


def _osm_filters(flags: Mapping[str, Union[str, bool]]) -> list[str]:
    raw_tags = flags.get("include_tags", flags.get("filter_key", ""))
    raw_pairs = flags.get("include_key_values", flags.get("filter_key_value", ""))
    tags = [
        v.strip()
        for v in ("" if isinstance(raw_tags, bool) else str(raw_tags)).split(";")
        if v.strip()
    ]
    pairs = [
        v.strip()
        for v in ("" if isinstance(raw_pairs, bool) else str(raw_pairs)).split(";")
        if v.strip()
    ]
    if not tags and not pairs:
        raw_preset = flags.get("filter_preset", "all")
        preset = str(raw_preset).strip().lower()
        if preset not in _OSM_FILTER_PRESETS:
            raise ValueError(f"unsupported filter_preset: {preset}")
        return list(_OSM_FILTER_PRESETS[preset])

    explicit: list[str] = []
    for key in tags:
        explicit.append(f"[{json.dumps(key, ensure_ascii=False)}]")
    for pair in pairs:
        if "=" in pair:
            key, val = pair.split("=", 1)
            key = key.strip()
            if not key:
                raise ValueError("Overpass tag filters require a non-empty key")
            explicit.append(
                f"[{json.dumps(key, ensure_ascii=False)}={json.dumps(val.strip(), ensure_ascii=False)}]"
            )
        else:
            key = pair.strip()
            if not key:
                raise ValueError("Overpass tag filters require a non-empty key")
            explicit.append(f"[{json.dumps(key, ensure_ascii=False)}]")
    return sorted(set(explicit))


def _osm_query(
    bbox: tuple[float, float, float, float],
    flags: Mapping[str, Union[str, bool]],
) -> str:
    west, south, east, north = bbox
    timeout = max(5.0, _positive_float(flags.get("timeout_seconds"), 25.0, "timeout_seconds"))
    timeout_str = str(int(timeout)) if timeout.is_integer() else str(timeout)
    bbox_str = f"{south:.7f},{west:.7f},{north:.7f},{east:.7f}"
    nodes = _flag_bool(flags.get("include_points"), True)
    ways = _flag_bool(flags.get("include_lines"), True) or _flag_bool(
        flags.get("include_polygons"), True
    )
    relations = _flag_bool(flags.get("include_polygons"), True)
    filters = _osm_filters(flags)
    effective = filters if filters else [""]
    parts: list[str] = []
    for flt in effective:
        if nodes:
            parts.append(f"  node{flt}({bbox_str});")
        if ways:
            parts.append(f"  way{flt}({bbox_str});")
        if relations:
            parts.append(f"  relation{flt}({bbox_str});")
    body = "\n".join(parts)
    return f"[out:json][timeout:{timeout_str}];\n(\n{body}\n);\nout body;\n>;\nout skel qt;"


def _osm_chunks(
    bbox: tuple[float, float, float, float],
    flags: Mapping[str, Union[str, bool]],
) -> list[tuple[float, float, float, float]]:
    west, south, east, north = bbox
    if not _flag_bool(flags.get("chunk_large_aoi"), True):
        return [bbox]
    max_area = _positive_float(flags.get("chunk_max_area_deg2"), 4.0, "chunk_max_area_deg2")
    max_chunks = _positive_int(flags.get("max_chunk_count"), 64, "max_chunk_count", 1024)
    width = east - west
    height = north - south
    area = width * height
    if area <= max_area:
        return [bbox]
    target = max(1, math.ceil(area / max_area))
    ratio = width / height if height > 1e-12 else 1.0
    nx = max(1, math.ceil(math.sqrt(target * ratio)))
    ny = max(1, math.ceil(target / nx))
    if nx * ny > max_chunks:
        raise ValueError(f"chunking would require {nx * ny} tiles (max_chunk_count={max_chunks})")
    chunks: list[tuple[float, float, float, float]] = []
    for iy in range(ny):
        for ix in range(nx):
            chunks.append(
                (
                    west + width * ix / nx,
                    south + height * iy / ny,
                    east if ix + 1 == nx else west + width * (ix + 1) / nx,
                    north if iy + 1 == ny else south + height * (iy + 1) / ny,
                )
            )
    return chunks


def _http_post_overpass(endpoint: str, query: str, timeout_seconds: float) -> bytes:
    """POST an Overpass QL query with bounded retries on 429/5xx/network errors."""
    payload = urllib.parse.urlencode({"data": query}).encode("utf-8")
    last_error: Optional[Exception] = None
    for attempt in range(4):
        req = urllib.request.Request(
            endpoint,
            data=payload,
            method="POST",
            headers={
                "Content-Type": "application/x-www-form-urlencoded",
                "User-Agent": "geolibre-wasm (https://github.com/opengeos/geolibre-rust)",
            },
        )
        try:
            with _RANGE_OPENER.open(req, timeout=timeout_seconds + 5.0) as resp:  # noqa: S310
                body = resp.read(_MAX_OVERPASS_RESPONSE_BYTES + 1)
                if len(body) > _MAX_OVERPASS_RESPONSE_BYTES:
                    raise RuntimeError(
                        f"Overpass response exceeded {_MAX_OVERPASS_RESPONSE_BYTES}-byte limit"
                    )
                return body
        except urllib.error.HTTPError as exc:
            last_error = RuntimeError(f"Overpass returned HTTP {exc.code}")
            if exc.code != 429 and exc.code < 500:
                raise last_error from exc
        except (urllib.error.URLError, TimeoutError, OSError) as exc:
            last_error = exc
        if attempt < 3:
            time.sleep(1.0 * (2**attempt))
    raise last_error or RuntimeError("Overpass request failed")


def _run_osm_download_tool(
    args: Sequence[str],
    inputs: Optional[Mapping[str, InputSource]],
    wasm_path: Optional[PathLike],
) -> ToolResult:
    try:
        flags = _parse_flag_args(args)
        if "overpass_response_prefix" in flags:
            return _exec(["download_osm_vector", *args], inputs=inputs, wasm_path=wasm_path)
        raw_bbox = []
        for key in ("west", "south", "east", "north"):
            val = flags.get(key)
            if val is None or isinstance(val, bool):
                raise ValueError("west, south, east, and north must be numbers")
            num = float(val)
            if not math.isfinite(num):
                raise ValueError("west, south, east, and north must be numbers")
            raw_bbox.append(num)
        raw_epsg = flags.get("input_extent_epsg", "4326")
        epsg = int(float(raw_epsg)) if not isinstance(raw_epsg, bool) else 4326
        if epsg == 4326:
            west, south, east, north = raw_bbox
        elif epsg == 3857:
            west, south = _mercator_to_wgs84(raw_bbox[0], raw_bbox[1])
            east, north = _mercator_to_wgs84(raw_bbox[2], raw_bbox[3])
        else:
            raise ValueError(
                f"unsupported input_extent_epsg={epsg} in Python wrapper "
                "(pass WGS84 EPSG:4326 or EPSG:3857 bounds)"
            )
        if west >= east or south >= north:
            raise ValueError("west/east or south/north extent is reversed")
        if west < -180.0 or east > 180.0 or south < -90.0 or north > 90.0:
            raise ValueError("extent must be within WGS84 longitude/latitude bounds")

        raw_url = flags.get("overpass_url")
        if raw_url is not None and not isinstance(raw_url, bool) and str(raw_url).strip():
            endpoint = str(raw_url).strip()
        else:
            profile = str(flags.get("overpass_profile", "main")).strip().lower()
            if profile not in _OVERPASS_PROFILES:
                expected = ", ".join(_OVERPASS_PROFILES.keys())
                raise ValueError(
                    f"unsupported overpass_profile: {profile} (expected one of: {expected})"
                )
            endpoint = _OVERPASS_PROFILES[profile]

        parsed = urllib.parse.urlsplit(endpoint)
        if parsed.scheme.lower() != "https" or parsed.username or parsed.password or not parsed.netloc:
            raise ValueError("Overpass endpoints must be credential-free HTTPS URLs")

        bbox = (west, south, east, north)
        chunks = _osm_chunks(bbox, flags)
        timeout = max(5.0, _positive_float(flags.get("timeout_seconds"), 25.0, "timeout_seconds"))
        concurrency = min(
            len(chunks),
            _positive_int(flags.get("chunk_parallel_requests"), 1, "chunk_parallel_requests", 16),
        )
        queries = [_osm_query(chunk, flags) for chunk in chunks]

        responses: list[bytes] = []
        total_bytes = 0
        if concurrency <= 1:
            for q in queries:
                body = _http_post_overpass(endpoint, q, timeout)
                total_bytes += len(body)
                if total_bytes > _MAX_OVERPASS_TOTAL_BYTES:
                    raise RuntimeError(
                        f"aggregate Overpass responses exceeded {_MAX_OVERPASS_TOTAL_BYTES}-byte limit"
                    )
                responses.append(body)
        else:
            pool = ThreadPoolExecutor(max_workers=concurrency)
            try:
                futs = [pool.submit(_http_post_overpass, endpoint, q, timeout) for q in queries]
                for fut in futs:
                    body = fut.result()
                    total_bytes += len(body)
                    if total_bytes > _MAX_OVERPASS_TOTAL_BYTES:
                        raise RuntimeError(
                            f"aggregate Overpass responses exceeded {_MAX_OVERPASS_TOTAL_BYTES}-byte limit"
                        )
                    responses.append(body)
            except BaseException:
                pool.shutdown(wait=False, cancel_futures=True)
                raise
            else:
                pool.shutdown(wait=True)

        merged_inputs: dict[str, InputSource] = dict(inputs or {})
        for idx, body in enumerate(responses):
            merged_inputs[f"overpass_chunk_{idx}.json"] = body
        return _exec(
            [
                "download_osm_vector",
                *args,
                "--overpass_response_prefix=/work/overpass_chunk_",
            ],
            inputs=merged_inputs,
            wasm_path=wasm_path,
        )
    except Exception as exc:  # noqa: BLE001
        return ToolResult(exit_code=1, stdout=[str(exc)], files={})


def _parse_bbox_flag(raw: Any) -> tuple[float, float, float, float]:
    if raw is None or isinstance(raw, bool):
        raise ValueError("--bbox must be ordered as minX,minY,maxX,maxY")
    parts = [p.strip() for p in str(raw).split(",")]
    if len(parts) != 4:
        raise ValueError("--bbox must be ordered as minX,minY,maxX,maxY")
    vals = [float(p) for p in parts]
    if any(not math.isfinite(v) for v in vals) or vals[0] >= vals[2] or vals[1] >= vals[3]:
        raise ValueError("--bbox must be ordered as minX,minY,maxX,maxY")
    return (vals[0], vals[1], vals[2], vals[3])


def _parse_optional_zoom(raw: Any, default: Optional[int]) -> Optional[int]:
    if raw is None or raw == "":
        return default
    if isinstance(raw, bool):
        raise ValueError("zoom levels must be whole numbers in 0..=30")
    val = float(raw)
    if not math.isfinite(val) or not val.is_integer() or val < 0 or val > 30:
        raise ValueError("zoom levels must be whole numbers in 0..=30")
    return int(val)


def _run_pmtiles_extract_url(args: Sequence[str]) -> ToolResult:
    try:
        flags = _parse_flag_args(args)
        raw_url = flags.get("url")
        raw_input = flags.get("input")
        has_input = raw_input is not None and not isinstance(raw_input, bool) and bool(str(raw_input).strip())
        if has_input:
            raise ValueError("provide only one source: --url or --input")
        if raw_url is None or isinstance(raw_url, bool) or not str(raw_url).strip():
            raise ValueError("provide either --url=<http pmtiles> or --input=/work/local.pmtiles")
        url = str(raw_url).strip()
        raw_bbox = _parse_bbox_flag(flags.get("bbox"))
        raw_crs = flags.get("bbox_crs", flags.get("bboxCrs", flags.get("crs")))
        if raw_crs is None or raw_crs == "":
            bbox_crs = 4326
        elif isinstance(raw_crs, bool):
            raise ValueError("--bbox_crs must be a positive EPSG integer")
        else:
            crs_val = float(raw_crs)
            if not math.isfinite(crs_val) or not crs_val.is_integer() or crs_val <= 0:
                raise ValueError("--bbox_crs must be a positive EPSG integer")
            bbox_crs = int(crs_val)
        if bbox_crs == 4326:
            bbox = raw_bbox
        elif bbox_crs == 3857:
            min_lon, min_lat = _mercator_to_wgs84(raw_bbox[0], raw_bbox[1])
            max_lon, max_lat = _mercator_to_wgs84(raw_bbox[2], raw_bbox[3])
            bbox = (min_lon, min_lat, max_lon, max_lat)
        else:
            raise ValueError(
                f"unsupported bbox_crs={bbox_crs} in Python pmtiles_extract --url "
                "(pass WGS84 EPSG:4326 or EPSG:3857 bounds)"
            )
        min_zoom_opt = _parse_optional_zoom(flags.get("min_zoom", flags.get("minZoom")), 0)
        min_zoom = 0 if min_zoom_opt is None else min_zoom_opt
        max_zoom = _parse_optional_zoom(flags.get("max_zoom", flags.get("maxZoom")), None)
        max_tiles_raw = flags.get("max_tiles", flags.get("maxTiles"))
        max_tiles = (
            _positive_int(max_tiles_raw, DEFAULT_MAX_TILES, "max_tiles", 100_000_000)
            if max_tiles_raw is not None and max_tiles_raw != ""
            else DEFAULT_MAX_TILES
        )
        raw_output = flags.get("output")
        if raw_output is None or isinstance(raw_output, bool) or not str(raw_output).strip():
            out_key = "extract.pmtiles"
        else:
            out_key = str(raw_output).strip()
            if out_key.startswith("/work/"):
                out_key = out_key[len("/work/") :]
            elif out_key == "/work":
                out_key = "extract.pmtiles"
            out_key = _validate_work_relpath(out_key).as_posix()

        archive = extract_pmtiles_url(
            url,
            bbox,
            min_zoom=min_zoom,
            max_zoom=max_zoom,
            max_tiles=max_tiles,
        )
        return ToolResult(
            exit_code=0,
            stdout=[json.dumps({"output": f"/work/{out_key}", "bytes": len(archive)})],
            files={out_key: archive},
        )
    except Exception as exc:  # noqa: BLE001
        return ToolResult(exit_code=1, stdout=[str(exc)], files={})


def run_tool(
    tool: str,
    args: Optional[Sequence[str]] = None,
    input: Optional[Mapping[str, InputSource]] = None,
    wasm_path: Optional[PathLike] = None,
) -> ToolResult:
    """Run one tool over an in-memory ``/work`` filesystem.

    Host-backed integrations:
        - ``download_osm_vector``: when ``--overpass_response_prefix`` is not
          provided, fetches Overpass chunks over HTTPS on the host (with
          chunking, retries, and bounded concurrency) and feeds them into the
          WASI tool.
        - ``pmtiles_extract``: when ``--url=<http(s)://...>`` is passed,
          extracts only the requested bbox/zoom tiles using HTTP Range requests
          without downloading the full archive.

    Args:
        tool: Tool id, e.g. ``"slope"`` (see :func:`list_tools`).
        args: CLI args, e.g.
            ``["--input=/work/dem.tif", "--output=/work/slope.tif", "--units=degrees"]``.
        input: Files placed under ``/work`` before the run, keyed by filename.
            Each value may be ``bytes``, an ``http(s)`` URL to download, or a path
            to a local file to read. This is format-agnostic: it works for raster
            inputs (``cog.tif``) and vector inputs (``data.parquet``,
            ``data.geojson``, ``data.fgb``, ...) alike. The whole file is fetched
            (no HTTP range reads).
        wasm_path: Optional explicit runtime path (see :func:`runtime_path`).

    Returns:
        A :class:`ToolResult` with the exit code, captured output, and any new
        files the tool wrote (keyed by path relative to ``/work``).
    """
    arg_list = list(args or [])
    if tool == "download_osm_vector":
        return _run_osm_download_tool(arg_list, input, wasm_path)
    if tool == "pmtiles_extract":
        try:
            flags = _parse_flag_args(arg_list)
        except ValueError as exc:
            return ToolResult(exit_code=1, stdout=[str(exc)], files={})
        if "url" in flags:
            return _run_pmtiles_extract_url(arg_list)
    return _exec([tool, *arg_list], inputs=input, wasm_path=wasm_path)
