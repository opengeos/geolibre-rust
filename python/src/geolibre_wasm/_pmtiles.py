"""Pure-stdlib PMTiles v3 HTTP Range extractor for ``geolibre_wasm``.

Enables ``run_tool("pmtiles_extract", args=["--url=https://...", ...])`` in
Python without downloading the full remote archive. Mirrors the wire format
and range-planning rules of ``crates/geolibre-pmtiles``.
"""

from __future__ import annotations

import gzip
import math
import struct
import urllib.error
import urllib.request
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass
from typing import Callable, Optional

HEADER_LEN = 127
PRELUDE_LEN = 16_384
MAX_DECOMPRESSED_BYTES = 64 * 1024 * 1024
MAX_LEAF_DEPTH = 8
MAX_ZOOM = 31
DEFAULT_MAX_TILES = 2_000_000
DEFAULT_CONCURRENCY = 6
COALESCE_GAP_BYTES = 64 * 1024
COALESCE_MAX_BYTES = 4 * 1024 * 1024
MAX_EXTRACT_BYTES = 512 * 1024 * 1024

COMPRESSION_UNKNOWN = 0
COMPRESSION_NONE = 1
COMPRESSION_GZIP = 2

_MERCATOR_MAX_LAT = 85.051_128_78
_HEADER_STRUCT = struct.Struct("<7sB11Q6B4iB2i")
_USER_AGENT = "Mozilla/5.0 (geolibre-wasm)"


@dataclass
class PmtilesHeader:
    root_dir_offset: int
    root_dir_length: int
    metadata_offset: int
    metadata_length: int
    leaf_dirs_offset: int
    leaf_dirs_length: int
    tile_data_offset: int
    tile_data_length: int
    num_addressed_tiles: int
    num_tile_entries: int
    num_tile_contents: int
    clustered: bool
    internal_compression: int
    tile_compression: int
    tile_type: int
    min_zoom: int
    max_zoom: int
    min_lon_e7: int
    min_lat_e7: int
    max_lon_e7: int
    max_lat_e7: int
    center_zoom: int
    center_lon_e7: int
    center_lat_e7: int

    @classmethod
    def parse(cls, data: bytes) -> "PmtilesHeader":
        if len(data) < HEADER_LEN:
            raise ValueError("truncated PMTiles header")
        fields = _HEADER_STRUCT.unpack_from(data, 0)
        magic, version = fields[0], fields[1]
        if magic != b"PMTiles":
            raise ValueError("not a PMTiles archive")
        if version != 3:
            raise ValueError(f"unsupported PMTiles version: {version}")
        return cls(
            root_dir_offset=fields[2],
            root_dir_length=fields[3],
            metadata_offset=fields[4],
            metadata_length=fields[5],
            leaf_dirs_offset=fields[6],
            leaf_dirs_length=fields[7],
            tile_data_offset=fields[8],
            tile_data_length=fields[9],
            num_addressed_tiles=fields[10],
            num_tile_entries=fields[11],
            num_tile_contents=fields[12],
            clustered=fields[13] == 1,
            internal_compression=fields[14],
            tile_compression=fields[15],
            tile_type=fields[16],
            min_zoom=fields[17],
            max_zoom=fields[18],
            min_lon_e7=fields[19],
            min_lat_e7=fields[20],
            max_lon_e7=fields[21],
            max_lat_e7=fields[22],
            center_zoom=fields[23],
            center_lon_e7=fields[24],
            center_lat_e7=fields[25],
        )

    def to_bytes(self) -> bytes:
        return _HEADER_STRUCT.pack(
            b"PMTiles",
            3,
            self.root_dir_offset,
            self.root_dir_length,
            self.metadata_offset,
            self.metadata_length,
            self.leaf_dirs_offset,
            self.leaf_dirs_length,
            self.tile_data_offset,
            self.tile_data_length,
            self.num_addressed_tiles,
            self.num_tile_entries,
            self.num_tile_contents,
            1 if self.clustered else 0,
            self.internal_compression,
            self.tile_compression,
            self.tile_type,
            self.min_zoom,
            self.max_zoom,
            self.min_lon_e7,
            self.min_lat_e7,
            self.max_lon_e7,
            self.max_lat_e7,
            self.center_zoom,
            self.center_lon_e7,
            self.center_lat_e7,
        )


@dataclass(frozen=True)
class DirEntry:
    tile_id: int
    offset: int
    length: int
    run_length: int


def _write_uvarint(buf: bytearray, value: int) -> None:
    if value < 0:
        raise ValueError("uvarint cannot encode negative integers")
    while value >= 0x80:
        buf.append((value & 0x7F) | 0x80)
        value >>= 7
    buf.append(value)


def _read_uvarint(data: bytes, pos: int) -> tuple[int, int]:
    shift = 0
    result = 0
    length = len(data)
    while pos < length:
        byte = data[pos]
        pos += 1
        result |= (byte & 0x7F) << shift
        if (byte & 0x80) == 0:
            return result, pos
        shift += 7
        if shift > 63:
            raise ValueError("corrupt PMTiles varint")
    raise ValueError("truncated PMTiles varint")


def _decompress_internal(compression: int, payload: bytes) -> bytes:
    if compression in (COMPRESSION_NONE, COMPRESSION_UNKNOWN):
        if len(payload) > MAX_DECOMPRESSED_BYTES:
            raise ValueError("PMTiles internal section exceeds size limit")
        return payload
    if compression == COMPRESSION_GZIP:
        with gzip.GzipFile(fileobj=_BytesView(payload)) as gz:
            out = gz.read(MAX_DECOMPRESSED_BYTES + 1)
        if len(out) > MAX_DECOMPRESSED_BYTES:
            raise ValueError("decompressed PMTiles directory exceeds 64 MiB limit")
        return out
    raise ValueError(f"unsupported PMTiles internal compression: {compression}")


class _BytesView:
    """Minimal file-like wrapper over ``bytes`` for ``gzip.GzipFile``."""

    def __init__(self, data: bytes) -> None:
        self._data = data
        self._pos = 0

    def read(self, size: int = -1) -> bytes:
        if size is None or size < 0:
            chunk = self._data[self._pos :]
            self._pos = len(self._data)
            return chunk
        chunk = self._data[self._pos : self._pos + size]
        self._pos += len(chunk)
        return chunk


def serialize_directory(entries: list[DirEntry]) -> bytes:
    buf = bytearray()
    _write_uvarint(buf, len(entries))
    last_id = 0
    for e in entries:
        _write_uvarint(buf, e.tile_id - last_id)
        last_id = e.tile_id
    for e in entries:
        _write_uvarint(buf, e.run_length)
    for e in entries:
        _write_uvarint(buf, e.length)
    for i, e in enumerate(entries):
        if i > 0 and e.offset == entries[i - 1].offset + entries[i - 1].length:
            _write_uvarint(buf, 0)
        else:
            _write_uvarint(buf, e.offset + 1)
    return bytes(buf)


def parse_directory(data: bytes) -> list[DirEntry]:
    n, pos = _read_uvarint(data, 0)
    max_entries = max(0, len(data) - pos) // 4
    if n > max_entries:
        raise ValueError(f"PMTiles directory claims {n} entries in {len(data)} bytes")

    tile_ids: list[int] = [0] * n
    last_id = 0
    for i in range(n):
        delta, pos = _read_uvarint(data, pos)
        last_id += delta
        tile_ids[i] = last_id

    run_lengths: list[int] = [0] * n
    for i in range(n):
        run_lengths[i], pos = _read_uvarint(data, pos)

    lengths: list[int] = [0] * n
    for i in range(n):
        lengths[i], pos = _read_uvarint(data, pos)

    offsets: list[int] = [0] * n
    for i in range(n):
        raw, pos = _read_uvarint(data, pos)
        if raw == 0:
            if i == 0:
                raise ValueError("PMTiles directory has clustered offset 0 at index 0")
            offsets[i] = offsets[i - 1] + lengths[i - 1]
        else:
            offsets[i] = raw - 1

    return [
        DirEntry(tile_ids[i], offsets[i], lengths[i], run_lengths[i])
        for i in range(n)
    ]


def zxy_to_tile_id(z: int, x: int, y: int) -> int:
    acc = 0
    for t in range(z):
        dim = 1 << t
        acc += dim * dim
    n = 1 << z
    xx, yy = x, y
    d = 0
    s = n // 2
    while s > 0:
        rx = 1 if (xx & s) > 0 else 0
        ry = 1 if (yy & s) > 0 else 0
        d += s * s * ((3 * rx) ^ ry)
        if ry == 0:
            if rx == 1:
                xx = s - 1 - xx
                yy = s - 1 - yy
            xx, yy = yy, xx
        s //= 2
    return acc + d


def _lonlat_to_tile(lon: float, lat: float, z: int) -> tuple[int, int]:
    n = float(1 << z)
    clamped_lat = max(-_MERCATOR_MAX_LAT, min(_MERCATOR_MAX_LAT, lat))
    x = math.floor((lon + 180.0) / 360.0 * n)
    lat_rad = math.radians(clamped_lat)
    y = math.floor(
        (1.0 - math.log(math.tan(lat_rad) + 1.0 / math.cos(lat_rad)) / math.pi)
        / 2.0
        * n
    )
    upper = max(0, (1 << z) - 1)
    return max(0, min(upper, int(x))), max(0, min(upper, int(y)))


def bbox_tile_ranges(
    bbox: tuple[float, float, float, float],
    min_zoom: int,
    max_zoom: int,
    max_tiles: int = DEFAULT_MAX_TILES,
) -> tuple[list[tuple[int, int]], int]:
    min_lon, min_lat, max_lon, max_lat = bbox
    if not (
        math.isfinite(min_lon)
        and math.isfinite(min_lat)
        and math.isfinite(max_lon)
        and math.isfinite(max_lat)
    ) or not (min_lon < max_lon and min_lat < max_lat):
        raise ValueError(
            "bbox must be finite with min < max on both axes "
            f"(got {bbox})"
        )
    if not (-180.0 <= min_lon <= 180.0 and -180.0 <= max_lon <= 180.0) or not (
        -90.0 <= min_lat <= 90.0 and -90.0 <= max_lat <= 90.0
    ):
        raise ValueError("bbox out of WGS84 bounds (lon in [-180, 180], lat in [-90, 90])")
    if min_zoom < 0 or max_zoom < 0 or min_zoom > max_zoom or max_zoom > MAX_ZOOM:
        raise ValueError(f"invalid zoom range: {min_zoom}..={max_zoom}")

    total = 0
    for z in range(min_zoom, max_zoom + 1):
        x0, y0 = _lonlat_to_tile(min_lon, max_lat, z)
        x1, y1 = _lonlat_to_tile(max_lon, min_lat, z)
        total += (x1 - x0 + 1) * (y1 - y0 + 1)
        if total > max_tiles:
            raise ValueError(
                f"selection addresses {total} tiles, exceeding max_tiles={max_tiles}"
            )

    ids: list[int] = []
    for z in range(min_zoom, max_zoom + 1):
        x0, y0 = _lonlat_to_tile(min_lon, max_lat, z)
        x1, y1 = _lonlat_to_tile(max_lon, min_lat, z)
        for y in range(y0, y1 + 1):
            for x in range(x0, x1 + 1):
                ids.append(zxy_to_tile_id(z, x, y))
    ids.sort()

    ranges: list[tuple[int, int]] = []
    for tid in ids:
        if ranges and ranges[-1][1] == tid:
            ranges[-1] = (ranges[-1][0], tid + 1)
        else:
            ranges.append((tid, tid + 1))
    return ranges, total


def _ranges_overlap(
    wanted: list[tuple[int, int]], start: int, end: int
) -> bool:
    # Binary search for first wanted range with range_end > start.
    lo, hi = 0, len(wanted)
    while lo < hi:
        mid = (lo + hi) // 2
        if wanted[mid][1] <= start:
            lo = mid + 1
        else:
            hi = mid
    return lo < len(wanted) and wanted[lo][0] < end


def _clip_entry_to_wanted(
    entry: DirEntry, wanted: list[tuple[int, int]]
) -> list[DirEntry]:
    start = entry.tile_id
    end = entry.tile_id + entry.run_length
    lo, hi = 0, len(wanted)
    while lo < hi:
        mid = (lo + hi) // 2
        if wanted[mid][1] <= start:
            lo = mid + 1
        else:
            hi = mid
    clipped: list[DirEntry] = []
    idx = lo
    while idx < len(wanted) and wanted[idx][0] < end:
        a = max(start, wanted[idx][0])
        b = min(end, wanted[idx][1])
        if a < b:
            clipped.append(DirEntry(a, entry.offset, entry.length, b - a))
        idx += 1
    return clipped


class _NoHttpsDowngradeRedirectHandler(urllib.request.HTTPRedirectHandler):
    """Block redirects that downgrade an HTTPS request to plain HTTP."""

    def redirect_request(self, req, fp, code, msg, headers, newurl):
        orig_scheme = req.type.lower() if req.type else ""
        if orig_scheme == "https" and newurl.lower().startswith("http://"):
            raise urllib.error.HTTPError(
                newurl,
                code,
                "refusing HTTPS-to-HTTP redirect downgrade",
                headers,
                fp,
            )
        return super().redirect_request(req, fp, code, msg, headers, newurl)


_RANGE_OPENER = urllib.request.build_opener(_NoHttpsDowngradeRedirectHandler())


def _http_range(url: str, offset: int, length: int, timeout: int = 120) -> bytes:
    if offset < 0 or length < 0:
        raise ValueError(f"invalid byte range: offset={offset}, length={length}")
    if length == 0:
        return b""
    if length > MAX_DECOMPRESSED_BYTES:
        raise ValueError(
            f"requested byte range length {length} exceeds maximum {MAX_DECOMPRESSED_BYTES} bytes"
        )
    end = offset + length - 1
    req = urllib.request.Request(
        url,
        headers={
            "Range": f"bytes={offset}-{end}",
            "User-Agent": _USER_AGENT,
        },
    )
    try:
        with _RANGE_OPENER.open(req, timeout=timeout) as resp:  # noqa: S310
            if resp.status != 206:
                raise RuntimeError(
                    f"server must support HTTP Range requests (expected 206, got {resp.status})"
                )
            body = resp.read(length + 1)
            if len(body) > length:
                raise RuntimeError(
                    f"server returned more than requested {length} bytes for range {offset}-{end}"
                )
            return body
    except urllib.error.HTTPError as exc:
        raise RuntimeError(
            f"HTTP {exc.code} fetching byte range {offset}-{end} from {url}"
        ) from exc


def _coalesce_spans(spans: list[tuple[int, int]]) -> list[tuple[int, int]]:
    """Merge nearby (offset, length) spans to reduce HTTP Range round trips."""
    if not spans:
        return []
    ordered = sorted(set(spans))
    merged: list[tuple[int, int]] = []
    cur_start, cur_len = ordered[0]
    cur_end = cur_start + cur_len
    for start, length in ordered[1:]:
        end = start + length
        gap = start - cur_end
        new_end = max(cur_end, end)
        if gap <= COALESCE_GAP_BYTES and (new_end - cur_start) <= COALESCE_MAX_BYTES:
            cur_end = new_end
        else:
            merged.append((cur_start, cur_end - cur_start))
            cur_start, cur_end = start, end
    merged.append((cur_start, cur_end - cur_start))
    return merged


def _build_directories(entries: list[DirEntry]) -> tuple[bytes, bytes]:
    """Encode entries into a gzipped root directory (<= 16 KiB - 127 B) + leaf dirs."""
    max_root = PRELUDE_LEN - HEADER_LEN
    root_gz = gzip.compress(serialize_directory(entries))
    if len(root_gz) <= max_root:
        return root_gz, b""

    # Split into leaf directories until root fits inside the 16 KiB prelude.
    leaf_size = max(1, min(4096, len(entries) // 2))
    while leaf_size >= 1:
        leaf_buf = bytearray()
        root_entries: list[DirEntry] = []
        for i in range(0, len(entries), leaf_size):
            chunk = entries[i : i + leaf_size]
            leaf_gz = gzip.compress(serialize_directory(chunk))
            root_entries.append(
                DirEntry(chunk[0].tile_id, len(leaf_buf), len(leaf_gz), 0)
            )
            leaf_buf.extend(leaf_gz)
        root_gz = gzip.compress(serialize_directory(root_entries))
        if len(root_gz) <= max_root:
            return root_gz, bytes(leaf_buf)
        if leaf_size == len(entries):
            break
        leaf_size = min(len(entries), leaf_size * 2)
    raise RuntimeError("PMTiles root directory exceeds 16 KiB prelude limit")


def extract_pmtiles_url(
    url: str,
    bbox: tuple[float, float, float, float],
    min_zoom: int = 0,
    max_zoom: Optional[int] = None,
    max_tiles: int = DEFAULT_MAX_TILES,
    *,
    timeout: int = 120,
    concurrency: int = DEFAULT_CONCURRENCY,
    fetch_range: Optional[Callable[[str, int, int, int], bytes]] = None,
) -> bytes:
    """Extract a bbox/zoom subset from a remote HTTP(S) PMTiles v3 archive."""
    if not url.lower().startswith(("http://", "https://")):
        raise ValueError(f"url must be HTTP(S), got: {url}")
    if max_tiles <= 0:
        raise ValueError("max_tiles must be a positive integer")

    range_fn = fetch_range or _http_range
    prelude = range_fn(url, 0, PRELUDE_LEN, timeout)
    header = PmtilesHeader.parse(prelude)

    eff_min_zoom = max(min_zoom, header.min_zoom)
    eff_max_zoom = header.max_zoom if max_zoom is None else min(max_zoom, header.max_zoom)
    if eff_min_zoom > eff_max_zoom:
        wanted: list[tuple[int, int]] = []
    else:
        wanted, _ = bbox_tile_ranges(bbox, eff_min_zoom, eff_max_zoom, max_tiles)

    if header.root_dir_length > MAX_DECOMPRESSED_BYTES:
        raise ValueError(
            f"PMTiles root directory length {header.root_dir_length} exceeds {MAX_DECOMPRESSED_BYTES}-byte limit"
        )
    if header.metadata_length > MAX_DECOMPRESSED_BYTES:
        raise ValueError(
            f"PMTiles metadata length {header.metadata_length} exceeds {MAX_DECOMPRESSED_BYTES}-byte limit"
        )

    root_end = header.root_dir_offset + header.root_dir_length
    if root_end <= len(prelude):
        root_raw = prelude[header.root_dir_offset : root_end]
    else:
        root_raw = range_fn(url, header.root_dir_offset, header.root_dir_length, timeout)
    root_entries = parse_directory(
        _decompress_internal(header.internal_compression, root_raw)
    )

    matched: list[DirEntry] = []
    if wanted:
        # Traverse root + intersecting leaf directories breadth-first.
        pending_leaves: list[tuple[int, int, int]] = []  # (abs_offset, length, depth)

        def _collect_dir(entries: list[DirEntry], depth: int) -> None:
            for idx, e in enumerate(entries):
                if e.run_length == 0:
                    if depth >= MAX_LEAF_DEPTH:
                        raise ValueError("PMTiles leaf directory nesting exceeds limit")
                    if e.length > MAX_DECOMPRESSED_BYTES:
                        raise ValueError(
                            f"PMTiles leaf directory length {e.length} exceeds {MAX_DECOMPRESSED_BYTES}-byte limit"
                        )
                    next_start = entries[idx + 1].tile_id if idx + 1 < len(entries) else (1 << 63)
                    if _ranges_overlap(wanted, e.tile_id, next_start):
                        pending_leaves.append(
                            (header.leaf_dirs_offset + e.offset, e.length, depth + 1)
                        )
                else:
                    if e.length > MAX_DECOMPRESSED_BYTES:
                        raise ValueError(
                            f"PMTiles tile length {e.length} exceeds {MAX_DECOMPRESSED_BYTES}-byte limit"
                        )
                    matched.extend(_clip_entry_to_wanted(e, wanted))

        _collect_dir(root_entries, 0)
        while pending_leaves:
            batch = pending_leaves
            pending_leaves = []
            with ThreadPoolExecutor(max_workers=max(1, min(concurrency, len(batch)))) as pool:
                futs = [
                    (depth, pool.submit(range_fn, url, off, length, timeout))
                    for off, length, depth in batch
                ]
                for depth, fut in futs:
                    leaf_raw = fut.result()
                    leaf_entries = parse_directory(
                        _decompress_internal(header.internal_compression, leaf_raw)
                    )
                    _collect_dir(leaf_entries, depth)

    matched.sort(key=lambda e: e.tile_id)

    # Fetch metadata (from prelude when already buffered, otherwise via Range)
    # and normalize to gzip so it matches the output header's internal_compression.
    meta_end = header.metadata_offset + header.metadata_length
    if header.metadata_length == 0:
        metadata_bytes = b""
    else:
        if meta_end <= len(prelude):
            metadata_raw = prelude[header.metadata_offset : meta_end]
        else:
            metadata_raw = range_fn(
                url, header.metadata_offset, header.metadata_length, timeout
            )
        if header.internal_compression == COMPRESSION_GZIP:
            metadata_bytes = metadata_raw
        else:
            metadata_plain = _decompress_internal(
                header.internal_compression, metadata_raw
            )
            metadata_bytes = gzip.compress(metadata_plain)

    # Deduplicate source tile spans and fetch them in coalesced Range requests.
    unique_spans = sorted({(header.tile_data_offset + e.offset, e.length) for e in matched})
    coalesced = _coalesce_spans(unique_spans)
    total_fetch_bytes = sum(length for _, length in coalesced)
    if total_fetch_bytes > MAX_EXTRACT_BYTES:
        raise ValueError(
            f"selected PMTiles range download ({total_fetch_bytes} bytes) exceeds "
            f"{MAX_EXTRACT_BYTES}-byte limit"
        )
    fetched_chunks: list[tuple[int, bytes]] = []
    if coalesced:
        with ThreadPoolExecutor(max_workers=max(1, min(concurrency, len(coalesced)))) as pool:
            futs = [
                (off, pool.submit(range_fn, url, off, length, timeout))
                for off, length in coalesced
            ]
            for off, fut in futs:
                fetched_chunks.append((off, fut.result()))

    # Slice each unique source blob out of its coalesced chunk and pack deduplicated tile data.
    tile_data = bytearray()
    src_to_dst: dict[tuple[int, int], tuple[int, int]] = {}
    chunk_idx = 0
    for src_abs, length in unique_spans:
        while chunk_idx < len(fetched_chunks):
            c_off, c_bytes = fetched_chunks[chunk_idx]
            if c_off <= src_abs and src_abs + length <= c_off + len(c_bytes):
                rel = src_abs - c_off
                dst_off = len(tile_data)
                tile_data.extend(c_bytes[rel : rel + length])
                src_to_dst[(src_abs - header.tile_data_offset, length)] = (dst_off, length)
                break
            chunk_idx += 1
        else:
            raise RuntimeError(
                f"range response missing expected tile bytes at offset {src_abs} (len {length})"
            )

    out_entries: list[DirEntry] = []
    for e in matched:
        dst_off, dst_len = src_to_dst[(e.offset, e.length)]
        out_entries.append(DirEntry(e.tile_id, dst_off, dst_len, e.run_length))

    root_gz, leaf_bytes = _build_directories(out_entries)
    root_off = HEADER_LEN
    meta_off = root_off + len(root_gz)
    leaf_off = meta_off + len(metadata_bytes)
    tile_off = leaf_off + len(leaf_bytes)

    min_lon, min_lat, max_lon, max_lat = bbox
    out_min_zoom = eff_min_zoom if out_entries else header.min_zoom
    out_max_zoom = eff_max_zoom if out_entries else header.min_zoom
    out_header = PmtilesHeader(
        root_dir_offset=root_off,
        root_dir_length=len(root_gz),
        metadata_offset=meta_off,
        metadata_length=len(metadata_bytes),
        leaf_dirs_offset=leaf_off,
        leaf_dirs_length=len(leaf_bytes),
        tile_data_offset=tile_off,
        tile_data_length=len(tile_data),
        num_addressed_tiles=sum(e.run_length for e in out_entries),
        num_tile_entries=len(out_entries),
        num_tile_contents=len(src_to_dst),
        clustered=True,
        internal_compression=COMPRESSION_GZIP,
        tile_compression=header.tile_compression,
        tile_type=header.tile_type,
        min_zoom=out_min_zoom,
        max_zoom=out_max_zoom,
        min_lon_e7=int(round(min_lon * 1e7)),
        min_lat_e7=int(round(min_lat * 1e7)),
        max_lon_e7=int(round(max_lon * 1e7)),
        max_lat_e7=int(round(max_lat * 1e7)),
        center_zoom=out_min_zoom,
        center_lon_e7=int(round(((min_lon + max_lon) / 2.0) * 1e7)),
        center_lat_e7=int(round(((min_lat + max_lat) / 2.0) * 1e7)),
    )
    return out_header.to_bytes() + root_gz + metadata_bytes + leaf_bytes + bytes(tile_data)
