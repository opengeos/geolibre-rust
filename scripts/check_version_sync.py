#!/usr/bin/env python3
"""Verify that version numbers stay synchronized across Rust, npm, and Python."""

from __future__ import annotations

import json
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent


def _extract_regex(path: Path, pattern: str) -> str:
    text = path.read_text(encoding="utf-8")
    match = re.search(pattern, text, re.MULTILINE)
    if not match:
        raise RuntimeError(f"could not find version matching {pattern!r} in {path}")
    return match.group(1)


def main() -> int:
    versions: dict[str, str] = {}

    for cargo_toml in sorted((ROOT / "crates").glob("*/Cargo.toml")):
        rel = cargo_toml.relative_to(ROOT).as_posix()
        versions[rel] = _extract_regex(cargo_toml, r'^version\s*=\s*"([^"]+)"')

    pkg_json = ROOT / "npm" / "package.json"
    versions["npm/package.json"] = json.loads(pkg_json.read_text(encoding="utf-8"))["version"]

    pyproject = ROOT / "python" / "pyproject.toml"
    versions["python/pyproject.toml"] = _extract_regex(
        pyproject, r'^version\s*=\s*"([^"]+)"'
    )

    py_init = ROOT / "python" / "src" / "geolibre_wasm" / "__init__.py"
    versions["python/src/geolibre_wasm/__init__.py"] = _extract_regex(
        py_init, r'^__version__\s*=\s*"([^"]+)"'
    )

    py_core = ROOT / "python" / "src" / "geolibre_wasm" / "_core.py"
    runtime_ver = _extract_regex(py_core, r'^RUNTIME_VERSION\s*=\s*"v([^"]+)"')
    versions["python/src/geolibre_wasm/_core.py (RUNTIME_VERSION)"] = runtime_ver

    unique = set(versions.values())
    if len(unique) != 1:
        print("Version mismatch across packages:", file=sys.stderr)
        for loc, ver in sorted(versions.items()):
            print(f"  {loc}: {ver}", file=sys.stderr)
        return 1

    version = next(iter(unique))
    print(f"All {len(versions)} package version declarations match: {version}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
