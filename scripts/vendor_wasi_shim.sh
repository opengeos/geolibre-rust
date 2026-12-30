#!/usr/bin/env bash
# Download and verify @bjorn3/browser_wasi_shim and copy its ES-module dist/
# files and license files into the target directory so demo/index.html works
# offline (Docker and static hosting) without relying on esm.sh.
set -euo pipefail

DEST="${1:-site/vendor/browser_wasi_shim}"
VERSION="0.4.2"
URL="https://registry.npmjs.org/@bjorn3/browser_wasi_shim/-/browser_wasi_shim-${VERSION}.tgz"
SHA256="9c0281520d0e99f027ec7c1c79b4036c0f8168ed9bf98aba19db4737a1333782"

TMP_DIR="$(mktemp -d)"
trap 'rm -rf "$TMP_DIR"' EXIT

CACHE_DIR="${XDG_CACHE_HOME:-${HOME:-/tmp}/.cache}/geolibre"
CACHE_TGZ="${CACHE_DIR}/browser_wasi_shim-${VERSION}.tgz"

TGZ="$TMP_DIR/browser_wasi_shim.tgz"
if [ -f "$CACHE_TGZ" ] && echo "${SHA256}  ${CACHE_TGZ}" | sha256sum -c - >/dev/null 2>&1; then
  cp "$CACHE_TGZ" "$TGZ"
else
  curl -fsSL -o "$TGZ" "$URL"
  echo "${SHA256}  ${TGZ}" | sha256sum -c -
  if mkdir -p "$CACHE_DIR" 2>/dev/null; then
    cp "$TGZ" "${CACHE_TGZ}.tmp.$$" 2>/dev/null && mv -f "${CACHE_TGZ}.tmp.$$" "$CACHE_TGZ" 2>/dev/null || rm -f "${CACHE_TGZ}.tmp.$$"
  fi
fi
tar -xzf "$TGZ" -C "$TMP_DIR" package/dist package/LICENSE-MIT package/LICENSE-APACHE

mkdir -p "$DEST"
cp -R "$TMP_DIR"/package/dist/. "$DEST/"
cp "$TMP_DIR"/package/LICENSE-MIT "$TMP_DIR"/package/LICENSE-APACHE "$DEST/"
