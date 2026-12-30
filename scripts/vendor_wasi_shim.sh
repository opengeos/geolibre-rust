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

TGZ="$TMP_DIR/browser_wasi_shim.tgz"
curl -fsSL -o "$TGZ" "$URL"
echo "${SHA256}  ${TGZ}" | sha256sum -c -
tar -xzf "$TGZ" -C "$TMP_DIR" package/dist package/LICENSE-MIT package/LICENSE-APACHE

mkdir -p "$DEST"
cp -R "$TMP_DIR"/package/dist/. "$DEST/"
cp "$TMP_DIR"/package/LICENSE-MIT "$TMP_DIR"/package/LICENSE-APACHE "$DEST/"
