# syntax=docker/dockerfile:1
#
# Self-hostable image for the geolibre-rust browser demo.
#
# Stage 1 compiles the two WASM artifacts (wasm-bindgen library + WASI tool
# runner) with the same toolchain CI uses and assembles the static site exactly
# like .github/workflows/pages.yml. Stage 2 serves that site with nginx — no
# Rust, no GDAL, no server-side compute; every tool still runs in the visitor's
# browser.
#
#   docker build -t geolibre-rust .
#   docker run --rm -p 8080:80 geolibre-rust   # http://localhost:8080

# ---- Stage 1: build the WASM artifacts and assemble the site ----------------
FROM rust:1-bookworm AS builder

# wasm targets + tooling. binaryen provides wasm-opt (shrinks the WASI runner);
# it comes from a pinned release because old distro binaryen (e.g. Ubuntu
# 24.04's 108) mis-targets the externref table export of wasm-bindgen >= 0.2.130;
# clang/llvm/lld let cc-rs cross-compile C deps to wasm32-unknown-unknown (the
# browser-library target — GitHub's CI runners ship these preinstalled); wasi-sdk
# is the separate C toolchain for the wasm32-wasip1 WASI runner (zstd-sys).
RUN rustup target add wasm32-unknown-unknown wasm32-wasip1 \
 && apt-get update \
 && apt-get install -y --no-install-recommends curl ca-certificates clang llvm lld \
 && rm -rf /var/lib/apt/lists/*

ENV WASM_PACK_VERSION=0.15.2
ARG WASM_PACK_SHA256=2de6f571dc0dcaa5e141930310b2ac63be16d93712f74897c110399a16203adf
RUN curl -fsSL -o /tmp/wasm-pack.tar.gz "https://github.com/wasm-bindgen/wasm-pack/releases/download/v${WASM_PACK_VERSION}/wasm-pack-v${WASM_PACK_VERSION}-x86_64-unknown-linux-musl.tar.gz" \
 && echo "${WASM_PACK_SHA256}  /tmp/wasm-pack.tar.gz" | sha256sum -c - \
 && tar xzf /tmp/wasm-pack.tar.gz -C /usr/local/bin --strip-components=1 "wasm-pack-v${WASM_PACK_VERSION}-x86_64-unknown-linux-musl/wasm-pack" \
 && rm /tmp/wasm-pack.tar.gz

ENV BINARYEN_VERSION=133
ARG BINARYEN_SHA256=2dc9c7813f5375db93d96ead4b78222fcc3e2677bbb832297af4797782a37489
RUN curl -fsSL -o /tmp/binaryen.tar.gz "https://github.com/WebAssembly/binaryen/releases/download/version_${BINARYEN_VERSION}/binaryen-version_${BINARYEN_VERSION}-x86_64-linux.tar.gz" \
 && echo "${BINARYEN_SHA256}  /tmp/binaryen.tar.gz" | sha256sum -c - \
 && tar xzf /tmp/binaryen.tar.gz -C /opt \
 && rm /tmp/binaryen.tar.gz
ENV PATH=/opt/binaryen-version_${BINARYEN_VERSION}/bin:${PATH}

ENV WASI_SDK_VERSION=33.0
ARG WASI_SDK_SHA256=0ba8b5bfaeb2adf3f29bab5841d76cf5318ab8e1642ea195f88baba1abd47bce
RUN curl -fsSL -o /tmp/wasi-sdk.tar.gz "https://github.com/WebAssembly/wasi-sdk/releases/download/wasi-sdk-33/wasi-sdk-${WASI_SDK_VERSION}-x86_64-linux.tar.gz" \
 && echo "${WASI_SDK_SHA256}  /tmp/wasi-sdk.tar.gz" | sha256sum -c - \
 && tar xzf /tmp/wasi-sdk.tar.gz -C /opt \
 && rm /tmp/wasi-sdk.tar.gz
ENV WASI_SDK=/opt/wasi-sdk-${WASI_SDK_VERSION}-x86_64-linux \
    CC_wasm32_wasip1=/opt/wasi-sdk-${WASI_SDK_VERSION}-x86_64-linux/bin/clang \
    AR_wasm32_wasip1=/opt/wasi-sdk-${WASI_SDK_VERSION}-x86_64-linux/bin/llvm-ar \
    CFLAGS_wasm32_wasip1=--sysroot=/opt/wasi-sdk-${WASI_SDK_VERSION}-x86_64-linux/share/wasi-sysroot

# cargo-about renders the site's THIRD-PARTY-NOTICES.txt.
ENV CARGO_ABOUT_VERSION=0.9.3
ARG CARGO_ABOUT_SHA256=3ad1e94ea1e63d69d1961f4fb15ccbbe9575d906111f96d2cb4dce6df48f71b4
RUN curl -fsSL -o /tmp/cargo-about.tar.gz "https://github.com/EmbarkStudios/cargo-about/releases/download/${CARGO_ABOUT_VERSION}/cargo-about-${CARGO_ABOUT_VERSION}-x86_64-unknown-linux-musl.tar.gz" \
 && echo "${CARGO_ABOUT_SHA256}  /tmp/cargo-about.tar.gz" | sha256sum -c - \
 && tar xzf /tmp/cargo-about.tar.gz -C /usr/local/bin --strip-components=1 "cargo-about-${CARGO_ABOUT_VERSION}-x86_64-unknown-linux-musl/cargo-about" \
 && rm /tmp/cargo-about.tar.gz

WORKDIR /src
COPY . .

# Cache-bust token baked into index.html (mirrors pages.yml's __BUILD__ swap so
# returning visitors never mix an old cached loader with a fresh module). The
# publish workflow passes the commit SHA; local builds default to "docker".
ARG BUILD_REF=docker
RUN ./build.sh \
 && mkdir -p site \
 && cp demo/index.html           site/index.html \
 && cp demo/benchmark.html       site/benchmark.html \
 && cp npm/tools.mjs             site/tools.mjs \
 && cp npm/geolibre-cli.wasm     site/geolibre-cli.wasm \
 && cp npm/geolibre_wasm.js      site/geolibre_wasm.js \
 && cp npm/geolibre_wasm_bg.wasm site/geolibre_wasm_bg.wasm \
 && cp examples/sample.tif       site/sample.tif \
 && cp LICENSE                   site/LICENSE.txt \
 && bash scripts/vendor_wasi_shim.sh site/vendor/browser_wasi_shim \
 && python3 scripts/third_party_notices.py site/THIRD-PARTY-NOTICES.txt \
 && sed -i "s/__BUILD__/${BUILD_REF}/g" site/index.html site/benchmark.html

# ---- Stage 2: serve the static site -----------------------------------------
FROM nginx:alpine AS runtime

# Ensure .wasm/.mjs are served with the MIME types ES-module + WebAssembly
# streaming compilation require.
COPY docker/nginx.conf /etc/nginx/conf.d/default.conf
COPY --from=builder /src/site /usr/share/nginx/html

EXPOSE 80
