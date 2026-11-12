#!/usr/bin/env bash
# Build the EvoGuide engine for the browser:
#   src/engine/pkg/st  single-threaded SIMD build (stable Rust)
#   src/engine/pkg/mt  multithreaded SIMD build (nightly Rust + build-std; used when
#                      the page is cross-origin isolated)
# Requires: rustup target wasm32-unknown-unknown, wasm-bindgen CLI matching the
# crate's pinned wasm-bindgen version, and (for mt) the pinned nightly with rust-src.
set -euo pipefail
here="$(cd "$(dirname "$0")/.." && pwd)"
root="$(cd "$here/.." && pwd)"
out="$here/src/engine/pkg"
nightly="${EVOGUIDE_NIGHTLY:-nightly-2026-11-01}"
target_dir="${CARGO_TARGET_DIR:-$root/target}"

cd "$root"
echo "== single-threaded (stable)"
RUSTFLAGS="-C target-feature=+simd128" \
  cargo build --release --target wasm32-unknown-unknown -p evoguide-wasm \
  --target-dir "$target_dir/wasm-st"
wasm-bindgen --target web --out-dir "$out/st" \
  "$target_dir/wasm-st/wasm32-unknown-unknown/release/evoguide_wasm.wasm"

if [[ "${EVOGUIDE_SKIP_MT:-0}" != "1" ]]; then
  echo "== multithreaded ($nightly)"
  # Shared memory must be requested explicitly from the linker (max 4 GiB).
  mt_link="-C link-arg=--shared-memory -C link-arg=--import-memory -C link-arg=--max-memory=4294967296"
  mt_link+=" -C link-arg=--export=__wasm_init_tls -C link-arg=--export=__tls_size"
  mt_link+=" -C link-arg=--export=__tls_align -C link-arg=--export=__tls_base -C link-arg=--export=__heap_base"
  RUSTFLAGS="-C target-feature=+atomics,+bulk-memory,+mutable-globals,+simd128 $mt_link" \
    cargo "+$nightly" build --release --target wasm32-unknown-unknown -p evoguide-wasm \
    --features threads -Z build-std=panic_abort,std --target-dir "$target_dir/wasm-mt"
  wasm-bindgen --target web --out-dir "$out/mt" \
    "$target_dir/wasm-mt/wasm32-unknown-unknown/release/evoguide_wasm.wasm"
fi
# wasm-bindgen-rayon's worker imports its package by directory, so each output
# directory needs a package.json pointing at the entry module.
for v in st mt; do
  [[ -d "$out/$v" ]] && printf '{ "name": "evoguide-wasm-%s", "type": "module", "main": "evoguide_wasm.js", "module": "evoguide_wasm.js", "types": "evoguide_wasm.d.ts", "sideEffects": false }\n' "$v" > "$out/$v/package.json"
done
echo "wasm packages written to $out"
