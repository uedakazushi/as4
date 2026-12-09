#!/usr/bin/env bash
set -eu
AS4_FLINT_ROOT=${AS4_FLINT_ROOT:-/workspace/as4-tools/flint-deps/root}
for AS4_VARIANT in 8083_small_pool_Gauss_compressed_output 8083_materialize_trace24_compressed 8083_materialize_trace27_compressed 8083_materialize_E28_compressed 8083_verify_compressed_full_RAW 8087_compressed_writer_guard_probe 8088_protected_source_E_compressed_output 8088_multi_source_unit_compressed_output; do
 g++ -O2 -std=c++17 -I"$AS4_FLINT_ROOT/usr/include" "work/$AS4_VARIANT.cpp" "$AS4_FLINT_ROOT/usr/lib/x86_64-linux-gnu/libflint.so.19.0.0" -lgmp -lz -lzstd -lcrypto -Wl,-rpath,"$AS4_FLINT_ROOT/usr/lib/x86_64-linux-gnu" -o "work/$AS4_VARIANT"
done
