#!/usr/bin/env bash
set -eu
AS4_FLINT_ROOT=${AS4_FLINT_ROOT:-/workspace/as4-tools/flint-deps/root}
for AS4_VARIANT in 8105_count_only_compound_Gauss_forecast 8106_bounded_compressed_compound_Gauss; do
 g++ -O2 -std=c++17 -I"$AS4_FLINT_ROOT/usr/include" "work/$AS4_VARIANT.cpp" "$AS4_FLINT_ROOT/usr/lib/x86_64-linux-gnu/libflint.so.19.0.0" -lgmp -lz -lzstd -lcrypto -Wl,-rpath,"$AS4_FLINT_ROOT/usr/lib/x86_64-linux-gnu" -o "work/$AS4_VARIANT"
done
