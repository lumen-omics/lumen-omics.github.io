#!/bin/sh
# C port with the flags that engine/build.py gives the Blood kernels, and both again for x86-64-v3.
# KERNELS_IR is the file that KEEP_IR=... makes engine/build.py write.
set -e
cd "$(dirname "$0")"; mkdir -p build
Z="${PYTHON:-python} -m ziglang cc -O3"
$Z kernels.c -target x86_64-linux-gnu.2.17 -shared -fPIC -s -o build/c.so
$Z kernels.c -target x86_64-linux-gnu.2.17 -shared -fPIC -s -mcpu=x86_64_v3 -o build/c-v3.so
$Z "$KERNELS_IR" -target x86_64-linux-gnu.2.17 -shared -fPIC -s -mcpu=x86_64_v3 -o build/blood-v3.so
$Z kernels.c -target wasm32-freestanding -msimd128 -nostdlib -Wl,--no-entry -Wl,--export=__heap_base \
  $(for k in autocorrelation local_statistics edge_null project polygon average; do printf ' -Wl,--export=%s' $k; done) -o build/c.wasm
