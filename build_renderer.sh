#!/usr/bin/env bash
# Builds build/librender.a (host code with the device program embedded; nothing to locate at run time).
#   OPTIX="$PWD/optix-dev/include" CUDA=/usr/local/cuda-13.2 ARCH=sm_89
# Link:  g++ ... build/librender.a -L$CUDA/lib64 -lcudart_static -ldl -lrt -lpthread -fopenmp
set -euo pipefail
cd "$(dirname "$0")"; mkdir -p build; B=build
CUDA=${CUDA:-/usr/local/cuda-13.2}; OPTIX=${OPTIX:-"$PWD/optix-dev/include"}; ARCH=${ARCH:-sm_89}; FORMAT=${FORMAT:-optix-ir}
test -x "$CUDA/bin/nvcc" || { echo "Set CUDA to the CUDA toolkit directory." >&2; exit 2; }
test -f "$OPTIX/optix.h" || { echo "Set OPTIX to the directory containing optix.h." >&2; exit 2; }
"$CUDA/bin/nvcc" --$FORMAT -std=c++17 -arch="$ARCH" -O3 -use_fast_math -Iinclude -I"$OPTIX" src/device.cu -o $B/render.device
{ echo 'extern "C" { extern const unsigned char kSnowDevice[]; extern const unsigned long long kSnowDeviceSize; alignas(16) const unsigned char kSnowDevice[] = {'; od -An -v -tu1 $B/render.device | sed 's/^ *//; s/  */,/g; s/$/,/'; echo '0,0,0,0,0,0,0,0};'; echo "const unsigned long long kSnowDeviceSize = $(stat -c %s $B/render.device); }"; } > $B/render_device.cpp
g++ -O0 -c $B/render_device.cpp -o $B/render_device.o & EMBED=$!
g++ -std=c++17 -O3 -march=x86-64-v3 -fopenmp -Wno-unused-result -Iinclude -I"$OPTIX" -I"$CUDA/include" -c src/render.cpp -o $B/render.o
wait $EMBED; rm -f $B/librender.a; ar rcs $B/librender.a $B/render.o $B/render_device.o; echo "built $B/librender.a"
