#!/bin/bash
# build-cuda.sh <builddir>     (env: CUDA_HOME, GPU_ARCH, JOBS)
# Compiles the CUSPICE (CUDA) variant. GPU_ARCH: 86 = RTX 30xx, 75 = RTX 20xx, 89 = RTX 40xx.
# Needs CUDA 13. Compiling does not use the GPU.
ROOT=$(cd "$(dirname "$0")/.." && pwd)
CUDA=${CUDA_HOME:-/usr/local/cuda-13.0}; A=${GPU_ARCH:-86}
[ -n "$1" ] || { echo "usage: build-cuda.sh <builddir>"; exit 2; }
export PATH=$HOME/cuspice-tools/bin:$HOME/cuspice-tools/usr/bin:$CUDA/bin:$PATH
mkdir -p "$1" && cd "$1" || exit 9
"$ROOT/ngspice/configure" --enable-cuspice --with-cuda="$CUDA" --disable-debug > configure.log 2>&1 \
    || { echo "configure failed, see $PWD/configure.log"; exit 1; }
make -j${JOBS:-4} CFLAGS="-O2 -g -Wall -Wextra -Wno-unused-but-set-variable" \
    CUDA_CFLAGS="-gencode arch=compute_$A,code=sm_$A -DCOMPILED_BY_NVCC -O2 -Wno-deprecated-gpu-targets" \
    LDFLAGS="-L$CUDA/lib64" LIBS="-lm -lcusparse -lcudart -lcuda -lstdc++" > make.log 2>&1
rc=$?
echo "make rc=$rc"; exit $rc
