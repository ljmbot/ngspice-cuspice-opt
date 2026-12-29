#!/bin/bash
# build.sh <builddir> [configure args...]   (env: MAKE_CFLAGS, JOBS)
# Configures (if needed) and builds ngspice out-of-tree from the ngspice/ directory next to tools/.
ROOT=$(cd "$(dirname "$0")/.." && pwd)
BD=$1; shift
export PATH=$HOME/cuspice-tools/bin:$HOME/cuspice-tools/usr/bin:$PATH
mkdir -p "$BD" && cd "$BD" || exit 9
if [ ! -f Makefile ]; then
    "$ROOT/ngspice/configure" "$@" > configure.log 2>&1 || { echo "configure failed" > build.status; exit 1; }
fi
rm -f build.status
make -j${JOBS:-7} CFLAGS="${MAKE_CFLAGS:--O2 -g -Wall -Wextra -Wno-unused-but-set-variable}" > make.log 2>&1
echo "make rc=$?" > build.status
