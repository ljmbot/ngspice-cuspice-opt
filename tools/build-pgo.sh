#!/bin/bash
# build-pgo.sh <builddir> [configure args...]      (env: JOBS, PGO_CPUS, PGO_CFLAGS)
#
# Profile-guided build of ngspice from ngspice/:
#   1. build with instrumentation,
#   2. train: the reference decks (runs/t30ms_opt, runs/t30ld_opt) and,
#      so that the rest of the simulator is not treated as never used, the
#      regression decks of the source tree,
#   3. build again in the same directory with the profile.
# The floating point arithmetic is not touched (no -ffast-math), the results
# stay bit-identical to those of the ordinary build.
#
# The profile belongs to the source it was made from: rerun this script
# after every change of the source.
ROOT=$(cd "$(dirname "$0")/.." && pwd)
BD=$1; shift
BASE="${PGO_CFLAGS:--O2 -g -Wall -Wextra -Wno-unused-but-set-variable}"
CPUS=${PGO_CPUS:-0-7}
cd "$ROOT" || exit 9
case "$BD" in /*) ;; *) BD=$ROOT/$BD ;; esac

echo "== 1. instrumented build"
rm -rf "$BD"
MAKE_CFLAGS="$BASE -fprofile-generate -fprofile-update=single" \
    taskset -c $CPUS ./tools/build.sh "$BD" "$@"
grep -q "rc=0" "$BD/build.status" || { echo "instrumented build failed, see $BD/make.log"; exit 1; }
cp "$BD/src/ngspice" "$BD/ngspice-instrumented"
mv "$BD/make.log" "$BD/make.gen.log"

echo "== 2. training"
for d in t30ms t30ld; do
    T=$BD/train/$d
    mkdir -p "$T"
    cp runs/${d}_opt/deck.net runs/${d}_opt/*.lib "$T"/
    (cd "$T" && taskset -c $CPUS "$BD/ngspice-instrumented" -b deck.net > stdout.txt 2> stderr.txt)
    if [ -f runs/${d}_ref/out.raw ]; then
        ./tools/rawcmp "$T/out.raw" runs/${d}_ref/out.raw | tail -1
    fi
done
if [ -x bin/ngspice-ref ]; then
    taskset -c $CPUS python3 tools/regress.py bin/ngspice-ref "$BD/ngspice-instrumented" \
        "$BD/train/regress" --jobs ${JOBS:-4} --timeout 600 | tail -1
fi
echo "profile files: $(find "$BD" -name '*.gcda' | wc -l)"

echo "== 3. optimised build"
find "$BD" \( -name '*.o' -o -name '*.lo' -o -name '*.a' -o -name '*.la' \) -delete
rm -f "$BD/src/ngspice"
MAKE_CFLAGS="$BASE -fprofile-use -fprofile-correction -Wno-missing-profile" \
    taskset -c $CPUS ./tools/build.sh "$BD" "$@"
grep -q "rc=0" "$BD/build.status" || { echo "optimised build failed, see $BD/make.log"; exit 1; }
echo "done: $BD/src/ngspice"
