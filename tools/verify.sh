#!/bin/bash
# verify.sh [binary] [deck...]    default: bin/ngspice-opt, decks t2ms t30ms t30ld
# Runs the short decks with the original engine and with <binary> on this
# machine and compares the outputs bit for bit. (Both have to run here: the
# maths library picks different code on different processors, so rawfiles from
# another machine may differ in the last digits.)
ROOT=$(cd "$(dirname "$0")/.." && pwd)
BIN=$(realpath "${1:-$ROOT/bin/ngspice-opt}"); [ $# -gt 0 ] && shift
[ $# -gt 0 ] || set -- t2ms t30ms t30ld
W=$(mktemp -d); trap 'rm -rf "$W"' EXIT
cc -O2 -o "$W/rawcmp" "$ROOT/tools/rawcmp.c" -lm || exit 2
bad=0
for d in "$@"; do
    for v in ref new; do
        mkdir -p "$W/$d-$v"
        cp "$ROOT/runs/${d}_opt/deck.net" "$ROOT/runs/${d}_opt/"*.lib "$W/$d-$v/"
        [ $v = ref ] && B=$ROOT/bin/ngspice-ref || B=$BIN
        s=$(date +%s.%N)
        (cd "$W/$d-$v" && "$B" -b deck.net > log.txt 2>&1)
        printf '%s %s %.2f s\n' "$d" $v "$(awk "BEGIN{print $(date +%s.%N) - $s}")"
    done
    "$W/rawcmp" "$W/$d-new/out.raw" "$W/$d-ref/out.raw" > "$W/cmp.txt" || bad=1
    tail -1 "$W/cmp.txt"
    rm -f "$W/$d"-*/out.raw
done
exit $bad
