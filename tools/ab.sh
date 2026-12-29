#!/bin/bash
# ab.sh <rundir> <reps> <cpu> <variant>...     variant = [ENV=val,...:]binary
# Runs the variants interleaved, <reps> times each, and prints the minimum
# and all wall times per variant.
RD=$1; REPS=$2; CPU=$3; shift 3
BASE=$PWD
cd "$RD" || exit 9
declare -A T
for ((r = 0; r < REPS; r++)); do
    for v in "$@"; do
        if [[ "$v" == *:* ]]; then envs=${v%%:*}; bin=${v#*:}; else envs=; bin=$v; fi
        [[ "$bin" == /* ]] || bin=$BASE/$bin
        [ -x "$bin" ] || { echo "no such binary: $bin"; exit 9; }
        s=$(date +%s.%N)
        env ${envs//,/ } taskset -c $CPU "$bin" -b deck.net >/dev/null 2>&1
        e=$(date +%s.%N)
        T[$v]="${T[$v]} $(echo "$e - $s" | bc -l | xargs printf '%.2f')"
    done
done
for v in "$@"; do
    m=$(echo ${T[$v]} | tr ' ' '\n' | sort -n | head -1)
    echo "min $m  [${T[$v]} ]  $v"
done
