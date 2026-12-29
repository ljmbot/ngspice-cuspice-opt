#!/bin/bash
# runit.sh <rundir> <ngspice-binary> <cpu> [env assignments...]
# Runs deck.net in <rundir> pinned to <cpu>; records wall/user/sys in time.txt.
RD=$1; BIN=$2; CPU=$3; shift 3
cd "$RD" || exit 9
rm -f out.raw done.flag
/usr/bin/env "$@" /usr/bin/time -o time.txt -f "wall=%e user=%U sys=%S maxrss_kb=%M" \
    taskset -c "$CPU" "$BIN" -b deck.net > stdout.txt 2> stderr.txt
echo "rc=$?" > done.flag
