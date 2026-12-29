#!/bin/bash
# mkrun.sh <rundir> <T_STOP> [extra sed expr...]
# Creates a scratch run dir holding a derived copy of the reference deck
# (pristine deck in deck/ is never modified) with the given stop time.
# Deck/model files come from $DECK_NET / $DECK_LIB (defaults: deck/deck.net,
# deck/models.lib); the rawfile is always written as out.raw inside the run dir.
set -e
ROOT=$(cd "$(dirname "$0")/.." && pwd)
RD=$1; TS=$2; shift 2
DECK_NET=${DECK_NET:-$ROOT/deck/deck.net}
DECK_LIB=${DECK_LIB:-$ROOT/deck/models.lib}
mkdir -p "$RD"
cp -f "$DECK_LIB" "$RD/"
chmod u+w "$RD/$(basename "$DECK_LIB")"
sed -e "s/^\.param T_STOP=0\.60$/.param T_STOP=$TS/" \
    -e "s/^run .*\.raw$/run out.raw\\nrusage all/" \
    "$@" "$DECK_NET" > "$RD/deck.net"
grep -q "^\.param T_STOP=$TS\$" "$RD/deck.net" || { echo "T_STOP substitution failed"; exit 1; }
grep -q "^run out.raw$" "$RD/deck.net" || { echo "raw substitution failed"; exit 1; }
