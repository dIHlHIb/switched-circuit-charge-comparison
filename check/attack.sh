#!/bin/sh
# Independent simulation: sh check/attack.sh CARD.pm     (after replay.sh; minutes, one process)
set -eu
CARD="$(cd "$(dirname "$1")" && pwd)/$(basename "$1")"
cd "$(dirname "$0")/.."; mkdir -p build; CXX=${CXX:-c++}
python3 -B check/export.py
for p in cmp nor two; do $CXX -O2 -std=c++17 check/$p.cpp -o build/$p; done
build/cmp "$CARD" build/table.txt
# arguments: levels schedule traces C-V-form gate-form budget-factor step seed
build/nor "$CARD" build/levels_fast.txt 0 2400 1 0 1 0.25 11
build/nor "$CARD" build/levels_nor.txt 1 1200 1 0 1 0.25 12
echo "sensitivity: other C-V selector, other gate-charge form"
build/nor "$CARD" build/levels_fast.txt 0 600 0 0 1 0.25 13
build/nor "$CARD" build/levels_fast.txt 0 600 0 1 1 0.25 14
echo "control: four times the allowed disturbance must break bounds"
build/nor "$CARD" build/levels_fast.txt 0 600 1 0 4 0.25 15
if [ -f build/two_domino.txt ]; then build/two "$CARD" d build/two_domino.txt 100 1 8; build/two "$CARD" l build/two_latch.txt 60 1 9; fi
