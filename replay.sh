#!/bin/sh
# One replay command.
#   sh replay.sh               checks the saved bounds (Python 3.9+, no device card needed)
#   sh replay.sh CARD.pm       first recomputes every device bound (adds a C++17 compiler and your own card)
# Lean step: put lean 4.19.0 on PATH and set MATHLIB_ROOT to a Mathlib tree already built for it.
set -eu
CARD=; if [ "$#" -gt 0 ]; then CARD="$(cd "$(dirname "$1")" && pwd)/$(basename "$1")"; fi
cd "$(dirname "$0")"
mkdir -p build results; export TMPDIR="$PWD/build" CLANG_MODULE_CACHE_PATH="$PWD/build/modules" PYTHONDONTWRITEBYTECODE=1
H=sources/sram-hold-charge-certificate; R=sources/voltage-time-comparator-certificate
FLAGS="-O2 -std=c++17 -fno-fast-math -ffp-contract=off -Ibuild"
CXX=${CXX:-c++}
if [ -n "$CARD" ]; then
  $CXX $FLAGS "$H/src/card.cpp" -o build/card
  trap 'rm -f build/params.inc' EXIT   # build/ still holds programs with card values: do not share it
  build/card "$CARD" build/params.inc
  $CXX $FLAGS -I"$R/device" device.cpp -o build/device
  $CXX $FLAGS "$H/src/check.cpp" -o build/hold
  $CXX $FLAGS stationary.cpp -o build/stationary
  sed -e 's/"pace.hpp"/"ledger.hpp"/' -e 's/ofstream ledger/BlockStream ledger/' -e 's/cout/cerr/g' "$R/cert.cpp" > build/race.cpp
  $CXX $FLAGS -I. -I"$R/device" build/race.cpp -o build/race
  echo "== hold cell"
  build/hold 560 30 0.122875 .00125 -.1575 .1575 4 3 results/hold .015 .023 .035 .05 .073 .108 .15 .22 .32 > build/hold.log; tail -4 build/hold.log
  python3 -B kernels.py 0.122875 results/0.122875.links
  build/stationary results/hold.grid results/0.122875.links results/0.122875.K results/0.122875.counts
  build/stationary results/hold.grid results/0.122875.links results/0.122875.K results/0.122875.counts results/0.122875.K
  echo "== NOR"
  python3 -B synth.py cases/nor.json results/nor
  python3 -B shorten.py
  python3 -B synth.py cases/fast.json results/fast
  echo "== two further netlists"
  python3 -B synth.py cases/domino.json results/domino
  python3 -B synth.py cases/latch.json results/latch
  echo "== comparator"
  python3 -B race_replay.py 2>build/race.log
fi
echo "== saved bounds: NOR, short NOR, hold, column clock, damaged certificates"
python3 -B replay.py cases/nor.json results/nor.json results/nor
python3 -B replay.py cases/fast.json results/fast.json results/fast
python3 -B hold_audit.py
python3 -B column.py
python3 -B regression.py
python3 -B export_lean.py
if command -v lean >/dev/null && [ -n "${MATHLIB_ROOT:-}" ]; then
  LEAN_PATH="$PWD/build:$MATHLIB_ROOT/.lake/build/lib/lean"
  for d in "$MATHLIB_ROOT"/.lake/packages/*/.lake/build/lib/lean; do LEAN_PATH="$LEAN_PATH:$d"; done
  export LEAN_PATH
  for m in Barrier History Ledger; do lean -j1 -o build/$m.olean $m.lean; done
  lean -j1 Tables.lean; lean -j1 Boundary.lean
  echo "REPLAY OK, Lean included"
else
  echo "REPLAY OK for the numerical part. LEAN NOT CHECKED: needs lean 4.19.0 on PATH and MATHLIB_ROOT"
fi
