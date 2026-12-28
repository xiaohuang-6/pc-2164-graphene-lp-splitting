#!/usr/bin/env bash
set -euo pipefail

if [[ "${PYTHONOPTIMIZE:-}" != "" ]]; then
  echo "ERROR: PYTHONOPTIMIZE must not be set (python3 -O is refused)." >&2
  exit 2
fi

export PYTHONDONTWRITEBYTECODE=1
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$SCRIPT_DIR"

TMPDIR_BUILD="$(mktemp -d)"
trap 'rm -rf "$TMPDIR_BUILD"' EXIT

# 1. Recompile zero-dependency ISO C++17 engine with strict warnings-as-errors and verify byte-identical outputs
g++ -O2 -std=c++17 -Wall -Wextra -Wpedantic -Werror "$SCRIPT_DIR/src/flake_mp_sim.cpp" -o "$TMPDIR_BUILD/flake_mp_sim"
"$TMPDIR_BUILD/flake_mp_sim" "$TMPDIR_BUILD/sim_out" >/dev/null

for f in flake_modes_notched_12x12.csv flake_modes_notched_10x10.csv flake_modes_rect_12x12.csv \
         flake_B_sweep_705.csv spectra_models_n705.csv two_cavity_crossover.csv sim_summary.json; do
    diff -u "$SCRIPT_DIR/data/$f" "$TMPDIR_BUILD/sim_out/$f"
done
echo "CPP17_DETERMINISTIC_REBUILD=7/7_BYTE_IDENTICAL"

# 2. Run strict Python verifier (refuses python3 -O / -OO)
python3 -B "$SCRIPT_DIR/verify.py" "$@"
