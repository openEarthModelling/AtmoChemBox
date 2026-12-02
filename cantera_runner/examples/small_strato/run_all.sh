#!/usr/bin/env bash
# Reproduce the Chapman + NOx verification (Sect. 3.2, Fig. 3):
#   1. run the three configurations (configs/*.yaml)
#   2. run the 20-member pure-Chapman ensemble (Fig. 3a)
#   3. check the results against the analytical relations
# About two minutes on one core (the ensemble dominates). Output goes to examples/small_strato/output/.
#
# Usage (from any directory):
#     bash cantera_runner/examples/small_strato/run_all.sh [python executable]
# The interpreter defaults to $PYTHON, then `python`, then `python3`.
#
# On a Slurm cluster wrap the call:
#     srun -c 1 --mem=2G bash cantera_runner/examples/small_strato/run_all.sh
set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PYTHON="${1:-${PYTHON:-$(command -v python || command -v python3)}}"
if [[ "$PYTHON" == */* && "$PYTHON" != /* ]]; then
    PYTHON="$PWD/$PYTHON"
fi
cd "$HERE/../../.."
exec "$PYTHON" -m cantera_runner.examples.small_strato.run
