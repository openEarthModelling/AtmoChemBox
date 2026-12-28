#!/usr/bin/env bash
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
python=${1:-${PYTHON:-python3}}
if [[ "$python" == */* && "$python" != /* ]]; then python="$PWD/$python"; fi
output=${2:-"$here/output/$(date +%Y%m%d-%H%M%S)"}
if [[ "$output" != /* ]]; then output="$PWD/$output"; fi
cd "$here/../../.."
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
echo "MCM run directory: $output"
"$python" -m cantera_runner.examples.mcm_diurnal.run_ensemble "$output"
