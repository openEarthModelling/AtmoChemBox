#!/usr/bin/env bash
# Reproduce the FIXCIT chamber benchmark (Sect. 3.3, Fig. 4 and the rate table behind Fig. 5):
#   1. chamber simulation: MCM v3.3.1 isoprene subset, 28 January experiment,
#      hybrid constraint mode, dilution 1.2e-5 s^-1, all species and rates saved
#      (~20 min, 1 core)
#   2. simulated/observed peak table
#   3. species-level flux diagnostics (replayed forward rates of the core network)
#   4. quick-look plots and manuscript figure 4
# Manuscript figure 5 (the Graphviz flux network) is drawn by the paper's own
# figure script from the all_reaction_rates.csv written in step 1; it needs
# Graphviz (see "Notes on the method" in the README of this example).
# Output: examples/fixcit/output/sim_ch3ono_hybrid_dil/
# Needs examples/fixcit/data/d789025_wide.csv (see data/README.md).
#
# Usage (from any directory):
#     bash cantera_runner/examples/fixcit/run_all.sh [python executable]
# The interpreter defaults to $PYTHON, then `python`, then `python3`.
#
# On a Slurm cluster wrap the call:
#     srun -n 1 -c 1 --mem=8G bash cantera_runner/examples/fixcit/run_all.sh
set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PYTHON="${1:-${PYTHON:-$(command -v python || command -v python3)}}"
RUN="$HERE/output/sim_ch3ono_hybrid_dil"

if [ ! -f "$HERE/data/d789025_wide.csv" ]; then
    bash "$HERE/data/fetch_input.sh" "$PYTHON"
fi

cd "$HERE/src"

echo "=== chamber simulation (hybrid, kdil = 1.2e-5) ==="
"$PYTHON" fixcit_simulate.py --kdil 1.2e-5 --save-all-species --output-dir "$RUN"

echo "=== simulated/observed peak ratios ==="
"$PYTHON" peak_ratios.py "$RUN" --out "$RUN/peak_ratios.csv"

echo "=== reaction-flux analysis ==="
"$PYTHON" reaction_flux_graph.py --results-dir "$RUN" --replay

echo "=== quick-look plots and manuscript figure 4 ==="
"$PYTHON" plot_simulation.py "$RUN"
"$PYTHON" paper_figure4.py "$RUN"

echo "Done. Output directory: $RUN"
