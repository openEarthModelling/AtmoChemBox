#!/usr/bin/env bash
# Reproduce the results of the AtmoCantera v1.0 paper (GMD).
#
#   bash paper_v1.0/reproduce.sh numbers       the numbers quoted in the paper, recomputed from the
#                                              archived data (5 s)
#   bash paper_v1.0/reproduce.sh check         verify the archived data against data/MANIFEST.tsv
#   bash paper_v1.0/reproduce.sh tests         regression tests of the runtime and of the figure code
#   bash paper_v1.0/reproduce.sh figures       Figures 3-5 and their source tables from the
#                                              archived simulation output (about 1 min, no simulation),
#                                              then a comparison with the archived figures
#   bash paper_v1.0/reproduce.sh all           rerun both cases from their inputs (about 20 min
#                                              on one core), redraw the figures, compare with the archive
#   bash paper_v1.0/reproduce.sh sensitivity   the two sensitivity runs quoted in Sects. 3.1 and
#                                              3.3.3 (about 18 min), then compare with the archive
#   bash paper_v1.0/reproduce.sh input         optional: rebuild the observation table of the chamber
#                                              experiment from the archive of Brune et al. (2024)
#                                              (download 5.9 MB, verify, unpack, derive; needs internet)
#
# Everything needed is in the repository. A rerun writes to the output directories of
# the examples and to paper_v1.0/regenerated/; the archive under paper_v1.0/data/ is
# never written.
#
# Python: the interpreter passed as the second argument or in $PYTHON; else the
# first of `python`, .venv/bin/python in the repository root and `python3`
# that has pandas and numpy.
#   bash paper_v1.0/reproduce.sh all .venv/bin/python
# Figure 5 needs the `dot` (Graphviz) and `rsvg-convert` executables on PATH.
# On a Slurm cluster wrap the call:  srun -n 1 -c 1 --mem=8G bash paper_v1.0/reproduce.sh all
set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO="$(cd "$HERE/.." && pwd)"
usage() { sed -n '2,/^set -euo pipefail/p' "$0" | sed '$d' | sed 's/^# \{0,1\}//'; }

COMMAND="${1:-}"
case "$COMMAND" in
  numbers|check|tests|figures|all|sensitivity|input) ;;
  *)  usage; exit 1 ;;
esac

PYTHON="${2:-${PYTHON:-}}"
if [ -z "$PYTHON" ]; then
    for candidate in "$(command -v python || true)" "$REPO/.venv/bin/python" "$(command -v python3 || true)"; do
        if [ -n "$candidate" ] && "$candidate" -c "import pandas, numpy" 2>/dev/null; then
            PYTHON="$candidate"
            break
        fi
    done
fi
if [ -z "$PYTHON" ]; then
    echo "No Python interpreter with pandas and numpy was found. Create an environment and name its interpreter:" >&2
    echo "    uv venv --python 3.11 .venv  &&  uv pip install -r paper_v1.0/requirements.txt" >&2
    echo "    bash paper_v1.0/reproduce.sh $COMMAND .venv/bin/python" >&2
    exit 1
fi

EXAMPLES="$REPO/cantera_runner/examples"
FIXCIT="$EXAMPLES/fixcit"
FIXCIT_INPUT="$FIXCIT/data/d789025_wide.csv"

# the observation table is part of the repository; `input` rebuilds it from the archive
need_input() {
    if [ ! -f "$FIXCIT_INPUT" ]; then
        echo "Missing $FIXCIT_INPUT, the observation table of the chamber experiment. It is part of the
repository; to rebuild it from the archive of Brune et al. (2024) run

    bash paper_v1.0/reproduce.sh input

or see cantera_runner/examples/fixcit/data/README.md." >&2
        exit 1
    fi
}

cd "$REPO"
echo "Python: $("$PYTHON" -c "import sys, numpy, pandas; print(sys.executable, f'({sys.version.split()[0]}; numpy {numpy.__version__}, pandas {pandas.__version__})')" 2>/dev/null || echo "$PYTHON")"

case "$COMMAND" in
  numbers) "$PYTHON" "$HERE/scripts/paper_numbers.py" ;;
  check)   "$PYTHON" "$HERE/scripts/archive.py" check ;;
  tests)   "$PYTHON" -m pytest -q -rs -p no:cacheprovider \
                "$REPO/cantera_runner/tests" \
                "$EXAMPLES/small_strato/test_analytical.py" \
                "$HERE/figures/fig_gen/test_fig_6_flux_graph.py" ;;
  input)   bash "$FIXCIT/data/fetch_input.sh" "$PYTHON" ;;

  figures)
    need_input
    bash "$HERE/scripts/make_figures.sh" "$HERE/regenerated/figures" \
         "$HERE/data/stratospheric" "$HERE/data/fixcit/output" "$PYTHON"
    "$PYTHON" "$HERE/scripts/compare_figures.py" "$HERE/regenerated/figures" ;;

  all)
    need_input
    echo
    echo "##### 1/4  Chapman + NOx verification (Sect. 3.2, Figure 3) #####"
    bash "$EXAMPLES/small_strato/run_all.sh" "$PYTHON"
    echo
    echo "##### 2/4  FIXCIT chamber benchmark (Sect. 3.3, Figures 4-5) #####"
    bash "$FIXCIT/run_all.sh" "$PYTHON"
    echo
    echo "##### 3/4  Figures from the rerun output #####"
    bash "$HERE/scripts/make_figures.sh" "$HERE/regenerated/figures" \
         "$EXAMPLES/small_strato/output" "$FIXCIT/output/sim_ch3ono_hybrid_dil" "$PYTHON"
    echo
    echo "##### 4/4  Comparison with the archived data (paper_v1.0/data) #####"
    status=0
    "$PYTHON" "$HERE/scripts/archive.py" compare --strato-run "$EXAMPLES/small_strato/output" \
        --fixcit-runs "$FIXCIT/output" || status=1
    echo
    "$PYTHON" "$HERE/scripts/compare_figures.py" "$HERE/regenerated/figures" || status=1
    echo
    "$PYTHON" "$HERE/scripts/paper_numbers.py"
    exit "$status" ;;

  sensitivity)
    need_input
    echo "##### Sensitivity runs: no dilution, and no dilution with 60 s steps #####"
    ( cd "$FIXCIT/src"
      "$PYTHON" fixcit_simulate.py --kdil 0 --no-rate-table \
          --output-dir "$FIXCIT/output/sim_ch3ono_hybrid_nodil"
      "$PYTHON" peak_ratios.py "$FIXCIT/output/sim_ch3ono_hybrid_nodil" \
          --out "$FIXCIT/output/sim_ch3ono_hybrid_nodil/peak_ratios.csv"
      "$PYTHON" fixcit_simulate.py --kdil 0 --dt 60 --no-rate-table \
          --output-dir "$FIXCIT/output/sim_ch3ono_hybrid_nodil_dt60"
      "$PYTHON" peak_ratios.py "$FIXCIT/output/sim_ch3ono_hybrid_nodil_dt60" \
          --out "$FIXCIT/output/sim_ch3ono_hybrid_nodil_dt60/peak_ratios.csv" )
    "$PYTHON" "$HERE/scripts/archive.py" compare ;;
esac
