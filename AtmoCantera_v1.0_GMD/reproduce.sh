#!/usr/bin/env bash
# Reproduce the results of the AtmoCantera v1.0 paper (GMD).
#
#   bash AtmoCantera_v1.0_GMD/reproduce.sh numbers       the numbers quoted in the paper, recomputed from the
#                                                      archived data (5 s)
#   bash AtmoCantera_v1.0_GMD/reproduce.sh check         verify every archived file against MANIFEST.tsv
#   bash AtmoCantera_v1.0_GMD/reproduce.sh tests         regression tests of the runtime and of the figure code
#   bash AtmoCantera_v1.0_GMD/reproduce.sh figures       Figures 3-5 and their source tables from the
#                                                      archived data (about 1 min, no simulation), then
#                                                      a comparison with the archive
#   bash AtmoCantera_v1.0_GMD/reproduce.sh all           rerun both cases from their inputs (about 20 min
#                                                      on one core), redraw the figures, compare with the archive
#   bash AtmoCantera_v1.0_GMD/reproduce.sh sensitivity   the two sensitivity runs quoted in Sects. 3.1 and
#                                                      3.3.3 (about 18 min), then compare with the archive
#   bash AtmoCantera_v1.0_GMD/reproduce.sh input         verify the observation table of the chamber experiment,
#                                                      which is part of the repository, and rebuild it from the
#                                                      archive of Brune et al. (2024) if it is missing (internet)
#
# A redraw writes to AtmoCantera_v1.0_GMD/regenerated/ and a rerun also to the output
# directories of the two examples. The archive (data/, source_data/, figures/) is never
# written.
#
# Python: the interpreter passed as the second argument or in $PYTHON; else the
# first of `python`, .venv/bin/python in the repository root and `python3`
# that has pandas and numpy.
#   bash AtmoCantera_v1.0_GMD/reproduce.sh all .venv/bin/python
# Figure 5 needs the `dot` (Graphviz) and `rsvg-convert` executables on PATH.
# On a Slurm cluster wrap the call:  srun -n 1 -c 1 --mem=8G bash AtmoCantera_v1.0_GMD/reproduce.sh all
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
    echo "    uv venv --python 3.11 .venv  &&  uv pip install -r AtmoCantera_v1.0_GMD/requirements.txt" >&2
    echo "    bash AtmoCantera_v1.0_GMD/reproduce.sh $COMMAND .venv/bin/python" >&2
    exit 1
fi

if [[ "$PYTHON" == */* && "$PYTHON" != /* ]]; then
    PYTHON="$PWD/$PYTHON"
fi
export PYTHONPATH="$REPO${PYTHONPATH:+:$PYTHONPATH}"

EXAMPLES="$REPO/cantera_runner/examples"
FIXCIT="$EXAMPLES/fixcit"
FIXCIT_INPUT="$FIXCIT/data/d789025_wide.csv"

need_input() {
    if [ ! -f "$FIXCIT_INPUT" ]; then
        bash "$FIXCIT/data/fetch_input.sh" "$PYTHON"
    fi
}

need_graphviz() {
    for tool in dot rsvg-convert; do
        if ! command -v "$tool" >/dev/null 2>&1; then
            echo "'$tool' is not on PATH. Figure 5 needs Graphviz and librsvg:
    Debian/Ubuntu:  sudo apt-get install graphviz librsvg2-bin
    macOS:          brew install graphviz librsvg" >&2
            exit 1
        fi
    done
}

# Draw Figures 3 to 5 into regenerated/ (source_data/ and figures/), starting from an
# empty directory. $1 = output of the Chapman + NOx runs, $2 = the FIXCIT paper run,
# $3 = its all_reaction_rates.csv, or nothing to draw Figure 5 from the archived table.
draw() {
    local out="$HERE/regenerated" rates="${3:-}"
    rm -rf "$out"
    "$PYTHON" "$HERE/scripts/fig3.py" --data "$1" --out "$out"
    "$PYTHON" "$REPO/cantera_runner/examples/fixcit/src/paper_figure4.py" "$2" \
        --out "$out/figures" --source "$out/source_data"
    "$PYTHON" "$HERE/scripts/fig5.py" --out "$out" ${rates:+--rates "$rates"}
}

cd "$REPO"
echo "Python: $("$PYTHON" -c "import sys, numpy, pandas; print(sys.executable, f'({sys.version.split()[0]}; numpy {numpy.__version__}, pandas {pandas.__version__})')" 2>/dev/null || echo "$PYTHON")"

case "$COMMAND" in
  numbers) "$PYTHON" "$HERE/scripts/paper_numbers.py" ;;
  check)   "$PYTHON" "$HERE/scripts/archive.py" check ;;
  tests)   "$PYTHON" -m pytest -q -rs -p no:cacheprovider \
                "$REPO/cantera_runner/tests" \
                "$REPO/tests/test_ch3ono_extension.py" \
                "$REPO/tests/test_postprocess_compare.py" \
                "$HERE/scripts/test_figures.py" ;;
  input)   bash "$FIXCIT/data/fetch_input.sh" "$PYTHON" ;;

  figures)
    need_graphviz
    need_input
    draw "$HERE/data/stratospheric" "$HERE/data/fixcit/output"
    "$PYTHON" "$HERE/scripts/archive.py" figures "$HERE/regenerated" ;;

  all)
    need_graphviz
    need_input
    echo
    echo "##### 1/4  Chapman + NOx verification (Sect. 3.2, Figure 3) #####"
    bash "$EXAMPLES/small_strato/run_all.sh" "$PYTHON"
    echo
    echo "##### 2/4  FIXCIT chamber benchmark (Sect. 3.3, Figures 4-5) #####"
    bash "$FIXCIT/run_all.sh" "$PYTHON"
    echo
    echo "##### 3/4  Figures from the rerun output #####"
    draw "$EXAMPLES/small_strato/output" "$FIXCIT/output/sim_ch3ono_hybrid_dil" \
         "$FIXCIT/output/sim_ch3ono_hybrid_dil/all_reaction_rates.csv"
    echo
    echo "##### 4/4  Comparison with the archive #####"
    status=0
    "$PYTHON" "$HERE/scripts/archive.py" runs --strato-run "$EXAMPLES/small_strato/output" \
        --fixcit-runs "$FIXCIT/output" || status=1
    echo
    "$PYTHON" "$HERE/scripts/archive.py" figures "$HERE/regenerated" --complete || status=1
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
    "$PYTHON" "$HERE/scripts/archive.py" runs ;;
esac
