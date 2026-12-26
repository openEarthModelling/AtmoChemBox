#!/usr/bin/env bash
# Reproduce the results of the AtmoCantera v1.0 paper (GMD).
#
#   bash AtmoCantera_v1.0_GMD/reproduce.sh numbers       the numbers quoted in the paper, recomputed from the
#                                                      archived data (5 s)
#   bash AtmoCantera_v1.0_GMD/reproduce.sh check         verify every archived file against MANIFEST.tsv
#   bash AtmoCantera_v1.0_GMD/reproduce.sh tests         regression tests of the runtime and of the figure code
#   bash AtmoCantera_v1.0_GMD/reproduce.sh figures       Figures 3-6 and their source tables from the
#                                                      archived data (about 1 min, no simulation), then
#                                                      a comparison with the archive
#   bash AtmoCantera_v1.0_GMD/reproduce.sh mcm           run the KPP comparison and verify the ensemble
#   bash AtmoCantera_v1.0_GMD/reproduce.sh all           rerun all three cases from their inputs
#                                                      on one core, redraw the figures, compare with the archive
#   bash AtmoCantera_v1.0_GMD/reproduce.sh sensitivity   the two sensitivity runs quoted in Sects. 3.1 and
#                                                      3.4.3 (about 18 min), then compare with the archive
#   bash AtmoCantera_v1.0_GMD/reproduce.sh input         verify the observation table of the chamber experiment,
#                                                      which is part of the repository, and rebuild it from the
#                                                      archive of Brune et al. (2024) if it is missing (internet)
#
# A redraw writes to AtmoCantera_v1.0_GMD/regenerated/ and a rerun also to the output
# example output directories. The archive (data/, source_data/, figures/) is never
# written.
#
# Python: the interpreter passed as the second argument or in $PYTHON; else the
# first of `python`, .venv/bin/python in the repository root and `python3`
# that has pandas and numpy.
#   bash AtmoCantera_v1.0_GMD/reproduce.sh all .venv/bin/python
# Figure 6 needs the `dot` (Graphviz) and `rsvg-convert` executables on PATH.
# On a Slurm cluster wrap the call:  srun -n 1 -c 1 --mem=8G bash AtmoCantera_v1.0_GMD/reproduce.sh all
set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO="$(cd "$HERE/.." && pwd)"
usage() { sed -n '2,/^set -euo pipefail/p' "$0" | sed '$d' | sed 's/^# \{0,1\}//'; }

COMMAND="${1:-}"
case "$COMMAND" in
  numbers|check|tests|figures|mcm|all|sensitivity|input) ;;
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
archive_py="$HERE/scripts/archive.py"

# The observation table of the chamber experiment is part of the repository. This
# verifies it and rebuilds it from the archive of Brune et al. (2024) when it is missing.
need_input() {
    "$PYTHON" -m cantera_runner.examples.fixcit.prepare_input
}

need_graphviz() {
    for tool in dot rsvg-convert; do
        if ! command -v "$tool" >/dev/null 2>&1; then
            echo "'$tool' is not on PATH. Figure 6 needs Graphviz and librsvg:
    Debian/Ubuntu:  sudo apt-get install graphviz librsvg2-bin
    macOS:          brew install graphviz librsvg" >&2
            exit 1
        fi
    done
}

run_mcm() {
    local parent="$EXAMPLES/mcm_diurnal/output"
    mkdir -p "$parent"
    mcm_run="$(mktemp -d "$parent/run.XXXXXXXX")/results"
    bash "$EXAMPLES/mcm_diurnal/run_all.sh" "$PYTHON" "$mcm_run"
    "$PYTHON" "$archive_py" runs --mcm-run "$mcm_run"
}

cd "$REPO"
echo "Python: $("$PYTHON" -c "import sys, numpy, pandas; print(sys.executable, f'({sys.version.split()[0]}; numpy {numpy.__version__}, pandas {pandas.__version__})')" 2>/dev/null || echo "$PYTHON")"

case "$COMMAND" in
  numbers) "$PYTHON" "$HERE/scripts/paper_numbers.py" ;;
  check)   "$PYTHON" "$archive_py" check ;;
  tests)   "$PYTHON" -m pytest -q -rs -p no:cacheprovider \
                "$REPO/cantera_runner/tests" \
                "$REPO/tests/test_ch3ono_extension.py" \
                "$REPO/tests/test_postprocess_compare.py" \
                "$EXAMPLES/mcm_diurnal" \
                "$HERE/scripts/test_figures.py" ;;
  input)   need_input ;;

  mcm) run_mcm ;;

  figures)
    need_graphviz
    need_input
    "$PYTHON" "$archive_py" redraw \
        --strato-run "$HERE/data/stratospheric" --fixcit-run "$HERE/data/fixcit/output"
    "$PYTHON" "$archive_py" figures "$HERE/regenerated" ;;

  all)
    need_graphviz
    need_input
    echo
    echo "##### 1/5  Chapman + NOx verification (Sect. 3.2, Figure 3) #####"
    bash "$EXAMPLES/small_strato/run_all.sh" "$PYTHON"
    echo
    echo "##### 2/5  MCM diurnal comparison (Sect. 3.3, Figure 4) #####"
    run_mcm
    echo "##### 3/5  FIXCIT chamber benchmark (Sect. 3.4, Figures 5-6) #####"
    bash "$EXAMPLES/fixcit/run_all.sh" "$PYTHON"
    echo
    echo "##### 4/5  Figures from the rerun output #####"
    "$PYTHON" "$archive_py" redraw --mcm-run "$mcm_run"
    echo
    echo "##### 5/5  Comparison with the archive #####"
    status=0
    "$PYTHON" "$archive_py" runs || status=1
    echo
    "$PYTHON" "$archive_py" figures "$HERE/regenerated" --complete || status=1
    echo
    "$PYTHON" "$HERE/scripts/paper_numbers.py"
    exit "$status" ;;

  sensitivity)
    bash "$EXAMPLES/fixcit/run_all.sh" "$PYTHON" sensitivity
    "$PYTHON" "$archive_py" runs ;;
esac
