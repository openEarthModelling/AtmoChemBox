#!/usr/bin/env bash
# Figures 3-5 of the paper and their source tables, from stored simulation output.
#
#   bash AtmoCantera_v1.0_GMD/scripts/make_figures.sh [OUT] [STRATOSPHERIC_DATA] [FIXCIT_RUN] [PYTHON]
#
# Defaults: OUT = AtmoCantera_v1.0_GMD/regenerated/figures and the data under AtmoCantera_v1.0_GMD/data/.
# After a rerun pass the fresh output directories instead (reproduce.sh all does this).
# Figure 5 needs the `dot` (Graphviz) and `rsvg-convert` executables on PATH.
set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PAPER="$(cd "$HERE/.." && pwd)"
REPO="$(cd "$PAPER/.." && pwd)"
OUT="${1:-$PAPER/regenerated/figures}"
STRATO="${2:-$PAPER/data/stratospheric}"
FIXCIT="${3:-$PAPER/data/fixcit/output}"
PYTHON="${4:-${PYTHON:-$(command -v python || command -v python3)}}"

mkdir -p "$OUT"

# Figure 5 is drawn by Graphviz; stop here, before the minute of work, if it is missing
for tool in dot rsvg-convert; do
    if ! command -v "$tool" >/dev/null 2>&1; then
        echo "'$tool' is not on PATH. Figure 5 needs Graphviz and librsvg:
    Debian/Ubuntu:  sudo apt-get install graphviz librsvg2-bin
    macOS:          brew install graphviz librsvg" >&2
        exit 1
    fi
done

echo "=== Figure 3: Chapman + NOx verification ==="
"$PYTHON" "$HERE/make_fig3.py" --data "$STRATO" --out "$OUT"

echo "=== Figure 4: FIXCIT chamber experiment ==="
"$PYTHON" "$REPO/cantera_runner/examples/fixcit/src/paper_figure4.py" "$FIXCIT" --out "$OUT"

echo "=== Figure 5: reaction-flux network ==="
FLUX="$PAPER/figures/fig_gen/fig_6_flux_graph.py"
if [ "$FIXCIT" = "$PAPER/data/fixcit/output" ]; then
    "$PYTHON" "$FLUX" --out-dir "$OUT" --stem Fig5
    cp "$PAPER/figures/source_data/fig_6_flux_graph_data.csv" "$OUT/fig_6_flux_graph_data.csv"
else
    "$PYTHON" "$FLUX" \
        --rates-csv "$FIXCIT/all_reaction_rates.csv" \
        --avg-rop-csv "$FIXCIT/rpa/avg_rop.csv" \
        --concentrations-csv "$FIXCIT/all_species_concentrations.csv" \
        --source-csv "$OUT/fig_6_flux_graph_data.csv" \
        --out-dir "$OUT" --stem Fig5
fi

echo
echo "Figures and source tables -> $OUT"
echo "  images/Fig3a...Fig3d (the panels of Figure 3), Fig4.png (+ Fig4.pdf), Fig5.png (+ .pdf/.svg)"
echo "  source tables: source_data/fig_4_*_data.csv (Figure 3), Fig4_source.csv, fig_6_flux_graph_data.csv (Figure 5)"
