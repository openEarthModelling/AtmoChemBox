#!/usr/bin/env bash
# Regenerate the GEOS-Chem carbon mechanism YAML from the vendored upstream
# KPP source (geoschem/geos-chem tag 14.8.0, KPP/carbon/carbon.eqn —
# provenance in origin_mechanisms/geoschem_14.8.0/NOTES.md).
#
# Command (the one the committed YAML was frozen with):
#   python3 kpp_cantera_converter.py \
#       origin_mechanisms/geoschem_14.8.0/carbon/carbon.eqn \
#       -o mechanisms/geoschem_14.8.0/geoschem_carbon.yaml --keep-comments --dialect geoschem
#
# --keep-comments: the carbon mechanism ships WITH its comment layers —
# banner groups (TROP CHEM / STRAT CHEM) and // provenance land in
# multi-line reaction note fields, the file header in the description.
# (The fullchem twins re-froze WITH comments 2026-11-02 via the in-process
# freeze path; the WRF/MCM families stay flag-off, byte-identical.)
#
# BYTE-GATE: identical contract to scripts/convert_wrf_chem.sh — convert to
# a tmp file, replace the committed YAML only on byte-identity (cmp); drift
# prints DIFF and exits 1 with the committed file untouched; a missing
# output is bootstrapped from the fresh output.
#
# Census pin: 8 reactions / 15 declared species (20 species entries incl.
# the pipeline's O2/N2/H2O/M/PROD) — see tests/test_carbon_pipeline.py.
set -euo pipefail
cd "$(dirname "$0")/.."

ORIGIN="origin_mechanisms/geoschem_14.8.0/carbon/carbon.eqn"
OUT="mechanisms/geoschem_14.8.0/geoschem_carbon.yaml"

if [[ ! -f "$ORIGIN" ]]; then
    echo "ERROR: vendored source $ORIGIN missing" >&2
    exit 1
fi

tmp="$(mktemp /tmp/convert_carbon.XXXXXX.yaml)"
trap 'rm -f "$tmp"' EXIT

echo "convert_carbon: converting carbon.eqn ..."
python3 kpp_cantera_converter.py "$ORIGIN" -o "$tmp" --keep-comments --dialect geoschem

if [[ -f "$OUT" ]]; then
    if cmp -s "$tmp" "$OUT"; then
        mv -f "$tmp" "$OUT"
        echo "convert_carbon: byte-identical ($(wc -l < "$OUT") lines)"
    else
        echo "DIFF: regenerated $OUT differs from committed copy:" >&2
        echo "  fresh   : $(md5sum "$tmp" | cut -d' ' -f1)  $(wc -l < "$tmp") lines" >&2
        echo "  committed: $(md5sum "$OUT" | cut -d' ' -f1)  $(wc -l < "$OUT") lines" >&2
        echo "  committed file NOT modified; investigate before re-freezing." >&2
        exit 1
    fi
else
    mv "$tmp" "$OUT"
    echo "convert_carbon: $OUT was absent -> installed fresh output"
fi

echo "convert_carbon: OK — $OUT present and byte-verified"
