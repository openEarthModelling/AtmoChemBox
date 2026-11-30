#!/usr/bin/env bash
# Regenerate the GEOS-Chem Hg mechanism YAML from the vendored upstream KPP
# source (geoschem/geos-chem tag 14.8.0, KPP/Hg/Hg.eqn — provenance in
# origin_mechanisms/geoschem_14.8.0/NOTES.md).
#
# Command (the one the committed YAML was frozen with):
#   python3 kpp_cantera_converter.py \
#       origin_mechanisms/geoschem_14.8.0/Hg/Hg.eqn \
#       -o mechanisms/geoschem_14.8.0/geoschem_hg.yaml --keep-comments --dialect geoschem
#
# --keep-comments: the Hg mechanism ships WITH its comment layers — banner
# groups ({OXIDATION BY Br} / {In liquid clouds} / photolysis {Br}...) land
# in reaction note fields, the file header in the description.  Photolysis
# rows are host-supplied-J placeholders (A=0 arrhenius + photolysis-index:
# Hg's channels are NOT in the frozen TUV-x table).
#
# BYTE-GATE: identical contract to scripts/convert_carbon.sh — convert to a
# tmp file, replace the committed YAML only on byte-identity (cmp); drift
# prints DIFF and exits 1 with the committed file untouched; a missing
# output is bootstrapped from the fresh output.
#
# Census pin: 94 reactions (36 gas + 35 gc-het-hg + 23 photo) / 44 species
# entries — see tests/test_hg_pipeline.py.
set -euo pipefail
cd "$(dirname "$0")/.."

ORIGIN="origin_mechanisms/geoschem_14.8.0/Hg/Hg.eqn"
OUT="mechanisms/geoschem_14.8.0/geoschem_hg.yaml"

if [[ ! -f "$ORIGIN" ]]; then
    echo "ERROR: vendored source $ORIGIN missing" >&2
    exit 1
fi

tmp="$(mktemp /tmp/convert_hg.XXXXXX.yaml)"
trap 'rm -f "$tmp"' EXIT

echo "convert_hg: converting Hg.eqn ..."
python3 kpp_cantera_converter.py "$ORIGIN" -o "$tmp" --keep-comments --dialect geoschem

if [[ -f "$OUT" ]]; then
    if cmp -s "$tmp" "$OUT"; then
        mv -f "$tmp" "$OUT"
        echo "convert_hg: byte-identical ($(wc -l < "$OUT") lines)"
    else
        echo "DIFF: regenerated $OUT differs from committed copy:" >&2
        echo "  fresh   : $(md5sum "$tmp" | cut -d' ' -f1)  $(wc -l < "$tmp") lines" >&2
        echo "  committed: $(md5sum "$OUT" | cut -d' ' -f1)  $(wc -l < "$OUT") lines" >&2
        echo "  committed file NOT modified; investigate before re-freezing." >&2
        exit 1
    fi
else
    mv "$tmp" "$OUT"
    echo "convert_hg: $OUT was absent -> installed fresh output"
fi

echo "convert_hg: OK — $OUT present and byte-verified"
