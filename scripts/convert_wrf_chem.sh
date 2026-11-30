#!/usr/bin/env bash
# Regenerate the 30 WRF-Chem mechanism YAMLs from the vendored upstream
# KPP sources under origin_mechanisms/wrf_chem_v4.8.0/ (upstream WRF tag
# v4.8.0, commit 06d4240ae989cc3e50af412bb472df3d9048783c).
#
# Command per mechanism (the one the committed YAMLs were frozen with):
#   python3 kpp_cantera_converter.py \
#       origin_mechanisms/wrf_chem_v4.8.0/<m>/<m>.def \
#       -o mechanisms/wrf_chem_v4.8.0/<m>.yaml --no-species-thermo --engine chemmechsim --dialect wrf
#
# BYTE-GATE: every mechanism is converted to a tmp file first; the
# committed mechanisms/wrf_chem_v4.8.0/<m>.yaml is replaced ONLY if the fresh output is
# byte-identical (cmp). Any drift prints DIFF and exits 1 with the
# committed file left untouched. A missing output is
# bootstrapped from the fresh output (mv). The mechanism list is derived
# from the actual directory listing (never hardcoded), asserting exactly
# 30 mechanism directories.
set -euo pipefail
cd "$(dirname "$0")/.."

WRF_ORIGIN="origin_mechanisms/wrf_chem_v4.8.0"
OUT_DIR="mechanisms/wrf_chem_v4.8.0"
EXPECT_COUNT=30

# --- derive the mechanism list from the actual directory listing -------
shopt -s nullglob
mechs=()
for d in "$WRF_ORIGIN"/*/; do
    name="$(basename "$d")"
    if [[ ! -f "$WRF_ORIGIN/$name/$name.def" ]]; then
        echo "ERROR: $WRF_ORIGIN/$name has no $name.def" >&2
        exit 1
    fi
    mechs+=("$name")
done
shopt -u nullglob

count="${#mechs[@]}"
if [[ "$count" -ne "$EXPECT_COUNT" ]]; then
    echo "ERROR: expected $EXPECT_COUNT WRF mechanism dirs under $WRF_ORIGIN, found $count:" >&2
    printf '  %s\n' "${mechs[@]}" >&2
    exit 1
fi
echo "convert_wrf_chem: $count mechanisms discovered under $WRF_ORIGIN"

tmp="$(mktemp /tmp/convert_wrf_chem.XXXXXX.yaml)"
trap 'rm -f "$tmp"' EXIT

# --- convert + byte-gate each mechanism --------------------------------
done_n=0
for m in "${mechs[@]}"; do
    echo "  [$m] converting ..."
    python3 kpp_cantera_converter.py \
        "$WRF_ORIGIN/$m/$m.def" \
        -o "$tmp" \
        --no-species-thermo \
        --engine chemmechsim --dialect wrf
    if [[ -f "$OUT_DIR/$m.yaml" ]]; then
        if cmp -s "$tmp" "$OUT_DIR/$m.yaml"; then
            # replace with the byte-identical fresh output
            mv -f "$tmp" "$OUT_DIR/$m.yaml"
            echo "  [$m] byte-identical ($(wc -l < "$OUT_DIR/$m.yaml") lines)"
        else
            echo "DIFF: regenerated $OUT_DIR/$m.yaml differs from committed copy:" >&2
            echo "  fresh   : $(md5sum "$tmp" | cut -d' ' -f1)  $(wc -l < "$tmp") lines" >&2
            echo "  committed: $(md5sum "$OUT_DIR/$m.yaml" | cut -d' ' -f1)  $(wc -l < "$OUT_DIR/$m.yaml") lines" >&2
            echo "  committed file NOT modified; investigate before re-freezing." >&2
            exit 1
        fi
    else
        mv "$tmp" "$OUT_DIR/$m.yaml"
        echo "  [$m] $OUT_DIR/$m.yaml was absent -> installed fresh output"
    fi
    done_n=$((done_n + 1))
done

# --- final self-check ---------------------------------------------------
missing=0
for m in "${mechs[@]}"; do
    if [[ ! -f "$OUT_DIR/$m.yaml" ]]; then
        echo "SELF-CHECK FAIL: $OUT_DIR/$m.yaml missing" >&2
        missing=1
    fi
done
if [[ "$missing" -ne 0 ]] || [[ "$done_n" -ne "$EXPECT_COUNT" ]]; then
    exit 1
fi
echo "convert_wrf_chem: OK — $done_n/$EXPECT_COUNT YAMLs present and byte-verified under $OUT_DIR/"
