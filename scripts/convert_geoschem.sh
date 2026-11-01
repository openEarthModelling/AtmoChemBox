#!/usr/bin/env bash
# Regenerate the GEOS-Chem fullchem outputs from the vendored upstream
# sources under origin_mechanisms/geoschem_14.5.0/ (upstream geoschem/
# geos-chem, content snapshot 14.5.0-dev; see that directory's NOTES.md).
#
#   1. fullchem_gas.eqn — gas-phase extract via scripts/extract_gas_phase.py
#      (defaults already read/write the vendored origin copies). Gated:
#      regenerated to a tmp file and cmp'd against the committed copy;
#      identical -> keep the committed file, drift -> DIFF + exit 1
#      (committed file untouched). Missing -> generated in place.
#   2. mechanisms/geoschem_14.5.0/geoschem_fullchem_het.yaml — scripts/geoschem_het_freeze.py
#      must print "byte-reproducible: OK" (a self-consistency check), and
#      the committed copy is backup-gated here: any byte drift (e.g. the
#      'Source KPP:' provenance header embedding the input path) restores
#      the committed bytes and exits 1.
#   3. mechanisms/geoschem_14.5.0/geoschem_fullchem_tuvx.yaml + the 4 photolysis CSV tables
#      — scripts/geoschem_tuvx_photolysis.py directly (the het freeze only
#      calls its pure convert_mech(), never generate()). Gated: outputs are
#      backed up first, regenerated, and cmp'd; any byte drift (including a
#      provenance-header-only diff) exits 1 for adjudication.
set -euo pipefail
cd "$(dirname "$0")/.."

ORIGIN="origin_mechanisms/geoschem_14.5.0"
GAS_EQN="$ORIGIN/fullchem_gas.eqn"
HET_YAML="mechanisms/geoschem_14.5.0/geoschem_fullchem_het.yaml"
TUVX_YAML="mechanisms/geoschem_14.5.0/geoschem_fullchem_tuvx.yaml"
TUVX_CSVS=(julia_runner/data/photolysis_j_geoschem.csv julia_runner/data/photolysis_solar_geoschem.csv
           julia_runner/data/photolysis_j_diurnal_geoschem.csv julia_runner/data/photolysis_solar_diurnal_geoschem.csv)

tmp="$(mktemp /tmp/convert_geoschem.XXXXXX.eqn)"
log="$(mktemp /tmp/convert_geoschem.XXXXXX.log)"
bkdir="$(mktemp -d /tmp/convert_geoschem.XXXXXX.d)"
trap 'rm -f "$tmp" "$log"; rm -rf "$bkdir"' EXIT

# --- step 1: gas-phase extract, gated -----------------------------------
echo "convert_geoschem: [1/3] gas-phase extract gate ($GAS_EQN)"
if [[ -f "$GAS_EQN" ]]; then
    python3 scripts/extract_gas_phase.py --output "$tmp"
    if cmp -s "$tmp" "$GAS_EQN"; then
        echo "  extract byte-identical -> keeping committed fullchem_gas.eqn"
    else
        echo "DIFF: regenerated fullchem_gas.eqn differs from committed copy:" >&2
        echo "  fresh   : $(md5sum "$tmp" | cut -d' ' -f1)" >&2
        echo "  committed: $(md5sum "$GAS_EQN" | cut -d' ' -f1)" >&2
        echo "  committed file NOT modified. If the drift is intended, refresh it" >&2
        echo "  explicitly with: python3 scripts/extract_gas_phase.py" >&2
        exit 1
    fi
else
    python3 scripts/extract_gas_phase.py
    echo "  $GAS_EQN was absent -> generated fresh with default paths"
fi

# --- step 2: het freeze ---------------------------------------------------
# NOTE: geoschem_het_freeze.py's own "byte-reproducible: OK" gate is a
# SELF-consistency check (it md5-compares a second in-memory regeneration
# against the file it just wrote) — it does NOT compare against the
# committed copy and overwrites $HET_YAML unconditionally. Gate the
# committed bytes here: back up, freeze, cmp, restore on drift.
echo "convert_geoschem: [2/3] het freeze -> $HET_YAML"
cp "$HET_YAML" "$bkdir/$(basename "$HET_YAML")"
python3 scripts/geoschem_het_freeze.py | tee "$log"
if ! grep -q "byte-reproducible: OK" "$log"; then
    echo "ERROR: geoschem_het_freeze.py did not print 'byte-reproducible: OK'" >&2
    cp "$bkdir/$(basename "$HET_YAML")" "$HET_YAML"
    exit 1
fi
if ! cmp -s "$HET_YAML" "$bkdir/$(basename "$HET_YAML")"; then
    echo "DIFF: regenerated $HET_YAML drifted (committed bytes restored):" >&2
    diff "$bkdir/$(basename "$HET_YAML")" "$HET_YAML" | head -10 >&2 || true
    cp "$bkdir/$(basename "$HET_YAML")" "$HET_YAML"
    echo "  Known cause after the origin_mechanisms restructure: the YAML's" >&2
    echo "  'Source KPP:' provenance header embeds the input path" >&2
    echo "  (examples/... -> origin_mechanisms/geoschem_14.5.0/...)." >&2
    exit 1
fi

# --- step 3: tuvx YAML + photolysis tables, backup-gated ------------------
echo "convert_geoschem: [3/3] tuvx regeneration -> $TUVX_YAML"
cp "$TUVX_YAML" "$bkdir/"
for csv in "${TUVX_CSVS[@]}"; do
    if [[ -f "$csv" ]]; then cp "$csv" "$bkdir/"; fi
done
python3 scripts/geoschem_tuvx_photolysis.py >"$log" 2>&1 || {
    echo "ERROR: geoschem_tuvx_photolysis.py failed:" >&2; cat "$log" >&2; exit 1
}
if ! cmp -s "$TUVX_YAML" "$bkdir/$(basename "$TUVX_YAML")"; then
    echo "DIFF: regenerated $TUVX_YAML drifted (committed bytes restored):" >&2
    diff "$bkdir/$(basename "$TUVX_YAML")" "$TUVX_YAML" | head -10 >&2 || true
    cp "$bkdir/$(basename "$TUVX_YAML")" "$TUVX_YAML"
    for csv in "${TUVX_CSVS[@]}"; do
        if [[ -f "$bkdir/$(basename "$csv")" ]]; then
            cp "$bkdir/$(basename "$csv")" "$csv"
        fi
    done
    echo "  Known cause after the origin_mechanisms restructure: the YAML's" >&2
    echo "  'Source KPP:' provenance header embeds the input path" >&2
    echo "  (examples/... -> origin_mechanisms/geoschem_14.5.0/...)." >&2
    exit 1
fi
for csv in "${TUVX_CSVS[@]}"; do
    if ! cmp -s "$csv" "$bkdir/$(basename "$csv")"; then
        echo "DIFF: regenerated $csv drifted (committed bytes restored)" >&2
        cp "$bkdir/$(basename "$csv")" "$csv"
        exit 1
    fi
done

# --- final self-check ----------------------------------------------------
if [[ ! -f "$HET_YAML" ]]; then
    echo "SELF-CHECK FAIL: $HET_YAML missing" >&2
    exit 1
fi
echo "convert_geoschem: OK — extract byte-gated, het freeze byte-reproducible, tuvx+CSVs byte-gated"
echo "  $(md5sum "$HET_YAML")"
echo "  $(md5sum "$TUVX_YAML")"
