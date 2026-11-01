#!/usr/bin/env bash
# Regenerate the GEOS-Chem fullchem outputs from the vendored upstream
# sources under origin_mechanisms/geoschem_14.5.0/ and, with the arg,
# origin_mechanisms/geoschem_14.8.0/ (upstream geos-chem/geos-chem content
# snapshots; see each directory's NOTES.md).
#
#   usage: bash scripts/convert_geoschem.sh [geoschem_14.5.0|geoschem_14.8.0|all]
#   default (no arg): geoschem_14.5.0 — byte-gates the frozen 14.5.0 outputs
#
# Per family, three gated steps:
#   1. fullchem_gas.eqn — gas-phase extract via scripts/extract_gas_phase.py
#      --family <family> (defaults already read/write the vendored origin
#      copies). Gated: regenerated to a tmp file and cmp'd against the
#      committed copy; identical -> keep the committed file, drift -> DIFF +
#      exit 1 (committed file untouched). Missing -> generated in place.
#   2. mechanisms/<family>/<het stem>.yaml — scripts/geoschem_het_freeze.py
#      --family <family> must print "byte-reproducible: OK" (a
#      self-consistency check), and the committed copy is backup-gated here:
#      any byte drift (e.g. the 'Source KPP:' provenance header embedding the
#      input path) restores the committed bytes and exits 1.
#   3. mechanisms/<family>/<tuvx stem>.yaml (+ the 4 photolysis CSV tables
#      for the TABLES-OWNING family geoschem_14.5.0 only — 14.8.0 shares the
#      '_geoschem'-suffixed table set and its freeze never rewrites them) —
#      scripts/geoschem_tuvx_photolysis.py --family <family>. Gated: outputs
#      are backed up first, regenerated, and cmp'd; any byte drift (including
#      a provenance-header-only diff) exits 1 for adjudication.
set -euo pipefail
cd "$(dirname "$0")/.."

FAMILY_ARG="${1:-geoschem_14.5.0}"
case "$FAMILY_ARG" in
    geoschem_14.5.0|geoschem_14.8.0) FAMILIES=("$FAMILY_ARG") ;;
    all) FAMILIES=(geoschem_14.5.0 geoschem_14.8.0) ;;
    *) echo "usage: $0 [geoschem_14.5.0|geoschem_14.8.0|all]" >&2; exit 2 ;;
esac

tmp="$(mktemp /tmp/convert_geoschem.XXXXXX.eqn)"
log="$(mktemp /tmp/convert_geoschem.XXXXXX.log)"
bkdir="$(mktemp -d /tmp/convert_geoschem.XXXXXX.d)"
trap 'rm -f "$tmp" "$log"; rm -rf "$bkdir"' EXIT

freeze_family() {
    local fam="$1" tables_owner="$2"
    local origin="origin_mechanisms/$fam"
    local gas_eqn="$origin/fullchem_gas.eqn"
    local suffix=""
    [[ "$fam" == geoschem_14.8.0 ]] && suffix="_1480"
    local het_yaml="mechanisms/$fam/geoschem_fullchem_het${suffix}.yaml"
    local tuvx_yaml="mechanisms/$fam/geoschem_fullchem_tuvx${suffix}.yaml"
    local tuvx_csvs=(julia_runner/data/photolysis_j_geoschem.csv
                     julia_runner/data/photolysis_solar_geoschem.csv
                     julia_runner/data/photolysis_j_diurnal_geoschem.csv
                     julia_runner/data/photolysis_solar_diurnal_geoschem.csv)

    # --- step 1: gas-phase extract, gated -----------------------------------
    echo "convert_geoschem [$fam]: [1/3] gas-phase extract gate ($gas_eqn)"
    if [[ -f "$gas_eqn" ]]; then
        python3 scripts/extract_gas_phase.py --family "$fam" --output "$tmp"
        if cmp -s "$tmp" "$gas_eqn"; then
            echo "  extract byte-identical -> keeping committed fullchem_gas.eqn"
        else
            echo "DIFF: regenerated fullchem_gas.eqn differs from committed copy:" >&2
            echo "  fresh   : $(md5sum "$tmp" | cut -d' ' -f1)" >&2
            echo "  committed: $(md5sum "$gas_eqn" | cut -d' ' -f1)" >&2
            echo "  committed file NOT modified. If the drift is intended, refresh it" >&2
            echo "  explicitly with: python3 scripts/extract_gas_phase.py --family $fam" >&2
            exit 1
        fi
    else
        python3 scripts/extract_gas_phase.py --family "$fam"
        echo "  $gas_eqn was absent -> generated fresh with default paths"
    fi

    # --- step 2: het freeze ---------------------------------------------------
    # NOTE: geoschem_het_freeze.py's own "byte-reproducible: OK" gate is a
    # SELF-consistency check (it md5-compares a second in-memory regeneration
    # against the file it just wrote) — it does NOT compare against the
    # committed copy and overwrites $het_yaml unconditionally. Gate the
    # committed bytes here: back up, freeze, cmp, restore on drift.
    echo "convert_geoschem [$fam]: [2/3] het freeze -> $het_yaml"
    if [[ -f "$het_yaml" ]]; then
        cp "$het_yaml" "$bkdir/$(basename "$het_yaml")"
    fi
    python3 scripts/geoschem_het_freeze.py --family "$fam" | tee "$log"
    if ! grep -q "byte-reproducible: OK" "$log"; then
        echo "ERROR: geoschem_het_freeze.py did not print 'byte-reproducible: OK'" >&2
        [[ -f "$bkdir/$(basename "$het_yaml")" ]] && \
            cp "$bkdir/$(basename "$het_yaml")" "$het_yaml"
        exit 1
    fi
    if [[ -f "$bkdir/$(basename "$het_yaml")" ]] \
       && ! cmp -s "$het_yaml" "$bkdir/$(basename "$het_yaml")"; then
        echo "DIFF: regenerated $het_yaml drifted (committed bytes restored):" >&2
        diff "$bkdir/$(basename "$het_yaml")" "$het_yaml" | head -10 >&2 || true
        cp "$bkdir/$(basename "$het_yaml")" "$het_yaml"
        echo "  Known cause after the origin_mechanisms restructure: the YAML's" >&2
        echo "  'Source KPP:' provenance header embeds the input path" >&2
        echo "  (examples/... -> origin_mechanisms/$fam/...)." >&2
        exit 1
    fi

    # --- step 3: tuvx YAML (+ tables for the owner), backup-gated ------------
    echo "convert_geoschem [$fam]: [3/3] tuvx regeneration -> $tuvx_yaml"
    if [[ -f "$tuvx_yaml" ]]; then
        cp "$tuvx_yaml" "$bkdir/"
    fi
    if [[ "$tables_owner" == 1 ]]; then
        for csv in "${tuvx_csvs[@]}"; do
            if [[ -f "$csv" ]]; then cp "$csv" "$bkdir/"; fi
        done
    fi
    python3 scripts/geoschem_tuvx_photolysis.py --family "$fam" >"$log" 2>&1 || {
        echo "ERROR: geoschem_tuvx_photolysis.py failed:" >&2; cat "$log" >&2; exit 1
    }
    if [[ -f "$bkdir/$(basename "$tuvx_yaml")" ]] \
       && ! cmp -s "$tuvx_yaml" "$bkdir/$(basename "$tuvx_yaml")"; then
        echo "DIFF: regenerated $tuvx_yaml drifted (committed bytes restored):" >&2
        diff "$bkdir/$(basename "$tuvx_yaml")" "$tuvx_yaml" | head -10 >&2 || true
        cp "$bkdir/$(basename "$tuvx_yaml")" "$tuvx_yaml"
        if [[ "$tables_owner" == 1 ]]; then
            for csv in "${tuvx_csvs[@]}"; do
                if [[ -f "$bkdir/$(basename "$csv")" ]]; then
                    cp "$bkdir/$(basename "$csv")" "$csv"
                fi
            done
        fi
        echo "  Known cause after the origin_mechanisms restructure: the YAML's" >&2
        echo "  'Source KPP:' provenance header embeds the input path" >&2
        echo "  (examples/... -> origin_mechanisms/$fam/...)." >&2
        exit 1
    fi
    if [[ "$tables_owner" == 1 ]]; then
        for csv in "${tuvx_csvs[@]}"; do
            if ! cmp -s "$csv" "$bkdir/$(basename "$csv")"; then
                echo "DIFF: regenerated $csv drifted (committed bytes restored)" >&2
                cp "$bkdir/$(basename "$csv")" "$csv"
                exit 1
            fi
        done
    fi

    # --- final self-check ----------------------------------------------------
    if [[ ! -f "$het_yaml" || ! -f "$tuvx_yaml" ]]; then
        echo "SELF-CHECK FAIL: $het_yaml or $tuvx_yaml missing" >&2
        exit 1
    fi
    echo "convert_geoschem [$fam]: OK — extract byte-gated, het freeze byte-reproducible, tuvx byte-gated"
    echo "  $(md5sum "$het_yaml")"
    echo "  $(md5sum "$tuvx_yaml")"
}

for fam in "${FAMILIES[@]}"; do
    # only geoschem_14.5.0 owns (and regenerates/gates) the shared CSV tables
    tables_owner=0
    [[ "$fam" == geoschem_14.5.0 ]] && tables_owner=1
    freeze_family "$fam" "$tables_owner"
done
