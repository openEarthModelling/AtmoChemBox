#!/usr/bin/env bash
# KPP reference box — Phase-1: pinned KPP dist build + 14.8.0 gckpp generation.
#
# Subcommands:
#   gen    fetch/cache the KPP 3.5.0 dist tarball -> build bin/kpp -> stage the
#          14.8.0 fullchem mechanism from origin_mechanisms (read-only) ->
#          run kpp -> collect gckpp_*.F90 into gckpp_1480/ -> per-file md5
#          gate -> print census.  Implemented in Task 1.
#   precompute   parse gckpp_1480/ (Task 2): gen/species_table.csv +
#          census.json (parse_gckpp.py) + gen/slot_j_60s.csv (slot_j_table.py,
#          5761 x 60 s rows x 177 slot columns).  Requires a prior `gen`.
#   gas | het | figs | all    accepted names for the later tasks; gas/het/all
#          now REUSE run_precompute() as their first step (Task 2 wiring),
#          het/all additionally run run_export() (Task 3), and all still
#          exit "not implemented" for the box parts those tasks own.
#   export   standalone Task 3 step: het_box.jl --export-scenario srun run
#          (timeline/IC/educt/K-fallback dump into gen/scenario/) + the
#          parse_gckpp.py --join-ic IC join into gen/.  Requires a prior
#          `precompute` (species_table.csv + census.json are join inputs).
#
# gen only compiles (dist build + code generation = ordinary compiles, run
# directly in the shell).  The later box RUNS go through Slurm per cluster
# rules — every run path in this script's subcommands uses:
#   srun -c 1 --mem=2G <box executable> ...
#
# Layout (all gitignored — dist + generated code never enter git):
#   kpp_dist/kpp-3.5.0.tar.gz  cached tarball (fetch skips if present)
#   kpp_dist/KPP-3.5.0/        extracted dist; bin/kpp built inside it
#   gen/                       staging: origin mechanism copies + kpp run site
#   gckpp_1480/                collected gckpp_*.F90, md5-gated
#   build_phase1/              (later tasks) gas/het box assembly + compile
set -euo pipefail

PINNED_KPP_TAG=v3.5.0
BOX_DIR="$(cd "$(dirname "$0")" && pwd)"
REPO="$(cd "$BOX_DIR/.." && pwd)"
# Mechanism sources are copied OUT of the read-only origin_mechanisms/ tree;
# kpp runs in a staging dir so #INCLUDE resolution and output land in one place.
ORIGIN_KPP="$REPO/origin_mechanisms/geoschem_14.8.0/fullchem/fullchem.kpp"
ORIGIN_EQN="$REPO/origin_mechanisms/geoschem_14.8.0/fullchem/fullchem.eqn"
ORIGIN_ATOMS="$REPO/origin_mechanisms/geoschem_14.8.0/atoms.kpp"

# Upstream KPP tags carry NO "v" prefix (3.5.0, not v3.5.0 — the v-form URL
# 404s), so the GitHub tag is the pinned constant minus its leading "v".
# PINNED_KPP_TAG itself keeps the "v" form: it is the interface constant that
# Task 2/4 tests reference.
TARBALL_URL="https://api.github.com/repos/KineticPreProcessor/KPP/tarball/${PINNED_KPP_TAG#v}"
DIST_DIR="$BOX_DIR/kpp_dist"
TARBALL="$DIST_DIR/kpp-${PINNED_KPP_TAG#v}.tar.gz"
SRC_TREE="$DIST_DIR/KPP-${PINNED_KPP_TAG#v}"
KPP_BIN="$SRC_TREE/bin/kpp"
GEN_STAGE="$BOX_DIR/gen"
GCKPP_DIR="$BOX_DIR/gckpp_1480"

# Per-file md5 gate over the generated gckpp_*.F90 (keys = basenames).
# GitHub tarball bytes are NOT stable, so the dist tarball itself is never
# md5-pinned — the gate is per-file md5 of the GENERATED code.  The table
# ships empty and is bootstrapped on the first run: run #1 prints the entries
# below in paste-ready form, you solidify them into this array and rerun;
# every later run hard-verifies (same flow as Phase-0 Task 2).
declare -A GCKPP_1480_MD5=(
  [gckpp_Function.F90]=fefe874195288bbb227b0d1aee0d5514
  [gckpp_Global.F90]=0477c35dfda4f4d3833676b976d5d0d5
  [gckpp_Initialize.F90]=e5c714b3e073b29ef10f82769dc10768
  [gckpp_Integrator.F90]=f6c361e8effb5d7180b267048a28b818
  [gckpp_Jacobian.F90]=2490f6d55c89e3e422188d54d58eac58
  [gckpp_JacobianSP.F90]=81611e99d4f380a10b581e37c3c97c76
  [gckpp_LinearAlgebra.F90]=16df118a922718afdca2c7b3f794d7f7
  [gckpp_Model.F90]=d62a6fe2cb931fe5b0179b9802197d46
  [gckpp_Monitor.F90]=fd3c67bb93eb363bec5487c380e6719c
  [gckpp_Parameters.F90]=be6dfebd30e602016c2c04acc7e7c50a
  [gckpp_Precision.F90]=736e1caba7471c7d699ba09f8d8182ec
  [gckpp_Rates.F90]=ee4b5e0309ce629543806299c976e97f
  [gckpp_Util.F90]=f25bb48415f9f02b8a751269837554b7
)

die() { echo "ERROR: $*" >&2; exit 1; }

md5_of() { md5sum "$1" | awk '{print $1}'; }

fetch_dist() {
  mkdir -p "$DIST_DIR"
  if [ -s "$TARBALL" ]; then
    echo "dist cache: $(basename "$TARBALL") present — skipping download"
    return 0
  fi
  echo "dist cache MISS — fetching ${TARBALL_URL}"
  # .part + mv: a killed curl must never leave a half tarball that later
  # passes the -s cache check.
  if ! curl -fsSL "$TARBALL_URL" -o "$TARBALL.part"; then
    rm -f "$TARBALL.part"
    die "curl failed for ${TARBALL_URL} — if this host needs the proxy, rerun with: export https_proxy=http://127.0.0.1:7892 http_proxy=http://127.0.0.1:7892"
  fi
  mv "$TARBALL.part" "$TARBALL"
  echo "dist: fetched and cached $(basename "$TARBALL") @${PINNED_KPP_TAG}"
}

build_kpp() {
  # Fresh extraction each run (idempotent).  The tarball root dir name varies
  # by endpoint (KineticPreProcessor-KPP-<sha>), so strip it into a fixed path.
  rm -rf "$SRC_TREE"
  mkdir -p "$SRC_TREE"
  tar -xzf "$TARBALL" -C "$SRC_TREE" --strip-components=1
  [ -f "$SRC_TREE/src/Makefile" ] || die "build_kpp: no src/Makefile in tarball @${PINNED_KPP_TAG}"
  ( cd "$SRC_TREE/src" && make )
  [ -x "$KPP_BIN" ] || die "build_kpp: make produced no $KPP_BIN"
  echo "build: $KPP_BIN ready (KPP ${PINNED_KPP_TAG})"
}

gen_gckpp() {
  local f
  for f in "$ORIGIN_KPP" "$ORIGIN_EQN" "$ORIGIN_ATOMS"; do
    [ -f "$f" ] || die "gen: origin mechanism file missing: $f"
  done
  # Always regenerate from scratch (self-healing: a tampered gckpp_1480/ is
  # rebuilt before the md5 gate looks at it).
  rm -rf "$GEN_STAGE" "$GCKPP_DIR"
  mkdir -p "$GEN_STAGE" "$GCKPP_DIR"
  cp "$ORIGIN_KPP" "$ORIGIN_EQN" "$ORIGIN_ATOMS" "$GEN_STAGE/"
  # KPP derives module AND file names from the ROOT file name.  The gckpp_*
  # naming (MODULE gckpp_Parameters, consumed by the drivers' USE
  # GCKPP_PARAMETERS) requires the root to be "gckpp" — upstream KPP-Standalone
  # ships exactly this file as gckpp.kpp (identical to fullchem.kpp modulo
  # #MINVERSION).  Running on fullchem.kpp directly would emit
  # MODULE fullchem_Parameters, which nothing consumes.
  cp "$GEN_STAGE/fullchem.kpp" "$GEN_STAGE/gckpp.kpp"
  # KPP_HOME: kpp resolves int/<integrator>.def + util/ files relative to it.
  if ! ( cd "$GEN_STAGE" && KPP_HOME="$SRC_TREE" "$KPP_BIN" gckpp.kpp ) \
       > "$GEN_STAGE/kpp_gen.log" 2>&1; then
    tail -20 "$GEN_STAGE/kpp_gen.log" >&2 || true
    die "gen: kpp exited nonzero (full log: $GEN_STAGE/kpp_gen.log)"
  fi
  grep -q "This is KPP-${PINNED_KPP_TAG#v}\." "$GEN_STAGE/kpp_gen.log" \
    || die "gen: running kpp is not ${PINNED_KPP_TAG} — dist tag drifted (see $GEN_STAGE/kpp_gen.log)"
  grep -q "successfully created the model" "$GEN_STAGE/kpp_gen.log" \
    || die "gen: kpp reported no success (see $GEN_STAGE/kpp_gen.log)"
  # Collect the generated code into gckpp_1480/ (the Makefile_gckpp /
  # fullchem.log byproducts stay in the staging dir).
  local n=0
  for f in "$GEN_STAGE"/gckpp_*.F90; do
    [ -f "$f" ] || die "gen: no gckpp_*.F90 produced (see $GEN_STAGE/kpp_gen.log)"
    cp "$f" "$GCKPP_DIR/"
    n=$((n + 1))
  done
  echo "gen: collected ${n} gckpp_*.F90 into $(basename "$GCKPP_DIR")/"

  # ---- md5 gate ------------------------------------------------------------
  if [ "${#GCKPP_1480_MD5[@]}" -eq 0 ]; then
    echo "----------------------------------------------------------------------"
    echo "GEN BOOTSTRAP: GCKPP_1480_MD5 is empty.  First-generation md5s:"
    echo "paste the lines below into declare -A GCKPP_1480_MD5=( ... ) in"
    echo "$(basename "$0"), then rerun to hard-verify:"
    for f in "$GCKPP_DIR"/gckpp_*.F90; do
      printf '  [%s]=%s\n' "$(basename "$f")" "$(md5_of "$f")"
    done
    echo "----------------------------------------------------------------------"
    die "md5 table not solidified — GEN NOT PASSED (this is the expected first-run exit)"
  fi
  local rel got want extra=0
  for f in "$GCKPP_DIR"/gckpp_*.F90; do
    rel="$(basename "$f")"
    want="${GCKPP_1480_MD5[$rel]:-}"
    [ -n "$want" ] || die "md5 FAIL: $rel generated but not pinned in GCKPP_1480_MD5 (table has ${#GCKPP_1480_MD5[@]} entries) — solidify the full table"
    got="$(md5_of "$f")"
    [ "$got" = "$want" ] || die "md5 MISMATCH $rel: got $got want $want — regenerated code drifted from the pin (dist tag / mechanism files / kpp build changed)"
  done
  for rel in "${!GCKPP_1480_MD5[@]}"; do
    if [ ! -f "$GCKPP_DIR/$rel" ]; then
      echo "md5 FAIL: pinned $rel absent from the generated set" >&2
      extra=1
    fi
  done
  [ "$extra" -eq 0 ] || die "GCKPP_1480_MD5 pins files this generation did not produce"
  echo "md5 gate: ${#GCKPP_1480_MD5[@]}/${#GCKPP_1480_MD5[@]} gckpp files verified"
}

print_census_and_pass() {
  local params="$GCKPP_DIR/gckpp_Parameters.F90" nspec nreact nfiles
  [ -f "$params" ] || die "census: no gckpp_Parameters.F90 in $(basename "$GCKPP_DIR")/"
  nspec="$(grep -oE 'NSPEC *= *[0-9]+' "$params" | head -1 | grep -oE '[0-9]+')"
  nreact="$(grep -oE 'NREACT *= *[0-9]+' "$params" | head -1 | grep -oE '[0-9]+')"
  nfiles="$(find "$GCKPP_DIR" -maxdepth 1 -name 'gckpp_*.F90' | wc -l)"
  [ -n "$nspec" ] && [ -n "$nreact" ] || die "census: NSPEC/NREACT not found in gckpp_Parameters.F90"
  echo "GEN PASS (NSPEC=${nspec}, NREACT=${nreact}, ${nfiles} gckpp files)"
}

# Task 2 precompute inputs (repo-side, read-only consumers).
SPECIES_DB="$REPO/origin_mechanisms/geoschem_14.8.0/species_database.yml"
YAML_MECH_1480="$REPO/mechanisms/geoschem_14.8.0/geoschem_fullchem_tuvx_1480.yaml"
J_DIURNAL_CSV="$REPO/julia_runner/data/photolysis_j_diurnal_geoschem.csv"
PHOTO_AUDIT_CSV="$REPO/julia_runner/output/data/geoschem_fullchem_tuvx/photolysis_mapping_audit.csv"

require_gckpp_1480() {
  local f
  for f in gckpp_Parameters.F90 gckpp_Rates.F90; do
    [ -f "$GCKPP_DIR/$f" ] || \
      die "precompute: no $f in $(basename "$GCKPP_DIR")/ — run: bash $0 gen"
  done
}

# Task 2: parse the generated gckpp + fold the slot-J table into gen/.
# Reused as the first implemented step of gas|het|all (later tasks keep it
# and append the box assembly on top).  Regenerates all three outputs on
# every call (idempotent; gen_gckpp wipes gen/ on its own runs).
run_precompute() {
  require_gckpp_1480
  local f
  for f in "$SPECIES_DB" "$YAML_MECH_1480" "$J_DIURNAL_CSV" "$PHOTO_AUDIT_CSV"; do
    [ -f "$f" ] || die "precompute: input file missing: $f"
  done
  python3 "$BOX_DIR/precompute/parse_gckpp.py" \
    --gckpp-dir "$GCKPP_DIR" --out-dir "$GEN_STAGE" \
    --yaml-mech "$YAML_MECH_1480" --species-db "$SPECIES_DB"
  python3 "$BOX_DIR/precompute/slot_j_table.py" \
    --j-csv "$J_DIURNAL_CSV" --audit-csv "$PHOTO_AUDIT_CSV" \
    --out-csv "$GEN_STAGE/slot_j_60s.csv"
  # Output gate: the three driver-consumable artifacts + the pinned slot
  # table shape (5761 data rows = 0..345600 s inclusive at 60 s).
  local nrows
  for f in species_table.csv census.json slot_j_60s.csv; do
    [ -s "$GEN_STAGE/$f" ] || die "precompute: $GEN_STAGE/$f missing/empty"
  done
  nrows="$(($(wc -l < "$GEN_STAGE/slot_j_60s.csv") - 1))"
  [ "$nrows" -eq 5761 ] || \
    die "precompute: slot_j_60s.csv has ${nrows} data rows, want 5761"
  echo "PRECOMPUTE PASS (species_table.csv + census.json + slot_j_60s.csv [${nrows} rows] in $(basename "$GEN_STAGE")/)"
}

# Task 3: instrumented re-run of the frozen het reference solve.  SAME 4-day
# diurnal het solve as the frozen reference, plus a --export-scenario dump:
# timeline.csv (scenario + State_Het + k_cld/k_mdl fallback columns on the
# 60 s refresh grid), ic_het.csv and educt_pin.csv — everything the Fortran
# KPP box (Tasks 4/5) cannot compute itself.  Export mode diverts ALL solve
# outputs under gen/scenario/ and the md5 guard below proves the frozen
# reference products in julia_runner/output/ were untouched.
CMS_PROJECT="${CMS_PROJECT:-/home/zhangfan/Project/20260529_ChemSim/ChemMechSim.jl}"
EXPORT_DIR="$GEN_STAGE/scenario"
FROZEN_OUT="$REPO/julia_runner/output/data/geoschem_fullchem_het_1480"

run_export() {
  [ -d "$CMS_PROJECT" ] || die "export: ChemMechSim project dir missing: $CMS_PROJECT (override: CMS_PROJECT=<dir> bash $0 ...)"
  require_gckpp_1480
  local f
  for f in species_table.csv census.json; do
    [ -s "$GEN_STAGE/$f" ] || die "export: $GEN_STAGE/$f missing — run: bash $0 precompute"
  done
  [ -d "$FROZEN_OUT" ] || die "export: frozen reference output dir missing: $FROZEN_OUT"
  # md5 snapshot of the frozen reference products, taken BEFORE the run so a
  # pre-existing drift is not blamed on the export; re-checked after.
  local before_sig after_sig nrows
  before_sig="$( cd "$FROZEN_OUT" && md5sum ./*.csv ./*.log 2>/dev/null || true )"
  rm -rf "$EXPORT_DIR"
  mkdir -p "$EXPORT_DIR"
  if ! srun -c 1 --mem=2G julia --project="$CMS_PROJECT" \
       "$REPO/julia_runner/drivers/het_box.jl" \
       geoschem_fullchem_het_1480 4.0 rodas5p diurnal het \
       --export-scenario "$EXPORT_DIR" \
       > "$EXPORT_DIR/run_export.log" 2>&1; then
    tail -30 "$EXPORT_DIR/run_export.log" >&2 || true
    die "export: het_box --export-scenario exited nonzero (full log: $EXPORT_DIR/run_export.log)"
  fi
  # Output gate: the three export artifacts + timeline shape (5761 data
  # rows = explicit t=0 row + one row per 60 s tick through 345600 s).
  for f in timeline.csv ic_het.csv educt_pin.csv; do
    [ -s "$EXPORT_DIR/$f" ] || die "export: $EXPORT_DIR/$f missing/empty"
  done
  nrows="$(($(wc -l < "$EXPORT_DIR/timeline.csv") - 1))"
  [ "$nrows" -eq 5761 ] || \
    die "export: timeline.csv has ${nrows} data rows, want 5761"
  # Join the IC/educt tables onto the KPP species table (case-insensitive;
  # any unmatched-name drift off the census exception lists exits 1).
  python3 "$BOX_DIR/precompute/parse_gckpp.py" \
    --join-ic "$EXPORT_DIR" --out-dir "$GEN_STAGE"
  for f in ic_gas_kpp.csv ic_het_kpp.csv educt_pin_kpp.csv; do
    [ -s "$GEN_STAGE/$f" ] || die "export: $GEN_STAGE/$f missing/empty"
  done
  after_sig="$( cd "$FROZEN_OUT" && md5sum ./*.csv ./*.log 2>/dev/null || true )"
  [ "$after_sig" = "$before_sig" ] || \
    die "export: frozen reference products DRIFTED — $FROZEN_OUT changed during the export run"
  echo "EXPORT PASS (gen/scenario/{timeline.csv [${nrows} rows],ic_het.csv,educt_pin.csv} + gen/{ic_gas_kpp.csv,ic_het_kpp.csv,educt_pin_kpp.csv})"
}

usage() {
  cat <<EOF
usage: bash $0 <subcommand>
  gen    build pinned KPP ${PINNED_KPP_TAG} + (re)generate gckpp_1480/ (md5-gated)  [Task 1]
  precompute   parse gckpp_1480 -> gen/{species_table.csv,census.json,slot_j_60s.csv}  [Task 2]
  export het_box --export-scenario instrumented run -> gen/scenario/ + IC join  [Task 3]
  gas    gas box vs Julia ChemMechSim — box part pending (precompute wired)  [Task 4]
  het    het box — export wired; box part pending  [Task 5]
  figs   comparison figures — pending  [Task 6]
  all    gen + precompute + export + gas + het + figs (box/figs parts pending)
EOF
}

main() {
  case "${1:-}" in
    gen)
      fetch_dist
      build_kpp
      gen_gckpp
      print_census_and_pass
      ;;
    precompute)
      run_precompute
      ;;
    export)
      run_export
      ;;
    gas)
      # Task 4: assemble build_phase1/, compile, and run the box via
      #   srun -c 1 --mem=2G ./gas_box.exe ...
      # run_precompute is the Task-2 step this subcommand reuses; the box
      # assembly on top of it is what the later tasks implement.
      run_precompute
      die "subcommand 'gas': box assembly not implemented yet (planned: Task 4)"
      ;;
    het)
      run_precompute
      run_export
      die "subcommand 'het': box assembly not implemented yet (planned: Task 5)"
      ;;
    figs)
      die "subcommand 'figs' is not implemented yet (planned: Task 6)"
      ;;
    all)
      fetch_dist
      build_kpp
      gen_gckpp
      print_census_and_pass
      run_precompute
      run_export
      die "subcommand 'all': gas/het box + figs not implemented yet (planned: Tasks 4-6)"
      ;;
    *)
      usage >&2
      exit 2
      ;;
  esac
}

main "$@"
