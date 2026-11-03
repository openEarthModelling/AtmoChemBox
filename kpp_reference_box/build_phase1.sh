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
#   gas | het | figs | all    the box subcommands; gas (Task 4) and het
#          (Task 5) reuse run_precompute() + the shared assemble/build, then
#          run the box under srun with output assertions (gas adds the
#          observational ATOL sensitivity sub-run; het preconditions on the
#          Task-3 export artifacts and adds report-only observational
#          prints); figs (Task 6) draws the KPP-vs-ChemMechSim comparison
#          figures + delta CSVs from the two box outputs and the two frozen
#          Julia references (python3 directly — plotting/pytest are ordinary
#          tooling, not scientific compute; no srun).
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
# Phase-2 Task 1 vendored host closure (read-only; md5-pinned by its
# NOTES.md table + tests/test_host_closure.py).  Linked into the box from
# Task 2 on (compile + link only — the calls are wired in Task 4).
HOST_CLOSURE="$REPO/origin_mechanisms/geoschem_14.8.0_host"
HOST_CLOSURE_NF90=29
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

# Task 4: gas-mode KPP box.  Assembles build_phase1/ (gckpp_1480 + gas_box +
# the three rate/shared files from origin_mechanisms/geoschem_14.8.0 + the
# phase-2 host closure tree into host/ with species_database.yml), makes,
# runs the box under srun, asserts the output CSV, and finishes with the
# observational ATOL×10 sensitivity sub-run (6 h) — no gate on the latter.
PHASE1_BUILD="$BOX_DIR/build_phase1"
GAS_OUT_DIR="$BOX_DIR/output/gas_1480"
GAS_BOX_CSV="$GAS_OUT_DIR/box_states.csv"
GAS_RUN_LOG="$GAS_OUT_DIR/run_gas.log"
GAS_ATOL_CSV="$GAS_OUT_DIR/box_states_atol10_6h.csv"
FROZEN_GAS_CSV="$REPO/julia_runner/output/data/geoschem_fullchem_tuvx_1480/box_states_diurnal.csv"

# Flat het-RCONST index table for the Fortran driver (Fortran never parses
# JSON): line 1 = count, then one reaction index per line, from census.json.
derive_het_idx() {
  python3 - "$GEN_STAGE/census.json" "$GEN_STAGE/het_rconst.idx" <<'PY'
import json, sys
with open(sys.argv[1]) as fh:
    het = json.load(fh)["het_rconst"]
with open(sys.argv[2], "w") as fh:
    fh.write(f"{len(het)}\n")
    for i in het:
        fh.write(f"{i}\n")
PY
  echo "gen/het_rconst.idx derived: $(head -1 "$GEN_STAGE/het_rconst.idx") indices"
}

assemble_gas() {
  [ -s "$GEN_STAGE/ic_gas_kpp.csv" ] || \
    die "gas: gen/ic_gas_kpp.csv missing — run: bash $0 export (Task 3 IC join) first"
  [ -s "$FROZEN_GAS_CSV" ] || die "gas: frozen Julia reference missing: $FROZEN_GAS_CSV"
  [ -d "$HOST_CLOSURE/Headers" ] && [ -d "$HOST_CLOSURE/GeosUtil" ] || \
    die "assemble: host closure missing at $HOST_CLOSURE (Task 1 artifact)"
  rm -rf "$PHASE1_BUILD"
  mkdir -p "$PHASE1_BUILD/host"
  cp "$GCKPP_DIR"/gckpp_*.F90 "$PHASE1_BUILD/"
  cp "$BOX_DIR/gas_box/kpp_box_driver.F90" "$BOX_DIR/gas_box/Makefile" \
     "$BOX_DIR/gas_box/host_link_stubs.F90" "$BOX_DIR/gas_box/kpp_box_host_glue.F90" \
     "$BOX_DIR/gas_box/host_state_dump.F90" "$BOX_DIR/gas_box/t0_rate_check.F90" \
     "$BOX_DIR/gas_box/t0_hetrow_dump.F90" "$PHASE1_BUILD/"
  cp "$REPO/origin_mechanisms/geoschem_14.8.0/rateLawUtilFuncs.F90" \
     "$REPO/origin_mechanisms/geoschem_14.8.0/commonIncludeVars.H" \
     "$REPO/origin_mechanisms/geoschem_14.8.0/fullchem/fullchem_RateLawFuncs.F90" \
     "$PHASE1_BUILD/"
  # Real het chain entry points (phase-2 Task 4, T3-review handoff item 2):
  # the two mechanism-side files the het-mode driver calls per tick.  Staged
  # read-only copies from origin_mechanisms (the build never edits them).
  cp "$REPO/origin_mechanisms/geoschem_14.8.0/fullchem/fullchem_HetStateFuncs.F90" \
     "$REPO/origin_mechanisms/geoschem_14.8.0/fullchem/fullchem_SulfurChemFuncs.F90" \
     "$PHASE1_BUILD/"
  # Host closure (phase-2 Task 2): byte-faithful copy of the vendored tree
  # into host/{GeosUtil,Headers}/ — the Makefile's HOSTSRC group compiles it
  # with its own flags (-DFASTJX -DUSE_REAL8, the classic-default fp=8;
  # ruling 2026-11-03) and links the objects;
  # since Task 4 the het-mode driver calls into it every tick (glue + the
  # real chain).  species_database.yml is the runtime input of
  # species_database_mod::LOAD_SPECIES_DATABASE, staged next to the exe
  # (run cwd) for host_state_init.
  cp -R "$HOST_CLOSURE/GeosUtil" "$HOST_CLOSURE/Headers" "$PHASE1_BUILD/host/"
  cp "$SPECIES_DB" "$PHASE1_BUILD/species_database.yml"
  local nhost
  nhost="$(find "$PHASE1_BUILD/host" -name '*.F90' | wc -l)"
  [ "$nhost" -eq "$HOST_CLOSURE_NF90" ] || \
    die "assemble: host closure copy has ${nhost} .F90 files, want ${HOST_CLOSURE_NF90} (drift in $HOST_CLOSURE?)"
  echo "assemble: build_phase1/ populated (13 gckpp + driver + Makefile + glue/dump + 3 rate/shared files + 2 het chain files + ${nhost}-file host closure + species_database.yml)"
}

build_gas() {
  ( cd "$PHASE1_BUILD" && make ) > "$PHASE1_BUILD/make.log" 2>&1 || {
    tail -30 "$PHASE1_BUILD/make.log" >&2 || true
    die "gas: make failed (full log: $PHASE1_BUILD/make.log)"
  }
  [ -x "$PHASE1_BUILD/kpp_box_driver.exe" ] || die "gas: make produced no kpp_box_driver.exe"
  echo "build: kpp_box_driver.exe ready"
}

run_gas_box() {
  run_precompute
  derive_het_idx
  assemble_gas
  build_gas
  mkdir -p "$GAS_OUT_DIR"
  # Clear this run's outputs first: assertions below must only ever see
  # artifacts produced by THIS run (Phase-0 lesson, commit 6333b43).
  rm -f "$GAS_BOX_CSV" "$GAS_RUN_LOG" "$GAS_ATOL_CSV"

  local t0 t1 rc
  t0=$(date +%s)
  ( cd "$PHASE1_BUILD" && \
    srun --ntasks=1 -c 1 --mem=2G ./kpp_box_driver.exe gas ../gen ../output/gas_1480/box_states.csv ) \
    > "$GAS_RUN_LOG" 2>&1 || rc=$?
  t1=$(date +%s)
  rc="${rc:-0}"
  echo "gas run wall time: $((t1 - t0)) s"

  # ---- assertions (brief Step 2) ------------------------------------------
  local failed=0 nrows ncol nnan
  [ "$rc" -eq 0 ] || { echo "ASSERT FAIL: srun exit code $rc"; failed=1; }
  grep -q 'DRIVER COMPLETE' "$GAS_RUN_LOG" || {
    echo "ASSERT FAIL: DRIVER COMPLETE banner missing (see $GAS_RUN_LOG)"; failed=1; }
  if [ -f "$GAS_BOX_CSV" ]; then
    nrows=$(( $(wc -l < "$GAS_BOX_CSV") - 1 ))
    [ "$nrows" -eq 577 ] || {
      echo "ASSERT FAIL: box_states.csv has $nrows data rows, want 577"; failed=1; }
    # time column bitwise vs the frozen Julia reference (both 0.0,600.0,...,345600.0)
    if ! diff <(tail -n +2 "$GAS_BOX_CSV"  | cut -d, -f1) \
              <(tail -n +2 "$FROZEN_GAS_CSV" | cut -d, -f1) > "$GAS_OUT_DIR/time_col.diff" 2>&1; then
      echo "ASSERT FAIL: time column differs from the frozen reference:" \
           "(see $GAS_OUT_DIR/time_col.diff)"; failed=1
    else
      echo "time column: bitwise equal to frozen reference (577 rows)"
    fi
    nnan=$(grep -c 'NaN\|Inf' "$GAS_BOX_CSV" || true)
    [ "$nnan" -eq 0 ] || {
      echo "ASSERT FAIL: $nnan NaN/Inf matches in box_states.csv"; failed=1; }
    ncol=$(awk -F, 'NR==1{print NF-1}' "$GAS_BOX_CSV")
    local nspec
    nspec=$(python3 -c 'import json,sys;print(json.load(open(sys.argv[1]))["nspec"])' \
            "$GEN_STAGE/census.json")
    [ "$ncol" -eq "$nspec" ] || {
      echo "ASSERT FAIL: species columns = $ncol, want census nspec $nspec"; failed=1; }
    # Canonical product md5 gate (plan Global Constraint): the only byte-level
    # drift detector for the Phase-1 gas reference trajectory — self-enforced
    # here (final-review Important 1; was a manual gate before).
    local gas_md5
    gas_md5="$(md5_of "$GAS_BOX_CSV")"
    [ "$gas_md5" = "a5c729bab22c9546e1e775264e527c1c" ] || {
      echo "ASSERT FAIL: gas box_states.csv md5 drift (got $gas_md5, want a5c729bab22c9546e1e775264e527c1c)"; failed=1; }
    echo "assertions: rows=$nrows species_columns=$ncol NaN/Inf matches=$nnan"
  else
    echo "ASSERT FAIL: $GAS_BOX_CSV was not written"; failed=1
  fi
  [ "$failed" -eq 0 ] || {
    echo "--- last 20 lines of $GAS_RUN_LOG ---" >&2
    tail -20 "$GAS_RUN_LOG" >&2 || true
    die "gas run assertions failed"
  }

  # ---- ATOL×10 sensitivity spot-check (observational, NO gate) ------------
  echo "--- ATOL x10 sensitivity (6 h sub-run, observational) ---"
  ( cd "$PHASE1_BUILD" && \
    srun --ntasks=1 -c 1 --mem=2G ./kpp_box_driver.exe gas ../gen \
         ../output/gas_1480/box_states_atol10_6h.csv 21600 10.0 ) \
    >> "$GAS_RUN_LOG" 2>&1 || die "gas: ATOL sensitivity sub-run exited nonzero"
  python3 - "$GAS_BOX_CSV" "$GAS_ATOL_CSV" <<'PY'
import csv, sys

def state(path, t):
    with open(path) as fh:
        r = csv.reader(fh)
        hdr = next(r)
        for row in r:
            if row[0] == t:
                return {k: float(v) for k, v in zip(hdr[1:], row[1:])}
    sys.exit(f"t={t} row not found in {path}")

base = state(sys.argv[1], "21600.0")   # main run, pinned ATOL
sens = state(sys.argv[2], "21600.0")   # ATOL x10
diffs = []
for k, vb in base.items():
    if vb > 1.0e6:  # molec/cm3 floor: skip structural zeros / IC-void species
        diffs.append((abs(sens[k] - vb) / vb, k, vb, sens[k]))
diffs.sort(reverse=True)
print(f"ATOL x10 @ t=21600 s: {len(diffs)} species above 1e6 floor")
for rel, k, vb, va in diffs[:5]:
    print(f"  {k:10s} base={vb:.6e} atol10={va:.6e} rel={rel:.3e}")
print(f"max end-state relative difference: {diffs[0][0]:.3e} ({diffs[0][1]})"
      if diffs else "no species above floor")
PY
  echo "GAS RUN PASS (577 rows, time column bitwise-equal, 0 NaN/Inf," \
       "$ncol species columns; wall $((t1 - t0)) s)"
}

# Task 5: het-mode KPP box.  Same driver/build as gas (shared assembly +
# make); the het inputs are the Task-3 export artifacts (scenario timeline,
# het IC, educt pin table) — PRECONDITIONS here, not re-exports (re-running
# the reference solve is `export`'s job; `all` does it in pipeline order).
# Assertions mirror the gas family (577 rows, time column bitwise vs the
# frozen Julia het reference grid, no NaN/Inf, 362 species) and finish with
# HET RUN PASS; the t=0 SO2-seed and educt end-state prints are
# observational only (record in the report, no gate).
#
# Phase-2 Task 6 preflight ruling: the Phase-2 het rerun (real Fortran het
# chain per tick, pin-6/release-3) lands in output/het_1480_phase2/ — the
# Phase-1 het run at output/het_1480/ (K_CLD/K_MDL timeline playback, pin-9)
# stays on disk as the superseded Phase-1 record, and the Task-6 comparison
# figures/delta CSV carry the _phase2 suffix.
HET_OUT_DIR="$BOX_DIR/output/het_1480_phase2"
HET_BOX_CSV="$HET_OUT_DIR/box_states.csv"
HET_RUN_LOG="$HET_OUT_DIR/run_het.log"
FROZEN_HET_CSV="$REPO/julia_runner/output/data/geoschem_fullchem_het_1480/box_states_diurnal_het.csv"

run_het_box() {
  run_precompute
  # Preconditions: the export artifacts het mode consumes (die pointing at
  # the producing subcommand, never silently proceed).
  local f
  for f in "$GEN_STAGE/scenario/timeline.csv" "$GEN_STAGE/ic_het_kpp.csv" \
           "$GEN_STAGE/educt_pin_kpp.csv"; do
    [ -s "$f" ] || die "het: $f missing — run: bash $0 export (Task 3)"
  done
  [ -s "$FROZEN_HET_CSV" ] || die "het: frozen Julia het reference missing: $FROZEN_HET_CSV"
  derive_het_idx
  assemble_gas
  build_gas
  mkdir -p "$HET_OUT_DIR"
  # Clear this run's outputs first (Phase-0 lesson, commit 6333b43).
  rm -f "$HET_BOX_CSV" "$HET_RUN_LOG"

  local t0 t1 rc
  t0=$(date +%s)
  ( cd "$PHASE1_BUILD" && \
    srun --ntasks=1 -c 1 --mem=2G ./kpp_box_driver.exe het ../gen \
         "$HET_BOX_CSV" ) \
    > "$HET_RUN_LOG" 2>&1 || rc=$?
  t1=$(date +%s)
  rc="${rc:-0}"
  echo "het run wall time: $((t1 - t0)) s"

  # ---- assertions (brief Step 2 — same family as gas) ---------------------
  local failed=0 nrows ncol nnan
  [ "$rc" -eq 0 ] || { echo "ASSERT FAIL: srun exit code $rc"; failed=1; }
  grep -q 'DRIVER COMPLETE' "$HET_RUN_LOG" || {
    echo "ASSERT FAIL: DRIVER COMPLETE banner missing (see $HET_RUN_LOG)"; failed=1; }
  grep -q 'timeline.csv open: 147 columns name-indexed' "$HET_RUN_LOG" || {
    echo "ASSERT FAIL: timeline name-index banner missing"; failed=1; }
  grep -q 'educt pin table: 6' "$HET_RUN_LOG" || {
    echo "ASSERT FAIL: educt pin table banner missing (want 6 aerosol educts)"; failed=1; }
  if [ -f "$HET_BOX_CSV" ]; then
    nrows=$(( $(wc -l < "$HET_BOX_CSV") - 1 ))
    [ "$nrows" -eq 577 ] || {
      echo "ASSERT FAIL: box_states.csv has $nrows data rows, want 577"; failed=1; }
    # time column bitwise vs the frozen Julia het reference grid
    if ! diff <(tail -n +2 "$HET_BOX_CSV"  | cut -d, -f1) \
              <(tail -n +2 "$FROZEN_HET_CSV" | cut -d, -f1) > "$HET_OUT_DIR/time_col.diff" 2>&1; then
      echo "ASSERT FAIL: time column differs from the frozen het reference:" \
           "(see $HET_OUT_DIR/time_col.diff)"; failed=1
    else
      echo "time column: bitwise equal to frozen het reference (577 rows)"
    fi
    nnan=$(grep -c 'NaN\|Inf' "$HET_BOX_CSV" || true)
    [ "$nnan" -eq 0 ] || {
      echo "ASSERT FAIL: $nnan NaN/Inf matches in box_states.csv"; failed=1; }
    ncol=$(awk -F, 'NR==1{print NF-1}' "$HET_BOX_CSV")
    local nspec
    nspec=$(python3 -c 'import json,sys;print(json.load(open(sys.argv[1]))["nspec"])' \
            "$GEN_STAGE/census.json")
    [ "$ncol" -eq "$nspec" ] || {
      echo "ASSERT FAIL: species columns = $ncol, want census nspec $nspec"; failed=1; }
    echo "assertions: rows=$nrows species_columns=$ncol NaN/Inf matches=$nnan"
  else
    echo "ASSERT FAIL: $HET_BOX_CSV was not written"; failed=1
  fi
  [ "$failed" -eq 0 ] || {
    echo "--- last 20 lines of $HET_RUN_LOG ---" >&2
    tail -20 "$HET_RUN_LOG" >&2 || true
    die "het run assertions failed"
  }

  # ---- observational checks (report-only, NO gate) ------------------------
  python3 - "$HET_BOX_CSV" "$GEN_STAGE/ic_het_kpp.csv" "$GEN_STAGE/educt_pin_kpp.csv" <<'PY'
import csv, sys

def rows(path):
    with open(path) as fh:
        r = csv.reader(fh)
        return next(r), list(r)

hdr, data = rows(sys.argv[1])
first = dict(zip(hdr[1:], data[0][1:]))
last = dict(zip(hdr[1:], data[-1][1:]))

with open(sys.argv[2]) as fh:
    r = csv.reader(fh)
    next(r)
    ic = {nm: val for _, nm, val in r}

# box_states.csv is ES13.6 (7 significant digits): compare as floats at a
# 1e-6 rel tolerance — the file rounding itself is <=5e-7, so exact string
# equality would structurally read DIFF for a full-precision seed
v0, vseed = float(first['SO2']), float(ic['SO2'])
rel0 = abs(v0 - vseed) / vseed if vseed else 0.0
print(f"observational: t=0 SO2 row = {v0:.6e} "
      f"vs ic_het seed {vseed:.6e} rel={rel0:.2e} "
      f"({'MATCH' if rel0 < 1e-6 else 'DIFF'})")

with open(sys.argv[3]) as fh:
    r = csv.reader(fh)
    next(r)
    pins = [(nm, float(val)) for _, nm, val in r]
print("observational: educt end states (post-step ZOH drift, no gate):")
for nm, pv in pins:
    lv = float(last[nm])
    rel = abs(lv - pv) / pv if pv else 0.0
    print(f"  {nm:8s} pin={pv:.3e} end={lv:.6e} rel-drift={rel:.3e}")
PY
  echo "HET RUN PASS (577 rows, time column bitwise-equal, 0 NaN/Inf," \
       "$ncol species columns; wall $((t1 - t0)) s)"
}

# Task 6: KPP-vs-ChemMechSim comparison figures + delta CSVs.  Runs
# python3 tools/plot_kpp_vs_chemmechsim.py (both modes) directly — plotting
# is ordinary analysis tooling, not scientific compute (repo convention: no
# srun for figures/pytest).  Preconditions on the two box outputs, the two
# frozen Julia references and gen/census.json (the delta-side cross-check).
FIGS_ROOT="$REPO/julia_runner/output/figs"

run_figs() {
  local f failed=0
  for f in "$GAS_BOX_CSV" "$HET_BOX_CSV" "$FROZEN_GAS_CSV" "$FROZEN_HET_CSV" \
           "$GEN_STAGE/census.json"; do
    [ -s "$f" ] || die "figs: $f missing — run: bash $0 gas / het (and export) first"
  done
  python3 "$REPO/tools/plot_kpp_vs_chemmechsim.py"
  python3 "$REPO/tools/plot_kpp_vs_chemmechsim.py" --linear
  for f in png/figure_kpp_vs_chemmechsim_gas.png \
           png/figure_kpp_vs_chemmechsim_gas_linear.png \
           png/figure_kpp_vs_chemmechsim_het_phase2.png \
           png/figure_kpp_vs_chemmechsim_het_phase2_linear.png \
           artifacts/figure_kpp_vs_chemmechsim_gas_delta.csv \
           artifacts/figure_kpp_vs_chemmechsim_het_phase2_delta.csv; do
    [ -s "$FIGS_ROOT/$f" ] || {
      echo "ASSERT FAIL: figs: $FIGS_ROOT/$f not written"; failed=1; }
  done
  [ "$failed" -eq 0 ] || die "figs run assertions failed"
  echo "FIGS PASS (4 figure groups png/svg/pdf + 2 delta CSVs in julia_runner/output/figs/; het pair = Phase-2 rerun, _phase2 stems)"
}

usage() {
  cat <<EOF
usage: bash $0 <subcommand>
  gen    build pinned KPP ${PINNED_KPP_TAG} + (re)generate gckpp_1480/ (md5-gated)  [Task 1]
  precompute   parse gckpp_1480 -> gen/{species_table.csv,census.json,slot_j_60s.csv}  [Task 2]
  export het_box --export-scenario instrumented run -> gen/scenario/ + IC join  [Task 3]
  gas    assemble + make + srun the gas-mode KPP box vs the frozen Julia gas
         reference (assertions + ATOL sensitivity; needs a prior export for
         gen/ic_gas_kpp.csv)  [Task 4]
  het    assemble + make + srun the het-mode KPP box (scenario timeline +
         host state fill, 6-aerosol-educt pinning, the real Fortran het
         chain for K_MT/K_CLD/K_MDL + State_Het) vs the
         frozen Julia het reference; output lands in output/het_1480_phase2/
         (Phase-2 ruling; Phase-1's timeline-playback run stays at
         output/het_1480/); needs a prior export for
         gen/scenario/timeline.csv + gen/{ic_het_kpp,educt_pin_kpp}.csv  [Task 5]
  figs   KPP-vs-ChemMechSim comparison figures + delta CSVs from the two box
         outputs and the two frozen Julia references (python3, no srun;
         needs prior gas + het + precompute)  [Task 6]
  all    gen + precompute + export + gas + het + figs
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
      run_gas_box
      ;;
    het)
      run_het_box
      ;;
    figs)
      run_figs
      ;;
    all)
      fetch_dist
      build_kpp
      gen_gckpp
      print_census_and_pass
      run_precompute
      run_export
      run_gas_box
      run_het_box
      run_figs
      ;;
    *)
      usage >&2
      exit 2
      ;;
  esac
}

main "$@"
