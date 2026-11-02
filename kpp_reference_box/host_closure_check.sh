#!/usr/bin/env bash
# host_closure_check.sh — standalone compile gate for the vendored
# GEOS-Chem 14.8.0 host closure (kpp-box phase 2, Task 1).
#
# Compiles EVERY .F90 in origin_mechanisms/geoschem_14.8.0_host/ to .o with
# gfortran.  Exit 0 = pass.  The closure is compiled ALONE: no box code, no
# driver, and NO dependency on kpp_reference_box/geos_chem_src/ (the
# shallow clone is only the extraction source; the vendored tree is
# self-contained).
#
# FINAL MACRO SET: -DFASTJX  (plus nothing else)
# ------------------------------------------------
# Zero -D start (classic branch = absence of MODEL_GCHP / MAPL_ESMF /
# USE_ESMF / EXTERNAL_GRID / MODEL_CESM / MODEL_GEOS).  Error-driven
# convergence needed exactly ONE define:
#
#   Headers/phot_container_mod.F90 takes `USE Cldj_Cmn_Mod` unless FASTJX
#   is defined.  Cldj_Cmn_Mod is the Cloud-J external repo (the classic
#   superproject links CloudJ_Core; it is NOT in the geos-chem tree).
#   -DFASTJX switches that single USE to the in-tree Headers/CMN_FJX_MOD.
#   The switch is INERT for the box: the PhotContainer TYPE is ifdef-free
#   (all the box ever touches), and the only FASTJX-sensitive routine,
#   Init_Phot_Container, is never called.  FASTJX is referenced by no other
#   closure file (verified by grep over the vendored tree).
#
# NO USE_REAL8: classic 14.8.0 compiles with 4-byte fp — verified at tag
# 14.8.0: neither the GCClassic superproject CMakeLists nor the geos-chem
# classic CMake path defines USE_REAL8 (it only appears inside the
# GCHP/MAPL3 block).  Keeping it undefined reproduces classic precision
# semantics.
#
# gckpp .mod seam (compile-time, not link-time)
# ---------------------------------------------
# Headers/state_chm_mod.F90, Headers/state_diag_mod.F90 and
# Headers/species_database_mod.F90 USE gckpp_Parameters / gckpp_Monitor at
# compile time (classic does the same: its Headers library links
# KPP_FirstPass).  Two modes:
#
#   FULL (default when kpp_reference_box/gckpp_1480/ exists): the three
#     gckpp modules (gckpp_Precision, gckpp_Parameters, gckpp_Monitor —
#     the md5-gated phase-1 artifacts the box itself links) are compiled
#     into the scratch mod dir first; then EVERY closure file must reach
#     .o.  Regenerate them with: bash kpp_reference_box/build_phase1.sh gen
#
#   SEAM-TOLERATED (fallback when gckpp_1480/ is absent, e.g. a fresh
#     clone before `gen`): the ONLY tolerated failure class is gfortran's
#     "Cannot open module file 'gckpp_*.mod'" — any other error fails the
#     gate.  Files failing only in that class are counted and reported.
#
# Compiler flags mirror the classic GNU set (geos-chem 14.8.0 CMakeLists):
# -cpp -std=legacy -ffree-line-length-none -fno-range-check, -O1 for speed.
set -euo pipefail

REPO="$(cd "$(dirname "$0")/.." && pwd)"
HOST_DIR="$REPO/origin_mechanisms/geoschem_14.8.0_host"
GCKPP_DIR="$REPO/kpp_reference_box/gckpp_1480"
FC="${FC:-gfortran}"
FFLAGS="-cpp -DFASTJX -std=legacy -ffree-line-length-none -fno-range-check -O1"

[ -d "$HOST_DIR" ] || { echo "ERROR: no host closure at $HOST_DIR" >&2; \
                         echo "  run: python3 kpp_reference_box/gen/extract_host_closure.py" >&2; exit 2; }
command -v "$FC" >/dev/null 2>&1 || { echo "ERROR: $FC not found" >&2; exit 2; }

BUILD="$(mktemp -d /tmp/host_closure_check.XXXXXX)"
trap 'rm -rf "$BUILD"' EXIT
MODS="$BUILD/mods"
mkdir -p "$MODS"

MODE="SEAM-TOLERATED"
if [ -d "$GCKPP_DIR" ]; then
  MODE="FULL"
  for g in gckpp_Precision.F90 gckpp_Parameters.F90 gckpp_Monitor.F90; do
    [ -f "$GCKPP_DIR/$g" ] || { echo "ERROR: $GCKPP_DIR/$g missing" >&2; exit 2; }
    # shellcheck disable=SC2086
    "$FC" $FFLAGS -c "$GCKPP_DIR/$g" -J"$MODS" -I"$MODS" \
          -o "$BUILD/$g.o" 2> "$BUILD/prepass_$g.log" || {
      echo "ERROR: gckpp pre-pass failed on $g:" >&2
      cat "$BUILD/prepass_$g.log" >&2
      exit 2
    }
  done
  echo "gckpp pre-pass: gckpp_{Precision,Parameters,Monitor}.mod staged"
else
  echo "NOTE: $GCKPP_DIR absent — SEAM-TOLERATED mode (only gckpp_*.mod"
  echo "      missing-module failures tolerated; run build_phase1.sh gen"
  echo "      for the strict gate)"
fi

# Iterative-round compile: each round compiles every file whose module
# deps are already satisfied; stops when all done or no progress.
mapfile -t FILES < <(find "$HOST_DIR" -name '*.F90' | sort)
TOTAL="${#FILES[@]}"
declare -A DONE
compiled=0
while [ "$compiled" -lt "$TOTAL" ]; do
  progress=0
  for f in "${FILES[@]}"; do
    [ "${DONE[$f]:-0}" = "1" ] && continue
    base="$(basename "$f" .F90)"
    if "$FC" $FFLAGS -J"$MODS" -I"$MODS" -c "$f" \
         -o "$BUILD/$base.o" 2> "$BUILD/err_$base.log"; then
      DONE[$f]=1; compiled=$((compiled + 1)); progress=$((progress + 1))
    fi
  done
  [ "$progress" -gt 0 ] || break
done

seam_only=0
failed=0
echo "------------------------------------------------------------------"
for f in "${FILES[@]}"; do
  [ "${DONE[$f]:-0}" = "1" ] && continue
  base="$(basename "$f" .F90)"
  rel="${f#"$HOST_DIR"/}"
  # Tolerate ONLY the gckpp mod-file seam (any mode): filter those fatal
  # errors out; anything left is a real failure.  (Filtered to a file first —
  # a `grep -v | grep -q` pipe under pipefail can misread SIGPIPE as a
  # seam-only failure when the log holds both classes.)
  grep -v "Cannot open module file ‘gckpp_[a-z_]*\.mod’" \
    "$BUILD/err_$base.log" > "$BUILD/err_$base.real" || true
  if ! grep -q "Error" "$BUILD/err_$base.real"; then
    if [ "$MODE" = "SEAM-TOLERATED" ]; then
      echo "  seam-tolerated (gckpp .mod missing): $rel"
      seam_only=$((seam_only + 1))
      continue
    fi
  fi
  echo "FAIL: $rel"
  sed 's/^/    /' "$BUILD/err_$base.log" | tail -12
  failed=$((failed + 1))
done
echo "------------------------------------------------------------------"

if [ "$failed" -gt 0 ]; then
  echo "HOST CLOSURE CHECK FAIL ($failed real failures, $compiled/$TOTAL compiled)"
  exit 1
fi
if [ "$MODE" = "FULL" ]; then
  echo "HOST CLOSURE CHECK PASS — FULL mode: $TOTAL/$TOTAL compiled to .o" \
       "(macros: -DFASTJX; gckpp pre-pass from gckpp_1480/)"
else
  echo "HOST CLOSURE CHECK PASS — SEAM-TOLERATED mode: $compiled/$TOTAL" \
       "compiled to .o, $seam_only tolerated (gckpp .mod seam only;" \
       "macros: -DFASTJX)"
fi
