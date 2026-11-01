#!/usr/bin/env bash
# rerun_output_boxes.sh — regenerate julia_runner/output/{data,figs}/ from the
# family layout mechanisms/<family>/<mech>.yaml (post-restructure rerun;
# data/figs split 2026-11-01).
#
# Discovered invocation templates (julia_runner/README.md + julia_runner/drivers/wrf_box.jl /
# julia_runner/drivers/het_box.jl docstrings + docs/summary.md batch history):
#   WRF 30:  srun -c 4 --mem=8G  julia -t 4 --project=<CMS> julia_runner/drivers/wrf_box.jl <mech> 2 rodas5p frozen
#   WRF 30:  srun -c 4 --mem=8G  julia -t 4 --project=<CMS> julia_runner/drivers/wrf_box.jl <mech> 4 rodas5p diurnal
#   GC gas:  srun -c 4 --mem=8G  julia -t 4 --project=<CMS> julia_runner/drivers/wrf_box.jl geoschem_fullchem_tuvx 4 rodas5p diurnal
#   MCM:     srun -c 8 --mem=16G julia --threads 8 --project=<CMS> julia_runner/drivers/wrf_box.jl mcm_isoprene_tuvx 4 rodas5p diurnal
#   GC het:  srun -c 8 --mem=16G julia --threads 8 --project=<CMS> julia_runner/drivers/het_box.jl geoschem_fullchem_het 4 rodas5p diurnal zero|het
#   GC 14.8.0: same two drivers on the *_1480 stems; het_box additionally
#             takes the so2mp scenario (SO2-multiphase-activated variant,
#             writes box_states_diurnal_so2mp.csv)
# The frozen 2-day runs are REQUIRED alongside the task's diurnal runs:
# tools/plot_wrf_box.py (6 mechs) and plot_wrf_box_all.py (30 mechs) read
# julia_runner/output/data/<mech>/box_states.csv, which only the frozen mode writes
# (diurnal writes box_states_diurnal.csv).
# Figure scripts: 9 total (8 + the 14.8.0-vs-14.5.0 comparison); all but
# plot_wrf_box.py take --linear (repo convention: every log-axis figure
# ships a --linear twin).
# Figure output layout (2026-11-01 split): PNG rasters -> output/figs/png/,
# svg/pdf + alignment QA + bias CSVs -> output/figs/artifacts/.
#
# Phases: A wipe+recreate julia_runner/output/{data,figs/{png,artifacts}} ->
# B 30 WRF boxes (frozen+diurnal each, batches of 6 concurrent srun jobs;
# boxes land in output/data/<mech>/) -> C geoschem_tuvx + geoschem_het (zero
# and het) + the 14.8.0 pair (tuvx gas + het zero/het/so2mp) +
# mcm_isoprene_tuvx -> D 9 plot scripts (both axis modes) -> E
# julia_runner/output/.rerun_status summary with final DONE line.
#
# No git commands anywhere. A failed box records FAILED and the run continues.

set -uo pipefail

REPO=/home/zhangfan/Project/PAPER/kpp-cantera-converter_geoschem
CMS=/home/zhangfan/Project/20260529_ChemSim/ChemMechSim.jl   # --project must point at the package itself
JULIA=/home/zhangfan/.juliaup/bin/julia
PY=/home/zhangfan/anaconda3/bin/python3
export PATH="/home/zhangfan/.juliaup/bin:/home/zhangfan/anaconda3/bin:$PATH"

OUT="$REPO/julia_runner/output"          # data/figs split (boxes -> data, figures -> figs)
OUT_DATA="$OUT/data"
OUT_FIGS="$OUT/figs"
LOG="$REPO/julia_runner/output_rerun.log"
STATUS="$OUT/.rerun_status"

ts()  { date '+%F %T'; }
log() { echo "[$(ts)] $*" >> "$LOG"; }

# records files (consumed by PHASE E)
REC="$OUT/.rerun_records"; mkdir -p "$REC"
: > "$REC/wrf_frozen.ok"; : > "$REC/wrf_frozen.failed"
: > "$REC/wrf_diurnal.ok"; : > "$REC/wrf_diurnal.failed"
: > "$REC/phase_c.ok";    : > "$REC/phase_c.failed"
: > "$REC/plots.ok";      : > "$REC/plots.failed"

cd "$REPO" || { echo "cannot cd $REPO" >&2; exit 1; }

# ————————————————————————————————————————————————————————————————
# PHASE A — wipe and recreate julia_runner/output (this run starts from scratch).
# The wipe also removes the conversion-time audit CSVs that live under
# julia_runner/output/data/<mech>/photolysis_mapping_audit.csv — regenerate them
# with scripts/convert_{geoschem,mcm}.sh when needed.
# ————————————————————————————————————————————————————————————————
: > "$LOG"
log "PHASE A: rm -rf julia_runner/output && mkdir -p julia_runner/output/{data,figs/{png,artifacts}}"
rm -rf "$OUT"
mkdir -p "$OUT_DATA" "$OUT_FIGS/png" "$OUT_FIGS/artifacts" "$REC"
# re-create the record files AFTER the wipe ($REC lives under $OUT, so the
# initializations above were deleted with it; without them every `wc -l <
# ….failed` redirect errors, the failure counts read as empty, and the
# final verdict falls into COMPLETED WITH FAILURES even at zero failures)
for r in wrf_frozen wrf_diurnal phase_c plots; do
    : > "$REC/$r.ok"; : > "$REC/$r.failed"
done
log "PHASE A done"

# ————————————————————————————————————————————————————————————————
# PHASE B — 30 WRF boxes, batches of 6 concurrent srun jobs
# Mech list: mechanisms/*/*.yaml minus the non-WRF mechanisms
# (geoschem_fullchem_{tuvx,het}{,_1480}, mcm_isoprene_tuvx, and the
# mcm_isoprene_converted_v2 chain intermediate — the 30-name result equals
# MECHS in tools/plot_wrf_box_all.py; stems are unique across families).
# ————————————————————————————————————————————————————————————————
MECHS=()
for y in "$REPO"/mechanisms/*/*.yaml; do
    m=$(basename "$y" .yaml)
    case "$m" in
        geoschem_fullchem_tuvx|geoschem_fullchem_het|geoschem_fullchem_tuvx_1480|geoschem_fullchem_het_1480|mcm_isoprene_tuvx|mcm_isoprene_converted_v2) continue ;;
    esac
    MECHS+=("$m")
done
log "PHASE B: ${#MECHS[@]} WRF mechanisms: ${MECHS[*]}"

# One background unit = one mech: frozen 2-day box, then diurnal 4-day box.
# Never exits nonzero — failures are recorded in the .failed file.
run_wrf_mech() {
    local mech=$1 d
    d="$OUT_DATA/$mech"; mkdir -p "$d"
    if srun -c 4 --mem=8G "$JULIA" -t 4 --project="$CMS" \
            julia_runner/drivers/wrf_box.jl "$mech" 2 rodas5p frozen \
            > "$d/run.log" 2>&1; then
        echo "$mech" >> "$REC/wrf_frozen.ok"
    else
        echo "$mech (log: julia_runner/output/data/$mech/run.log)" >> "$REC/wrf_frozen.failed"
    fi
    if srun -c 4 --mem=8G "$JULIA" -t 4 --project="$CMS" \
            julia_runner/drivers/wrf_box.jl "$mech" 4 rodas5p diurnal \
            > "$d/run_diurnal.log" 2>&1; then
        echo "$mech" >> "$REC/wrf_diurnal.ok"
    else
        echo "$mech (log: julia_runner/output/data/$mech/run_diurnal.log)" >> "$REC/wrf_diurnal.failed"
    fi
}

BATCH=6
batch=(); pids=()
flush_batch() {
    [ ${#batch[@]} -eq 0 ] && return 0
    log "PHASE B: launching batch: ${batch[*]}"
    pids=()
    for m in "${batch[@]}"; do
        run_wrf_mech "$m" &
        pids+=($!)
    done
    for p in "${pids[@]}"; do wait "$p"; done
    log "PHASE B: batch finished: ${batch[*]}"
    batch=()
}

for m in "${MECHS[@]}"; do
    batch+=("$m")
    [ ${#batch[@]} -eq "$BATCH" ] && flush_batch
done
flush_batch

n_fr_ok=$(wc -l < "$REC/wrf_frozen.ok");   n_fr_bad=$(wc -l < "$REC/wrf_frozen.failed")
n_du_ok=$(wc -l < "$REC/wrf_diurnal.ok");  n_du_bad=$(wc -l < "$REC/wrf_diurnal.failed")
log "PHASE B done: frozen $n_fr_ok OK / $n_fr_bad FAILED; diurnal $n_du_ok OK / $n_du_bad FAILED"

# ————————————————————————————————————————————————————————————————
# PHASE C — geoschem_fullchem_tuvx, geoschem_fullchem_het (zero + het),
#           mcm_isoprene_tuvx (same srun pattern, sequential)
# ————————————————————————————————————————————————————————————————
# gas freeze (reference of plot_gc_vs_wrf + gas side of the het figure)
mkdir -p "$OUT_DATA/geoschem_fullchem_tuvx"
log "PHASE C: geoschem_fullchem_tuvx diurnal starting"
if srun -c 4 --mem=8G "$JULIA" -t 4 --project="$CMS" \
        julia_runner/drivers/wrf_box.jl geoschem_fullchem_tuvx 4 rodas5p diurnal \
        > "$OUT_DATA/geoschem_fullchem_tuvx/run_diurnal.log" 2>&1; then
    echo "geoschem_fullchem_tuvx diurnal" >> "$REC/phase_c.ok"
    log "PHASE C: geoschem_fullchem_tuvx diurnal OK"
else
    echo "geoschem_fullchem_tuvx diurnal (log: julia_runner/output/data/geoschem_fullchem_tuvx/run_diurnal.log)" >> "$REC/phase_c.failed"
    log "PHASE C: geoschem_fullchem_tuvx diurnal FAILED"
fi

# het freeze: zero-perturbation regression (box_states_diurnal.csv) AND the
# standard prescribed-scenario het run (box_states_diurnal_het.csv — the
# figure input); both were present in the previous output tree.
for scen in zero het; do
    mkdir -p "$OUT_DATA/geoschem_fullchem_het"
    log "PHASE C: geoschem_fullchem_het diurnal $scen starting"
    if srun -c 8 --mem=16G "$JULIA" --threads 8 --project="$CMS" \
            julia_runner/drivers/het_box.jl geoschem_fullchem_het 4 rodas5p diurnal "$scen" \
            > "$OUT_DATA/geoschem_fullchem_het/run_diurnal_$scen.log" 2>&1; then
        echo "geoschem_fullchem_het diurnal $scen" >> "$REC/phase_c.ok"
        log "PHASE C: geoschem_fullchem_het diurnal $scen OK"
    else
        echo "geoschem_fullchem_het diurnal $scen (log: julia_runner/output/data/geoschem_fullchem_het/run_diurnal_$scen.log)" >> "$REC/phase_c.failed"
        log "PHASE C: geoschem_fullchem_het diurnal $scen FAILED"
    fi
done

# —— 14.8.0 family (2026-11-01): the same protocol on the new freezes.  The
# so2mp scenario activates the SO2-multiphase P4 fields (gamma_SO2_* +
# KaqHMS/KaqHMS2) for the 14.8.0-vs-14.5.0 comparison figure; 14.5.0 rows
# never read those fields, so the scenario is 1480-only by construction.
mkdir -p "$OUT_DATA/geoschem_fullchem_tuvx_1480"
log "PHASE C: geoschem_fullchem_tuvx_1480 diurnal starting"
if srun -c 4 --mem=8G "$JULIA" -t 4 --project="$CMS" \
        julia_runner/drivers/wrf_box.jl geoschem_fullchem_tuvx_1480 4 rodas5p diurnal \
        > "$OUT_DATA/geoschem_fullchem_tuvx_1480/run_diurnal.log" 2>&1; then
    echo "geoschem_fullchem_tuvx_1480 diurnal" >> "$REC/phase_c.ok"
    log "PHASE C: geoschem_fullchem_tuvx_1480 diurnal OK"
else
    echo "geoschem_fullchem_tuvx_1480 diurnal (log: julia_runner/output/data/geoschem_fullchem_tuvx_1480/run_diurnal.log)" >> "$REC/phase_c.failed"
    log "PHASE C: geoschem_fullchem_tuvx_1480 diurnal FAILED"
fi

for scen in zero het so2mp; do
    mkdir -p "$OUT_DATA/geoschem_fullchem_het_1480"
    log "PHASE C: geoschem_fullchem_het_1480 diurnal $scen starting"
    if srun -c 8 --mem=16G "$JULIA" --threads 8 --project="$CMS" \
            julia_runner/drivers/het_box.jl geoschem_fullchem_het_1480 4 rodas5p diurnal "$scen" \
            > "$OUT_DATA/geoschem_fullchem_het_1480/run_diurnal_$scen.log" 2>&1; then
        echo "geoschem_fullchem_het_1480 diurnal $scen" >> "$REC/phase_c.ok"
        log "PHASE C: geoschem_fullchem_het_1480 diurnal $scen OK"
    else
        echo "geoschem_fullchem_het_1480 diurnal $scen (log: julia_runner/output/data/geoschem_fullchem_het_1480/run_diurnal_$scen.log)" >> "$REC/phase_c.failed"
        log "PHASE C: geoschem_fullchem_het_1480 diurnal $scen FAILED"
    fi
done

# MCM isoprene on the TUV-x table (31st mechanism, mcm_vs_wrf reference)
mkdir -p "$OUT_DATA/mcm_isoprene_tuvx"
log "PHASE C: mcm_isoprene_tuvx diurnal starting"
if srun -c 8 --mem=16G "$JULIA" --threads 8 --project="$CMS" \
        julia_runner/drivers/wrf_box.jl mcm_isoprene_tuvx 4 rodas5p diurnal \
        > "$OUT_DATA/mcm_isoprene_tuvx/run_diurnal.log" 2>&1; then
    echo "mcm_isoprene_tuvx diurnal" >> "$REC/phase_c.ok"
    log "PHASE C: mcm_isoprene_tuvx diurnal OK"
else
    echo "mcm_isoprene_tuvx diurnal (log: julia_runner/output/data/mcm_isoprene_tuvx/run_diurnal.log)" >> "$REC/phase_c.failed"
    log "PHASE C: mcm_isoprene_tuvx diurnal FAILED"
fi
log "PHASE C done"

# ————————————————————————————————————————————————————————————————
# PHASE D — the 9 figure scripts (log mode + --linear twin where supported)
# ————————————————————————————————————————————————————————————————
log "PHASE D: plot scripts"

run_plot() {  # run_plot <script.py> [extra args...]
    local s=$1; shift
    local tag; tag=$(basename "$s" .py)
    [ $# -gt 0 ] && tag="${tag}_$*"
    if "$PY" "tools/$s" "$@" > "$OUT/.$tag.plot.log" 2>&1; then
        echo "$tag" >> "$REC/plots.ok"
        log "PHASE D: $s $* OK"
    else
        echo "$tag (log: julia_runner/output/.$tag.plot.log)" >> "$REC/plots.failed"
        log "PHASE D: $s $* FAILED"
    fi
}

run_plot plot_photolysis_diurnal.py            # independent of the boxes
run_plot plot_wrf_box.py                       # no argparse -> no --linear twin
run_plot plot_wrf_box_all.py
run_plot plot_wrf_box_all.py --linear
run_plot plot_wrf_box_diurnal.py
run_plot plot_wrf_box_diurnal.py --linear
run_plot plot_wrf_box_diurnal_species.py
run_plot plot_wrf_box_diurnal_species.py --linear
run_plot plot_mcm_vs_wrf.py
run_plot plot_mcm_vs_wrf.py --linear
run_plot plot_gc_vs_wrf.py
run_plot plot_gc_vs_wrf.py --linear
run_plot plot_geoschem_het_vs_gas.py
run_plot plot_geoschem_het_vs_gas.py --linear
run_plot plot_geoschem_1480_vs_1450.py
run_plot plot_geoschem_1480_vs_1450.py --linear

n_pl_ok=$(wc -l < "$REC/plots.ok"); n_pl_bad=$(wc -l < "$REC/plots.failed")
log "PHASE D done: $n_pl_ok OK / $n_pl_bad FAILED"

# ————————————————————————————————————————————————————————————————
# PHASE E — status summary
# ————————————————————————————————————————————————————————————————
{
    echo "rerun_output_boxes.sh status — written $(ts)"
    echo
    echo "WRF frozen 2-day boxes : $n_fr_ok OK, $n_fr_bad FAILED"
    echo "WRF diurnal 4-day boxes: $n_du_ok OK, $n_du_bad FAILED"
    echo "Phase C special boxes  : $(wc -l < "$REC/phase_c.ok") OK, $(wc -l < "$REC/phase_c.failed") FAILED"
    echo "Plot runs              : $n_pl_ok OK, $n_pl_bad FAILED"
    echo
    echo "— OK lists —"
    echo "[wrf_frozen]";   cat "$REC/wrf_frozen.ok"
    echo "[wrf_diurnal]";  cat "$REC/wrf_diurnal.ok"
    echo "[phase_c]";      cat "$REC/phase_c.ok"
    echo "[plots]";        cat "$REC/plots.ok"
    echo
    echo "— FAILED lists —"
    echo "[wrf_frozen]";   cat "$REC/wrf_frozen.failed"
    echo "[wrf_diurnal]";  cat "$REC/wrf_diurnal.failed"
    echo "[phase_c]";      cat "$REC/phase_c.failed"
    echo "[plots]";        cat "$REC/plots.failed"
    echo
    if [ "$n_fr_bad" -eq 0 ] && [ "$n_du_bad" -eq 0 ] && [ "$n_pl_bad" -eq 0 ] \
       && [ ! -s "$REC/phase_c.failed" ]; then
        echo "DONE $(ts) — ALL RUNS OK"
    else
        echo "DONE $(ts) — COMPLETED WITH FAILURES (see lists above)"
    fi
} > "$STATUS"
log "PHASE E: status written to julia_runner/output/.rerun_status"
log "rerun complete."
