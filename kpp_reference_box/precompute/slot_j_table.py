"""Fold the TUV-x photolysis tables into a per-slot 60 s J grid.

Produces gen/slot_j_60s.csv: header ``t_s,slot_1,...,slot_177`` and one row
per 60 s step over the 4-day run window (t = 0..345600 s inclusive ->
5761 data rows).  Each PHOTOL slot column is the audit-folded sum

    slot_j(t) = j_scale * sum(scale_c * interp_c(t))   over its channels

with interp_c the linear interpolation of the channel's diurnal J table
between hourly nodes.  Slots with no audit mapping — and slots whose only
channels carry scale 0.0 — are constant 0 columns.

Input formats (pinned against the real files, Task 2):

- julia_runner/data/photolysis_j_diurnal_geoschem.csv — header
  ``t_s,<168 Pj_*> channels``; t_s in SECONDS, 96 hourly nodes
  (0..342000 s) spanning the full 4-day window (no wrap needed).  The
  brief's "hours?" question resolves to: seconds, first column named t_s.
- julia_runner/output/data/geoschem_fullchem_tuvx/
  photolysis_mapping_audit.csv — columns ``channel,...,channel_name,
  scale,...``; ``channel`` is the mechanism PHOTOL slot number (1..177,
  168 mapped == exactly the PHOTOL slots gckpp_Rates.F90 references),
  ``channel_name`` the J-table column, ``scale`` the fold scale.

Interpolation reproduces BoxCore.jl:368-382 (`apply_photolysis!`)
EXACTLY, node-boundary behavior included (0-based here, 1-based in Julia):

    dt      = ptimes[2] - ptimes[1]                      # uniform hourly
    lo      = clamp(floor(t / dt), 0, n_nodes - 2)
    frac    = clamp((t - ptimes[lo]) / dt, 0.0, 1.0)
    value   = (1 - frac) * v_lo + frac * v_hi

so an interior node boundary t=k*dt takes the node's own value from the
NEXT segment (lo advanced, frac = 0), and t past the last node holds it
(clamped lo, frac = 1).  The per-channel scale multiplies the interpolated
value and j_scale multiplies the channel sum AFTER the loop — the same
order BoxCore applies.

j_scale = 1.0 and NO cap are literal facts of the 14.8.0 reference run:
j_scale is hard-pinned 1.0 at the BoxCore call site
(julia_runner/drivers/het_box.jl:612, `j_scale = 1.0`) and the 1480
mechanism YAMLs carry no photolysis cap keys (a key-level grep for
`cap:` over both freezes counts 0; BoxCore skips the min() unless a cap
is set, `isnan(ph.kin.cap) || ...`), so no capping is implemented here
either.
"""

import argparse
import csv
import math
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent.parent.parent

DEFAULT_J_CSV = (REPO_ROOT / "julia_runner" / "data" /
                 "photolysis_j_diurnal_geoschem.csv")
DEFAULT_AUDIT_CSV = (REPO_ROOT / "julia_runner" / "output" / "data" /
                     "geoschem_fullchem_tuvx" / "photolysis_mapping_audit.csv")

# 4-day run window on the 60 s refresh grid (5761 rows, t = 0..345600 s
# inclusive); 177 = the mechanism's PHOTOL slot count (audit channel max).
T_END_S = 345600.0
DT_S = 60.0
N_SLOTS = 177


def load_jtable(j_csv):
    """Return (ptimes, channel names, per-node channel values)."""
    with open(j_csv, newline="") as fh:
        reader = csv.reader(fh)
        header = next(reader)
        if not header or header[0] != "t_s":
            sys.exit(f"slot_j_table: {j_csv}: expected 't_s' first column, "
                     f"got {header[:1]}")
        channels = header[1:]
        ptimes = []
        values = []
        for row in reader:
            if not row:
                continue
            ptimes.append(float(row[0]))
            values.append([float(v) for v in row[1:]])
    if len(ptimes) < 2:
        sys.exit(f"slot_j_table: {j_csv}: need >= 2 nodes, got {len(ptimes)}")
    return ptimes, channels, values


def load_audit(audit_csv, channels, n_slots):
    """Return {slot: [(channel column, scale), ...]} from the audit CSV.

    channel/slot-column names pinned from the real file: the PHOTOL slot
    number rides the `channel` column, the J-table column in
    `channel_name`, the fold scale in `scale`.
    """
    col_of = {name: i for i, name in enumerate(channels)}
    slot_channels = {}
    with open(audit_csv, newline="") as fh:
        for row in csv.DictReader(fh):
            slot = int(row["channel"])
            if not 1 <= slot <= n_slots:
                sys.exit(f"slot_j_table: {audit_csv}: audit channel {slot} "
                         f"outside 1..{n_slots}")
            chan = row["channel_name"].strip()
            if chan not in col_of:
                sys.exit(f"slot_j_table: {audit_csv}: channel_name '{chan}' "
                         f"not a column of the J table")
            slot_channels.setdefault(slot, []).append(
                (col_of[chan], float(row["scale"])))
    return slot_channels


def interp_lo_frac(t, ptimes, dt):
    """BoxCore lo/frac (0-based here; BoxCore.jl:369-370 is 1-based).

    Same float ops as Julia's ``clamp(Int(floor(t/dt))+1, 1, n-1)`` /
    ``clamp((t-ptimes[lo])/dt, 0, 1)``: floor of the division, then clamp.
    """
    lo = min(max(int(math.floor(t / dt)), 0), len(ptimes) - 2)
    frac = (t - ptimes[lo]) / dt
    if frac < 0.0:
        frac = 0.0
    elif frac > 1.0:
        frac = 1.0
    return lo, frac


def main(j_csv, audit_csv, out_csv, j_scale=1.0,
         t_end=T_END_S, dt=DT_S, n_slots=N_SLOTS):
    """Fold the audit-mapped channels of the diurnal J table -> out_csv."""
    ptimes, channels, values = load_jtable(j_csv)
    slot_channels = load_audit(audit_csv, channels, n_slots)

    # Node spacing from the first two nodes, exactly like BoxCore's
    # `dt_step = ptimes[2] - ptimes[1]` (the real table is a uniform hourly
    # grid; a non-uniform table would mis-interpolate here the same way it
    # would in BoxCore — mirrored, not "fixed").
    dt_node = ptimes[1] - ptimes[0]

    header = ["t_s"] + [f"slot_{i}" for i in range(1, n_slots + 1)]
    n_steps = int(round(t_end / dt))  # 345600/60 -> 5760 -> 5761 rows
    with open(out_csv, "w", newline="") as fh:
        writer = csv.writer(fh)
        writer.writerow(header)
        for k in range(n_steps + 1):
            t = k * dt
            lo, frac = interp_lo_frac(t, ptimes, dt_node)
            v_lo, v_hi = values[lo], values[lo + 1]
            row = [str(int(t))]
            for slot in range(1, n_slots + 1):
                jv = 0.0
                for col, scale in slot_channels.get(slot, ()):
                    jv += scale * ((1.0 - frac) * v_lo[col]
                                   + frac * v_hi[col])
                jv = j_scale * jv
                row.append(f"{jv:.6e}")
            writer.writerow(row)
        n_rows = n_steps + 1
    print(f"slot_j_60s: {n_rows} rows x {n_slots} slot columns "
          f"({len(slot_channels)} mapped slots) -> {out_csv}")
    return n_rows


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--j-csv", default=str(DEFAULT_J_CSV),
                    help="diurnal photolysis J table (t_s seconds + channels)")
    ap.add_argument("--audit-csv", default=str(DEFAULT_AUDIT_CSV),
                    help="photolysis mapping audit (channel/channel_name/scale)")
    ap.add_argument("--out-csv", required=True, help="output slot table CSV")
    ap.add_argument("--j-scale", type=float, default=1.0,
                    help="global J scale (reference run pins 1.0)")
    args = ap.parse_args()
    main(args.j_csv, args.audit_csv, args.out_csv, j_scale=args.j_scale)
