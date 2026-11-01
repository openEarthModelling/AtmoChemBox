#!/usr/bin/env python
"""TUV-x photolysis J-value generation for the WRF-Chem converted mechanisms.

Two modes, ONE output schema (CSV):

  frozen   python scripts/tuv_photolysis.py [--sza-deg 30] [--esd-au 1.014]
           [--out julia_runner/data/photolysis_j.csv]
           One TUV-x snapshot (defaults: SZA 30 deg = mid-latitude summer noon,
           Earth-Sun distance 1.014 AU = July). Writes exactly ONE table row
           with t_s = 0.

  diurnal  python scripts/tuv_photolysis.py --diurnal [--lat 40] [--lon 0]
           [--start 2026-07-01] [--days 4] [--step-min 60]
           One row per time step, driven by pvlib solar positions; night rows
           (apparent zenith >= 90 deg) are all zero.

  geoschem  python scripts/tuv_photolysis.py --geoschem [--lat 40] [--lon 0]
            [--start 2026-07-01] [--days 4] [--step-min 60]
            Same scenario/CSV schema as --diurnal, but the 168 columns are the
            GEOS-Chem fullchem v14.5.0 PHOTOL(N) channels mapped onto tuv_5_4
            reactions by scripts/geoschem_tuvx_mapping.py (3 tiers, GC j2j
            referenced; per-channel scale x J).  Writes
            julia_runner/data/photolysis_j_diurnal_geoschem.csv (+ _solar_ sidecar) and
            the audit CSV under julia_runner/output/data/geoschem_fullchem_tuvx/.  The
            frozen suite outputs above are untouched by this mode.

CSV schema (shared with julia_runner/drivers/wrf_box.jl — one parser serves both modes, a
frozen table is simply a single-row diurnal table):

    t_s,<channel 1>,...,<channel N>     # channels sorted alphabetically
    0.0,<J>,...,<J>                     # values in %.6e

Both modes also write a solar-geometry SIDECAR next to the J table
(photolysis_solar.csv frozen / photolysis_solar_diurnal.csv diurnal):

    t_s,apparent_zenith_deg,earth_sun_distance_au

The sidecar persists the pvlib values that actually drove TUV-x, so figures
can show the exact forcing inputs instead of a later recomputation (which
could drift with the pvlib version or the spa-vs-default algorithm choice).

Channel-mapping provenance (CHANNEL_MAP below):
  * KEYS (Pj_* names) come from the WRF mechanisms themselves: the .eqn files
    reference photolysis as j(Pj_xxx) (optionally scaled). The 42 entries are
    exactly the union of the channels referenced by all 29 WRF mechanisms
    (verified 1:1 by census, no gaps either way).
  * Chlorine block (Pj_cl2/Pj_hocl/Pj_clno2/Pj_fmcl; used by the chlorine
    chemistry of racm_soa_vbs_het and cb05_sorg_aq/cb05_sorg_vbs_aq): the
    first three have exact TUV-x labels. Pj_fmcl is FMCL = formyl chloride
    (HCOCl), the RACM surrogate for the stabilized Cl + alkene adduct
    (formed by ETE/OLT/OLI/ISO + CL; lost via photolysis CL+CO+HO2 and
    OH + FMCL -> CL+CO+H2O). tuv_5_4 has no ClCHO/HCOCl channel — its
    nearest structural relative, phosgene CCl2O, photolyzes only in the
    far UV-B and would be a badly slow surrogate — so Pj_fmcl maps to None
    and is reported as J = 0.0 (formyl-chloride photolysis switched off in
    the box driver rather than approximated by an unphysical rate).
  * VALUES (TUV-x reaction labels such as "NO2+hv->NO+O(3P)") must match the
    TUV-x built-in photolysis set (tuv_5_4.json, 109 reactions, resolved by
    the musica package); build_evaluator() validates every label at startup.
  * The key->value pairing is hand-curated atmospheric-chemistry judgment:
    each lumped WRF family is matched to the closest explicit TUV-x reaction
    (approximations annotated inline). WRF's own photolysis modules are absent
    from the checkout, so there was nothing to transcribe; the mechanism-side
    .tuv.jmap files (mozart family only) target WRF's TUV numbering, not
    TUV-x labels.
"""

from __future__ import annotations

import argparse
import csv
import math
import os
import sys

from musica.tuvx.v54 import get_tuvx_calculator

HERE = os.path.dirname(os.path.abspath(__file__))
NIGHT_ZENITH_DEG = 90.0

# WRF photolysis channel -> TUV-x photolysis reaction name (see the module
# docstring for provenance). Approximations for lumped families are annotated.
CHANNEL_MAP = {
    "Pj_no2":      "NO2+hv->NO+O(3P)",
    "Pj_o31d":     "O3+hv->O2+O(1D)",
    "Pj_o33p":     "O3+hv->O2+O(3P)",
    "Pj_O2":       "O2+hv->O+O",
    "Pj_o2":       "O2+hv->O+O",
    "Pj_h2o2":     "H2O2+hv->OH+OH",
    "Pj_ch2or":    "CH2O+hv->H+HCO",          # HCHO radical channel
    "Pj_ch2om":    "CH2O+hv->H2+CO",          # HCHO molecular channel
    "Pj_ch3o2h":   "CH3OOH+hv->CH3O+OH",      # MEOH/ROOH-class peroxide proxy
    "Pj_hno3":     "HNO3+hv->OH+NO2",
    "Pj_hno2":     "HNO2+hv->OH+NO",
    "Pj_hno4":     "HNO4+hv->HO2+NO2",
    "Pj_HNO4_2":   "HNO4+hv->HO2+NO2",
    "Pj_no3o":     "NO3+hv->NO2+O(3P)",
    "Pj_no3o2":    "NO3+hv->NO+O2",
    "Pj_n2o5":     "N2O5+hv->NO2+NO3",
    "Pj_N2O5":     "N2O5+hv->NO2+NO3",
    "Pj_PAN":      "PAN+hv->CH3CO(OO)+NO2",
    "Pj_pan":      "PAN+hv->CH3CO(OO)+NO2",
    "Pj_ACET":     "CH3COCH3+hv->CH3CO+CH3",  # acetone
    "Pj_ch3coch3": "CH3COCH3+hv->CH3CO+CH3",
    "Pj_MGLO":     "CH3COCHO+hv->CH3CO+HCO",  # methylglyoxal
    "Pj_ch3cocho": "CH3COCHO+hv->CH3CO+HCO",
    "Pj_ch3cho":   "CH3CHO+hv->CH3+HCO",
    "Pj_gly":      "CHOCHO+hv->HCO+HCO",      # glyoxal radical channel
    "Pj_hcocho":   "CHOCHO+hv->HCO+HCO",
    "Pj_glyald":   "HOCH2CHO+hv->CH2OH+HCO",  # glycolaldehyde
    "Pj_hcochob":  "HOCH2CHO+hv->CH2OH+HCO",
    "Pj_hcochest": "HOCH2CHO+hv->CH3OH+CO",
    "Pj_hyac":     "CH2(OH)COCH3+hv->CH3CO+CH2(OH)",  # hydroxyacetone
    "Pj_mvk":      "MVK+hv->Products",
    "Pj_macr":     "CH2=C(CH3)CHO+hv->Products",      # methacrolein
    "Pj_mek":      "CH3COCH2CH3+hv->CH3CO+CH2CH3",    # MEK
    "Pj_ch3coc2h5": "CH3COCH2CH3+hv->CH3CO+CH2CH3",
    "Pj_pooh":     "HOCH2OOH+hv->CH2(OH)O+OH",        # higher peroxide proxy
    "Pj_n2o":      "N2O+hv->N2+O(1D)",
    "Pj_ch3coo2h": "CH3COOOH+hv->Products",           # peracetic acid
    "Pj_ch3ono2":  "CH3ONO2+hv->CH3O+NO2",
    # Chlorine block (racm_soa_vbs_het; also cb05_sorg_aq/cb05_sorg_vbs_aq).
    # A None value = no TUV-x channel exists; surface_j reports J = 0.0.
    "Pj_cl2":      "Cl2+hv->Cl+Cl",
    "Pj_hocl":     "HOCl+hv->HO+Cl",
    "Pj_clno2":    "ClNO2+hv->Cl+NO2",
    "Pj_fmcl":     None,                       # formyl chloride (HCOCl); no
                                               # ClCHO channel in tuv_5_4 —
                                               # see docstring
}


def build_evaluator():
    """Create the TUV-x calculator and validate the channel mapping.

    Returns (calculator, column_of_label) where column_of_label maps a TUV-x
    reaction label to its position in the returned rate-constant vector.
    """
    tuvx = get_tuvx_calculator()
    column = {label: i for i, label in enumerate(tuvx.photolysis_rate_names)}
    missing = sorted({t for t in CHANNEL_MAP.values()
                      if t is not None and t not in column})
    if missing:
        sys.exit(f"tuv_photolysis: reactions not in the TUV-x config: {missing}")
    return tuvx, column


def surface_j(tuvx, column: dict, sza_deg: float, esd_au: float) -> dict[str, float]:
    """One TUV-x evaluation -> surface-layer J for every channel.

    Night short-circuits to all zeros without evaluating. The surface is the
    lowest vertical layer: TUV-x grids run bottom-up, so index 0 of the
    midpoint dimension (or of the edge grid when midpoints are absent).
    """
    if sza_deg >= NIGHT_ZENITH_DEG:
        return {ch: 0.0 for ch in CHANNEL_MAP}
    ds = tuvx.run(sza=math.radians(sza_deg), earth_sun_distance=esd_au)
    v = ds["photolysis_rate_constants"]
    vert = "vertical_midpoint" if "vertical_midpoint" in v.dims else "vertical_edge"
    surf = v.isel({vert: 0})                      # bottom-up: index 0 = surface
    return {ch: 0.0 if target is None else float(surf.values[column[target]])
            for ch, target in CHANNEL_MAP.items()}


def solar_geometry(times, lat: float, lon: float):
    """pvlib apparent zenith (deg) and Earth-Sun distance (AU) per timestamp.

    pvlib is imported lazily so the frozen mode runs without it installed.
    """
    import pvlib

    get_pos = getattr(pvlib.solarposition, "get_spa", None) \
        or pvlib.solarposition.get_solarposition
    sp = get_pos(times, lat, lon)
    return sp["apparent_zenith"], pvlib.solarposition.nrel_earthsun_distance(times)


def write_table(path: str, rows: list[tuple[float, dict[str, float]]]) -> None:
    """Write the shared CSV schema: t_s + one column per channel (sorted)."""
    channels = sorted(CHANNEL_MAP)
    with open(path, "w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["t_s", *channels])
        for t_s, row in rows:
            writer.writerow([f"{t_s:.0f}", *(f"{row[ch]:.6e}" for ch in channels)])


def write_solar(path: str, rows: list[tuple[float, float, float]]) -> None:
    """Write the solar-geometry sidecar (see module docstring): one
    (t_s, apparent zenith deg, Earth-Sun distance AU) row per J-table row."""
    with open(path, "w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["t_s", "apparent_zenith_deg", "earth_sun_distance_au"])
        for t_s, zen, esd in rows:
            writer.writerow([f"{t_s:.0f}", f"{zen:.6f}", f"{esd:.10f}"])


def run_frozen(args) -> None:
    """Single TUV-x snapshot -> one-row CSV (t_s = 0)."""
    tuvx, column = build_evaluator()
    row = surface_j(tuvx, column, args.sza_deg, args.esd_au)
    bad = sorted(ch for ch, j in row.items() if not math.isfinite(j) or j < 0)
    if bad:
        sys.exit(f"tuv_photolysis: non-physical J for {bad} at SZA {args.sza_deg} deg")
    for ch in sorted(CHANNEL_MAP):
        print(f"  {ch:14s} J = {row[ch]:.4e}")
    out = os.path.abspath(args.out)
    os.makedirs(os.path.dirname(out), exist_ok=True)
    write_table(out, [(0.0, row)])
    sidecar = os.path.join(os.path.dirname(out), "photolysis_solar.csv")
    write_solar(sidecar, [(0.0, args.sza_deg, args.esd_au)])
    print(f"wrote {out} (1 row x {len(row)} channels, SZA {args.sza_deg} deg, "
          f"ESD {args.esd_au} AU)")
    print(f"wrote {sidecar} (solar sidecar, 1 row)")


def run_diurnal(args) -> None:
    """Hourly J table over multiple days: pvlib solar positions drive TUV-x."""
    import datetime as dt

    import pandas as pd

    tuvx, column = build_evaluator()
    start = dt.datetime.fromisoformat(args.start + "T00:00:00+00:00")
    n_steps = int(round(args.days * 24 * 60 / args.step_min))
    times = pd.date_range(start, periods=n_steps, freq=f"{args.step_min:g}min")
    zenith, esd = solar_geometry(times, args.lat, args.lon)

    rows = []
    solar_rows = []
    for i, ts in enumerate(times):
        sza = float(zenith.iloc[i])
        esd_i = float(esd.iloc[i])
        row = surface_j(tuvx, column, sza, esd_i)
        t_s = (ts - start).total_seconds()
        rows.append((t_s, row))
        solar_rows.append((t_s, sza, esd_i))
        print(f"  {ts:%m-%d %H:%M}  sza={sza:6.2f}  J_no2={row['Pj_no2']:.3e}")

    out = os.path.abspath(os.path.join(HERE, "..", "julia_runner", "data", "photolysis_j_diurnal.csv"))
    write_table(out, rows)
    print(f"wrote {out} ({len(rows)} rows x {len(CHANNEL_MAP)} channels, "
          f"{args.days} days from {args.start} UTC, lat {args.lat} lon {args.lon}, "
          f"step {args.step_min:g} min)")
    sidecar = os.path.join(os.path.dirname(out), "photolysis_solar_diurnal.csv")
    write_solar(sidecar, solar_rows)
    print(f"wrote {sidecar} (solar sidecar, {len(solar_rows)} rows)")


def _load_geoschem_mapping():
    """Import the GEOS-Chem mapping companion module (same directory)."""
    try:
        import geoschem_tuvx_mapping
    except ImportError:
        sys.path.insert(0, HERE)
        import geoschem_tuvx_mapping
    return geoschem_tuvx_mapping


def write_table_channels(path: str, rows: list[tuple[float, dict[str, float]]],
                         channels: list[str]) -> None:
    """write_table for an explicit channel list (geoschem mode): the shared
    CSV schema, channels sorted alphabetically, values in %.6e."""
    channels = sorted(channels)
    with open(path, "w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["t_s", *channels])
        for t_s, row in rows:
            writer.writerow([f"{t_s:.0f}", *(f"{row[ch]:.6e}" for ch in channels)])


def run_geoschem(args) -> None:
    """Diurnal J table for the GEOS-Chem fullchem PHOTOL channels.

    Same scenario, code paths and CSV schema as run_diurnal, but each of the
    168 columns is a PHOTOL(N) channel: value = scale x J(tuv reaction) per
    scripts/geoschem_tuvx_mapping.py (J = 0.0 for the zero channels and at
    night).  Also writes the mapping audit CSV.  Staging outputs only — the
    frozen suite tables are never touched by this mode.
    """
    import datetime as dt

    import pandas as pd

    gmap = _load_geoschem_mapping()
    tuvx = get_tuvx_calculator()
    column = {label: i for i, label in enumerate(tuvx.photolysis_rate_names)}
    eqn_channels = gmap.parse_eqn_channels()
    report = gmap.validate(tuv_labels=set(column), eqn_channels=eqn_channels)
    print("geoschem mapping validated:", report)

    entries = sorted(gmap.GC_TUVX_MAP.items())
    start = dt.datetime.fromisoformat(args.start + "T00:00:00+00:00")
    n_steps = int(round(args.days * 24 * 60 / args.step_min))
    times = pd.date_range(start, periods=n_steps, freq=f"{args.step_min:g}min")
    zenith, esd = solar_geometry(times, args.lat, args.lon)

    rows = []
    solar_rows = []
    for i, ts in enumerate(times):
        sza = float(zenith.iloc[i])
        esd_i = float(esd.iloc[i])
        vec = None
        if sza < NIGHT_ZENITH_DEG:
            ds = tuvx.run(sza=math.radians(sza), earth_sun_distance=esd_i)
            v = ds["photolysis_rate_constants"]
            vert = "vertical_midpoint" if "vertical_midpoint" in v.dims else "vertical_edge"
            vec = v.isel({vert: 0}).values          # bottom-up: index 0 = surface
        row = {}
        for _, m in entries:
            if vec is None or m["tuv_reaction"] is None:
                row[m["channel_name"]] = 0.0
            else:
                row[m["channel_name"]] = m["scale"] * float(vec[column[m["tuv_reaction"]]])
        bad = sorted(n for n, j in row.items() if not math.isfinite(j) or j < 0)
        if bad:
            sys.exit(f"tuv_photolysis --geoschem: non-physical J for {bad} at {ts}")
        t_s = (ts - start).total_seconds()
        rows.append((t_s, row))
        solar_rows.append((t_s, sza, esd_i))
        print(f"  {ts:%m-%d %H:%M}  sza={sza:6.2f}  J_no2={row['Pj_no2']:.3e}")

    outdir = os.path.abspath(os.path.join(HERE, "..", "julia_runner", "data"))
    out = os.path.join(outdir, "photolysis_j_diurnal_geoschem.csv")
    write_table_channels(out, rows, gmap.channel_names())
    print(f"wrote {out} ({len(rows)} rows x {len(gmap.GC_TUVX_MAP)} channels, "
          f"{args.days} days from {args.start} UTC, lat {args.lat} lon {args.lon}, "
          f"step {args.step_min:g} min)")
    sidecar = os.path.join(outdir, "photolysis_solar_diurnal_geoschem.csv")
    write_solar(sidecar, solar_rows)
    print(f"wrote {sidecar} (solar sidecar, {len(solar_rows)} rows)")

    j2j = gmap.parse_j2j()
    # REPO-rooted, NOT derived from outdir (the data/ dir): the audit is a
    # conversion-time artifact of output/, like geoschem_tuvx_photolysis.py's
    # AUDIT_CSV. (a2 2026-11-01 had derived it from outdir, landing the file
    # under julia_runner/data/output/data/ after the data/ split.)
    audit_dir = os.path.abspath(os.path.join(
        HERE, "..", "julia_runner", "output", "data", "geoschem_fullchem_tuvx"))
    os.makedirs(audit_dir, exist_ok=True)
    audit = os.path.join(audit_dir, "photolysis_mapping_audit.csv")
    with open(audit, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["channel", "equation", "j2j_reaction", "j2j_factor",
                    "j2j_band", "tier", "tuv_reaction", "channel_name",
                    "scale", "scale_method", "rationale"])
        for c, m in entries:
            j = j2j.get(c, ("", "", ""))
            w.writerow([c, " | ".join(eqn_channels.get(c, [])), j[0], j[1],
                        j[2], m["tier"], m["tuv_reaction"] or "",
                        m["channel_name"], m["scale"], m["scale_method"],
                        m["rationale"]])
    print(f"wrote {audit} (mapping audit, {len(entries)} rows)")


def parse_args(argv=None):
    ap = argparse.ArgumentParser(
        description="Generate TUV-x photolysis J tables for the WRF box driver "
                    "(CSV; frozen = single-row table, --diurnal = hourly grid). "
                    "See the module docstring for the channel-mapping provenance.")
    ap.add_argument("--out", default=os.path.join(HERE, "..", "julia_runner", "data", "photolysis_j.csv"),
                    help="frozen-mode output CSV (default: julia_runner/data/photolysis_j.csv)")
    ap.add_argument("--sza-deg", type=float, default=30.0,
                    help="solar zenith angle in degrees (30 = mid-latitude summer noon)")
    ap.add_argument("--esd-au", type=float, default=1.014,
                    help="Earth-Sun distance in astronomical units (July)")
    ap.add_argument("--diurnal", action="store_true",
                    help="generate an hourly J table over multiple days using pvlib "
                         "solar positions (writes julia_runner/data/photolysis_j_diurnal.csv)")
    ap.add_argument("--geoschem", action="store_true",
                    help="diurnal J table for the GEOS-Chem fullchem PHOTOL(N) "
                         "channels mapped onto tuv_5_4 (writes "
                         "julia_runner/data/photolysis_j_diurnal_geoschem.csv + audit; "
                         "see scripts/geoschem_tuvx_mapping.py)")
    ap.add_argument("--lat", type=float, default=40.0,
                    help="site latitude in degrees (diurnal mode)")
    ap.add_argument("--lon", type=float, default=0.0,
                    help="site longitude in degrees; 0 makes UTC equal local solar time")
    ap.add_argument("--start", default="2026-07-01",
                    help="UTC start date YYYY-MM-DD (diurnal mode)")
    ap.add_argument("--days", type=float, default=4.0,
                    help="simulation length in days (diurnal mode)")
    ap.add_argument("--step-min", type=float, default=60.0,
                    help="table time step in minutes (diurnal mode)")
    return ap.parse_args(argv)


def main(argv=None):
    args = parse_args(argv)
    if args.geoschem:
        run_geoschem(args)
    elif args.diurnal:
        run_diurnal(args)
    else:
        run_frozen(args)


if __name__ == "__main__":
    main()
