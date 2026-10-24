#!/usr/bin/env python
"""TUV-x photolysis J-value generation for the WRF-Chem converted mechanisms.

Uses the NCAR musica Python package: `musica.tuvx.v54.get_tuvx_calculator()`
builds the standard TUV-x v5.4 setup (grids, atmospheric profiles, radiators,
the tuv_5_4.json reaction set — 109 photolysis reactions) with package-resolved
configuration. Maps the computed clear-sky surface J values onto WRF `Pj_*`
channel names and writes julia/photolysis_j.json for julia/wrf_box.jl.

    python scripts/tuv_photolysis.py [--sza-deg 30] [--esd-au 1.014]
        [--out julia/photolysis_j.json]

The mapping follows atmospheric chemistry practice: each WRF channel is a lumped
family matched to the closest TUV-x reaction (annotated per entry). Scale factors
the WRF .eqn applies (e.g. 3.7*j(Pj_PAN)) live in the mechanism YAML and are
applied by the Julia driver, not here.

Run conditions (defaults): mid-latitude summer clear sky, SZA 30 deg, Earth-Sun
distance 1.014 AU (July). Surface-layer J values are taken from the TUV-x
vertical grid (the layer with the lowest altitude).
"""

import argparse
import json
import math
import os
import sys

from musica.tuvx.v54 import get_tuvx_calculator

# WRF photolysis channel -> TUV-x photolysis reaction name (tuv_5_4 config).
# Approximations for lumped families are annotated.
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
}


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out", default=os.path.join(here, "..", "julia", "photolysis_j.json")
                    if (here := os.path.dirname(os.path.abspath(__file__))) else
                    "julia/photolysis_j.json")
    ap.add_argument("--sza-deg", type=float, default=30.0,
                    help="solar zenith angle in degrees (30 = mid-latitude summer noon)")
    ap.add_argument("--esd-au", type=float, default=1.014,
                    help="Earth-Sun distance in astronomical units (July)")
    args = ap.parse_args()

    tuvx = get_tuvx_calculator()
    names = list(tuvx.photolysis_rate_names)
    label_to_index = {n: i for i, n in enumerate(names)}

    missing_labels = sorted({t for t in CHANNEL_MAP.values() if t not in label_to_index})
    if missing_labels:
        sys.exit(f"tuv_photolysis: reactions not in the TUV-x config: {missing_labels}")

    ds = tuvx.run(sza=math.radians(args.sza_deg), earth_sun_distance=args.esd_au)

    var_name = "photolysis_rate_constants"
    if var_name not in ds:
        sys.exit(f"tuv_photolysis: '{var_name}' not in TUV-x output; has {list(ds.data_vars)}")
    v = ds[var_name]
    # Vertical coordinate: pick the midpoint dimension and the lowest-altitude layer.
    vert_dim = "vertical_midpoint" if "vertical_midpoint" in v.dims else v.dims[-1]
    alt_names = [c for c in ds.coords if "alt" in c.lower() or "height" in c.lower()]
    if alt_names:
        alt = ds.coords[alt_names[0]].values
        if alt.ndim > 1:
            alt = alt.reshape(-1)[: v.sizes[vert_dim]]
        surface_idx = int(alt[: len(alt)] .argmin()) if len(alt) == v.sizes[vert_dim] else 0
        surface_alt = float(alt[surface_idx]) if len(alt) > surface_idx else float("nan")
    else:
        surface_idx = 0
        surface_alt = float("nan")
    surface = v.isel({vert_dim: surface_idx})

    jvals = {}
    for channel, tname in sorted(CHANNEL_MAP.items()):
        j = float(surface.values[label_to_index[tname]])
        if not math.isfinite(j) or j < 0:
            sys.exit(f"tuv_photolysis: non-physical J for {channel} ({tname}): {j}")
        jvals[channel] = j
        print(f"  {channel:14s} J = {j:.4e}  [{tname}]")

    out = os.path.abspath(args.out)
    os.makedirs(os.path.dirname(out), exist_ok=True)
    with open(out, "w") as f:
        json.dump(jvals, f, indent=2, sort_keys=True)
    print(f"\nwrote {out} ({len(jvals)} channels, SZA {args.sza_deg} deg, "
          f"ESD {args.esd_au} AU, surface layer index {surface_idx}"
          + (f" at {surface_alt:.3f} km" if math.isfinite(surface_alt) else "") + ")")


if __name__ == "__main__":
    main()
