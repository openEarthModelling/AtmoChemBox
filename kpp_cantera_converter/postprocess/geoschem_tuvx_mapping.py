"""GEOS-Chem fullchem v14.5.0 PHOTOL(N) -> TUV-x (tuv_5_4) reaction mapping.

Companion module for ``tuv_photolysis.py --geoschem`` and for the phase-2
freeze script (``scripts/geoschem_tuvx_photolysis.py``).  It maps each of the
168 unique photolysis channels of ``origin_mechanisms/geoschem_14.5.0/fullchem_gas.eqn``
onto ONE of the 109 photolysis reactions of the stock TUV-x ``tuv_5_4``
config — no TUV-x config edits, no new cross-section files.

Mapping source (GC-referenced, three tiers)
-------------------------------------------
GEOS-Chem does not carry per-channel cross sections: ``FJX_j2j.dat`` maps each
PHOTOL channel to a FAST-JX *band* plus a factor, and GC computes
``J(channel) = factor * J(band)``.  The mapping here approximates ``J(band)``
by a tuv_5_4 reaction:

* tier 1 — j2j-anchor / distinct channel (71 channels): tuv_5_4 has the exact
  reactant (usually the exact product branch).  Scale 1.0: the TUV-x channel
  is branch-specific, which supersedes j2j band-split factors wherever j2j
  splits one band across channels (NO3 0.886/0.114, HNO4 0.950, BrNO3
  0.850/0.150, MPN 0.950, HAC 0.600 — each documented in the row rationale).
* tier 2 — family analog (75 channels): GC lumps a family onto one band
  (simple ROOH on /CH3OOH/, C4+ alkyl nitrates on /CH3NO3/, multifunctional
  hydroxy-carbonyl-peroxides on /PrAldP/, ...).  The tuv reaction is the
  analog of the *band*, and the scale is the official j2j factor when the
  band is split (MVK 0.6/0.2/0.2, HNO4 minor 0.05, MPN minor 0.05, ETP 0.5,
  BALD 0.06), the computed Acet-b branch ratio for the acetone band split
  (channel 77, scale_method ``xsec-ratio`` — see :func:`acetone_branch_ratio`),
  else 1.0.
* tier 3 — LSQ proxy / zero (22 channels): no band semantics available in
  tuv_5_4 (mostly higher iodine oxides and mixed dihalides) -> nearest proxy
  at scale 1.0, or an explicit J = 0.0 column when physics says the surface
  value is ~0 (NO, OCS, H2SO4), FAST-JX itself assigns a blank band (aerosol
  nitrate NIT/NITs, channels 130-133; Pj_fmcl precedent), or the j2j band
  has no X-section rows of its own (ALD2's /ActAlx/ molecular branch,
  channel 62 — FJX_spec.dat lines 594-597: "ActAlx (b) = CH4+CO <<<only
  short wavelength ... Qb = 0 in trop ... Can be dropped from most models
  (J=1e-14)").

Why no daylight-LSQ scales (MCM recipe): the MCM work fit a proxy to an
independent analytic J expression of the target channel.  GC channels have no
such expression — reproducing one would require running FAST-JX itself — so
every non-unity scale here is an official FJX_j2j factor, never a fit.  The
one exception is channel 77's ``xsec-ratio``: a band property (the Acet-b /
Acet-a cross-section ratio) computed directly from the FJX_spec.dat X-section
tables, not a fit to J values.

Channel naming: the suite ``Pj_*`` name is reused when the chosen tuv
reaction is that suite channel's reaction (e.g. 11 -> Pj_no2); all other
channels mint a new ``Pj_*`` name derived from the GC species / j2j band
(Pj_ppn, Pj_hpethnl, Pj_r4n2, ...).  Names are unique across the table.

Provenance of inputs
--------------------
* ``fullchem_gas.eqn`` — channel equations (parsed by :func:`parse_eqn_channels`).
* ``/data/GEOSChem/ExtData/CHEM_INPUTS/CLOUD_J/v2025-01/FJX_j2j.dat`` — band /
  factor reference.  GC 14.5.0's run template points at FAST_JX/v2024-05,
  whose FJX_j2j.dat was NOT fetchable (S3 403/404 on every mirror tried; see
  the P2 report).  The official successor CLOUD_J/v2025-01 (2025-03-15) is
  used instead: verified identical to the local FAST_JX/v2021-10 file for
  every shared channel 1-166 (zero band/factor/reaction diffs) and carrying
  the official band assignments for the monoterpene channels 167-177 that
  v2021-10 predates (all f=1.000 on /PPN/, /CH3OOH/, /ActAld/, /MGlyxl/).
"""

from __future__ import annotations

import collections
import os
import re

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))
EQN_PATH = os.path.join(
    REPO, "origin_mechanisms", "geoschem_14.5.0", "fullchem_gas.eqn"
)
J2J_PATH = "/data/GEOSChem/ExtData/CHEM_INPUTS/CLOUD_J/v2025-01/FJX_j2j.dat"
FJX_SPEC_PATH = "/data/GEOSChem/ExtData/CHEM_INPUTS/FAST_JX/v2021-10/FJX_spec.dat"


def acetone_branch_ratio(path: str = FJX_SPEC_PATH) -> float:
    """J(Acet-b) / J(Acet-a) surface ratio, computed from FJX_spec.dat.

    FJX_j2j splits acetone photolysis over /Acet-a/ (CH3CO+CH3) and /Acet-b/
    (CH3+CH3+CO); tuv_5_4 carries only the Acet-a channel, so GC channel 77
    rides the same TUV-x J scaled by this ratio (GC total = J(a) + J(b) =
    (1 + ratio) x J(a) ~ 1.33 x J(a)).  Computed from the FAST-JX X-section
    tables, not fitted:

    * numerator   — the ``Acet-b 298`` row (surface-temperature member of the
      T-keyed Acet-b tables; the rows already fold in the quantum yield)
    * denominator — the ``Acet-ap999`` row (Acet-a's 0 km / 295 K / 999 hPa
      table, the surface member of its three pressure-keyed tables)
    * weights     — the ``SOL#/cm2/s`` solar-flux row of the same file
      (J ~ sum_lambda sigma(lambda) * F(lambda))
    * bins        — 295, 303, 310, 316, 333 nm: the bins where both bands are
      nonzero AND lambda >= 295 nm (the 267/277 nm bins are excluded — the
      ozone Hartley band attenuates them to insignificance at the surface;
      both bands are zero above 333 nm).

    Per-bin raw ratios (sigma_b/sigma_a) are 0.304 / 0.295 / 0.574 / 1.102 /
    2.474 at 295-333 nm; flux-weighting pulls the aggregate down to the J
    ratio because the flux-weighted cross-section peaks at 295-303 nm.
    FJX_spec.dat's own acetone change note quotes the full FAST-JX result
    "J-b / J-a = 0.28 (0km) to 0.18 (4km)" — consistent with this value once
    its in-T interpolation toward the (lower) 260K-labeled row and true
    surface actinic flux are applied.

    Raises ``ValueError`` when the file is missing or the expected rows
    cannot be located.
    """
    if not os.path.exists(path):
        raise ValueError(f"FJX_spec.dat not found: {path}")
    val = re.compile(r"\d\.\d{3}E[+-]\d{2}")       # 1.053E-20 style data cells
    wlval = re.compile(r"\b\d{3}\.(?=\s|$)")       # '187.' wavelength header
    lines = open(path).read().splitlines()

    wl: list[float] = []
    sol: list[float] = []
    xsec: dict[tuple[str, str], list[float]] = {}
    i = 0
    while i < len(lines):
        if len(wl) < 18 and "w-eff" in lines[i]:
            wl += [float(x) for x in wlval.findall("\n".join(lines[i:i + 3]))]
            i += 3
        elif len(sol) < 18 and "SOL#" in lines[i]:
            sol += [float(x) for x in val.findall("\n".join(lines[i:i + 3]))]
            i += 3
        elif lines[i][:1].isalpha():
            toks = lines[i].split()
            vals = [float(x) for x in val.findall("\n".join(lines[i:i + 3]))]
            if toks[0].startswith("Acet-a") and len(toks[0]) > 6 and len(vals) == 18:
                xsec[("Acet-a", toks[0][6:])] = vals
                i += 3
            elif toks[0] == "Acet-b" and len(vals) == 18:
                xsec[("Acet-b", toks[1])] = vals
                i += 3
            else:
                i += 1
        else:
            i += 1
    if len(wl) != 18 or len(sol) != 18:
        raise ValueError(f"unexpected FJX_spec header sizes: {len(wl)}, {len(sol)}")
    try:
        a = xsec[("Acet-a", "p999")]
        b = xsec[("Acet-b", "298")]
    except KeyError as e:
        raise ValueError(f"acetone X-section rows missing from {path}: {e}") from None
    bins = [k for k in range(18) if a[k] > 0 and b[k] > 0 and wl[k] >= 295.0]
    num = sum(b[k] * sol[k] for k in bins)
    den = sum(a[k] * sol[k] for k in bins)
    if not bins or den <= 0:
        raise ValueError("no overlapping surface bins for the acetone ratio")
    return num / den


try:
    _ACET_B_RATIO = round(acetone_branch_ratio(), 4)
except Exception:
    # FJX_spec.dat unreadable on this host (e.g. outside the cluster): fall
    # back to the value derived from the v2021-10 file so the table below
    # still imports; the audit CSV records the scale actually in effect.
    _ACET_B_RATIO = 0.3263

CH3OOH = "CH3OOH+hv->CH3O+OH"
HYAC = "CH2(OH)COCH3+hv->CH3CO+CH2(OH)"
POOH = "HOCH2OOH+hv->CH2(OH)O+OH"
MGLY = "CH3COCHO+hv->CH3CO+HCO"
ACTALD = "CH3CHO+hv->CH3+HCO"
PRALD = "C2H5CHO+hv->C2H5+HCO"
MENO3 = "CH3ONO2+hv->CH3O+NO2"
ETNO3 = "C2H5ONO2+hv->C2H5O+NO2"
ONIT1 = "2-C4H9ONO2+hv->2-C4H9O+NO2"       # C4 sec-alkyl nitrate analog
MPN = "CH3(OONO2)+hv->CH3OO+NO2"
BRCL = "BrCl+hv->Br+Cl"                    # mixed dihalide analog
I2 = "I2+hv->I+I"
IO = "IO+hv->I+O"

# (channel, tier, tuv reaction or None, channel name, scale, scale_method,
#  rationale)
_TABLE = [
    # ---- tier 1: j2j-anchored exact / distinct channels -----------------
    (1, 1, "O2+hv->O+O", "Pj_O2", 1.0, "distinct-channel",
     "j2j /O2/ f=1.000; exact channel"),
    (2, 1, "O3+hv->O2+O(3P)", "Pj_o33p", 1.0, "distinct-channel",
     "j2j /O3/ f=1.000; exact O(3P) channel"),
    (3, 1, "O3+hv->O2+O(1D)", "Pj_o31d", 1.0, "distinct-channel",
     "j2j /O3(1D)/ f=1.000; exact O(1D) channel"),
    (7, 1, "CH2O+hv->H+HCO", "Pj_ch2or", 1.0, "distinct-channel",
     "j2j /H2COa/ f=1.000; exact radical channel"),
    (8, 1, "CH2O+hv->H2+CO", "Pj_ch2om", 1.0, "distinct-channel",
     "j2j /H2COb/ f=1.000; exact molecular channel"),
    (9, 1, "H2O2+hv->OH+OH", "Pj_h2o2", 1.0, "distinct-channel",
     "j2j /H2O2/ f=1.000; exact"),
    (10, 1, CH3OOH, "Pj_ch3o2h", 1.0, "distinct-channel",
     "MP = CH3OOH; j2j /CH3OOH/ f=1.000; exact"),
    (11, 1, "NO2+hv->NO+O(3P)", "Pj_no2", 1.0, "distinct-channel",
     "j2j /NO2/ f=1.000; exact"),
    (12, 1, "NO3+hv->NO2+O(3P)", "Pj_no3o", 1.0, "distinct-channel",
     "j2j /NO3/ 0.886; TUV-x branch-specific channel supersedes the band split"),
    (13, 1, "NO3+hv->NO+O2", "Pj_no3o2", 1.0, "distinct-channel",
     "j2j /NO3/ 0.114; TUV-x branch-specific channel supersedes the band split"),
    (14, 1, "N2O5+hv->NO2+NO3", "Pj_N2O5", 1.0, "distinct-channel",
     "j2j /N2O5/ f=1.000; exact"),
    (15, 1, "HNO2+hv->OH+NO", "Pj_hno2", 1.0, "distinct-channel",
     "HONO; j2j /HNO2/ f=1.000; exact"),
    (16, 1, "HNO3+hv->OH+NO2", "Pj_hno3", 1.0, "distinct-channel",
     "j2j /HNO3/ f=1.000; exact"),
    (18, 1, "HNO4+hv->HO2+NO2", "Pj_hno4", 1.0, "distinct-channel",
     "j2j /HNO4/ 0.950 for this HO2+NO2 branch; TUV-x channel is branch-specific"),
    (19, 1, "ClONO2+hv->Cl+NO3", "Pj_clno3a", 1.0, "distinct-channel",
     "ClNO3 = ClONO2; j2j /ClNO3a/ f=1.000; exact"),
    (20, 1, "ClONO2+hv->ClO+NO2", "Pj_clno3b", 1.0, "distinct-channel",
     "j2j /ClNO3b/ f=1.000; exact"),
    (21, 1, "ClNO2+hv->Cl+NO2", "Pj_clno2", 1.0, "distinct-channel",
     "j2j /ClNO2/ f=1.000; exact"),
    (22, 1, "Cl2+hv->Cl+Cl", "Pj_cl2", 1.0, "distinct-channel",
     "j2j /Cl2/ f=1.000; exact"),
    (23, 1, "Br2+hv->Br+Br", "Pj_br2", 1.0, "distinct-channel",
     "j2j /Br2/ f=1.000; exact"),
    (24, 1, "HOCl+hv->HO+Cl", "Pj_hocl", 1.0, "distinct-channel",
     "j2j /HOCl/ f=1.000; exact"),
    (25, 1, "OClO+hv->Products", "Pj_oclo", 1.0, "distinct-channel",
     "j2j /OClO/ f=1.000; exact reactant (TUV-x lumps OClO products)"),
    (26, 1, "ClOOCl+hv->Cl+ClOO", "Pj_cl2o2", 1.0, "distinct-channel",
     "Cl2O2; j2j /Cl2O2/ f=1.000; exact"),
    (27, 1, "ClO+hv->Cl+O(3P)", "Pj_clo", 1.0, "distinct-channel",
     "j2j /ClO/ f=1.000; O(3P) channel chosen (dominant actinic-UV branch; "
     "the O(1D) channel also exists in tuv_5_4)"),
    (28, 1, "BrO+hv->Br+O", "Pj_bro", 1.0, "distinct-channel",
     "j2j /BrO/ f=1.000; exact"),
    (29, 1, "BrONO2+hv->Br+NO3", "Pj_brno3a", 1.0, "distinct-channel",
     "j2j /BrNO3/ 0.850 for Br+NO3; TUV-x channel is branch-specific"),
    (30, 1, "BrONO2+hv->BrO+NO2", "Pj_brno3b", 1.0, "distinct-channel",
     "j2j /BrNO3/ 0.150 for BrO+NO2; TUV-x channel is branch-specific"),
    (31, 1, "BrNO2+hv->Br+NO2", "Pj_brno2", 1.0, "distinct-channel",
     "j2j /BrNO2/ f=1.000; exact"),
    (32, 1, "HOBr+hv->OH+Br", "Pj_hobr", 1.0, "distinct-channel",
     "j2j /HOBr/ f=1.000; exact"),
    (33, 1, BRCL, "Pj_brcl", 1.0, "distinct-channel",
     "j2j /BrCl/ f=1.000; exact"),
    (36, 1, "N2O+hv->N2+O(1D)", "Pj_n2o", 1.0, "distinct-channel",
     "j2j /N2O/ f=1.000; exact"),
    (37, 1, "CCl3F+hv->Products", "Pj_cfc11", 1.0, "distinct-channel",
     "CFC11 = CCl3F; j2j /CFCl3/ f=1.000; exact reactant"),
    (38, 1, "CCl2F2+hv->Products", "Pj_cfc12", 1.0, "distinct-channel",
     "CFC12 = CCl2F2; j2j /CF2Cl2/ f=1.000; exact reactant"),
    (39, 1, "CFC-113+hv->Products", "Pj_cfc113", 1.0, "distinct-channel",
     "j2j /F113/ f=1.000; exact reactant"),
    (40, 1, "CFC-114+hv->Products", "Pj_cfc114", 1.0, "distinct-channel",
     "j2j /F114/ f=1.000; exact reactant"),
    (41, 1, "CFC-115+hv->Products", "Pj_cfc115", 1.0, "distinct-channel",
     "j2j /F115/ f=1.000; exact reactant"),
    (42, 1, "CCl4+hv->Products", "Pj_ccl4", 1.0, "distinct-channel",
     "j2j /CCl4/ f=1.000; exact reactant"),
    (43, 1, "CH3Cl+hv->Products", "Pj_ch3cl", 1.0, "distinct-channel",
     "j2j /CH3Cl/ f=1.000; exact reactant"),
    (44, 1, "CH3CCl3+hv->Products", "Pj_ch3ccl3", 1.0, "distinct-channel",
     "j2j /MeCCl3/ f=1.000; exact reactant"),
    (46, 1, "HCFC-22+hv->Products", "Pj_hcfc22", 1.0, "distinct-channel",
     "j2j /CHF2Cl/ f=1.000; exact reactant"),
    (47, 1, "CF3CHCl2+hv->Products", "Pj_hcfc123", 1.0, "distinct-channel",
     "HCFC123 = CF3CHCl2; j2j /F123/ f=1.000; exact reactant"),
    (48, 1, "HCFC-141b+hv->Products", "Pj_hcfc141b", 1.0, "distinct-channel",
     "j2j /F141b/ f=1.000; exact reactant"),
    (49, 1, "HCFC-142b+hv->Products", "Pj_hcfc142b", 1.0, "distinct-channel",
     "j2j /F142b/ f=1.000; exact reactant"),
    (50, 1, "CH3Br+hv->Products", "Pj_ch3br", 1.0, "distinct-channel",
     "j2j /CH3Br/ f=1.000; exact reactant"),
    (51, 1, "CF2BrCl+hv->Products", "Pj_h1211", 1.0, "distinct-channel",
     "H1211 = CF2BrCl; j2j /H1211/ f=1.000; exact reactant"),
    (53, 1, "CF3Br+hv->Products", "Pj_h1301", 1.0, "distinct-channel",
     "H1301 = CF3Br; j2j /H1301/ f=1.000; exact reactant"),
    (54, 1, "CF2BrCF2Br+hv->Products", "Pj_h2402", 1.0, "distinct-channel",
     "H2402 = CF2BrCF2Br; j2j /H2402/ f=1.000; exact reactant"),
    (56, 1, "CHBr3+hv->Products", "Pj_chbr3", 1.0, "distinct-channel",
     "j2j /CHBr3/ f=1.000; exact reactant"),
    (59, 1, "PAN+hv->CH3CO(OO)+NO2", "Pj_pan", 1.0, "distinct-channel",
     "PAN + APAN rows; j2j /PAN/ f=1.000; acyl-peroxy+NO2 branch (GC's 0.3 "
     "NO3-branch yield rides the same J in GC)"),
    (61, 1, ACTALD, "Pj_ch3cho", 1.0, "distinct-channel",
     "ALD2 radical branch; j2j /ActAld/ f=1.000; acetaldehyde is the band reactant"),
    (66, 1, "CH2=C(CH3)CHO+hv->Products", "Pj_macr", 1.0, "distinct-channel",
     "MACR + ACR rows; j2j /MeAcr/ f=1.000; methacrolein is the band reactant"),
    (68, 1, "HOCH2CHO+hv->CH2OH+HCO", "Pj_glyald", 1.0, "distinct-channel",
     "GLYC = glycolaldehyde; j2j /GlyAld/ f=1.000; exact reactant (GC lumps products)"),
    (69, 1, "CH3COCH2CH3+hv->CH3CO+CH2CH3", "Pj_mek", 1.0, "distinct-channel",
     "MEK; j2j /MEKeto/ f=1.000; exact"),
    (70, 1, PRALD, "Pj_rcho", 1.0, "distinct-channel",
     "RCHO + AROMCHO rows; j2j /PrAld/ f=1.000; propanal is the band reactant"),
    (71, 1, MGLY, "Pj_ch3cocho", 1.0, "distinct-channel",
     "MGLY; j2j /MGlyxl/ f=1.000; exact"),
    (72, 1, "CHOCHO+hv->HCO+HCO", "Pj_gly", 1.0, "distinct-channel",
     "GLYX radical channel; j2j /Glyxla/ f=1.000; exact"),
    (73, 1, "CHOCHO+hv->H2+CO+CO", "Pj_glyxlb", 1.0, "distinct-channel",
     "j2j /Glyxlb/ f=1.000; exact molecular branch"),
    (74, 1, "CHOCHO+hv->CH2O+CO", "Pj_glyxlc", 1.0, "distinct-channel",
     "j2j /Glyxlc/ f=1.000; exact"),
    (75, 1, HYAC, "Pj_hyac", 1.0, "distinct-channel",
     "HAC = hydroxyacetone; j2j /HAC/ f=0.600 is the quantum-yield discount "
     "the TUV-x channel already carries"),
    (76, 1, "CH3COCH3+hv->CH3CO+CH3", "Pj_ch3coch3", 1.0, "distinct-channel",
     "ACET radical branch; j2j /Acet-a/ f=1.000; exact"),
    (86, 1, POOH, "Pj_pooh", 1.0, "distinct-channel",
     "HMHP = HOCH2OOH; j2j /HMHP/ f=1.000; exact reactant and products"),
    (89, 1, "nitro_acetone+hv->Products", "Pj_propnn", 1.0, "distinct-channel",
     "PROPNN; j2j /PROPNN/ f=1.000; exact reactant (products lumped)"),
    (101, 1, "ClOO+hv->Products", "Pj_cloo", 1.0, "distinct-channel",
     "j2j /ClOO/ f=1.000; exact reactant (products lumped)"),
    (104, 1, MPN, "Pj_mpn_no2", 1.0, "distinct-channel",
     "MPN = CH3(OONO2); j2j /MPN/ 0.950 for CH3OO+NO2; TUV-x channel is "
     "branch-specific"),
    (114, 1, I2, "Pj_i2", 1.0, "distinct-channel",
     "j2j /I2/ f=1.000; exact"),
    (115, 1, "IOH+hv->I+OH", "Pj_hoi", 1.0, "distinct-channel",
     "HOI = IOH; j2j /HOI/ f=1.000; exact"),
    (116, 1, IO, "Pj_io", 1.0, "distinct-channel",
     "j2j /IO/ f=1.000; exact"),
    (134, 1, MENO3, "Pj_ch3ono2", 1.0, "distinct-channel",
     "MENO3; j2j /MENO3/ f=1.000; exact"),
    (135, 1, ETNO3, "Pj_etno3", 1.0, "distinct-channel",
     "ETNO3; j2j /ETNO3/ f=1.000; exact"),
    (136, 1, "CH3CHONO2CH3+hv->CH3CHOCH3+NO2", "Pj_iprno3", 1.0,
     "distinct-channel",
     "IPRNO3 = isopropyl nitrate; j2j /IPRNO3/ f=1.000; exact"),
    (137, 1, "nC3H7ONO2+hv->C3H7O+NO2", "Pj_nprno3", 1.0, "distinct-channel",
     "NPRNO3; j2j /NPRNO3/ f=1.000; exact"),
    (167, 1, "PPN+hv->CH3CH2CO(OO)+NO2", "Pj_ppn", 1.0, "distinct-channel",
     "PPN; j2j /PPN/ f=1.000 (v2025-01); tuv_5_4 carries the exact PPN "
     "acyl-peroxy+NO2 channel"),
    # ---- tier 2: family analogs on the GC band --------------------------
    (17, 2, "HNO4+hv->HO2+NO2", "Pj_hno4b", 0.050, "j2j-factor",
     "minor OH+NO3 branch has no TUV-x channel; j2j branch factor applied to "
     "the major HNO4 channel"),
    (63, 2, "MVK+hv->Products", "Pj_mvk", 0.600, "j2j-factor",
     "j2j splits /MeVK/ 0.600/0.200/0.200; TUV-x has only total MVK, the "
     "factor carries the branch"),
    (64, 2, "MVK+hv->Products", "Pj_mvk2", 0.200, "j2j-factor",
     "j2j /MeVK/ branch 2 of 3 on total MVK"),
    (65, 2, "MVK+hv->Products", "Pj_mvk3", 0.200, "j2j-factor",
     "j2j /MeVK/ branch 3 of 3 on total MVK"),
    (77, 2, "CH3COCH3+hv->CH3CO+CH3", "Pj_acetb", _ACET_B_RATIO, "xsec-ratio",
     "ACET second branch; j2j /Acet-b/ f=1.000 — tuv_5_4 has only the Acet-a "
     "channel, so the SOL-flux-weighted Acet-b 298 / Acet-ap999 surface "
     "X-section ratio over the 295-333 nm bins (FJX_spec.dat; see "
     "acetone_branch_ratio) carries the band split"),
    (78, 2, "C(CH3)3(ONO2)+hv->C(CH3)(O.)+NO2", "Pj_onit2", 1.0, "unity",
     "IDN; j2j /ONIT2/ f=1.000; tert-alkyl-nitrate analog matches the band"),
    (79, 2, CH3OOH, "Pj_prpn", 1.0, "unity",
     "GC lumps simple ROOH on /CH3OOH/ f=1.000; methyl-hydroperoxide J per GC"),
    (80, 2, CH3OOH, "Pj_etp", 0.500, "j2j-factor",
     "ETP; j2j /CH3OOH/ f=0.500 discount transferred"),
    (81, 2, CH3OOH, "Pj_ra3p", 1.0, "unity", "j2j /CH3OOH/ f=1.000 (ROOH family)"),
    (82, 2, CH3OOH, "Pj_rb3p", 1.0, "unity", "j2j /CH3OOH/ f=1.000 (ROOH family)"),
    (83, 2, CH3OOH, "Pj_r4p", 1.0, "unity", "j2j /CH3OOH/ f=1.000 (ROOH family)"),
    (84, 2, CH3OOH, "Pj_pp", 1.0, "unity", "j2j /CH3OOH/ f=1.000 (ROOH family)"),
    (85, 2, CH3OOH, "Pj_rp", 1.0, "unity", "j2j /CH3OOH/ f=1.000 (ROOH family)"),
    (87, 2, HYAC, "Pj_hpethnl", 1.0, "unity",
     "j2j /PrAldP/ f=1.000 (multifunctional hydroxy-peroxide band shared "
     "with MVKPC); hydroxyacetone as the hydroxy-carbonyl analog"),
    (88, 2, MGLY, "Pj_pyac", 1.0, "unity",
     "PYAC; j2j /MGlyxl/ f=1.000 — GC rides the methylglyoxal band (TUV-x "
     "CH3COCOOH channel exists, GC-reference wins)"),
    (90, 2, MGLY, "Pj_mvkhc", 1.0, "unity", "MVKHC; j2j /MGlyxl/ f=1.000"),
    (91, 2, PRALD, "Pj_mvkhcb", 1.0, "unity", "MVKHCB; j2j /PrAld/ f=1.000"),
    (92, 2, CH3OOH, "Pj_mvkhp", 1.0, "unity", "j2j /CH3OOH/ f=1.000"),
    (93, 2, HYAC, "Pj_mvkpc", 1.0, "unity",
     "j2j /PrAldP/ f=1.000; hydroxy-carbonyl analog"),
    (94, 2, HYAC, "Pj_mcrenol", 1.0, "unity",
     "j2j /ENOL/ f=1.000; enol / hydroxy-carbonyl band"),
    (95, 2, HYAC, "Pj_mcrhp", 1.0, "unity", "j2j /PrAldP/ f=1.000"),
    (96, 2, HYAC, "Pj_macr1ooh", 1.0, "unity", "j2j /PrAldP/ f=1.000"),
    (97, 2, CH3OOH, "Pj_atooh", 1.0, "unity", "j2j /CH3OOH/ f=1.000"),
    (98, 2, MENO3, "Pj_rn2", 1.0, "unity",
     "R4N2/R7N2/RNO3/ALK4N2 rows; j2j /CH3NO3/ f=1.000 — GC rides the "
     "methyl-nitrate band for C4+ alkyl nitrates"),
    (99, 2, CH3OOH, "Pj_map", 1.0, "unity", "j2j /CH3OOH/ f=1.000"),
    (103, 2, MPN, "Pj_mpn_no3", 0.050, "j2j-factor",
     "minor CH2O+NO3 branch has no TUV-x channel; j2j branch factor applied "
     "to the exact MPN channel"),
    (105, 2, "H2O2+hv->OH+OH", "Pj_pip", 1.0, "unity",
     "j2j band is /H2O2/ f=1.000 (HOCH2OOH would be the structural "
     "alternative; GC-reference keeps H2O2)"),
    (106, 2, ONIT1, "Pj_icn", 1.0, "unity",
     "j2j /ICN/ f=1.000; C4-C5 sec-alkyl-nitrate analog"),
    (107, 2, ETNO3, "Pj_ethln", 1.0, "unity",
     "ETHLN = C2 hydroxy nitrate; j2j /ETHLN/ f=1.000; ethyl nitrate is the "
     "exact-size analog"),
    (108, 2, ONIT1, "Pj_mvkn", 1.0, "unity", "j2j /MVKN/ f=1.000; C4 nitrate analog"),
    (109, 2, ONIT1, "Pj_mcrhn", 1.0, "unity", "j2j /MACRN/ f=1.000"),
    (110, 2, ONIT1, "Pj_mcrhnb", 1.0, "unity", "j2j /MACRNP/ f=1.000"),
    (111, 2, ONIT1, "Pj_monits", 1.0, "unity", "j2j /ONIT1/ f=1.000"),
    (112, 2, ONIT1, "Pj_monitu", 1.0, "unity", "j2j /ONIT1/ f=1.000"),
    (113, 2, ONIT1, "Pj_honit", 1.0, "unity", "j2j /ONIT1/ f=1.000"),
    (122, 2, "perfluoro-1-iodopropane+hv->Products", "Pj_ch3i", 1.0, "unity",
     "j2j /CH3I/ f=1.000; the only alkyl-iodide channel in tuv_5_4 (the "
     "perfluoro tail red-shifts vs CH3I)"),
    (138, 2, CH3OOH, "Pj_ripa", 1.0, "unity", "j2j /CH3OOH/ f=1.000"),
    (139, 2, CH3OOH, "Pj_ripb", 1.0, "unity", "j2j /CH3OOH/ f=1.000"),
    (140, 2, CH3OOH, "Pj_ripc", 1.0, "unity", "j2j /CH3OOH/ f=1.000"),
    (141, 2, CH3OOH, "Pj_ripd", 1.0, "unity", "j2j /CH3OOH/ f=1.000"),
    (142, 2, HYAC, "Pj_hpald1", 1.0, "unity",
     "j2j /HPALD1/ f=1.000; HPALD chromophore (hydro-peroxy aldehyde) -> "
     "hydroxy-carbonyl analog"),
    (143, 2, HYAC, "Pj_hpald2", 1.0, "unity", "j2j /HPALD2/ f=1.000"),
    (144, 2, HYAC, "Pj_hpald3", 1.0, "unity", "j2j /PrAldP/ f=1.000"),
    (145, 2, HYAC, "Pj_hpald4", 1.0, "unity", "j2j /PrAldP/ f=1.000"),
    (146, 2, ONIT1, "Pj_ihn1", 1.0, "unity", "j2j /ONIT1/ f=1.000"),
    (147, 2, ONIT1, "Pj_ihn2", 1.0, "unity", "j2j /ONIT1/ f=1.000"),
    (148, 2, ONIT1, "Pj_ihn3", 1.0, "unity", "j2j /ONIT1/ f=1.000"),
    (149, 2, ONIT1, "Pj_ihn4", 1.0, "unity", "j2j /ONIT1/ f=1.000"),
    (150, 2, ONIT1, "Pj_inpb", 1.0, "unity",
     "j2j /NITP/ f=1.000; C4-C5 nitrate analog"),
    (151, 2, CH3OOH, "Pj_inpd", 1.0, "unity", "j2j /CH3OOH/ f=1.000"),
    (152, 2, ONIT1, "Pj_inpd2", 1.0, "unity", "j2j /ONIT1/ f=1.000"),
    (153, 2, PRALD, "Pj_icpdh", 1.0, "unity", "j2j /PrAld/ f=1.000"),
    (154, 2, CH3OOH, "Pj_icpdh2", 1.0, "unity", "j2j /CH3OOH/ f=1.000"),
    (155, 2, POOH, "Pj_idhdp", 1.0, "unity",
     "j2j /HP2/ f=1.000 (higher-hydroperoxide band) -> HOCH2OOH analog"),
    (156, 2, CH3OOH, "Pj_idhpe", 1.0, "unity", "j2j /CH3OOH/ f=1.000"),
    (157, 2, HYAC, "Pj_idchp", 1.0, "unity", "j2j /PrAldP/ f=1.000"),
    (158, 2, CH3OOH, "Pj_ithn", 1.0, "unity", "j2j /CH3OOH/ f=1.000"),
    (159, 2, ONIT1, "Pj_ithn2", 1.0, "unity", "j2j /ONIT1/ f=1.000"),
    (160, 2, ONIT1, "Pj_itcn", 1.0, "unity", "j2j /MACRNP/ f=1.000"),
    (161, 2, PRALD, "Pj_itcn2", 1.0, "unity", "j2j /PrAld/ f=1.000"),
    (162, 2, CH3OOH, "Pj_ethp", 1.0, "unity", "j2j /CH3OOH/ f=1.000"),
    (163, 2, "CH2CHCHO+hv->Products", "Pj_bald", 0.060, "j2j-factor",
     "BALD benzaldehyde; j2j /BALD/ f=0.060; acrolein is the only "
     "unsaturated-aldehyde TUV-x channel"),
    (164, 2, CH3OOH, "Pj_bzco3h", 1.0, "unity", "j2j /CH3OOH/ f=1.000"),
    (165, 2, CH3OOH, "Pj_benzp", 1.0, "unity", "j2j /CH3OOH/ f=1.000"),
    (166, 2, "nitro_acetone+hv->Products", "Pj_nphen", 1.0, "unity",
     "NPHEN; j2j /PROPNN/ f=1.000 — GC rides the nitro-acetone band"),
    (168, 2, CH3OOH, "Pj_apinp", 1.0, "unity",
     "APINP; j2j /CH3OOH/ f=1.000 (v2025-01; ROOH family)"),
    (169, 2, ACTALD, "Pj_pinal", 1.0, "unity",
     "PINAL C10 aldehyde; j2j /ActAld/ f=1.000 (v2025-01) — GC rides the "
     "acetaldehyde band"),
    (170, 2, CH3OOH, "Pj_pino3h", 1.0, "unity",
     "j2j /CH3OOH/ f=1.000 (v2025-01; ROOH family)"),
    (171, 2, MGLY, "Pj_pinonic", 1.0, "unity",
     "PINONIC; j2j /MGlyxl/ f=1.000 (v2025-01) — GC rides the methylglyoxal band"),
    (172, 2, CH3OOH, "Pj_c96o2h", 1.0, "unity",
     "j2j /CH3OOH/ f=1.000 (v2025-01; ROOH family)"),
    (173, 2, CH3OOH, "Pj_bpinp", 1.0, "unity",
     "j2j /CH3OOH/ f=1.000 (v2025-01; ROOH family)"),
    (174, 2, CH3OOH, "Pj_bpinooh", 1.0, "unity",
     "j2j /CH3OOH/ f=1.000 (v2025-01; ROOH family)"),
    (175, 2, CH3OOH, "Pj_limo3h", 1.0, "unity",
     "j2j /CH3OOH/ f=1.000 (v2025-01; ROOH family)"),
    (176, 2, MGLY, "Pj_limo2h", 1.0, "unity",
     "LIMO2H; j2j /MGlyxl/ f=1.000 (v2025-01) — GC rides the methylglyoxal band"),
    (177, 2, ACTALD, "Pj_limal", 1.0, "unity",
     "LIMAL C10 aldehyde; j2j /ActAld/ f=1.000 (v2025-01) — GC rides the "
     "acetaldehyde band"),
    # ---- tier 3: LSQ-proxy / zero ---------------------------------------
    (6, 3, None, "Pj_no", 0.0, "zero",
     "no TUV-x NO channel; NO photolysis (<190 nm) is O2-screened, ~0 at "
     "the surface (Pj_fmcl precedent)"),
    (34, 3, None, "Pj_ocs", 0.0, "zero",
     "no TUV-x OCS channel; surface J ~1e-7 /s — negligible in the "
     "troposphere (stratospheric loss channel)"),
    (45, 3, "CHCl3+hv->Products", "Pj_ch2cl2", 1.0, "proxy",
     "no CH2Cl2 channel; chloroform is the nearest chloromethane family analog"),
    (55, 3, "CHBr3+hv->Products", "Pj_ch2br2", 1.0, "proxy",
     "no CH2Br2 channel; bromoform is the nearest bromomethane family analog"),
    (62, 3, None, "Pj_ald2x", 0.0, "zero",
     "ALD2 molecular branch (CH4+CO); j2j band /ActAlx/ has NO X-section rows "
     "of its own — FJX_spec.dat lines 594-597: 'ActAlx (b) = CH4+CO <<<only "
     "short wavelength ... Qb = 0 in trop ... Can be dropped from most models "
     "(J=1e-14)'"),
    (100, 3, None, "Pj_so4", 0.0, "zero",
     "no TUV-x H2SO4 channel; significant only in the stratosphere (~0 at "
     "the surface)"),
    (117, 3, IO, "Pj_oio", 1.0, "proxy",
     "no OIO channel; IO is the closest iodine-oxide photolysis"),
    (118, 3, "BrNO+hv->Br+NO", "Pj_ino", 1.0, "proxy",
     "no INO channel; BrNO nitrite analog with matching X+NO products"),
    (119, 3, "BrNO2+hv->Br+NO2", "Pj_iono", 1.0, "proxy",
     "no IONO channel; BrNO2 analog (X+NO2 products)"),
    (120, 3, "BrONO2+hv->Br+NO3", "Pj_iono2", 1.0, "proxy",
     "no IONO2 channel; BrONO2 nitrate analog (X+NO3 products)"),
    (121, 3, I2, "Pj_i2o2", 1.0, "proxy",
     "no I2O2 channel; I-I bond photolysis analog"),
    (123, 3, I2, "Pj_ch2i2", 1.0, "proxy",
     "no CH2I2 channel; di-iodide analog"),
    (124, 3, BRCL, "Pj_ch2icl", 1.0, "proxy",
     "no CH2ICl channel; mixed-dihalide analog"),
    (125, 3, BRCL, "Pj_ch2ibr", 1.0, "proxy",
     "no CH2IBr channel; mixed-dihalide analog"),
    (126, 3, I2, "Pj_i2o4", 1.0, "proxy",
     "no I2O4 channel; iodine-cluster analog"),
    (127, 3, IO, "Pj_i2o3", 1.0, "proxy",
     "no I2O3 channel; IO analog"),
    (128, 3, BRCL, "Pj_ibr", 1.0, "proxy",
     "no IBr channel; mixed-dihalide analog"),
    (129, 3, BRCL, "Pj_icl", 1.0, "proxy",
     "no ICl channel; mixed-dihalide analog"),
    (130, 3, None, "Pj_nits_hno2", 0.0, "zero",
     "j2j band BLANK: FAST-JX assigns zero J to aerosol nitrate NITs"),
    (131, 3, None, "Pj_nits_no2", 0.0, "zero",
     "j2j band BLANK: FAST-JX assigns zero J to aerosol nitrate NITs"),
    (132, 3, None, "Pj_nit_hno2", 0.0, "zero",
     "j2j band BLANK: FAST-JX assigns zero J to aerosol nitrate NIT"),
    (133, 3, None, "Pj_nit_no2", 0.0, "zero",
     "j2j band BLANK: FAST-JX assigns zero J to aerosol nitrate NIT"),
]

GC_TUVX_MAP: dict[int, dict] = {
    chan: {"tier": tier, "tuv_reaction": rxn, "channel_name": name,
           "scale": scale, "scale_method": method, "rationale": why}
    for chan, tier, rxn, name, scale, method, why in _TABLE
}

#: Pj_* name -> channel (names are unique)
NAME_OF_CHANNEL = {m["channel_name"]: c for c, m in GC_TUVX_MAP.items()}


def mapping_for_index(n: int) -> dict:
    """Mapping record for PHOTOL channel ``n``.

    Returns a dict with keys ``tier`` (1/2/3), ``tuv_reaction`` (label into
    the tuv_5_4 photolysis set, or None for a J=0 column), ``channel_name``
    (unique Pj_* name), ``scale`` (multiplier applied to the TUV-x rate),
    ``scale_method`` (distinct-channel / j2j-factor / unity / xsec-ratio /
    proxy / zero) and ``rationale`` (one-line justification).
    """
    try:
        return dict(GC_TUVX_MAP[n])
    except KeyError:
        raise KeyError(f"PHOTOL({n}) is not a fullchem_gas.eqn channel") from None


def all_mappings() -> dict[int, dict]:
    """All 168 mapping records keyed by channel index."""
    return {c: dict(m) for c, m in GC_TUVX_MAP.items()}


def channel_names() -> list[str]:
    """The 168 unique Pj_* column names (sorted)."""
    return sorted(NAME_OF_CHANNEL)


def parse_eqn_channels(path: str = EQN_PATH) -> dict[int, list[str]]:
    """PHOTOL(N) -> equation strings from the fullchem .eqn file.

    Statements end with ';' and may span lines; ``{...}`` tags and ``//``
    comment-banner lines are stripped.  Channels referenced by several
    statements (PAN/APAN, MACR/ACR, the R4N2/R7N2/RNO3/ALK4N2 rows, the two
    PIP variants) return a list.
    """
    stmts, buf = [], []
    for line in open(path):
        l = re.sub(r"\{[^}]*\}", "", line).rstrip()
        if l.lstrip().startswith("//"):
            continue
        buf.append(l)
        if re.search(r";\s*$", l):
            stmts.append("\n".join(buf))
            buf = []
    chan_eq: dict[int, list[str]] = collections.defaultdict(list)
    for s in stmts:
        m = re.search(r"PHOTOL\((\d+)\)", s)
        if not m:
            continue
        eq = re.sub(r"\s+", " ", s.split(":")[0]).strip()
        chan_eq[int(m.group(1))].append(eq)
    return dict(chan_eq)


def parse_j2j(path: str = J2J_PATH) -> dict[int, tuple[str, float, str]]:
    """FJX_j2j.dat -> {channel: (reaction, factor, band)}.

    Fixed-format source: (i4,1x,a50,4x,f5.3,2x,a6).  A blank band label is
    kept as "" (FAST-JX zero-J marker).
    """
    if not os.path.exists(path):
        return {}
    out = {}
    for line in open(path):
        line = line.rstrip("\n")
        if not line.strip() or line.lstrip().startswith("<"):
            continue
        try:
            idx = int(line[0:4])
        except ValueError:
            continue
        if idx == 9999:
            continue
        out[idx] = (line[5:55].rstrip(), float(line[59:64]), line[66:72].strip())
    return out


def validate(tuv_labels=None, eqn_channels=None) -> dict:
    """Structural validation of the mapping table.

    Checks: 168 unique channels with unique names; every tuv reaction is in
    the tuv_5_4 label set (when given); coverage matches the .eqn channel
    census exactly (when given).  Returns tier counts etc.; raises
    AssertionError on any failure.
    """
    assert len(GC_TUVX_MAP) == 168, f"expected 168 channels, got {len(GC_TUVX_MAP)}"
    names = [m["channel_name"] for m in GC_TUVX_MAP.values()]
    assert len(set(names)) == 168, "duplicate channel names"
    if tuv_labels is not None:
        bad = sorted({m["tuv_reaction"] for m in GC_TUVX_MAP.values()
                      if m["tuv_reaction"] is not None
                      and m["tuv_reaction"] not in tuv_labels})
        assert not bad, f"labels not in tuv_5_4: {bad}"
    if eqn_channels is not None:
        missing = sorted(set(eqn_channels) - set(GC_TUVX_MAP))
        extra = sorted(set(GC_TUVX_MAP) - set(eqn_channels))
        assert not missing, f"eqn channels without mapping: {missing}"
        assert not extra, f"mapped channels not in eqn: {extra}"
    tiers = collections.Counter(m["tier"] for m in GC_TUVX_MAP.values())
    methods = collections.Counter(m["scale_method"] for m in GC_TUVX_MAP.values())
    return {
        "n_channels": len(GC_TUVX_MAP),
        "tier_counts": dict(sorted(tiers.items())),
        "scale_methods": dict(sorted(methods.items())),
        "zero_j_channels": sorted(c for c, m in GC_TUVX_MAP.items()
                                  if m["tuv_reaction"] is None),
        "unique_tuv_reactions": len({m["tuv_reaction"] for m in GC_TUVX_MAP.values()
                                     if m["tuv_reaction"] is not None}),
    }


def main():
    report = validate()
    print(report)


if __name__ == "__main__":
    main()
