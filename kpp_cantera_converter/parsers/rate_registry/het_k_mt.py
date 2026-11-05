"""Hand-authored physics table for the 6 ``K_MT`` sulfate & sea-salt rows
(``gc-het-sulfate-seasalt``).

Same design as ``het_uptake.py`` (2026-10-30): the physics is hardcoded in
the Fortran body (``fullchem_SulfurAqChem``, fullchem_SulfurChemFuncs.F90
:120-:314), transcribed ONCE by hand; the call site carries only the index.
Everything ships in the YAML ``het-params``; the runtime (Julia
GEOS_Chem_Het.jl, struct ``GEOS_Chem_KMT``) evaluates the schema and never sees the
Fortran.

Ground truth: ``origin_mechanisms/geoschem_14.5.0/fullchem_SulfurChemFuncs.F90``
(the 6 K_MT blocks), ``rateLawUtilFuncs.F90`` (Ars_L1k :77, kIIR1Ltd :98),
``fullchem.eqn`` :487-:492 (the rows), ``fullchem_HetStateFuncs.F90`` :127
(the HET_SURFACES index order — SSA = 11, SSC = 12, the SAME bins the
Fortran addresses as WetAeroArea(I,J,L,11/12)).

Schema (the Julia-port contract)
--------------------------------

Per-index table entry:

  ``mw-species``  the limiting gas species (SO2 / HCl / HNO3) — MW from
                  species_database.yml; the resistor's srMw = sqrt(mw).
  ``gamma``       the row's uptake coefficient (SO2+O3 rows 0.11, HCl rows
                  0.07, HNO3 rows 0.5) — a per-ROW constant (unlike the
                  uptake family's per-surface gamma forms).
  ``surface``     SSA (bin 11, fine alkaline sea salt SALAAL) or SSC (bin
                  12, coarse SALCAL).  The Fortran reads WetAeroArea — the
                  WET area — while the uptake family reads AeroArea; the
                  box scenario provides ONE area knob per bin used by both
                  (a host-model distinction the scenario absorbs).
  ``educt``       SALAAL / SALCAL — the alkalinity reservoir.  Fully
                  ENVIRONMENTALIZED (2026-10-31 decision): strip BOTH
                  equation sides at freeze (the LHS token everywhere; the
                  ``- SALAAL/- SALCAL`` product token on the SO2+O3 rows)
                  and prescribe the concentration through
                  ``HetScenario.educt_conc`` — NOT a state reactant, NOT
                  X_INIT.  The Fortran flux algebra is exact under the
                  strip: K_MT(1)*[SO2][SALAAL][O3] with
                  K_MT(1) = kII/[O3] collapses to kII*[SO2][SALAAL] =
                  k_ex*[SO2] (kIIR1Ltd's "educt abundant" fold), so the
                  post-strip row reproduces the Fortran flux tick-exactly.
  ``div-o3``      SO2+O3 rows only (1, 4): the Fortran divides K_MT by
                  C(ind_O3) to keep the KPP row's O3 mass action exact.
                  Post-strip the row keeps O3 as a reactant (order 2) and
                  the rate folds 1/[O3] at the refresh tick.

Runtime semantics (Julia, the unified RHS formula — design doc §4.1): the
resistor ``Ars_L1k(xArea(S), xRadi(S), gamma_eff, srMw)`` lives IN the RHS;
the refresh tick resolves ``gamma_eff`` (NOT an opaque k_j):

  * gates: educt_conc[educt] > 0.1 (molec/cm3; SulfurAqChem's div-by-zero
    guard) AND, on div-o3 rows, [O3] > 1e10 — else gamma_eff = 0 (the
    resistor's gamma < 1e-30 guard then gives the structural zero).
  * kIIR1Ltd's two lifetime floors (HET_MIN_LIFE = 1e-3 s) become a gamma
    cap: flux = min(k_ex*[gas], 1e3*min([gas], [educt])) is equivalent to
    gamma_eff = min(gamma_row, gamma_max) with
    gamma_max = 2.749064e-4*srMw/(sqrt(T)*(A/k_target - r/dfkg)) and
    k_target = 1e3*min(1, [educt]/[gas]) (Ars_L1k monotone in gamma; an
    unreachable target — A/k_target <= r/dfkg — leaves gamma_row).
"""

from __future__ import annotations

from .base import GCRateFunction

# ---------------------------------------------------------------------------
# Molecular weights [g/mol] (species_database.yml) of the K_MT limiting gases
# ---------------------------------------------------------------------------

K_MT_MW: dict[str, float] = {"SO2": 64.04, "HCl": 36.45, "HNO3": 63.01}

# ---------------------------------------------------------------------------
# The lookup table — one entry per K_MT index, transcribed by hand from
# fullchem_SulfurChemFuncs.F90 fullchem_SulfurAqChem (reaction-list comments
# :153-:186; gates SALAAL_gt_0_1 / SALCAL_gt_0_1 / O3_gt_1e10 :176-:182).
# ---------------------------------------------------------------------------

K_MT_TABLE: dict[int, dict] = {
    # SALAAL + SO2 + O3 = SO4 - SALAAL  (:194) — bin 11, γ 0.11, ÷O3
    1: {"mw-species": "SO2", "gamma": 0.11, "surface": "SSA",
        "educt": "SALAAL", "div-o3": True},
    # SALAAL + HCl = SALACL  (:211) — bin 11, γ 0.07
    2: {"mw-species": "HCl", "gamma": 0.07, "surface": "SSA",
        "educt": "SALAAL"},
    # SALAAL + HNO3 = NIT  (:222) — bin 11, γ 0.5
    3: {"mw-species": "HNO3", "gamma": 0.5, "surface": "SSA",
        "educt": "SALAAL"},
    # SALCAL + SO2 + O3 = SO4s - SALCAL  (:249) — bin 12, γ 0.11, ÷O3
    4: {"mw-species": "SO2", "gamma": 0.11, "surface": "SSC",
        "educt": "SALCAL", "div-o3": True},
    # SALCAL + HCl = SALCCL  (:266) — bin 12, γ 0.07
    5: {"mw-species": "HCl", "gamma": 0.07, "surface": "SSC",
        "educt": "SALCAL"},
    # SALCAL + HNO3 = NITs  (:277) — bin 12, γ 0.5
    6: {"mw-species": "HNO3", "gamma": 0.5, "surface": "SSC",
        "educt": "SALCAL"},
}


def extract_k_mt(args: list[float]) -> dict:
    """K_MT(index): sulfate & sea-salt heterogeneous rate (table-driven)."""
    index = int(args[0])
    try:
        row = K_MT_TABLE[index]
    except KeyError:
        raise ValueError(
            f"K_MT: index must be 1..6 (fullchem_SulfurAqChem), got {args[0]}"
        ) from None
    params: dict = {
        "cantera_type": "custom-rate",
        "class": "gc-het-sulfate-seasalt",
        "function_name": "K_MT",
        "index": index,
        "mw": K_MT_MW[row["mw-species"]],
        "mw-species": row["mw-species"],
        "surface": row["surface"],
        "gamma": row["gamma"],
        # same vocabulary as gc-het-uptake: the option-B educt key the
        # freeze strip matches and the Julia HetScenario.educt_conc reads
        "second-order": row["educt"],
    }
    if row.get("div-o3"):
        params["div-o3"] = True
    return params


def make_k_mt_registry_entry() -> GCRateFunction:
    """The REGISTRY entry for K_MT (arg = the 1..6 index)."""
    return GCRateFunction(
        name="K_MT",
        arg_names=["index"],
        cantera_type="custom-rate",
        extract_params=extract_k_mt,
    )
