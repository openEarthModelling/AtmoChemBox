"""Hg mechanism cloud rows (``gc-het-hg``): the Holmes 2019 entrainment
kernel onto organic / inorganic Hg(II) aerosol.

The 36 heterogeneous rows of GEOS-Chem's Hg mechanism (14.8.0) are all
first-order cloud losses::

    HgX = Hg2ORGP : Het_HgIIP_Org(  State_Het, 0.1d0, SR_MW(ind_HgX) );
    HgX = Hg2ClP  : Het_HgIIP_Inorg(State_Het, 0.1d0, SR_MW(ind_HgX) );

Both wrappers share ONE kernel — ``CloudHet_Hg`` (Hg_RateLawFuncs.F90
:67-119, modified from C. Holmes's CloudHet by V. Shah Oct 2020) — the
"entrainment limited uptake" equations of Holmes et al. (2019, GRL 46,
4980-4990, doi:10.1029/2019GL081990), differing only in the aerosol
fraction multiplier.  Unlike the fullchem families the physics rides IN
the KPP call site (gamma literal + ``SR_MW`` species reference), so the
extractor is call-site driven — no hand-authored per-function table
(the K_MT/UPTAKE_TABLE pattern) is needed; only the MW lookup is tabulated.

Ground truth: ``origin_mechanisms/geoschem_14.8.0/Hg/Hg_RateLawFuncs.F90``
(CloudHet_Hg :67, both wrappers :121/:139),
``Hg/Hg_HetStateFuncs.F90`` (Hg_SetStateHet: cloudBox = InTroposphere OR
T >= 258 OR CLDF >= 1e-3; ClearFr = 1 - CldFr; fracInorgAer = 1 -
fracOrgAer), ``rateLawUtilFuncs.F90`` (Ars_L1k :77, SafeDiv :459),
``Hg.eqn`` :114-:149 (the 36 call sites), ``GeosCore/species_database.yml``
(MW lookup), ``GeosCore/mercury_mod.F90`` :3832 (``srMw = SQRT(MW_g)``).

Schema (the Julia-port contract)
--------------------------------

Per-row ``het-params`` (the writer nests everything but ``function`` under
``het-params:``, K_MT precedent):

  ``function``     ``Het_HgIIP_Org`` | ``Het_HgIIP_Inorg`` — the call-site
                   name (the wrapper that chose the fraction multiplier).
  ``product``      ``organic`` | ``inorganic`` — which Hg(II) aerosol the
                   row produces: k is multiplied by ``fracOrgAer`` or
                   ``fracInorgAer`` (a host-supplied split; the two rows of
                   a species pair sum to the un-split loss).
  ``gamma``        reaction probability [1] from the call-site literal
                   (0.1 at every current row).
  ``mw``           the reactant's MW_g [g/mol] from species_database.yml —
                   every Hg mechanism species deliberately carries atomic
                   Hg's mol wt via the ``Hg_CHEM_PROP`` anchor ("Use mol wt
                   of atomic Hg"); the kernel takes ``srMw = sqrt(mw)``.
  ``mw-species``   provenance: the species named by ``SR_MW(ind_X)``.

Kernel (order-1 loss frequency, 1/s; needs T for ``Ars_L1k``'s gas-phase
diffusion term)::

    k = 0
    if cloudBox:                                  # Hg_SetStateHet gate
        k = CloudHet_Hg(gamma, sqrt(mw)) * frac   # frac per `product`

    CloudHet_Hg:                                   # Holmes 2019, in series
        if CldFr < 1e-4 or aLiq + aIce <= 0:  return 0
        kic   = Ars_L1k(aLiq, rLiq, gamma, sqrt(mw))
        kEinv = SafeDiv(3600 * ClearFr, CldFr, 1e30)   # entrainment (1/s)
        kIinv = SafeDiv(1, CldFr * kic, 1e30)          # in-cloud    (s)
        return SafeDiv(1, kEinv + kIinv, 0)

Python contract evaluator: ``tests/test_het_hg_params.py`` (``eval_hg_het``
vs the Fortran transcription, strict ``rel=1e-12, abs=0.0``).
"""

from __future__ import annotations

from .base import GCRateFunction
from .het_uptake import _SR_MW_RE, _parse_fortran_float

# ---------------------------------------------------------------------------
# Molecular weights [g/mol] of the Hg mechanism species.  species_database.yml
# sets MW_g = 200.59 ("Use mol wt of atomic Hg") for EVERY Hg(II) species —
# directly (Hg0, HgBr) or via the shared Hg_CHEM_PROP anchor the 18 het
# reactants all inherit.  mercury_mod.F90 :3832 fills srMw = SQRT(MW_g) from
# these entries.  The dict stays per-species (not one constant) so a future
# upstream divergence needs only a value edit.
# ---------------------------------------------------------------------------

HET_MW_HG: dict[str, float] = {
    "Hg0": 200.59, "HgBr": 200.59, "HgBrNO2": 200.59, "HgBrHO2": 200.59,
    "HgBrClO": 200.59, "HgBrBrO": 200.59, "HgBr2": 200.59, "HgBrOH": 200.59,
    "HgBrO": 200.59, "HgClNO2": 200.59, "HgClHO2": 200.59, "HgClClO": 200.59,
    "HgClBrO": 200.59, "HgClBr": 200.59, "HgClOH": 200.59, "HgCl": 200.59,
    "HgClO": 200.59, "HgOHNO2": 200.59, "HgOHHO2": 200.59, "HgOHClO": 200.59,
    "HgOHBrO": 200.59, "HgOH": 200.59, "HgOHO": 200.59, "HgOHOH": 200.59,
    "HgCl2": 200.59,
    "Hg2ClP": 200.59, "Hg2ORGP": 200.59,
}


def _extract_hg_hg(function_name: str, args, raw_args) -> dict:
    """Het_HgIIP_Org/Inorg(State_Het, gamma, SR_MW(ind_X)) — call-site driven."""
    # gamma: numeric arg 0 when the literal parses (0.1d0), else the first
    # raw token that is a Fortran real literal (kind-suffixed 0.1_dp arrives
    # as None in the numeric args — the het_uptake "@raw" precedent)
    gamma = None
    numeric = [a for a in (args or []) if a is not None]
    if numeric:
        gamma = float(numeric[0])
    else:
        for tok in raw_args or ():
            if _SR_MW_RE.search(tok):
                continue
            try:
                gamma = _parse_fortran_float(tok, function_name, 0)
                break
            except ValueError:
                continue
    if gamma is None:
        raise ValueError(
            f"{function_name}: cannot read the gamma literal from the call "
            f"site (args={args!r}, raw_args={raw_args!r})")

    # mw: the species named by SR_MW(ind_X), anywhere in the raw args (Hg
    # carries it at position 2, after State_Het and gamma)
    species = None
    for tok in raw_args or ():
        m = _SR_MW_RE.search(tok)
        if m is not None:
            species = m.group(1)
            break
    if species is None:
        raise ValueError(
            f"{function_name}: no SR_MW(ind_X) species reference in the call "
            f"site (raw_args={raw_args!r})")
    if species not in HET_MW_HG:
        raise ValueError(
            f"{function_name}: species {species} missing from HET_MW_HG "
            "lookup — add its MW_g from species_database.yml")

    return {
        "cantera_type": "custom-rate",
        "class": "gc-het-hg",
        "function_name": function_name,
        "product": "organic" if function_name == "Het_HgIIP_Org"
                   else "inorganic",
        "gamma": gamma,
        "mw": HET_MW_HG[species],
        "mw-species": species,
    }


def make_hg_registry_entry(function_name: str) -> GCRateFunction:
    """The REGISTRY entry for one Het_HgIIP_* wrapper (wants_raw)."""
    def _extract(args, raw_args=None, _coef=1.0) -> dict:
        return _extract_hg_hg(function_name, args, raw_args)

    return GCRateFunction(
        name=function_name,
        # Empty like the uptake/halide families: lookup_function enforces
        # len(args) == len(arg_names), but the het path forwards only the
        # NUMERIC args (State_Het/SR_MW parse as None) — gamma/srMw ride in
        # raw_args (see _extract_hg_hg).
        arg_names=[],
        cantera_type="custom-rate",
        extract_params=_extract,
        wants_raw=True,
    )
