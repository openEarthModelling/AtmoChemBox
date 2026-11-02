"""Hg mechanism heterogeneous rows (``gc-het-hg``): schema + Fortran contract.

The 36 cloud rows of GEOS-Chem's Hg mechanism (14.8.0) lower as
``Het_HgIIP_Org/Inorg( State_Het, 0.1d0, SR_MW(ind_X) )`` — the Holmes 2019
entrainment-limited cloud uptake kernel (``CloudHet_Hg``, Hg_RateLawFuncs.F90
:67-119) times the organic/inorganic Hg(II) aerosol fraction.  This file pins
the emitted ``het-params`` schema and recomputes k against a transcription of
the Fortran body (strict ``rel=1e-12, abs=0.0`` — see the pytest.approx abs
hole gotcha in CLAUDE.md).

Ground truth: ``origin_mechanisms/geoschem_14.8.0/Hg/Hg_RateLawFuncs.F90`` (both
wrappers + CloudHet_Hg), ``Hg/Hg_HetStateFuncs.F90`` (Hg_SetStateHet: cloudBox =
InTroposphere OR T>=258 OR CLDF>=1e-3; fracInorgAer = 1 - fracOrgAer),
``rateLawUtilFuncs.F90`` (SafeDiv :459, Ars_L1k :77 — via the Python
contract ``het_utils.ars_l1k``), ``GeosCore/species_database.yml`` (every Hg
mechanism species MW_g = 200.59 — the ``Hg_CHEM_PROP`` anchor's "Use mol wt
of atomic Hg"; ``mercury_mod.F90`` :3832 ``srMw = SQRT(MW_g)``).
"""

import math

import pytest

from custom_rates.geoschem_heterogeneous.het_utils import ars_l1k
from kpp_cantera_converter.parsers.rate_registry import REGISTRY, lookup_function
from kpp_cantera_converter.parsers.rate_registry.heterogeneous import (
    ALL_HET_FUNCTION_NAMES,
)

HG_HET_FUNCTIONS = ["Het_HgIIP_Org", "Het_HgIIP_Inorg"]

# Every Hg mechanism species deliberately carries atomic Hg's mol wt
# (species_database.yml Hg_CHEM_PROP anchor: "Use mol wt of atomic Hg").
HG_MW = 200.59

# The 18 reactant species of the het rows (SR_MW(ind_X) provenance keys).
HG_HET_SPECIES = [
    "HgBrNO2", "HgBrHO2", "HgBrOH", "HgBrBrO", "HgBrClO", "HgBr2",
    "HgClNO2", "HgClHO2", "HgClOH", "HgClBrO", "HgClClO", "HgClBr",
    "HgCl2", "HgOHNO2", "HgOHHO2", "HgOHOH", "HgOHBrO", "HgOHClO",
]


# ── Fortran transcription (reference) ──────────────────────────────

def safe_div(num: float, denom: float, alt: float) -> float:
    """rateLawUtilFuncs.F90 SafeDiv :459 — exponent-diff guarded division."""
    ediff = math.frexp(num)[1] - math.frexp(denom)[1]
    if ediff > 1023 or denom == 0.0:
        return alt
    if ediff < -1020:
        return 0.0
    return num / denom


def ref_cloud_het_hg(st: dict, gamma: float, sr_mw: float) -> float:
    """Hg_RateLawFuncs.F90 CloudHet_Hg :67-119 (Holmes 2019 entrainment limit)."""
    if st["CldFr"] < 1.0e-4 or st["aLiq"] + st["aIce"] <= 0.0:
        return 0.0
    kic = ars_l1k(Area=st["aLiq"], radius=st["rLiq"], gamma=gamma,
                  srMw=sr_mw, NUMDEN=st["NUMDEN"], T=st["T"])
    k_e_inv = safe_div(3600.0 * st["ClearFr"], st["CldFr"], 1.0e30)
    k_i_inv = safe_div(1.0, st["CldFr"] * kic, 1.0e30)
    return safe_div(1.0, k_e_inv + k_i_inv, 0.0)


def ref_het_hg(st: dict, function: str, gamma: float, mw: float) -> float:
    """Het_HgIIP_Org/Inorg wrapper :121-155 — cloudBox gate + aerosol fraction."""
    if not st["cloudBox"]:
        return 0.0
    k = ref_cloud_het_hg(st, gamma, math.sqrt(mw))
    if function == "Het_HgIIP_Org":
        return k * st["fracOrgAer"]
    return k * st["fracInorgAer"]


# ── Schema evaluator (reads the emitted het-params keys) ───────────

def _emitted(entry: dict) -> dict:
    """The writer's het-params transform: function_name -> function, the
    cantera_type/class dispatch keys dropped (writer.py custom-rate branch)."""
    row = {k: v for k, v in entry.items()
           if k not in ("cantera_type", "class", "function_name")}
    row["function"] = entry["function_name"]
    return row


def eval_hg_het(het_params: dict, st: dict) -> float:
    """Evaluate an emitted het-params row at a HetScenario-like state."""
    return ref_het_hg(st, het_params["function"], het_params["gamma"],
                      het_params["mw"])


def _lookup(function: str, species: str):
    return lookup_function(
        function, [0.1],
        raw_args=("State_Het", "0.1d0", f"SR_MW(ind_{species})"))


# ── Registry / schema ──────────────────────────────────────────────

class TestHgHetRegistry:
    def test_functions_registered_and_custom_rate(self):
        for name in HG_HET_FUNCTIONS:
            assert name in REGISTRY
            assert name in ALL_HET_FUNCTION_NAMES
            assert REGISTRY[name].cantera_type == "custom-rate"
            assert REGISTRY[name].wants_raw

    def test_org_schema_exact(self):
        entry = _lookup("Het_HgIIP_Org", "HgBrNO2")
        assert entry == {
            "cantera_type": "custom-rate",
            "class": "gc-het-hg",
            "function_name": "Het_HgIIP_Org",
            "product": "organic",
            "gamma": 0.1,
            "mw": HG_MW,
            "mw-species": "HgBrNO2",
        }

    def test_inorg_schema_exact(self):
        entry = _lookup("Het_HgIIP_Inorg", "HgCl2")
        assert entry == {
            "cantera_type": "custom-rate",
            "class": "gc-het-hg",
            "function_name": "Het_HgIIP_Inorg",
            "product": "inorganic",
            "gamma": 0.1,
            "mw": HG_MW,
            "mw-species": "HgCl2",
        }

    def test_every_het_species_resolves(self):
        # All 18 call-site species must resolve to the anchor MW.
        for species in HG_HET_SPECIES:
            for function in HG_HET_FUNCTIONS:
                entry = _lookup(function, species)
                assert entry["mw-species"] == species
                assert entry["mw"] == HG_MW

    def test_case_insensitive_lookup(self):
        entry = lookup_function(
            "het_hgiip_org", [0.1],
            raw_args=("State_Het", "0.1d0", "SR_MW(ind_HgBr2)"))
        assert entry["class"] == "gc-het-hg"

    def test_gamma_from_raw_when_numeric_dropped(self):
        # Kind-suffixed literals (0.1_dp) arrive as None numeric args — the
        # extractor must fall back to parsing the raw call string.
        entry = lookup_function(
            "Het_HgIIP_Org", [],
            raw_args=("State_Het", "0.1_dp", "SR_MW(ind_HgBr2)"))
        assert entry["gamma"] == pytest.approx(0.1)

    def test_unknown_species_raises(self):
        with pytest.raises(ValueError, match="HET_MW_HG"):
            _lookup("Het_HgIIP_Org", "NotHg")

    def test_missing_raw_args_raises(self):
        with pytest.raises(ValueError):
            lookup_function("Het_HgIIP_Org", [0.1])


# ── Fortran recompute ──────────────────────────────────────────────

# Sampled cloud states (CGS: aLiq [cm2/cm3], rLiq [cm]).
_BASE = dict(cloudBox=True, CldFr=0.2, ClearFr=0.8, aLiq=2.0e-6, aIce=0.0,
             rLiq=1.0e-3, NUMDEN=2.5e19, T=288.0, fracOrgAer=0.5,
             fracInorgAer=0.5)

STATES = {
    "mid-cloud": _BASE,
    "overcast": {**_BASE, "CldFr": 1.0, "ClearFr": 0.0},
    "thin-cloud": {**_BASE, "CldFr": 5.0e-3, "ClearFr": 0.995},
    "small-drops": {**_BASE, "aLiq": 1.0e-5, "rLiq": 5.0e-4},
    "with-ice": {**_BASE, "aIce": 3.0e-7},
    "cold": {**_BASE, "T": 259.0},
    "warm": {**_BASE, "T": 303.0},
    # gate states — structural zeros
    "no-cloudbox": {**_BASE, "cloudBox": False},
    "cldfr-below-floor": {**_BASE, "CldFr": 5.0e-5, "ClearFr": 0.99995},
    "zero-area": {**_BASE, "aLiq": 0.0, "aIce": 0.0},
    # fraction extremes
    "all-organic": {**_BASE, "fracOrgAer": 1.0, "fracInorgAer": 0.0},
    "all-inorganic": {**_BASE, "fracOrgAer": 0.0, "fracInorgAer": 1.0},
}


class TestHgHetRecompute:
    @pytest.mark.parametrize("function,product", [
        ("Het_HgIIP_Org", "organic"), ("Het_HgIIP_Inorg", "inorganic")])
    @pytest.mark.parametrize("state_name", sorted(STATES))
    @pytest.mark.parametrize("species", ["HgBrNO2", "HgCl2", "HgOHOH"])
    def test_schema_eval_matches_fortran(self, function, product, state_name,
                                         species):
        st = STATES[state_name]
        params = _emitted(_lookup(function, species))
        assert params["product"] == product
        got = eval_hg_het(params, st)
        want = ref_het_hg(st, function, 0.1, HG_MW)
        assert got == pytest.approx(want, rel=1e-12, abs=0.0)

    def test_gate_states_are_structural_zeros(self):
        for name in ("no-cloudbox", "cldfr-below-floor", "zero-area"):
            for function in HG_HET_FUNCTIONS:
                params = _emitted(_lookup(function, "HgBrNO2"))
                assert eval_hg_het(params, STATES[name]) == 0.0, name

    def test_all_organic_state_zero_for_inorganic(self):
        params = _emitted(_lookup("Het_HgIIP_Inorg", "HgBrNO2"))
        assert eval_hg_het(params, STATES["all-organic"]) == 0.0

    def test_all_inorganic_state_zero_for_organic(self):
        params = _emitted(_lookup("Het_HgIIP_Org", "HgBrNO2"))
        assert eval_hg_het(params, STATES["all-inorganic"]) == 0.0

    def test_overcast_pure_in_cloud(self):
        # ClearFr=0 -> kEinv=0 -> k = CldFr*kic exactly (no entrainment).
        st = STATES["overcast"]
        params = _emitted(_lookup("Het_HgIIP_Org", "HgBrNO2"))
        kic = ars_l1k(Area=st["aLiq"], radius=st["rLiq"], gamma=0.1,
                      srMw=math.sqrt(HG_MW), NUMDEN=st["NUMDEN"], T=st["T"])
        assert eval_hg_het(params, st) == pytest.approx(
            kic * st["fracOrgAer"], rel=1e-12, abs=0.0)
