"""Tests for the hand-authored K_MT lookup table (het_k_mt.py).

Two INDEPENDENT implementations must agree at sampled environmental states:

  1. the schema evaluator — evaluates the emitted het-params with the
     gamma-resolution contract (refresh tick resolves gamma_eff, NOT an
     opaque k_j; the kIIR1Ltd lifetime floors become the gamma_max cap).
     This is the contract the Julia runtime (GEOS_Chem_Het.GEOS_Chem_KMT)
     implements; keeping it in the test file makes it executable.
  2. the Fortran reference — direct transcription of fullchem_SulfurAqChem
     (fullchem_SulfurChemFuncs.F90 :120-:314) over verbatim Ars_L1k/
     kIIR1Ltd transcriptions (rateLawUtilFuncs.F90 :77/:98).

Both return the POST-STRIP row constant (the option-B effective rate
kII*educt[/O3] — mass action over the gas reactants only): the Fortran
flux K_MT(i)*prod(reactants) is reproduced exactly because the state educt
cancels against kIIR1Ltd's fold (see het_k_mt.py's docstring).
"""

import math

import pytest

from kpp_cantera_converter.parsers.rate_registry import lookup_function
from kpp_cantera_converter.parsers.rate_registry.het_k_mt import (
    K_MT_MW,
    K_MT_TABLE,
    extract_k_mt,
)


# ══════════════════════════════════════════════════════════════════════
# Fortran reference kernels (rateLawUtilFuncs.F90) — transcribed verbatim
# ══════════════════════════════════════════════════════════════════════

def ars_l1k_f(area, radius, gamma, sr_mw, st):
    """Ars_L1k (rateLawUtilFuncs.F90:77)."""
    if gamma < 1.0e-30 or radius < 1.0e-30:
        return 0.0
    dfkg = (9.45e17 / st["NUMDEN"]) * math.sqrt(st["T"]) * \
        math.sqrt(3.472e-2 + 1.0 / (sr_mw * sr_mw))
    return area / ((radius / dfkg)
                   + 2.749064e-4 * sr_mw / (gamma * math.sqrt(st["T"])))


def kiir1_ltd_f(conc_gas, conc_educt, k_source):
    """kIIR1Ltd (rateLawUtilFuncs.F90:98) — HET_MIN_LIFE = 1e-3 s."""
    if conc_educt < 1.0:
        return 0.0
    k_i_gas = k_source
    k_i_educt = k_i_gas * conc_gas / conc_educt
    k_ii = k_i_gas / conc_educt
    if k_i_gas > 0.0:
        life_a = 1.0 / k_i_gas
        # Fortran IEEE semantics: 1/0.0 is +Inf, not an exception (the
        # zero-gas state reaches this with k_i_educt = 0; life_b = Inf
        # makes both lifetime-floor branches false, as in the .F90)
        life_b = 1.0 / k_i_educt if k_i_educt > 0.0 else math.inf
        if life_a < life_b and life_a < 1.0e-3:
            k_ii = 1.0e3 / conc_educt
        elif life_b < 1.0e-3:
            k_ii = 1.0e3 / conc_gas
    return k_ii


def ref_k_mt_post(index, st):
    """The POST-STRIP row constant from the Fortran semantics:
    kII*educt (order-1 rows) resp. kII*educt/[O3] (div-o3 rows), where
    kII = kIIR1Ltd(C(gas), C(educt), Ars_L1k(...)) with the SulfurAqChem
    gates (educt > 0.1; [O3] > 1e10 on the SO2+O3 rows)."""
    row = K_MT_TABLE[index]
    educt, gas, surf = row["educt"], row["mw-species"], row["surface"]
    c_e = st["educt"][educt]
    c_gas = st["C"].get(gas, 0.0)
    if c_e <= 0.1:
        return 0.0
    if row.get("div-o3") and st["C"].get("O3", 0.0) <= 1.0e10:
        return 0.0
    k_ex = ars_l1k_f(st["xArea"][surf], st["xRadi"][surf], row["gamma"],
                     math.sqrt(K_MT_MW[gas]), st)
    k_ii = kiir1_ltd_f(c_gas, c_e, k_ex)
    return k_ii * c_e / st["C"]["O3"] if row.get("div-o3") else k_ii * c_e


# ══════════════════════════════════════════════════════════════════════
# Schema evaluator — the Julia gamma-resolution contract (design doc §4.1)
# ══════════════════════════════════════════════════════════════════════

def eval_k_mt(params, st):
    """The post-strip row constant from the emitted het-params: the
    resistor Ars_L1k(area, radius, gamma_eff, srMw) — gamma_eff resolved
    per refresh tick as min(gamma_row, gamma_max) with
    gamma_max = 2.749064e-4*srMw/(sqrt(T)*(A/k_target - r/dfkg)) and
    k_target = 1e3*min(1, [educt]/[gas]) — optionally folded with 1/[O3].
    Gates zero gamma_eff (the resistor's gamma < 1e-30 guard then gives
    the structural zero)."""
    educt = params["second-order"]
    c_e = st["educt"][educt]
    c_gas = st["C"].get(params["mw-species"], 0.0)
    if c_e <= 0.1:
        return 0.0
    if params.get("div-o3") and st["C"].get("O3", 0.0) <= 1.0e10:
        return 0.0
    area = st["xArea"][params["surface"]]
    radius = st["xRadi"][params["surface"]]
    sr_mw = math.sqrt(params["mw"])
    t = st["T"]
    dfkg = (9.45e17 / st["NUMDEN"]) * math.sqrt(t) * \
        math.sqrt(3.472e-2 + 1.0 / (sr_mw * sr_mw))
    k_target = 1.0e3 * min(1.0, c_e / c_gas if c_gas > 0.0 else math.inf)
    s = area / k_target - radius / dfkg
    gamma = params["gamma"]
    if s > 0.0:
        gamma = min(gamma, 2.749064e-4 * sr_mw / (math.sqrt(t) * s))
    k = ars_l1k_f(area, radius, gamma, sr_mw, st)
    return k / st["C"]["O3"] if params.get("div-o3") else k


# ══════════════════════════════════════════════════════════════════════
# Sampled environmental states
# ══════════════════════════════════════════════════════════════════════

def _base_state():
    return {
        "T": 288.0, "NUMDEN": 2.5e19,
        "xArea": {"SSA": 2.1e-7, "SSC": 4.3e-7},
        "xRadi": {"SSA": 0.8e-5, "SSC": 1.1e-5},
        "educt": {"SALAAL": 4.0e8, "SALCAL": 1.0e9},   # scenario (option B)
        "C": {"SO2": 1.0e10, "HCl": 2.0e9, "HNO3": 5.0e9,
              "O3": 3.0e12},
    }


STATES = {
    # k_ex ~ 1e-4 s^-1, no lifetime floor binds
    "mbl_moderate": _base_state(),
    "cold_dense": {**_base_state(), "T": 273.15, "NUMDEN": 2.7e19},
    # gas-lifetime floor (branch 1): enormous area, gas scarcer than educt
    # -> k_ex > 1e3, c_gas < c_educt -> k_post pinned to exactly 1e3 s^-1
    "gas_cap": {**_base_state(),
                "xArea": {"SSA": 2.0, "SSC": 3.0},
                "educt": {"SALAAL": 5.0e11, "SALCAL": 2.0e12}},
    # educt-lifetime floor (branch 2): tiny educt, huge gas
    # -> k_ex*c_gas/c_e > 1e3 -> k_post = 1e3*c_e/c_gas
    "educt_cap": {**_base_state(),
                  "educt": {"SALAAL": 1.0e3, "SALCAL": 2.0e3},
                  "C": {"SO2": 1.0e12, "HCl": 2.0e12, "HNO3": 5.0e12,
                        "O3": 3.0e12}},
    # SulfurAqChem gates: O3 <= 1e10 kills the SO2+O3 rows only
    "o3_gate_off": {**_base_state(),
                    "C": {"SO2": 1.0e10, "HCl": 2.0e9, "HNO3": 5.0e9,
                          "O3": 5.0e9}},
    # alkalinity below the 0.1 molec/cm3 guard kills the SALAAL rows
    "educt_gate_off": {**_base_state(),
                       "educt": {"SALAAL": 0.05, "SALCAL": 1.0e9}},
    # zero gas: uncapped k_ex, zero flux — the fold must stay finite
    "gas_zero": {**_base_state(),
                 "C": {"SO2": 0.0, "HCl": 0.0, "HNO3": 0.0,
                       "O3": 3.0e12}},
}


# ══════════════════════════════════════════════════════════════════════
# Tests
# ══════════════════════════════════════════════════════════════════════

class TestTableShape:
    def test_table_has_exactly_the_6_indices(self):
        assert sorted(K_MT_TABLE) == [1, 2, 3, 4, 5, 6]

    def test_row_constants_pinned(self):
        # gamma/bin/gas/educt per fullchem_SulfurAqChem's reaction list
        expect = {
            1: ("SO2", 0.11, "SSA", "SALAAL", True),
            2: ("HCl", 0.07, "SSA", "SALAAL", False),
            3: ("HNO3", 0.5, "SSA", "SALAAL", False),
            4: ("SO2", 0.11, "SSC", "SALCAL", True),
            5: ("HCl", 0.07, "SSC", "SALCAL", False),
            6: ("HNO3", 0.5, "SSC", "SALCAL", False),
        }
        for i, (gas, gamma, surf, educt, div) in expect.items():
            row = K_MT_TABLE[i]
            assert row["mw-species"] == gas
            assert row["gamma"] == gamma
            assert row["surface"] == surf
            assert row["educt"] == educt
            assert row.get("div-o3", False) is div

    def test_mw_matches_species_database(self):
        assert K_MT_MW == {"SO2": 64.04, "HCl": 36.45, "HNO3": 63.01}

    def test_educt_follows_the_bin(self):
        # SSA = fine alkaline sea salt (SALAAL), SSC = coarse (SALCAL)
        for row in K_MT_TABLE.values():
            assert row["educt"] == ("SALAAL" if row["surface"] == "SSA"
                                    else "SALCAL")


class TestExtraction:
    def test_full_schema(self):
        r = extract_k_mt([1.0])
        assert r["cantera_type"] == "custom-rate"
        assert r["class"] == "gc-het-sulfate-seasalt"
        assert r["function_name"] == "K_MT"     # writer routes via het-params
        assert r["index"] == 1
        assert r["mw"] == pytest.approx(64.04)
        assert r["mw-species"] == "SO2"
        assert r["surface"] == "SSA"
        assert r["gamma"] == pytest.approx(0.11)
        assert r["second-order"] == "SALAAL"    # option-B scenario link
        assert r["div-o3"] is True

    def test_order1_rows_omit_div_o3(self):
        for i in (2, 3, 5, 6):
            assert "div-o3" not in extract_k_mt([float(i)])

    def test_registry_entry_resolves_all_6(self):
        for i in range(1, 7):
            r = lookup_function("K_MT", [float(i)])
            assert isinstance(r, dict)   # narrow the dict | list[dict] union
            assert r["class"] == "gc-het-sulfate-seasalt"
            assert r["index"] == i

    def test_bad_index_raises(self):
        with pytest.raises(ValueError, match="1..6"):
            extract_k_mt([7.0])

    def test_wrong_arg_count_raises(self):
        with pytest.raises(ValueError, match="K_MT"):
            lookup_function("K_MT", [])


class TestRecomputeVsFortran:
    """Schema evaluator == Fortran transcription at every sampled state
    (the gamma_max cap path against the verbatim kIIR1Ltd branches)."""

    @pytest.mark.parametrize("index", list(range(1, 7)),
                             ids=[f"K_MT({i})" for i in range(1, 7)])
    @pytest.mark.parametrize("state_name", list(STATES))
    def test_post_strip_constant_matches_fortran(self, index, state_name):
        params = lookup_function("K_MT", [float(index)])
        st = STATES[state_name]
        got = eval_k_mt(params, st)
        want = ref_k_mt_post(index, st)
        assert got == pytest.approx(want, rel=1e-12, abs=0.0)

    def test_gas_cap_pins_k_to_1e3(self):
        """Branch 1 (gas lifetime floor): k_post is exactly HET_MIN_RATE."""
        params = lookup_function("K_MT", [2.0])
        got = eval_k_mt(params, STATES["gas_cap"])
        assert got == pytest.approx(1.0e3, rel=1e-9)

    def test_flux_identity_div_o3_row(self):
        """The post-strip row reproduces the Fortran FLUX exactly:
        k_post*[SO2]*[O3] == K_MT(1)*[SO2]*[SALAAL]*[O3] (state educt
        cancels against kIIR1Ltd's fold — the strip's exactness argument).
        """
        st = dict(STATES["mbl_moderate"])
        params = lookup_function("K_MT", [1.0])
        row = K_MT_TABLE[1]
        c_e = st["educt"][row["educt"]]
        k_ex = ars_l1k_f(st["xArea"][row["surface"]],
                         st["xRadi"][row["surface"]], row["gamma"],
                         math.sqrt(K_MT_MW[row["mw-species"]]), st)
        k_mt_fortran = kiir1_ltd_f(st["C"]["SO2"], c_e, k_ex) / st["C"]["O3"]
        flux_fortran = k_mt_fortran * st["C"]["SO2"] * c_e * st["C"]["O3"]
        flux_post = eval_k_mt(params, st) * st["C"]["SO2"] * st["C"]["O3"]
        assert flux_post == pytest.approx(flux_fortran, rel=1e-12)
