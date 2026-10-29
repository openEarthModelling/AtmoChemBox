"""Writer engine dialects for species-on-both-sides rows (`--engine`).

Two behaviors under test:

1. Symmetry guard (both engines): a RECYCLE row — the species reappears on the
   product side with a SMALLER coefficient (``ICNOO + NO => 0.67 ICNOO + ...``)
   — must never be catalyst-converted. The conversion deletes the species
   wholesale from both sides, which for unequal coefficients changes net
   stoichiometry (0.33 N created per ICNOO+NO event; found as the runaway
   nitrogen source in the geoschem_fullchem_tuvx 4-day box, 2026-10-29). Such
   rows keep the species on both sides of the emitted equation, which both
   Cantera and ChemMechSim parse natively.

2. Engine dialect: ``cantera`` (convert_catalysts=True, default) converts TRUE
   catalysts (equal coefficients on both sides) to three-body M rows;
   ``chemmechsim`` (convert_catalysts=False) keeps every equation verbatim —
   ChemMechSim's rate law runs over reactant-side coefficients and its ODE uses
   net products-minus-reactants, so no protection is needed.
"""

import copy

import pytest
import ruamel.yaml

from kpp_cantera_converter.writer import CanteraYamlWriter


def _mech(reactions):
    species = []
    for r in reactions:
        for token in r["equation"].replace("=>", "+").split("+"):
            nm = token.strip()
            if nm and not nm[0].isdigit() and nm not in {s["name"] for s in species}:
                species.append({"name": nm, "composition": {}})
    return {"species": species, "reactions": reactions}


RECYCLE = {
    # The runaway-N row: net -0.33 ICNOO per event must stay in the equation.
    "equation": "ICNOO + NO => 0.67 ICNOO + 0.231 PROPNN + NO2 + 0.099 ETHLN",
    "rate-constant": {"type": "arrhenius", "A": 2.0e-12, "b": 0.0, "Ea": 0.0},
    "orders": {"ICNOO": 1, "NO": 1},
}

TRUE_CATALYST = {
    "equation": "OH + TOLUENE => OH + TOLUENE + CVASOA4",
    "rate-constant": {"type": "arrhenius", "A": 1.7e-12, "b": 0.0, "Ea": 352.0},
    "orders": {"OH": 1, "TOLUENE": 1},
}


def _first_reaction(writer, reactions):
    parsed = ruamel.yaml.YAML().load(writer.to_yaml(_mech(copy.deepcopy(reactions))))
    return parsed["reactions"][0]


class TestSymmetryGuard:
    @pytest.mark.parametrize("convert_catalysts", [True, False])
    def test_recycle_row_keeps_full_equation(self, convert_catalysts):
        rxn = _first_reaction(CanteraYamlWriter(convert_catalysts=convert_catalysts),
                              [copy.deepcopy(RECYCLE)])
        # Equation unchanged, species on both sides preserved verbatim
        assert rxn["equation"] == RECYCLE["equation"]
        assert rxn["rate-constant"]["type"] == "arrhenius"

    @pytest.mark.parametrize("convert_catalysts", [True, False])
    def test_fractional_radical_recycle_keeps_full_equation(self, convert_catalysts):
        # MP + OH => 0.3 OH + ... (net -0.7 OH): radical-budget break if converted
        rxn = _first_reaction(
            CanteraYamlWriter(convert_catalysts=convert_catalysts),
            [{"equation": "MP + OH => 0.7 MO2 + 0.3 OH + 0.3 CH2O + H2O",
              "rate-constant": {"type": "arrhenius", "A": 1.9e-12, "b": 0.0, "Ea": 0.0},
              "orders": {"MP": 1, "OH": 1}}])
        assert rxn["equation"] == "MP + OH => 0.7 MO2 + 0.3 OH + 0.3 CH2O + H2O"


class TestEngineDialects:
    def test_cantera_mode_converts_true_catalyst(self):
        rxn = _first_reaction(CanteraYamlWriter(convert_catalysts=True),
                              [copy.deepcopy(TRUE_CATALYST)])
        assert rxn["equation"] == "TOLUENE + M => TOLUENE + CVASOA4 + M"
        assert rxn["type"] == "three-body"
        assert rxn["efficiencies"] == {"OH": 1.0}

    def test_default_is_cantera_mode(self):
        rxn = _first_reaction(CanteraYamlWriter(), [copy.deepcopy(TRUE_CATALYST)])
        assert rxn["type"] == "three-body"

    def test_chemmechsim_mode_keeps_true_catalyst_verbatim(self):
        rxn = _first_reaction(CanteraYamlWriter(convert_catalysts=False),
                              [copy.deepcopy(TRUE_CATALYST)])
        assert rxn["equation"] == "OH + TOLUENE => OH + TOLUENE + CVASOA4"
        assert rxn["rate-constant"]["type"] == "arrhenius"
        assert "efficiencies" not in rxn

    def test_engine_roundtrip_both_modes(self):
        # Same mechanism through both dialects: rates identical structure,
        # only the carrier representation differs.
        cantera = _first_reaction(CanteraYamlWriter(convert_catalysts=True),
                                  [copy.deepcopy(TRUE_CATALYST)])
        native = _first_reaction(CanteraYamlWriter(convert_catalysts=False),
                                 [copy.deepcopy(TRUE_CATALYST)])
        assert cantera["rate-constant"]["A"] == native["rate-constant"]["A"]


class TestCLIWiring:
    def test_config_default_engine_cantera(self):
        from kpp_cantera_converter.config import DEFAULT_CONFIG
        assert DEFAULT_CONFIG["engine"] == "cantera"
