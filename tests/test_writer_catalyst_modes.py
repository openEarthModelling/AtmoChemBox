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
import os
import re
import sys

import pytest
import ruamel.yaml

from kpp_cantera_converter.writer import CanteraYamlWriter


def _mech(reactions):
    species = []
    for r in reactions:
        for token in r["equation"].replace("=>", "+").split("+"):
            # strip a stoichiometric coefficient ("0.67 ICNOO" -> "ICNOO") so
            # coefficient-prefixed product species are declared too — the
            # emitted fixture must be loadable by a real loader, not just
            # ruamel (an undeclared species fails ct.Solution outright)
            nm = re.sub(r"^[\d.]+\s*", "", token.strip()).strip()
            if nm and nm not in {s["name"] for s in species}:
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

    def test_double_serialization_does_not_mutate_input(self):
        # The workaround must not leak mutations back into the caller's dict:
        # serializing the same cantera_dict through both dialects (what
        # --engine invites) must give a clean verbatim row on the second pass,
        # not a verbatim equation still typed three-body with stale
        # efficiencies.  The fixture carries `order` inside rate-constant
        # (real transformer output does; the writer pops it when emitting),
        # so a mutation leak would also eat it for the second pass.
        import ruamel.yaml

        reaction = copy.deepcopy(TRUE_CATALYST)
        reaction["rate-constant"]["order"] = 2
        mech = _mech([reaction])
        CanteraYamlWriter(convert_catalysts=True).to_yaml(mech)
        second = ruamel.yaml.YAML().load(
            CanteraYamlWriter(convert_catalysts=False).to_yaml(mech))
        rxn = second["reactions"][0]
        assert rxn["equation"] == "OH + TOLUENE => OH + TOLUENE + CVASOA4"
        assert rxn["rate-constant"]["type"] == "arrhenius"
        assert "efficiencies" not in rxn
        assert rxn["order"] == 2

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

    def test_yaml_config_rejects_bad_engine(self, tmp_path):
        from kpp_cantera_converter.config import load_yaml_config
        cfg = tmp_path / "c.yaml"
        cfg.write_text("conversion:\n  engine: ChemMechSim\n")
        with pytest.raises(ValueError, match="engine"):
            load_yaml_config(str(cfg))

    def test_cli_engine_end_to_end(self, tmp_path, monkeypatch):
        # Run the real CLI over the real fullchem extract in both dialects
        # and pin the structural contract at the OUTPUT level: chemmechsim
        # emits no catalyst conversions, cantera does.  The CLI script is
        # kpp_cantera_converter.py at the repo root — import it by path (the
        # same-named PACKAGE shadows a plain import).
        import importlib.util
        root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
        spec = importlib.util.spec_from_file_location(
            "kcc_cli", os.path.join(root, "kpp_cantera_converter.py"))
        assert spec is not None and spec.loader is not None
        cli = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(cli)

        out = {}
        for engine in ("chemmechsim", "cantera"):
            out[engine] = tmp_path / f"{engine}.yaml"
            monkeypatch.setattr(
                sys, "argv",
                ["kpp_cantera_converter.py",
                 "origin_mechanisms/geoschem_14.5.0/fullchem_gas.kpp",
                 "-o", str(out[engine]), "--engine", engine])
            cli.main()
        text = {e: out[e].read_text() for e in out}
        assert "[Converted to Three-Body" not in text["chemmechsim"]
        assert text["chemmechsim"].count("    type: three-body") == 1
        assert "[Converted to Three-Body" in text["cantera"]
        # 30 true-catalyst conversions + the native O+O2+M row at the 2026-10
        # freeze; the guard keeps this at true catalysts only (the pre-guard
        # writer converted 110 rows, 80 of them asymmetric recycle rows)
        assert text["cantera"].count("    type: three-body") > 25


class TestLoaderRoundTrip:
    """The docstring claims real loaders parse species-on-both-sides natively
    — exercise one real loader (Cantera) on the emitted fixture instead of
    only comparing ruamel dicts."""

    def test_recycle_row_loads_in_cantera_with_species_preserved(self):
        ct = pytest.importorskip("cantera")
        writer = CanteraYamlWriter(convert_catalysts=True)
        text = writer.to_yaml(_mech([copy.deepcopy(RECYCLE)]))
        import tempfile, os
        with tempfile.NamedTemporaryFile(
                "w", suffix=".yaml", delete=False) as f:
            f.write(text)
            path = f.name
        try:
            gas = ct.Solution(path)
        finally:
            os.unlink(path)
        assert gas.n_reactions == 1
        rxn = gas.reaction(0)
        # the recycled species stays a reactant (no cancellation)
        assert rxn.reactants["ICNOO"] == 1.0
        assert rxn.reactants["NO"] == 1.0
