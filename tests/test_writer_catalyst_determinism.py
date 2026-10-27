"""Writer catalyst-choice determinism (mozart_mosaic VBS rows).

mozart_mosaic's VBS rows reach the writer as two channels; the arrhenius
channel is ``{S021} OH + TOLUENE = OH + TOLUENE + CVASOA4 : ARR2(...)`` —
BOTH species catalytic (identical positive coefficients on both sides), so
the writer's catalytic -> three-body workaround has two valid catalysts. It
used to pick ``list(common)[0]`` — set order, i.e. hash-seed-random across
processes: two consecutive conversions of the same mechanism flipped
OH/TOLUENE roles and emitted different YAMLs. The choice must be
deterministic: the FIRST catalyst in the equation's own reactant order
(``OH``) is removed to the efficiency, leaving ``TOLUENE`` reacting.
"""

import pytest
from kpp_cantera_converter.writer import CanteraYamlWriter


@pytest.fixture
def vbs_dict():
    return {
        "species": [
            {"name": "OH", "composition": {}},
            {"name": "TOLUENE", "composition": {}},
            {"name": "CVASOA4", "composition": {}},
        ],
        "reactions": [
            {
                "equation": "OH + TOLUENE => OH + TOLUENE + CVASOA4",
                "rate-constant": {"type": "arrhenius", "A": 1.7e-12, "b": 0.0, "Ea": 352.0},
                "orders": {"OH": 1, "TOLUENE": 1},
            }
        ],
    }


class TestCatalystChoice:
    def test_first_reactant_is_the_catalyst(self, vbs_dict):
        import ruamel.yaml

        out = CanteraYamlWriter().to_yaml(vbs_dict)
        parsed = ruamel.yaml.YAML().load(out)
        rxn = parsed["reactions"][0]
        assert rxn["equation"] == "TOLUENE + M => TOLUENE + CVASOA4 + M"
        assert rxn["type"] == "three-body"
        assert rxn["efficiencies"] == {"OH": 1.0}

    def test_repeated_write_is_identical(self, vbs_dict):
        import copy

        # to_yaml converts the catalytic row in place; each call needs a
        # fresh copy of the same input.
        first = CanteraYamlWriter().to_yaml(copy.deepcopy(vbs_dict))
        second = CanteraYamlWriter().to_yaml(copy.deepcopy(vbs_dict))
        assert first == second
