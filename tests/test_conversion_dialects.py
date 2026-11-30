"""Photolysis names resolve in the input mechanism's dialect."""
from argparse import Namespace

import pytest
from ruamel.yaml import YAML

from kpp_cantera_converter.config import get_final_config
from kpp_cantera_converter.convert import convert
from kpp_cantera_converter.parsers.rate_registry import lookup_function
from kpp_cantera_converter.parsers.rate_registry.base import REGISTRY_FAMILIES

def test_mcm_kpp_photolysis(tmp_path):
    source = tmp_path / "photo.kpp"
    source.write_text(
        "#DEFVAR\nNO2 = IGNORE;\nNO = IGNORE;\nO = IGNORE;\n"
        "#EQUATIONS\n<1> NO2 + hv = NO + O : J(J_NO2);\n"
    )
    constants = tmp_path / "rates.f90"
    constants.write_text(
        "INTEGER, PARAMETER :: J_NO2 = 4\n"
        "SUBROUTINE UPDATE_J\n"
        "J(J_NO2) = 1.165E-02*(cos(zenith)**0.244)*exp(-0.267*(1./cos(zenith)))\n"
        "END SUBROUTINE UPDATE_J\n"
    )
    for dialect in ("auto", "mcm"):
        output, _, unresolved = convert(source, fortran_path=constants, dialect=dialect)
        assert not unresolved
        [photo] = YAML(typ="safe").load(output)["reactions"]
        assert photo["type"] == "zenith-angle-photolysis"
        assert photo["l"] == pytest.approx(1.165e-2)


@pytest.mark.parametrize("dialect", ["mcm", "geoschem"])
def test_non_wrf_j_lookup(dialect):
    with pytest.raises(ValueError, match="Unknown rate function"):
        lookup_function("J", [4], family=dialect)


def test_wrf_and_geoschem_keep_registered_rates():
    assert lookup_function("j", [None], raw_args=["Pj_no2"], family="wrf")["class"] == "wrf-photolysis"
    assert lookup_function("usr_HO2_HO2", [None] * 3, family="wrf")
    assert lookup_function("k_trop", [1], family="geoschem")


def test_registry_names_cannot_leak_between_families():
    for name, family in REGISTRY_FAMILIES.items():
        for other in {"wrf", "geoschem", "mcm"} - {family}:
            with pytest.raises(ValueError, match="Unknown rate function"):
                lookup_function(name.swapcase(), [], family=other)



def test_yaml_dialect_can_be_set_without_engine(tmp_path):
    config = tmp_path / "conversion.yaml"
    config.write_text("conversion:\n  dialect: mcm\n")
    assert get_final_config(Namespace(config=config, dialect=None))["dialect"] == "mcm"
    assert get_final_config(Namespace(config=config, dialect="wrf"))["dialect"] == "wrf"
