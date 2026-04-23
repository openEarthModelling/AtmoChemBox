import pytest
from kpp_cantera_converter.custom_rates.geoschem_heterogeneous.het_utils import (
    ars_l1k, dfk_gas, gamma_schwartz,
)


def test_dfk_gas_basic():
    """Gas-phase diffusion coefficient has correct order of magnitude."""
    d = dfk_gas(NUMDEN=2.5e19, T=298.0, srMw=34.0)
    assert d > 0
    assert 1e-4 < d < 1.0  # typical range for atmospheric conditions


def test_dfk_gas_increases_with_temperature():
    """Dfkg should increase with temperature."""
    d_cold = dfk_gas(NUMDEN=2.5e19, T=200.0, srMw=34.0)
    d_warm = dfk_gas(NUMDEN=2.5e19, T=300.0, srMw=34.0)
    assert d_warm > d_cold


def test_ars_l1k_basic():
    """Foundation uptake formula returns positive rate for reasonable inputs."""
    k = ars_l1k(Area=1.0e-6, radius=1.0e-5, gamma=0.2, srMw=34.0,
                NUMDEN=2.5e19, T=298.0)
    assert k > 0
    assert k < 1.0  # first-order rate, should be small


def test_ars_l1k_zero_gamma():
    """Zero uptake coefficient gives zero rate."""
    k = ars_l1k(Area=1.0e-6, radius=1.0e-5, gamma=0.0, srMw=34.0,
                NUMDEN=2.5e19, T=298.0)
    assert k == 0.0


def test_ars_l1k_increases_with_area():
    """Rate should increase with aerosol surface area."""
    k_small = ars_l1k(Area=1.0e-7, radius=1.0e-5, gamma=0.2, srMw=34.0,
                     NUMDEN=2.5e19, T=298.0)
    k_large = ars_l1k(Area=1.0e-5, radius=1.0e-5, gamma=0.2, srMw=34.0,
                     NUMDEN=2.5e19, T=298.0)
    assert k_large > k_small


def test_gamma_schwartz_basic():
    """Schwartz model gives correct effective gamma."""
    g = gamma_schwartz(alpha=0.5, gb=0.1)
    expected = 1.0 / (1.0 / 0.5 + 1.0 / 0.1)  # = 1/12
    assert abs(g - expected) < 1e-10


def test_gamma_schwartz_zero_gb():
    """Zero gas-phase uptake gives zero effective gamma."""
    g = gamma_schwartz(alpha=0.5, gb=0.0)
    assert g == 0.0


def test_gamma_schwartz_zero_alpha():
    """Zero accommodation coefficient gives zero effective gamma."""
    g = gamma_schwartz(alpha=0.0, gb=0.1)
    assert g == 0.0
