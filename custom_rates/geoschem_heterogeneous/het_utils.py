"""Shared mathematical utilities for GEOS-Chem heterogeneous rate functions."""
from __future__ import annotations
from math import sqrt


def dfk_gas(NUMDEN: float, T: float, srMw: float) -> float:
    """Gas-phase diffusion coefficient for aerosol uptake.

    Fortran: Dfkg = (9.45e17 / NUMDEN) * sqrt(T) * sqrt(3.472e-2 + 1/srMw^2)

    Parameters: NUMDEN [molec/cm3], T [K], srMw = sqrt(MW [g/mol])
    Returns: Dfkg [cm2/s]
    """
    return (9.45e17 / NUMDEN) * sqrt(T) * sqrt(3.472e-2 + 1.0 / (srMw * srMw))


def ars_l1k(Area: float, radius: float, gamma: float, srMw: float,
            NUMDEN: float, T: float) -> float:
    """Foundation aerosol uptake rate (Jacob 2000, used by most uptake functions).

    Formula: k = Area / (r/Dfkg + 2.749064e-4 * srMw / (gamma * sqrt(T)))
    (rateLawUtilFuncs.F90:77; srMw = sqrt(mol wt [g/mole]), F90:161)

    Parameters:
        Area [cm2/cm3], radius [cm], gamma (uptake coefficient),
        srMw = sqrt(MW [g/mol]), NUMDEN [molec/cm3], T [K]
    Returns: k [s-1] (first-order rate)
    """
    if gamma <= 0.0:
        return 0.0
    Dfkg = dfk_gas(NUMDEN, T, srMw)
    gas_phase_resistance = radius / Dfkg
    surface_resistance = 2.749064e-4 * srMw / (gamma * sqrt(T))
    return Area / (gas_phase_resistance + surface_resistance)


def gamma_schwartz(alpha: float, gb: float) -> float:
    """Effective uptake coefficient using Schwartz resistance model.

    Formula: 1/gamma_eff = 1/alpha + 1/gb

    Parameters: alpha (mass accommodation coeff), gb (gas-phase diffusion-limited uptake)
    Returns: gamma_eff (effective uptake coefficient)
    """
    if alpha <= 0.0 or gb <= 0.0:
        return 0.0
    return 1.0 / (1.0 / alpha + 1.0 / gb)
