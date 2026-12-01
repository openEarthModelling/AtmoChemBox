#!/usr/bin/env python3
"""Analytical relations of the Chapman + NOx mechanism at 270 K (CGS).

The rate constants are those of Table 2 of the paper and of the converted
mechanism. cantera_runner/examples/small_strato/analytical.py holds the same
values for the simulation scripts of that example.
"""
import numpy as np

# Chapman pure-oxygen cycle (R1-R4), CGS, T = 270 K
K1, K2, K3, K4 = 2.643e-10, 8.018e-17, 6.120e-4, 1.576e-15
# NOx catalytic cycle (R8-R10), CGS, T = 270 K
K8, K9, K10 = 6.062e-15, 1.069e-11, 1.289e-2


def chapman_o3_ss(O2, sun=1.0):
    """Pure-Chapman steady-state [O3]:  SUN * sqrt(k1*k2*[O2]^2 / (k3*k4))."""
    return sun * np.sqrt(K1 * K2 * O2**2 / (K3 * K4))


def leighton_ratio(O3, O, sun):
    """Instantaneous Leighton ratio [NO2]/[NO] ~= k8[O3] / (k9[O] + k10*SUN).

    Here k10*SUN == J_NO2. [O3], [O] and SUN may all vary in time.
    """
    return K8 * O3 / (K9 * O + K10 * sun)
