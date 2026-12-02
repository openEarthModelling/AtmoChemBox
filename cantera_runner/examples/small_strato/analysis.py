"""Derived quantities of the Chapman + NOx verification (CGS, T = 270 K).

The analytical relations of Sect. 3.2 and the statistics that the checks of
``run.py``, Figure 3 and the numbers quoted in the paper share. The rate
constants are those of R1-R4 and R8-R10 in the paper and the mechanism.

Nothing here reads a file, prints or asserts.
"""
import numpy as np

# Chapman pure-oxygen cycle (R1-R4), CGS, T = 270 K
K1, K2, K3, K4 = 2.643e-10, 8.018e-17, 6.120e-4, 1.576e-15
# NOx catalytic cycle (R8-R10), CGS, T = 270 K
K8, K9, K10 = 6.062e-15, 1.069e-11, 1.289e-2

DAYTIME_SUN_MIN = 0.1     # from this sun fraction on, the Leighton statistics leave the night out


def chapman_o3_ss(O2, sun=1.0):
    """Pure-Chapman steady-state [O3]:  SUN * sqrt(k1*k2*[O2]^2 / (k3*k4))."""
    return sun * np.sqrt(K1 * K2 * O2**2 / (K3 * K4))


def leighton_ratio(O3, O, sun):
    """Instantaneous Leighton ratio [NO2]/[NO] ~= k8[O3] / (k9[O] + k10*SUN).

    Here k10*SUN == J_NO2. [O3], [O] and SUN may all vary in time.
    """
    return K8 * O3 / (K9 * O + K10 * sun)


def steady_tail(series, frac=0.1):
    """Mean of the last *frac* of a time series, the steady-state estimate."""
    n = max(1, int(len(series) * frac))
    return float(np.mean(series.iloc[-n:]))


def relative_error(values, reference):
    """|values - reference| / reference, element by element."""
    return np.abs(values - reference) / reference


def ensemble_terminal_error(ensemble):
    """How far the last [O3] of every ensemble member is from the analytical steady state."""
    runs = [column for column in ensemble.columns if column.startswith("run_")]
    o3_ss = float(ensemble["O3_ss"].iloc[0])
    return relative_error(ensemble[runs].iloc[-1].to_numpy(), o3_ss)


def leighton_relative_error(species, sun):
    """[NO]/[NO2] of a run against the inverted Leighton ratio, at every time step.

    *species* holds the columns O3, O, NO and NO2 of a run; *sun* the sun
    fraction at the same times.
    """
    analytical = 1.0 / leighton_ratio(species["O3"], species["O"], sun)
    return relative_error(species["NO"] / species["NO2"], analytical)
