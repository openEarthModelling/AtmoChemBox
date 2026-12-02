"""The runs of the Chapman + NOx verification and where they write.

A configuration run is named after its file in configs/. The ensemble is the
pure-Chapman configuration started from many initial [O3].
"""
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
CONFIGS = HERE / "configs"
OUTPUT = HERE / "output"

CHAPMAN_CONSTANT = "chapman_constant"     # R1-R4 only, constant SUN
FULL_CONSTANT = "full_constant"           # R1-R10, constant SUN
FULL_DIURNAL = "full_diurnal"             # R1-R10, diurnal forcing (Figure 3b-d)
RUNS = (CHAPMAN_CONSTANT, FULL_CONSTANT, FULL_DIURNAL)

ENSEMBLE = "chapman_ensemble"             # one directory of this name under OUTPUT, with a member in each run_NN
ENSEMBLE_CONFIG = CHAPMAN_CONSTANT        # the members differ in their initial [O3] only
INITIAL_O3 = np.logspace(9, 14, 20)       # molec/cm3, log-spaced
ENSEMBLE_T_END = 2_592_000.0              # 30 days: the extremes need more than the 14 days of the configuration
ENSEMBLE_TABLE = "chapman_ensemble.csv"   # one column per member, the days, and the analytical [O3]_ss
