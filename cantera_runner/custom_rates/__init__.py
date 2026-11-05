# 注：本文件注释写作时使用重组前路径/模块名（2026-11-05 家族化重组之前的布局）
"""Cantera extensible-rate implementations.

Gas-phase GEOS-Chem ``gc-*`` classes are implemented only in Julia
(``julia_runner/src/GeosRates.jl``, loaded by ChemMechSim.jl); the former legacy
Python copies were removed 2026-10-29 (docs/ARCHITECTURE_REVIEW.md §4A).
This package keeps the generic families and the heterogeneous ``gc-het-*``
families.
"""

from .generic import *  # noqa: F401,F403
