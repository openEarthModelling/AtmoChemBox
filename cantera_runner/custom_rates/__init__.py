"""Cantera extensible-rate classes for KPP/MCM rate laws Cantera lacks natively.

``generic`` holds the mechanism-independent families used by the paper:
``sun-power-photolysis``, ``zenith-angle-photolysis``,
``external-input-photolysis``, ``tunneling-arrhenius``, ``sigmoid-branching``
and ``simplified-troe``, plus the shared ``ENV_STATE`` dict and the CGS -> SI
unit helpers. Importing this package registers them with Cantera, which must
happen before a converted YAML that uses them is loaded.

``geoschem_heterogeneous`` (imported separately) holds schema stubs for the
GEOS-Chem heterogeneous families; their runtime is Julia-only and they are not
part of the paper.
"""

from .generic import *  # noqa: F401,F403
