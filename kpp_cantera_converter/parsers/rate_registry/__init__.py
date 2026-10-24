"""Rate function registry: maps mechanism-specific function names to Cantera params."""

from .base import lookup_function, GCRateFunction, REGISTRY  # noqa: F401

# Import mechanism-specific plugins so they auto-register into REGISTRY.
from . import geoschem  # noqa: F401
from . import heterogeneous  # noqa: F401
from . import wrf  # noqa: F401
