"""Rate function registry: maps mechanism-specific function names to Cantera params."""

from .base import lookup_function, GCRateFunction, REGISTRY, REGISTRY_FAMILIES  # noqa: F401

# Import mechanism-specific plugins so they auto-register into REGISTRY.
_generic = set(REGISTRY)
from . import geoschem  # noqa: F401
from . import heterogeneous  # noqa: F401
_geoschem = set(REGISTRY)
REGISTRY_FAMILIES.update(dict.fromkeys(_geoschem - _generic, "geoschem"))
from . import wrf  # noqa: F401
REGISTRY_FAMILIES.update(dict.fromkeys(REGISTRY.keys() - _geoschem, "wrf"))
