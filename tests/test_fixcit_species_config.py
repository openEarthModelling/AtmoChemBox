"""Tests for the species-constraint configuration in fixcit_simulate.

These constants drive the hybrid/per_step/init_only constraint dispatch in main().
Importing the module is safe: main() runs only under ``if __name__ == "__main__"``.
"""
import sys
from pathlib import Path

# fixcit_simulate.py lives in cantera_runner/examples/fixcit/src/; add it to sys.path.
_FIXCIT_SRC = Path(__file__).resolve().parents[1] / "cantera_runner" / "examples" / "fixcit" / "src"
if str(_FIXCIT_SRC) not in sys.path:
    sys.path.insert(0, str(_FIXCIT_SRC))

import fixcit_simulate  # noqa: E402


def test_isoprene_is_per_step_constrained():
    """Isoprene is an injected boundary condition (113->0 ppbv monotonic decay)
    and must be constrained every timestep, like NO/O3."""
    assert "isoprene" in fixcit_simulate.ENVIRONMENT_SPECIES
    # Sanity: the mapping is consistent with SPECIES_MAP / OBSERVED_SPECIES.
    assert fixcit_simulate.ENVIRONMENT_SPECIES["isoprene"][0] == "C5H8"


def test_hybrid_mode_routes_isoprene_to_constraint_not_init():
    """In hybrid mode, isoprene must be in constrained_species and excluded
    from init_species (it is set at t=0 via the constraint path, which runs
    on the very first update() call before integration)."""
    init_species, constrained_species = fixcit_simulate.resolve_constraint_config("hybrid")
    assert "isoprene" in constrained_species
    assert "isoprene" not in init_species
