"""Scenario model and X_INIT expansion for MechBox Explorer.

A :class:`Scenario` is the user-facing simulation request (one per batch;
every mechanism in the batch runs the same scenario).  X_INIT expansion
turns concept-level initial conditions (``ISOP_PARENT``, ``NO``, …) into
per-mechanism species mole fractions via the crosswalk, layered on the
frozen per-mechanism defaults extracted from ``julia_runner/drivers/wrf_box.jl``.

All X_INIT values are mole fractions (PPB = 1e-9, PPM = 1e-6); the worker
converts them to concentrations with ``C_AIR = P0/(R_GAS·T)``.
"""

import csv
import json
import math
from dataclasses import dataclass, field, fields

from ruamel.yaml import YAML

from webapp.config import CROSSWALK_CSV, XINIT_DEFAULTS_JSON

#: ODE solvers offered by the Julia worker (exactly these, per plan).
SOLVERS = ("rodas5p", "fbdf", "qndf", "rosenbrock23", "tsit5")

#: Photolysis modes: ``frozen`` (fixed J from table row 1) or ``diurnal``
#: (60 s interpolated solar cycle).
PHOTOLYSIS_MODES = ("frozen", "diurnal")


@dataclass
class Scenario:
    """One box-simulation request, shared by every mechanism in a batch."""

    days: float = 4.0
    temperature_k: float = 298.0
    pressure_pa: float = 101325.0
    photolysis_mode: str = "diurnal"
    j_scale: float = 1.0
    solver: str = "rodas5p"
    #: concept -> mole fraction, resolved per mechanism via the crosswalk
    xinit_concepts: dict[str, float] = field(default_factory=dict)
    #: mech -> species -> mole fraction, applied verbatim (case-sensitive)
    xinit_overrides: dict[str, dict[str, float]] = field(default_factory=dict)

    def to_dict(self) -> dict:
        """Plain-dict form for persistence (config.json) and the protocol.

        Nested dicts are copied so later mutation of the Scenario (or of the
        returned dict) cannot alias the other side.
        """
        return {
            "days": self.days,
            "temperature_k": self.temperature_k,
            "pressure_pa": self.pressure_pa,
            "photolysis_mode": self.photolysis_mode,
            "j_scale": self.j_scale,
            "solver": self.solver,
            "xinit_concepts": dict(self.xinit_concepts),
            "xinit_overrides": {mech: dict(v) for mech, v in self.xinit_overrides.items()},
        }

    @classmethod
    def from_dict(cls, data: dict) -> "Scenario":
        """Rebuild a Scenario from :meth:`to_dict` output.

        Unknown keys are ignored (run configs persist the scenario dict plus
        a ``mech`` field); nested dicts are copied.
        """
        known = {f.name for f in fields(cls)}
        kwargs = {k: v for k, v in data.items() if k in known}
        kwargs["xinit_concepts"] = dict(kwargs.get("xinit_concepts", {}))
        kwargs["xinit_overrides"] = {
            mech: dict(v) for mech, v in kwargs.get("xinit_overrides", {}).items()
        }
        return cls(**kwargs)

    def validate(self) -> list[str]:
        """Return a list of bound violations (empty when the scenario is valid)."""
        errors: list[str] = []
        if not 1.0 <= self.days <= 30.0:
            errors.append(f"days={self.days} outside [1, 30]")
        if not 200.0 <= self.temperature_k <= 400.0:
            errors.append(f"temperature_k={self.temperature_k} outside [200, 400]")
        if not 0.0 <= self.j_scale <= 3.0:
            errors.append(f"j_scale={self.j_scale} outside [0, 3]")
        if self.solver not in SOLVERS:
            errors.append(f"solver={self.solver!r} not one of {list(SOLVERS)}")
        if self.photolysis_mode not in PHOTOLYSIS_MODES:
            errors.append(
                f"photolysis_mode={self.photolysis_mode!r} not one of {list(PHOTOLYSIS_MODES)}"
            )
        for concept, value in self.xinit_concepts.items():
            if not math.isfinite(value):
                errors.append(f"xinit concept {concept} value {value} is not finite")
            elif value < 0:
                errors.append(f"xinit concept {concept} value {value} < 0")
        for mech, overrides in self.xinit_overrides.items():
            for species, value in overrides.items():
                if not math.isfinite(value):
                    errors.append(f"xinit override {mech}/{species} value {value} is not finite")
                elif value < 0:
                    errors.append(f"xinit override {mech}/{species} value {value} < 0")
        return errors


def load_crosswalk(path=CROSSWALK_CSV) -> dict[str, dict[str, str]]:
    """Read the concept crosswalk into ``{concept: {mech: species}}``."""
    crosswalk: dict[str, dict[str, str]] = {}
    with open(path, newline="", encoding="utf-8") as f:
        for row in csv.DictReader(f):
            crosswalk.setdefault(row["concept"], {})[row["mech"]] = row["species"]
    return crosswalk


def load_xinit_defaults(path=XINIT_DEFAULTS_JSON) -> dict[str, dict[str, float]]:
    """Read the frozen per-mechanism X_INIT defaults (mole fractions)."""
    with open(path, encoding="utf-8") as f:
        return json.load(f)


def mech_species(yaml_path) -> list[str]:
    """Species names of a mechanism YAML (``data["species"][*]["name"]``).

    ruamel only (never PyYAML): under YAML 1.1 an unquoted ``NO`` scalar is
    a boolean and the project has hit that trap before.  ruamel's safe
    loader resolves YAML 1.2 booleans only, so ``NO`` stays a string — the
    tests lock that contract.
    """
    yaml = YAML(typ="safe")
    with open(yaml_path, encoding="utf-8") as f:
        data = yaml.load(f)
    return [entry["name"] for entry in data["species"]]


def expand_xinit(
    scenario: Scenario,
    mech: str,
    crosswalk: dict[str, dict[str, str]],
    species_list: list[str],
    defaults: dict[str, dict[str, float]],
) -> tuple[dict[str, float], list[str]]:
    """Build the mole-fraction X_INIT dict for one mechanism.

    Layering order: copy ``defaults[mech]`` → apply concept rows via
    ``crosswalk[concept].get(mech)`` → apply this mechanism's raw overrides
    (only when the species exists in ``species_list``).  Every miss (concept
    unmapped for this mechanism, override naming an unknown species) appends
    ``f"{mech}: <detail>"`` to the returned warnings instead of raising, so
    one bad concept never blocks the other mechanisms in a batch.
    """
    xinit = dict(defaults[mech])
    warnings: list[str] = []

    for concept, value in scenario.xinit_concepts.items():
        species = crosswalk.get(concept, {}).get(mech)
        if species is None:
            warnings.append(f"{mech}: concept {concept} has no crosswalk mapping")
            continue
        xinit[species] = value

    for species, value in scenario.xinit_overrides.get(mech, {}).items():
        if species not in species_list:
            warnings.append(f"{mech}: override species {species} not in mechanism")
            continue
        xinit[species] = value

    return xinit, warnings
