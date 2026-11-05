# tests/test_webapp_coverage.py — webapp 可见机制的 crosswalk/X_INIT 覆盖门
# (plan Task 2, 2026-11-05: 解封 geoschem_fullchem_tuvx_1480).
#
# The 14.8.0 tuvx freeze carries 6 species absent from 14.5.0 (LHMSAQ LHMSMP
# MDL PHMSAQ PHMSMP PSO4MP — the SO2-multiphase additions).  It stayed hidden
# until the crosswalk/X_INIT defaults covered the mechanism; these tests pin
# that coverage so the unhide cannot silently regress.

import csv
import json
import re
from pathlib import Path

from webapp import config

MECH_1480 = "geoschem_fullchem_tuvx_1480"
MECH_1450 = "geoschem_fullchem_tuvx"
YAML_1480 = config.MECH_DIR / "geoschem_14.8.0" / f"{MECH_1480}.yaml"


def _species(yaml_path: Path) -> set:
    """Species names from a mechanism YAML (text scan — no YAML bool traps)."""
    text = yaml_path.read_text(encoding="utf-8")
    body = text[text.index("species:"):text.index("reactions:")]
    return set(re.findall(r"^\s*- name: (\S+)", body, re.M))


def _crosswalk() -> dict:
    with config.CROSSWALK_CSV.open(newline="", encoding="utf-8") as fh:
        return {(r["concept"], r["mech"]): r["species"] for r in csv.DictReader(fh)}


def test_tuvx_1480_crosswalk_mirrors_1450():
    rows = _crosswalk()
    c1450 = {c for (c, m) in rows if m == MECH_1450}
    c1480 = {c for (c, m) in rows if m == MECH_1480}
    assert len(c1450) == 19
    assert c1480 == c1450  # same concept coverage as the visible 14.5.0 twin
    species1480 = _species(YAML_1480)
    for (c, m), sp in rows.items():
        if m == MECH_1480:
            assert sp in species1480, (c, sp)
            # mirror: identical species name as the 1450 row (shared gas set)
            assert sp == rows[(c, MECH_1450)]


def test_tuvx_1480_xinit_key_species_exist_and_mirror_1450():
    xi = json.loads(config.XINIT_DEFAULTS_JSON.read_text(encoding="utf-8"))
    assert MECH_1480 in xi
    assert set(xi[MECH_1480]) <= _species(YAML_1480)
    # 6 new multiphase species stay implicit-0 (products, not ICs): the key
    # mirrors the 1450 entry verbatim
    assert xi[MECH_1480] == xi[MECH_1450]
    assert not ({"LHMSAQ", "LHMSMP", "MDL", "PHMSAQ", "PHMSMP", "PSO4MP"}
                & set(xi[MECH_1480]))


def test_tuvx_1480_not_hidden():
    from webapp import app
    assert MECH_1480 not in app.WEBAPP_HIDDEN_MECHS
    assert MECH_1480 in app.list_mechanisms()


def test_hidden_reasons_complete():
    """Every hidden mechanism carries a non-trivial reason (plan Task 3) —
    the hidden list is census-managed, and a name without a reason is a
    name nobody will remember how to unhide."""
    from webapp import app
    reasons = getattr(app, "WEBAPP_HIDDEN_REASONS", None)
    assert isinstance(reasons, dict)
    assert set(reasons) == set(app.WEBAPP_HIDDEN_MECHS)
    for mech, reason in reasons.items():
        assert isinstance(reason, str) and len(reason) > 20, mech
