"""Tests for webapp.scenario + webapp.config — Scenario model, crosswalk
concept expansion, and env-overridable app constants.

All expansion tests run against the real ``julia_runner/data/species_crosswalk.csv`` and
``julia_runner/data/xinit_defaults.json`` (Task 1 artifacts).  Values coming out of the
defaults JSON are compared with ``pytest.approx`` — the artifact stores
``.12e``-formatted floats that may sit 1 ulp from a recomputed product —
while values the Scenario itself carries (3e-9 overrides) compare exactly.
"""

import importlib
from pathlib import Path

import pytest

from webapp import config
from webapp.scenario import (
    SOLVERS,
    Scenario,
    expand_xinit,
    load_crosswalk,
    load_xinit_defaults,
    mech_species,
)

CROSSWALK = load_crosswalk()
DEFAULTS = load_xinit_defaults()


# ---------------------------------------------------------------- Scenario


def test_scenario_roundtrip():
    scenario = Scenario(
        xinit_concepts={"ISOP_PARENT": 3e-9, "NO": 0.6e-9},
        xinit_overrides={"cbm4": {"ISOP": 3e-9}},
    )
    assert Scenario.from_dict(scenario.to_dict()) == scenario
    assert Scenario.from_dict(Scenario().to_dict()) == Scenario()


def test_from_dict_ignores_extra_keys_and_copies_nested():
    source = Scenario(xinit_overrides={"cbm4": {"ISOP": 3e-9}})
    d = source.to_dict()
    d["mech"] = "cbm4"  # run configs persist scenario + mech together
    rebuilt = Scenario.from_dict(d)
    assert rebuilt == source
    rebuilt.xinit_overrides["cbm4"]["ISOP"] = 1.0
    assert source.xinit_overrides["cbm4"]["ISOP"] == 3e-9


def test_validate_bounds():
    invalid = [
        dict(days=0.0),
        dict(days=31.0),
        dict(temperature_k=500.0),
        dict(j_scale=-1.0),
        dict(j_scale=4.0),
        dict(solver="rk4"),
        dict(photolysis_mode="wet"),
        dict(xinit_concepts={"ISOP_PARENT": -1e-9}),
        dict(xinit_overrides={"cbm4": {"O3": -5e-9}}),
        # non-finite xinit values (nan sneaks past ``value < 0``) must be
        # caught here, before they reach the jsonflat wire
        dict(xinit_concepts={"ISOP_PARENT": float("nan")}),
        dict(xinit_concepts={"ISOP_PARENT": float("inf")}),
        dict(xinit_overrides={"cbm4": {"O3": float("nan")}}),
        dict(xinit_overrides={"cbm4": {"O3": float("inf")}}),
    ]
    for kwargs in invalid:
        assert Scenario(**kwargs).validate(), kwargs
    assert Scenario().validate() == []
    assert set(SOLVERS) == {"rodas5p", "fbdf", "qndf", "rosenbrock23", "tsit5"}


def test_validate_names_the_non_finite_value():
    errors = Scenario(xinit_concepts={"ISOP_PARENT": float("nan")}).validate()
    assert any("ISOP_PARENT" in e and "nan" in e for e in errors)
    errors = Scenario(xinit_overrides={"cbm4": {"O3": float("inf")}}).validate()
    assert any("cbm4/O3" in e and "inf" in e for e in errors)


# ------------------------------------------------------------- expand_xinit


def test_expand_xinit_concept_over_default():
    scenario = Scenario(xinit_concepts={"ISOP_PARENT": 3e-9})
    species = mech_species(config.MECH_DIR / "wrf_chem_v4.8.0" / "racm.yaml")
    xinit, warnings = expand_xinit(scenario, "racm", CROSSWALK, species, DEFAULTS)
    assert xinit["ISO"] == 3e-9  # crosswalk maps racm ISOP_PARENT -> ISO
    assert warnings == []
    assert xinit["O3"] == pytest.approx(DEFAULTS["racm"]["O3"])
    assert xinit["NO"] == pytest.approx(0.5e-9)


def test_expand_xinit_warns_unmapped_concept_and_override():
    crosswalk = {concept: dict(mechs) for concept, mechs in CROSSWALK.items()}
    del crosswalk["ISOP_PARENT"]["mozcart"]  # simulate a mech with no mapping row

    scenario = Scenario(xinit_concepts={"ISOP_PARENT": 3e-9})
    species = mech_species(config.MECH_DIR / "wrf_chem_v4.8.0" / "mozcart.yaml")
    xinit, warnings = expand_xinit(scenario, "mozcart", crosswalk, species, DEFAULTS)
    assert any("mozcart" in w for w in warnings)
    assert xinit == DEFAULTS["mozcart"]  # concept skipped, defaults intact

    scenario = Scenario(xinit_overrides={"cbm4": {"NOSUCH": 1e-9, "O3": 5e-9}})
    species = mech_species(config.MECH_DIR / "wrf_chem_v4.8.0" / "cbm4.yaml")
    xinit, warnings = expand_xinit(scenario, "cbm4", CROSSWALK, species, DEFAULTS)
    assert any("NOSUCH" in w for w in warnings)
    assert "NOSUCH" not in xinit
    assert xinit["O3"] == 5e-9  # sibling override for a real species applies


def test_expand_xinit_override_for_other_mechs_is_ignored():
    scenario = Scenario(xinit_overrides={"cbm4": {"O3": 5e-9}})
    species = mech_species(config.MECH_DIR / "wrf_chem_v4.8.0" / "racm.yaml")
    xinit, warnings = expand_xinit(scenario, "racm", CROSSWALK, species, DEFAULTS)
    assert warnings == []
    assert xinit == DEFAULTS["racm"]


# ------------------------------------------------------------ mech_species


def test_mech_species_no_is_a_string():
    names = mech_species(config.MECH_DIR / "wrf_chem_v4.8.0" / "cbm4.yaml")
    assert "NO" in names and "NO2" in names
    assert all(isinstance(n, str) for n in names)
    assert not any(isinstance(n, bool) for n in names)
    cb05 = mech_species(config.MECH_DIR / "wrf_chem_v4.8.0" / "cb05_sorg_aq.yaml")
    assert "no" in cb05 and "no2" in cb05
    assert any(name.islower() for name in cb05)


# ------------------------------------------------------------------ config


def _reload_config():
    return importlib.reload(config)


def test_config_defaults():
    try:
        with pytest.MonkeyPatch.context() as mp:
            for var in ("MECHBOX_POOL", "MECHBOX_LRU", "MECHBOX_WORKER_CMD", "CMS_PROJECT"):
                mp.delenv(var, raising=False)
            cfg = _reload_config()
            assert cfg.REPO_ROOT == Path(__file__).resolve().parents[1]
            assert cfg.MECH_DIR.is_dir()
            # 32 webapp-visible + eight hidden: the gc-het-uptake freeze and
            # the mcm_isoprene conversion INTERMEDIATE (pinned bytes, installed
            # once from cantera_runner/examples/mcm — convert_mcm.sh gates but never installs
            # over them at HEAD; app.WEBAPP_HIDDEN_MECHS — the worker can't
            # lower either) plus the two 14.8.0 freezes (geoschem_fullchem_
            # {het,tuvx}_1480 — paper artifacts of the 14.8.0 upgrade, not
            # webapp-official: the crosswalk/X_INIT defaults don't cover the
            # 6 new multiphase species) plus geoschem_carbon (frozen 2026-11-02;
            # its 6 geoschem-host-rate slot rows have no Julia runtime handler
            # yet) plus geoschem_hg (frozen 2026-11-02; its 35 gc-het-hg rows
            # and 23 host-J photolysis placeholders have no Julia handlers
            # yet) plus the 2026-11-04 het-parity artifact
            # geoschem_fullchem_het_1480_unstripped (fix ④, the
            # --keep-educts variant — a Julia-only keeper dialect).
            # rglob: YAMLs live one per family subdir
            # (mechanisms/<family>/<mech>.yaml), no stray top-level YAMLs.
            # The fp re-freeze (geoschem_fullchem_het_1480_fp.yaml) is owned
            # by a separate thread and UNTRACKED here — excluded from the
            # census so it holds on a clean checkout (39 tracked); the fp
            # thread bumps this count when it lands.
            assert len(list(cfg.MECH_DIR.glob("*.yaml"))) == 0
            assert len([p for p in cfg.MECH_DIR.rglob("*.yaml") if not p.name.endswith("_fp.yaml")]) == 39
            assert cfg.CROSSWALK_CSV.is_file()
            assert cfg.XINIT_DEFAULTS_JSON.is_file()
            assert cfg.WORKER_SCRIPT == cfg.REPO_ROOT / "webapp" / "worker" / "worker.jl"
            assert cfg.RUNS_DIR == cfg.REPO_ROOT / "webapp" / "runs"
            expected_project = Path("~/Project/20260529_ChemSim/ChemMechSim.jl").expanduser()
            assert cfg.WORKER_CMD == ["julia", f"--project={expected_project}", "--startup-file=no"]
            # Task 9: import-time defaults follow the override chain
            # (env > sizing.json suggest > literal {2,8}) — pin the chain,
            # not frozen numbers. sizing_suggest() reads the committed
            # webapp/defaults/sizing.json and falls back to (2, 8) itself.
            assert (cfg.POOL_SIZE, cfg.LRU_CAP) == config.sizing_suggest()
            assert cfg.POLL_SECONDS == 2.0
    finally:
        _reload_config()


def test_config_env_overrides():
    try:
        with pytest.MonkeyPatch.context() as mp:
            mp.setenv("MECHBOX_POOL", "5")
            mp.setenv("MECHBOX_LRU", "11")
            mp.setenv("MECHBOX_WORKER_CMD", "julia --project=/tmp/other-cms")
            cfg = _reload_config()
            assert cfg.POOL_SIZE == 5
            assert cfg.LRU_CAP == 11
            assert cfg.WORKER_CMD == ["julia", "--project=/tmp/other-cms"]
        with pytest.MonkeyPatch.context() as mp:
            mp.setenv("CMS_PROJECT", "/tmp/cms-from-env")
            cfg = _reload_config()
            assert cfg.WORKER_CMD == ["julia", "--project=/tmp/cms-from-env", "--startup-file=no"]
    finally:
        _reload_config()
