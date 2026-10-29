"""Task 9: the lowering measurement gate — summarize + the config chain.

``summarize`` is the sizing brain of ``scripts/measure_lowering.py``: it
turns ``lowered`` events (mech, seconds, rss_gib) into the sizing.json
body.  These tests are fully synthetic (no Julia, no worker) — the real
subset sweep (cbm4, racm, crimech under srun) produced the committed
``webapp/defaults/sizing.json``; running that sweep is the README runbook.

Suggestion policy under test: ``pool_size`` stays at the floor of 2
(parallel workers multiply memory; raise it via MECHBOX_POOL) and
``lru_cap`` is the largest cap keeping
``pool_size * lru_cap * max_rss_gib <= 16 GiB`` (worst case: every cached
slot holds a copy of the largest measured mechanism).  Empty events fall
back to the pre-measurement defaults ``{2, 8}``.

The config tests pin the Task-9 override SEMANTICS, not frozen numbers:
``MECHBOX_POOL``/``MECHBOX_LRU`` env var > sizing.json ``suggest`` >
literal ``{2, 8}`` (file absent or unparseable).
"""

import importlib
import json
import sys

import pytest

from scripts.measure_lowering import BUDGET_GIB, main, summarize
from webapp import config


def ev(mech: str, seconds: float, rss_gib: float, cached: bool = False) -> dict:
    """One synthetic ``lowered``-event field dict, as the CLI collects them."""
    return {"mech": mech, "seconds": seconds, "rss_gib": rss_gib, "cached": cached}


# ------------------------------------------------------------ summarize


def test_summarize_two_mechs_suggest():
    """The brief's Step-1 case: one 1.4 GiB fast mech, one 1.4 GiB slow mech."""
    out = summarize([ev("cbm4", 25.0, 1.4), ev("bigma", 190.0, 1.4)])
    assert out["suggest"]["pool_size"] == 2
    assert out["suggest"]["lru_cap"] <= 11
    assert out["mechs"] == {
        "cbm4": {"seconds": 25.0, "rss_gib": 1.4},
        "bigma": {"seconds": 190.0, "rss_gib": 1.4},
    }
    assert out["max_rss_gib"] == 1.4
    # the suggestion actually respects the budget it claims to
    sug = out["suggest"]
    assert sug["pool_size"] * sug["lru_cap"] * out["max_rss_gib"] <= BUDGET_GIB


def test_summarize_empty_events_defaults():
    out = summarize([])
    assert out["mechs"] == {}
    assert out["max_rss_gib"] == 0.0
    assert out["suggest"] == {"pool_size": 2, "lru_cap": 8}


@pytest.mark.parametrize("rss", [0.9, 1.4, 1.58, 2.2, 3.9])
def test_summarize_budget_holds_across_sizes(rss):
    """Whatever the measured RSS, the suggestion stays inside 16 GiB."""
    out = summarize([ev(f"m{i}", 10.0 * i, rss) for i in range(3)])
    sug = out["suggest"]
    assert sug["pool_size"] >= 2
    assert sug["lru_cap"] >= 1
    assert sug["pool_size"] * sug["lru_cap"] * out["max_rss_gib"] <= BUDGET_GIB + 1e-9


def test_summarize_first_lower_per_mech_wins():
    """A cached re-lower (seconds=0) never overwrites the cold measurement,
    and non-lowered events sharing the list are skipped."""
    events = [
        {"type": "lowered", **ev("cbm4", 42.0, 1.5)},
        {"type": "lowered", **ev("cbm4", 0.0, 1.5, cached=True)},
        {"type": "error", "run_id": "", "message": "boom"},
    ]
    out = summarize(events)
    assert list(out["mechs"]) == ["cbm4"]
    assert out["mechs"]["cbm4"]["seconds"] == 42.0
    assert out["max_rss_gib"] == 1.5


# ------------------------------------------------- config override chain


def test_sizing_suggest_reads_file(tmp_path):
    path = tmp_path / "sizing.json"
    path.write_text(
        json.dumps(
            {"mechs": {}, "suggest": {"pool_size": 3, "lru_cap": 6}, "generated": "x"}
        )
    )
    assert config.sizing_suggest(path) == (3, 6)


@pytest.mark.parametrize(
    "content",
    [
        pytest.param(None, id="missing-file"),
        pytest.param("{not json", id="unparseable"),
        pytest.param("[]", id="json-not-object"),
        pytest.param("{}", id="no-suggest"),
        pytest.param('{"suggest": {"pool_size": 2}}', id="half-suggest"),
    ],
)
def test_sizing_suggest_fallback_literal(tmp_path, content):
    path = tmp_path / "sizing.json"
    if content is not None:
        path.write_text(content)
    assert config.sizing_suggest(path) == (2, 8)


def _reload_config():
    return importlib.reload(config)


def test_config_defaults_follow_sizing_json():
    """Env unset -> import-time defaults equal sizing.json's suggest (the
    literal {2, 8} only when the file is absent/unparseable)."""
    try:
        with pytest.MonkeyPatch.context() as mp:
            for var in ("MECHBOX_POOL", "MECHBOX_LRU"):
                mp.delenv(var, raising=False)
            cfg = _reload_config()
        expected = config.sizing_suggest()  # the committed sizing.json
        assert (cfg.POOL_SIZE, cfg.LRU_CAP) == expected
    finally:
        _reload_config()


def test_config_env_beats_sizing_json():
    """Env vars win over whatever sizing.json suggests."""
    try:
        with pytest.MonkeyPatch.context() as mp:
            mp.setenv("MECHBOX_POOL", "7")
            mp.setenv("MECHBOX_LRU", "3")
            cfg = _reload_config()
        assert (cfg.POOL_SIZE, cfg.LRU_CAP) == (7, 3)
    finally:
        _reload_config()


# ------------------------------------------- CLI against a fake worker


#: A minimal stand-in for the Julia worker's sweep surface: ready at
#: startup, ping -> ready, lower -> lowered (1.4 GiB, 12.3 s cold), EOF ->
#: clean exit.  Regression guard for the sweep loop actually SENDING a
#: lower command per mechanism (the first cut awaited ``lowered`` without
#: ever sending ``lower`` — the worker just sat in its read loop and the
#: sweep timed out with ``alive=True``).
FAKE_WORKER_SRC = '''
import json, os, sys

def emit(d):
    print(json.dumps(d), flush=True)

emit({"type": "ready", "pid": os.getpid()})
for line in sys.stdin:
    cmd = json.loads(line)
    if cmd.get("op") == "ping":
        emit({"type": "ready", "pid": os.getpid()})
    elif cmd.get("op") == "lower":
        emit({"type": "lowered", "mech": cmd.get("mech", ""), "seconds": 12.3,
              "rss_gib": 1.4, "cached": False})
    else:
        emit({"type": "error", "run_id": "", "message": "unknown op"})
'''


def test_cli_end_to_end_fake_worker(tmp_path, monkeypatch, capsys):
    fake = tmp_path / "fake_worker.py"
    fake.write_text(FAKE_WORKER_SRC)
    monkeypatch.setattr(config, "WORKER_CMD", [sys.executable, str(fake)])
    out = tmp_path / "sizing.json"

    rc = main(
        [
            "--mechs", "cbm4,racm",
            "--out", str(out),
            "--log", str(tmp_path / "worker.log"),
            "--ready-timeout", "30",
            "--lower-timeout", "30",
        ]
    )

    assert rc == 0
    data = json.loads(out.read_text())
    assert data["mechs"] == {
        "cbm4": {"seconds": 12.3, "rss_gib": 1.4},
        "racm": {"seconds": 12.3, "rss_gib": 1.4},
    }
    assert data["max_rss_gib"] == 1.4
    assert data["suggest"] == {"pool_size": 2, "lru_cap": 5}
    assert data["generated"]  # iso date stamp present
    # the sweep reported each mech as it landed
    assert "lowered cbm4" in capsys.readouterr().out


def test_cli_exits_nonzero_when_worker_errors(tmp_path, monkeypatch, capsys):
    """A worker that answers the lower op with `error` fails the sweep."""
    bad = tmp_path / "bad_worker.py"
    bad.write_text(
        "import json, sys\n"
        "print(json.dumps({'type': 'ready', 'pid': 1}), flush=True)\n"
        "for line in sys.stdin:\n"
        "    print(json.dumps({'type': 'error', 'run_id': '',\n"
        "                      'message': 'lower exploded'}), flush=True)\n"
    )
    monkeypatch.setattr(config, "WORKER_CMD", [sys.executable, str(bad)])

    rc = main(
        [
            "--mechs", "cbm4",
            "--out", str(tmp_path / "sizing.json"),
            "--log", str(tmp_path / "worker.log"),
            "--ready-timeout", "30",
            "--lower-timeout", "30",
        ]
    )

    assert rc == 1
    assert "lower exploded" in capsys.readouterr().err
    assert not (tmp_path / "sizing.json").exists()
