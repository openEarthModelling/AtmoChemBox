"""Tests for scripts/mcm_tuvx_photolysis.py — MCM v3.3.1 isoprene zenith-angle
photolysis hosted on the WRF TUV-x J table.

Pins the mapping facts from the plan brief: 308 photolysis rows collapse to
48 distinct (l, m, n) classes split 20 anchor / 10 ratio / 18 fit, row-level
anchor precedence (CH3CO3H vs the generic-ROOH class default), the HPALD
exact l-ratio, emitted-row schema, channel-table membership, LSQ bounds for
the nitrate family, byte reproducibility, and full preservation of the
non-photolysis content and the species list.
"""

import csv
import hashlib
import importlib
import os
import re
import sys
from collections import Counter

import pytest
from ruamel.yaml import YAML

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "scripts"))
mcm_tuvx = importlib.import_module("mcm_tuvx_photolysis")

REPO = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
SOURCE_YAML = os.path.join(REPO, "mechanisms", "mcm_v3.3.1",
                             "mcm_isoprene_converted_v2.yaml")
J_TABLE_CSV = os.path.join(REPO, "julia_runner", "data", "photolysis_j_diurnal.csv")

PHOTO_TYPE = "zenith-angle-photolysis"
NOTE_RE = re.compile(
    r"^mcm-zenith l=(?P<l>[^,]+),m=(?P<m>[^,]+),n=(?P<n>[^;]+);"
    r"tier=(?P<tier>anchor|ratio|fit);scale=(?P<scale>[-+0-9.eE]+)$"
)


def _load_rt(path):
    yaml = YAML()
    yaml.preserve_quotes = True
    with open(path) as f:
        return yaml.load(f)


@pytest.fixture(scope="module")
def source_doc():
    return _load_rt(SOURCE_YAML)


@pytest.fixture(scope="module")
def photo_rows(source_doc):
    """(row_index, row) for every zenith-angle-photolysis row, file order."""
    return [
        (i, r)
        for i, r in enumerate(source_doc["reactions"])
        if r.get("type") == PHOTO_TYPE
    ]


@pytest.fixture(scope="module")
def mapping():
    return mcm_tuvx.build_mapping()


@pytest.fixture(scope="module")
def generated(tmp_path_factory):
    """Run the generator once into a scratch dir (not the repo tree)."""
    out_dir = tmp_path_factory.mktemp("gen")
    yaml_path = out_dir / "mcm_isoprene_tuvx.yaml"
    audit_path = out_dir / "photolysis_mapping_audit.csv"
    mcm_tuvx.generate(out_yaml_path=str(yaml_path), audit_path=str(audit_path))
    return str(yaml_path), str(audit_path)


@pytest.fixture(scope="module")
def generated_doc(generated):
    """The generated mechanism, loaded once (round-trip parse is ~15 s)."""
    return _load_rt(generated[0])


def test_class_collapse(photo_rows, mapping):
    """308 photolysis rows collapse to 48 distinct (l, m, n) classes."""
    classes = {(float(r["l"]), float(r["m"]), float(r["n"])) for _, r in photo_rows}
    assert len(photo_rows) == 308
    assert len(classes) == 48
    assert len(mapping) == 308
    assert len({m.row_index for m in mapping}) == 308  # row-for-row bijection


def test_tier_split(mapping, generated):
    """Class tier split 20 anchor / 10 ratio / 18 fit; rows 170/24/114."""
    _, audit_path = generated
    with open(audit_path) as f:
        rows = list(csv.DictReader(f))
    assert len(rows) == 48
    assert Counter(r["tier"] for r in rows) == {"anchor": 20, "ratio": 10, "fit": 18}
    row_split = Counter(m.tier for m in mapping)
    assert row_split == {"anchor": 170, "ratio": 24, "fit": 114}


def test_anchor_row_precedence(mapping):
    """The anchor dict outranks the class default: CH3CO3H gets its own
    channel while another member of the same generic-ROOH class (HYETHO2H)
    inherits the class default Pj_ch3o2h (CH3OOH precedes CH3CO3H)."""
    by_eq = {m.equation: m for m in mapping}
    acorh = by_eq["CH3CO3H => CH3O2 + OH"]
    assert acorh.tier == "anchor"
    assert acorh.channel == "Pj_ch3coo2h"
    assert acorh.scale == 1.0
    rooh = by_eq["HYETHO2H => HOCH2CH2O + OH"]
    assert rooh.tier == "anchor"
    assert rooh.channel == "Pj_ch3o2h"
    assert rooh.scale == 1.0


def test_no3_anchor_channels(mapping):
    """NO3 branch channels follow the TUV-x physics (tuv_photolysis.py):
    Pj_no3o2 = NO3+hv->NO+O2, Pj_no3o = NO3+hv->NO2+O(3P) — each MCM branch
    draws the matching channel's J (review finding I1: were swapped)."""
    by_eq = {m.equation: m for m in mapping}
    no = by_eq["NO3 => NO"]
    assert (no.tier, no.scale) == ("anchor", 1.0)
    assert no.channel == "Pj_no3o2"
    no2o = by_eq["NO3 => NO2 + O"]
    assert (no2o.tier, no2o.scale) == ("anchor", 1.0)
    assert no2o.channel == "Pj_no3o"


def test_hpald_exact_ratio(photo_rows, mapping):
    """HPALD class (3.8e-4, 0.396, 0.298): tier 2 on MACR, scale = 3.8e-4 /
    1.482e-6 by exact algebra."""
    idx = [
        i
        for i, r in photo_rows
        if (float(r["l"]), float(r["m"]), float(r["n"])) == (3.8e-4, 0.396, 0.298)
    ]
    assert idx  # class exists in the source
    for i in idx:
        m = next(mm for mm in mapping if mm.row_index == i)
        assert m.tier == "ratio"
        assert m.channel == "Pj_macr"
        assert m.scale == pytest.approx(3.8e-4 / 1.482e-06)
        assert m.scale == pytest.approx(256.4, rel=1e-3)


def test_rowcount_preserved(generated_doc, photo_rows):
    """308 photo rows in and out as wrf-photolysis; 1981 reactions total;
    every emitted row carries the pinned schema and a faithful note."""
    rxns = generated_doc["reactions"]
    assert len(rxns) == 1981
    types = Counter(r.get("type") for r in rxns)
    assert types["wrf-photolysis"] == 308
    assert PHOTO_TYPE not in types
    src_by_idx = {i: r for i, r in photo_rows}
    for i, r in enumerate(rxns):
        if r.get("type") != "wrf-photolysis":
            continue
        assert "cap" not in r
        assert "l" not in r and "m" not in r and "n" not in r
        channels = r["channels"]
        assert len(channels) == 1
        assert set(channels[0].keys()) == {"name", "scale"}
        src = src_by_idx[i]
        note = r["note"]
        match = NOTE_RE.match(note)
        assert match, note
        # the note restates the source row's zenith parameters exactly
        assert float(match.group("l")) == float(src["l"])
        assert float(match.group("m")) == float(src["m"])
        assert float(match.group("n")) == float(src["n"])
        assert float(match.group("scale")) == channels[0]["scale"]
        # equation / order / duplicate flags survive untouched
        assert r["equation"] == src["equation"]
        assert r["order"] == src["order"]
        assert r.get("duplicate") == src.get("duplicate")


def test_duplicate_branch_rows(generated_doc):
    """C51OOH => C51O + OH appears twice (both flagged duplicate) and the two
    rows land on different channels: the (7.649e-6, 0.682, 0.279) row on the
    anchor default, the (5.804e-6, 1.092, 0.377) row on the tier-3 proxy."""
    rows = [
        r for r in generated_doc["reactions"]
        if r["equation"] == "C51OOH => C51O + OH"
    ]
    assert len(rows) == 2
    assert all(r["duplicate"] is True for r in rows)
    channels = {r["channels"][0]["name"]: r["channels"][0]["scale"] for r in rows}
    assert set(channels) == {"Pj_pooh", "Pj_ch3o2h"}
    assert channels["Pj_ch3o2h"] == 1.0


def test_channels_in_table(mapping):
    """Every emitted channel is a column of the TUV-x diurnal table."""
    with open(J_TABLE_CSV) as f:
        fieldnames = csv.DictReader(f).fieldnames
    assert fieldnames is not None
    header = set(fieldnames) - {"t_s"}
    used = {m.channel for m in mapping}
    assert used <= header


def test_nitrate_lsq_bounded(photo_rows, mapping):
    """Tier-3 nitrate classes fit on Pj_ch3ono2: the LSQ scale stays within
    [0.5, 2.0] x the pure l-ratio l/1.588e-6 (the CH3NO3 anchor's l)."""
    src_l = {i: float(r["l"]) for i, r in photo_rows}
    fitted = [
        m for m in mapping if m.tier == "fit" and m.channel == "Pj_ch3ono2"
    ]
    assert fitted  # the nitrate family is present
    for m in fitted:
        l_ratio = src_l[m.row_index] / 1.588e-06
        assert 0.5 <= m.scale / l_ratio <= 2.0, (
            f"scale {m.scale} vs l-ratio {l_ratio} for row {m.row_index}"
        )


def test_byte_reproducible(tmp_path):
    """Two runs into two temp dirs produce identical yaml and audit bytes."""
    hashes = []
    for run in ("run1", "run2"):
        d = tmp_path / run
        d.mkdir()
        yaml_path = d / "mcm_isoprene_tuvx.yaml"
        audit_path = d / "photolysis_mapping_audit.csv"
        mcm_tuvx.generate(out_yaml_path=str(yaml_path), audit_path=str(audit_path))
        hashes.append(
            (
                hashlib.md5(yaml_path.read_bytes()).hexdigest(),
                hashlib.md5(audit_path.read_bytes()).hexdigest(),
            )
        )
    assert hashes[0] == hashes[1]


def test_yaml_no_species_intact(generated_doc, source_doc):
    """Species/phases/description/units and every non-photolysis reaction
    pass through unchanged; NO stays the string 'NO' (ruamel, never PyYAML)."""
    out = generated_doc

    assert len(out["species"]) == 615
    phase_species = out["phases"][0]["species"]
    assert "NO" in phase_species
    assert isinstance(phase_species[phase_species.index("NO")], str)
    assert out["species"] == source_doc["species"]
    assert out["phases"] == source_doc["phases"]
    assert out["description"] == source_doc["description"]
    assert out["units"] == source_doc["units"]

    src_rxns = source_doc["reactions"]
    out_rxns = out["reactions"]
    assert len(out_rxns) == len(src_rxns)
    for src, new in zip(src_rxns, out_rxns):
        if src.get("type") == PHOTO_TYPE:
            assert new.get("type") == "wrf-photolysis"
        else:
            assert new == src
