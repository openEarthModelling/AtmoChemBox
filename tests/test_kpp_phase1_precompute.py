"""Offline unit tests for the Phase-1 precompute tools (Task 2).

Covers kpp_reference_box/precompute/parse_gckpp.py and slot_j_table.py
against small hand-written fixtures — no network, no Julia, no gckpp
generation.  The fixtures mirror the REAL generated-file formats as
pinned during the real run against kpp_reference_box/gckpp_1480/:

- gckpp_Parameters.F90: ``INTEGER, PARAMETER :: NSPEC = 362`` /
  ``NREACT`` census lines plus one ``INTEGER, PARAMETER :: ind_<NAME> = <N>``
  line per species covering 1..NSPEC (variable 1..NVAR, fixed after; KPP
  3.5.0 keeps SPC_NAMES itself in gckpp_Monitor.F90 as chunked SPC_NAMES_k
  arrays — the ind_ list carries the same order and is the parse surface).
- gckpp_Rates.F90: ``RCONST(<n>) = (<rhs>)`` assignments inside
  Update_RCONST; indices 891+ (the PHOTOL block) appear TWICE in the
  generated file (two F90_RCONST inline sections) so the parser must
  dedupe by index; constant-rate rows appear only as
  ``! RCONST(<n>) = constant rate coefficient`` comments.
- photolysis_j_diurnal_geoschem.csv: header ``t_s,<168 Pj_*> channels``;
  t_s in SECONDS, 96 hourly nodes (0..342000) spanning the full 4-day run.
- photolysis_mapping_audit.csv: columns
  ``channel,equation,j2j_reaction,j2j_factor,j2j_band,tier,tuv_reaction,
  channel_name,scale,scale_method,rationale``; ``channel`` = PHOTOL slot
  number, ``channel_name`` = J-table column, ``scale`` = fold scale.
"""

import csv
import json
import math
import re

import pytest

from kpp_reference_box.precompute import parse_gckpp, slot_j_table

# ---------------------------------------------------------------------------
# Solidified real-run exception lists (recorded from the actual 14.8.0 first
# generation, NOT asserted against any plan census): kpp_only = the 7 KPP
# prod/loss ledger species (== NFAM; every name matches the L*|P* tracker
# pattern), yaml_only = the YAML-species-section extras (bath gas M, het
# placeholders PROD, O3 stratospheric columns O3A/O3C, seasalt-SO2
# reservoirs).  Note the species section ends before `phases:` — the YAML's
# own `- name: gas` PHASE entry is not a species (a whole-file regex
# wrongly adds it as a 9th yaml_only entry).
# The offline test below pins their structure and the ledger pattern; the
# fixture-based checks pin the diff mechanics that produced them.
SOLIDIFIED_KPP_ONLY = [
    "LCH4", "LCO", "LOX", "PCO", "PH2O2", "POX", "PSO4",
]
SOLIDIFIED_YAML_ONLY = [
    "M", "O3A", "O3C", "PROD", "SALASO2", "SALASO3",
    "SALCSO2", "SALCSO3",
]
LEDGER_PATTERN = re.compile(r"^[LP][A-Za-z0-9_]+$")


# ---------------------------------------------------------------------------
# Fixture builders (miniature but format-faithful gckpp / database / CSVs)
# ---------------------------------------------------------------------------

def write_parameters(path, nspec, nreact, species):
    """species: list of names in KPP order (index = position + 1)."""
    lines = ["MODULE gckpp_Parameters", ""]
    for key, val in (("NSPEC", nspec), ("NREACT", nreact)):
        lines.append(f"  INTEGER, PARAMETER :: {key} = {val} ")
    for i, name in enumerate(species, start=1):
        lines.append(f"  INTEGER, PARAMETER :: ind_{name} = {i} ")
    lines += ["", "END MODULE gckpp_Parameters", ""]
    path.write_text("\n".join(lines))


def write_rates(path, rconst_lines):
    body = ["SUBROUTINE Update_RCONST ()", ""]
    body += [f"  {ln}" for ln in rconst_lines]
    body += ["", "END SUBROUTINE Update_RCONST", ""]
    path.write_text("\n".join(body))


MINI_RCONST = [
    "RCONST(1) = (K_MT(1))",
    "RCONST(2) = (GCARR_ac(1.50d-12,-90.0d0))",
    "RCONST(7) = (K_CLD(1))",
    "RCONST(100) = (GCARR_ac(2.70d-12,350.0d0))",
    "RCONST(825) = (IuptkBySulf1stOrd(State_Het))",
    "! RCONST(128) = constant rate coefficient",
    # The generated 14.8.0 file emits the PHOTOL block twice (two inlined
    # F90_RCONST sections); identical duplicates must dedupe to one entry.
    "RCONST(891) = (PHOTOL(2))",
    "RCONST(891) = (PHOTOL(2))",
]

MINI_SPECIES_DB = """\
# GEOS-Chem Species Database (mini fixture)
A3O2:
  Formula: CH3CH2CH2OO
  FullName: Primary peroxy radical from C3H8
  MW_g: 75.10
CO_PROP: &COproperties
  Formula: CO
  Is_Gas: true
  MW_g: 28.01
CO:
  << : *COproperties
  FullName: Carbon monoxide
  Background_VV: 1.0e-7
'NO':
  MW_g: 30.01   # quoted name (YAML 1.1 bool trap)
H2:
  MW_g: 2.016
N2:
  MW_g: 28.014
"""

# LCO is a KPP prod/loss ledger species deliberately given NO MW entry: the
# ledger (L*|P*) tracker pattern must register the gap without failing.
MINI_SPECIES_DB_LEDGER_GAP = MINI_SPECIES_DB.replace(
    "N2:\n  MW_g: 28.014\n",
    "N2:\n  MW_g: 28.014\nLCO:\n  FullName: CO loss ledger\n",
)

MINI_YAML_MECH = """\
description: mini mechanism fixture
species:
  - name: A3O2  # CH3CH2CH2OO
    composition: {}
  - name: CO
    composition: {}
  - name: M
    composition: {}
phases:
  - name: gas
    species: [A3O2, CO, M]
reactions: []
"""


def build_gckpp_dir(tmp, species_db_text=MINI_SPECIES_DB):
    gckpp = tmp / "gckpp_fixture"
    gckpp.mkdir()
    species = ["A3O2", "CO", "NO", "H2", "N2", "LCO"]
    write_parameters(gckpp / "gckpp_Parameters.F90", len(species), 891, species)
    write_rates(gckpp / "gckpp_Rates.F90", MINI_RCONST)
    db = tmp / "species_database.yml"
    db.write_text(species_db_text)
    yaml_mech = tmp / "mech.yaml"
    yaml_mech.write_text(MINI_YAML_MECH)
    return gckpp, db, yaml_mech


# ---------------------------------------------------------------------------
# Step-1 test 1: species table + MW join
# ---------------------------------------------------------------------------

def test_species_table_mw(tmp_path):
    gckpp, db, yaml_mech = build_gckpp_dir(tmp_path)
    out = tmp_path / "gen"
    out.mkdir()
    parse_gckpp.main(gckpp_dir=gckpp, out_dir=out,
                     yaml_mech=yaml_mech, species_db=db)
    rows = list(csv.DictReader((out / "species_table.csv").open()))
    # 1..NSPEC rows in KPP (ind_) order — here LCO carries the registered
    # ledger MW gap, so its mw_g cell is 0.0 but the row survives.
    assert [int(r["kpp_index"]) for r in rows] == [1, 2, 3, 4, 5, 6]
    assert [r["kpp_name"] for r in rows] == ["A3O2", "CO", "NO", "H2",
                                             "N2", "LCO"]
    # The brief's exact pin: A3O2 keeps the species_database.yml literal.
    assert rows[0]["mw_g"] == "75.10"
    # Anchor-merged entry (CO: << : *COproperties) and quoted-name entry.
    assert rows[1]["mw_g"] == "28.01"
    assert rows[2]["mw_g"] == "30.01"
    assert rows[5]["mw_g"] == "0.0"
    # Census carries the first-generation numbers from gckpp_Parameters.
    census = json.loads((out / "census.json").read_text())
    assert census["nspec"] == 6
    assert census["nreact"] == 891


def test_species_table_mw_gap_writes_zero(tmp_path):
    """A ledger species with no MW entry writes mw_g 0.0 — NEVER an empty
    trailing cell.  The Fortran consumer (kpp_box_driver.F90 species-table
    read, ``READ(LU_SPEC,*) idx, nm, mw_val``) is list-directed: an empty
    third field counts as a missing value, so the read silently consumes
    the NEXT record's index as the MW and swallows that row.  0.0 is inert
    — ledger trackers are diagnostic species with no reactions, so MW/
    SR_MW are never read for them.
    """
    gckpp, db, yaml_mech = build_gckpp_dir(tmp_path)
    out = tmp_path / "gen"
    out.mkdir()
    parse_gckpp.main(gckpp_dir=gckpp, out_dir=out,
                     yaml_mech=yaml_mech, species_db=db)
    lines = (out / "species_table.csv").read_text().splitlines()
    # LCO (ledger pattern, no MW entry in the fixture DB): numeric 0.0
    # third field, row present.
    assert "6,LCO,0.0" in lines
    # Never a trailing empty field on ANY row.
    assert not [ln for ln in lines if ln.endswith(",")]


# ---------------------------------------------------------------------------
# Step-1 test 2: het RCONST extraction
# ---------------------------------------------------------------------------

def test_het_rconst_extraction(tmp_path):
    gckpp, db, yaml_mech = build_gckpp_dir(tmp_path)
    out = tmp_path / "gen"
    out.mkdir()
    parse_gckpp.main(gckpp_dir=gckpp, out_dir=out,
                     yaml_mech=yaml_mech, species_db=db)
    census = json.loads((out / "census.json").read_text())
    # K_MT | K_CLD | K_MDL | State_Het on the RHS -> het; the GCARR row and
    # the commented constant-rate row are not; the duplicated PHOTOL row is
    # gas-side and dedupes.
    assert census["het_rconst"] == [1, 7, 825]


# ---------------------------------------------------------------------------
# Step-1 test 3: slot-J folding (hand-calc, BoxCore.jl:368-382 semantics)
# ---------------------------------------------------------------------------

MINI_J_CSV = """\
t_s,Pj_a,Pj_b
0,1.0,10.0
3600,3.0,30.0
7200,2.0,20.0
"""

MINI_AUDIT_CSV = """\
channel,equation,j2j_reaction,j2j_factor,j2j_band,tier,tuv_reaction,channel_name,scale,scale_method,rationale
1,A + hv = B,A        PHOTON    B,1.0,A,1,1,Pj_a,0.5,distinct-channel,fold x0.5
2,C + hv = D,C        PHOTON    D,1.0,C,1,1,Pj_b,1.0,distinct-channel,exact channel
4,E + hv = F,E        PHOTON    F,1.0,E,1,1,Pj_a,0.0,zero,dead slot
"""


def read_slot_rows(out_csv):
    with out_csv.open() as fh:
        rows = list(csv.DictReader(fh))
    return rows


def test_slot_j_folding(tmp_path):
    j_csv = tmp_path / "j.csv"
    j_csv.write_text(MINI_J_CSV)
    audit_csv = tmp_path / "audit.csv"
    audit_csv.write_text(MINI_AUDIT_CSV)
    out_csv = tmp_path / "slot_j.csv"

    # 0..7500 s at 60 s -> 126 rows; 4 slots (3 mapped, slot 3 unmapped).
    slot_j_table.main(j_csv=j_csv, audit_csv=audit_csv, out_csv=out_csv,
                      j_scale=1.0, t_end=7500.0, dt=60.0, n_slots=4)
    rows = read_slot_rows(out_csv)
    assert len(rows) == 126
    assert list(rows[0].keys()) == ["t_s", "slot_1", "slot_2", "slot_3",
                                    "slot_4"]

    def row_at(t):
        return next(r for r in rows if int(r["t_s"]) == t)

    # BoxCore lo/frac hand-calc: lo = clamp(floor(t/dt), 0, n_nodes-2) with
    # frac = clamp((t - t[lo])/dt, 0, 1); value = (1-frac)*v_lo + frac*v_hi.
    # t=1800 s (30 min): frac=0.5, Pj_a = 0.5*1.0 + 0.5*3.0 = 2.0 ->
    # slot_1 = scale 0.5 * 2.0 = 1.0 (the brief's worked example).
    r = row_at(1800)
    assert float(r["slot_1"]) == pytest.approx(1.0)
    assert float(r["slot_2"]) == pytest.approx(0.5 * 10.0 + 0.5 * 30.0)
    # t=0 must be node 0 exactly.
    r = row_at(0)
    assert float(r["slot_1"]) == pytest.approx(0.5 * 1.0)
    # Interior node boundary t=3600: next-segment semantics (lo advances,
    # frac = 0) -> the node's own value, NOT a previous-segment extrapolation.
    r = row_at(3600)
    assert float(r["slot_1"]) == pytest.approx(0.5 * 3.0)
    assert float(r["slot_2"]) == pytest.approx(30.0)
    # t=7200 == last node: lo clamps to n-2, frac clamps to 1 -> last node.
    r = row_at(7200)
    assert float(r["slot_1"]) == pytest.approx(0.5 * 2.0)
    assert float(r["slot_2"]) == pytest.approx(20.0)
    # t=7500 > last node: BoxCore clamp holds the last node value.
    r = row_at(7500)
    assert float(r["slot_1"]) == pytest.approx(0.5 * 2.0)

    # Unmapped slot (no audit row) and scale=0.0 slot: constant zero columns.
    for r in rows:
        assert float(r["slot_3"]) == 0.0
        assert float(r["slot_4"]) == 0.0

    # j_scale multiplies the folded sum after the channel loop (BoxCore
    # apply_photolysis! order) — t=1800 slot_1 = 0.5 * (0.5*2.0) = 0.5.
    out2 = tmp_path / "slot_j_scaled.csv"
    slot_j_table.main(j_csv=j_csv, audit_csv=audit_csv, out_csv=out2,
                      j_scale=0.5, t_end=7500.0, dt=60.0, n_slots=4)
    rows2 = read_slot_rows(out2)
    r2 = next(r for r in rows2 if int(r["t_s"]) == 1800)
    assert float(r2["slot_1"]) == pytest.approx(0.5)
    # Spot-check the lo-index arithmetic directly against BoxCore's formula
    # (1-based there, 0-based here) on a non-grid time.
    dt = 3600.0
    ptimes = [0.0, 3600.0, 7200.0]
    t = 5400.0
    lo = min(max(int(math.floor(t / dt)), 0), len(ptimes) - 2)
    frac = min(max((t - ptimes[lo]) / dt, 0.0), 1.0)
    interp = (1 - frac) * 3.0 + frac * 2.0
    r3 = next(r for r in rows if int(r["t_s"]) == 5400)
    assert float(r3["slot_1"]) == pytest.approx(0.5 * interp)


# ---------------------------------------------------------------------------
# Step-1 test 4: join exceptions recorded (both directions + MW-gap policy)
# ---------------------------------------------------------------------------

def test_join_exceptions_recorded(tmp_path):
    gckpp, db, yaml_mech = build_gckpp_dir(
        tmp_path, species_db_text=MINI_SPECIES_DB_LEDGER_GAP)
    out = tmp_path / "gen"
    out.mkdir()
    # LCO (ledger pattern, no MW) is registered, not fatal:
    parse_gckpp.main(gckpp_dir=gckpp, out_dir=out,
                     yaml_mech=yaml_mech, species_db=db)
    census = json.loads((out / "census.json").read_text())
    # Both-direction exception lists exist, are sorted non-empty string lists.
    for key in ("kpp_only", "yaml_only"):
        assert isinstance(census[key], list)
        assert census[key] and all(isinstance(s, str) for s in census[key])
        assert census[key] == sorted(census[key])
    # KPP = {A3O2, CO, NO, H2, N2, LCO}, YAML = {A3O2, CO, M}.
    assert census["kpp_only"] == ["H2", "LCO", "N2", "NO"]
    assert census["yaml_only"] == ["M"]

    # The solidified real-run lists obey the same shape: every kpp_only
    # entry is an L*|P* ledger tracker (the recorded exception pattern),
    # and neither list is empty.
    assert SOLIDIFIED_KPP_ONLY and SOLIDIFIED_YAML_ONLY
    assert SOLIDIFIED_KPP_ONLY == sorted(SOLIDIFIED_KPP_ONLY)
    assert SOLIDIFIED_YAML_ONLY == sorted(SOLIDIFIED_YAML_ONLY)
    assert all(LEDGER_PATTERN.match(s) for s in SOLIDIFIED_KPP_ONLY)

    # A NON-ledger species missing MW is a census gap -> exit 1.
    db_broken = tmp_path / "species_database_broken.yml"
    db_broken.write_text(MINI_SPECIES_DB_LEDGER_GAP.replace(
        "'NO':\n  MW_g: 30.01   # quoted name (YAML 1.1 bool trap)\n", ""))
    out_b = tmp_path / "gen_broken"
    out_b.mkdir()
    with pytest.raises(SystemExit) as exc:
        parse_gckpp.main(gckpp_dir=gckpp, out_dir=out_b,
                         yaml_mech=yaml_mech, species_db=db_broken)
    assert exc.value.code == 1
