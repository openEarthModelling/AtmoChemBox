"""Offline source-assertion tests for the Phase-1 scenario export (Task 3).

Covers the ``--export-scenario`` mode of ``julia_runner/drivers/het_box.jl``
and the ``join_ic`` step of ``kpp_reference_box/precompute/parse_gckpp.py``
— no Julia execution, no network, no gckpp generation.  Three contract
families:

1. ``KPP_TIMELINE_HEADER`` is the SINGLE-SOURCE timeline header literal in
   het_box.jl (prefix/suffix verbatim per the plan contract; byte-equal to
   ``EXPECTED_TIMELINE_HEADER`` in the Fortran driver once Task 4 creates
   it — skipped while that file is absent).
2. The State_Het section of that header COVERS THE DERIVED READ SET: the
   H% fields actually read by the het functions the origin fullchem.eqn
   calls (transitively through their Fortran call graph), arrays expanded
   name_i per the HetState declaration in commonIncludeVars.H.  This is a
   derivation from the vendored Fortran sources, never a copied list.
3. het_box.jl carries the export wiring (flag, header constant, geos_chem_het_k
   calls), and join_ic joins the exported IC/educt tables onto the KPP
   species table with the census-exception guard (a drifted name exits 1).

Not exported by contract (documented deviations, kept out of the required
column set): ``TurnOffHetRates`` (the KPP driver hard-sets ``.false.``) and
the mathematical constants ``PI``/``AVO`` (fixed State_Het members the
driver sets once at init — not scenario state).
"""

import json
import re
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parent.parent
HET_BOX = REPO / "julia_runner" / "drivers" / "het_box.jl"
# the KPP timeline serialization lives in GEOS_Chem_Het since the
# 2026-11-05 driver extraction: the KPP_TIMELINE_HEADER literal + the
# State_Het column table stay in the scenarios shard (this path), while
# kpp_dump_row!/_kpp_derived_header/_kpp_statehet_val moved on to
# het/layer.jl (restructure stage ②a, 2026-11-05)
HET_SCENARIOS = REPO / "julia_runner" / "src" / "GEOS_Chem" / "state" / "scenarios.jl"
DRIVER_F90 = REPO / "kpp_reference_box" / "gas_box" / "kpp_box_driver.F90"
PARSE_GCKPP = REPO / "kpp_reference_box" / "precompute" / "parse_gckpp.py"
ORIGIN = REPO / "origin_mechanisms" / "geoschem_14.8.0"
EQN = ORIGIN / "fullchem" / "fullchem.eqn"
RATE_SRCS = (ORIGIN / "rateLawUtilFuncs.F90",
             ORIGIN / "fullchem" / "fullchem_RateLawFuncs.F90")
COMMON_INC = ORIGIN / "commonIncludeVars.H"

# timeline.csv contract (plan Task 3): fixed prefix, fixed K-fallback suffix
TIMELINE_PREFIX = ["t_s", "suncos", "relhum", "temp", "numden", "h2o"]
TIMELINE_SUFFIX = ["k_cld_1", "k_cld_2", "k_cld_3",
                   "k_cld_4", "k_cld_5", "k_cld_6", "k_mdl"]

# State_Het members every Fortran het function can read but the timeline
# must NOT carry (see module docstring).
READSET_EXCLUDED = {"turnoffhetrates", "pi", "avo"}

HEADER_RE = re.compile(r'const\s+KPP_TIMELINE_HEADER\s*=\s*"([^"]*)"')


def het_box_header():
    """The KPP_TIMELINE_HEADER literal from het/scenarios.jl (must exist)."""
    text = HET_SCENARIOS.read_text() if HET_SCENARIOS.exists() else ""
    m = HEADER_RE.search(text)
    assert m, "KPP_TIMELINE_HEADER literal not found in het/scenarios.jl"
    return m.group(1)


# ---------------------------------------------------------------------------
# Fortran read-set derivation (shared by the coverage test)
# ---------------------------------------------------------------------------

# FUNCTION / SUBROUTINE unit starts, incl. type-prefixed FUNCTION
# declarations (REAL(dp) FUNCTION ...) — a bare `FUNCTION` anchor misses
# those and silently drops whole bodies (found during Task 3 derivation).
_UNIT_RE = re.compile(
    r"^\s*(?:(?:REAL|INTEGER|LOGICAL|DOUBLE\s+PRECISION)"
    r"(?:\s*\([^)]*\))?\s+)?(FUNCTION|SUBROUTINE)\s+(\w+)\s*[(\s]",
    re.IGNORECASE | re.M)
_H_READ_RE = re.compile(r"H%\s*(\w+)", re.IGNORECASE)


def _unit_bodies():
    """{UNITNAME: body text} over the two vendored rate-law sources."""
    bodies = {}
    for path in RATE_SRCS:
        src = path.read_text()
        for m in _UNIT_RE.finditer(src):
            kind, name = m.group(1), m.group(2)
            end = re.search(r"^\s*END\s*(?:" + kind + r"\s+\w+)?\s*$",
                            src[m.end():], re.IGNORECASE | re.M)
            assert end, f"unterminated {kind} {name} in {path.name}"
            # first definition wins; Fortran links one body per name anyway
            bodies.setdefault(name.upper(), src[m.end():m.end() + end.start()])
    return bodies


def _het_called():
    """Het function names actually called by the origin fullchem.eqn."""
    from kpp_cantera_converter.parsers.rate_registry.heterogeneous import (
        ALL_HET_FUNCTION_NAMES)
    tokens = set(re.findall(r"[A-Za-z_]\w*", EQN.read_text()))
    known = {n.upper() for n in ALL_HET_FUNCTION_NAMES}
    return {t.upper() for t in tokens} & known


def _transitive_reads():
    """H% field reads (lowered) reachable from the eqn-called het functions."""
    bodies = _unit_bodies()
    reads, seen, work = set(), set(), list(_het_called())
    while work:
        nm = work.pop()
        if nm in seen:
            continue
        seen.add(nm)
        body = bodies.get(nm)
        if body is None:
            continue  # e.g. K_MDL: an array filled in unbuildable Fortran
        reads |= {f.lower() for f in _H_READ_RE.findall(body)}
        work.extend(t.upper() for t in re.findall(r"[A-Za-z_]\w*", body)
                    if t.upper() in bodies and t.upper() != nm)
    return reads


def _hetstate_arrays():
    """{field.lower(): dim} for the array members of the HetState type."""
    src = COMMON_INC.read_text()
    block = re.search(r"^\s*TYPE\b[^!\n]*::\s*HetState\b(.*?)^\s*END\s+TYPE",
                      src, re.IGNORECASE | re.S | re.M)
    assert block, "HetState type not found in commonIncludeVars.H"
    return {m.group(1).lower(): int(m.group(2))
            for m in re.finditer(r"::\s*(\w+)\s*\((\d+)\)", block.group(1))}


def _required_statehet_columns():
    """Timeline columns the derived read set demands (arrays -> name_i)."""
    arrays = _hetstate_arrays()
    cols = set()
    for f in _transitive_reads() - READSET_EXCLUDED:
        if f in arrays:
            cols |= {f"{f}_{i}" for i in range(1, arrays[f] + 1)}
        else:
            cols.add(f)
    return cols


# ---------------------------------------------------------------------------
# 1. single-source header
# ---------------------------------------------------------------------------

def test_timeline_header_single_source():
    header = het_box_header()
    cols = header.split(",")
    assert cols[:len(TIMELINE_PREFIX)] == TIMELINE_PREFIX
    assert cols[-len(TIMELINE_SUFFIX):] == TIMELINE_SUFFIX
    assert len(cols) == len(set(cols)), "duplicate timeline column"
    # the State_Het section is nonempty between the pinned bookends
    assert len(cols) > len(TIMELINE_PREFIX) + len(TIMELINE_SUFFIX)
    if not DRIVER_F90.exists():
        pytest.skip("kpp_box_driver.F90 not created yet (Task 4 closes the loop)")
    m = re.search(r"EXPECTED_TIMELINE_HEADER[^='\"]*=['\"]([^'\"]*)['\"]",
                  DRIVER_F90.read_text())
    assert m, "EXPECTED_TIMELINE_HEADER literal not found in the F90 driver"
    assert m.group(1) == header


# ---------------------------------------------------------------------------
# 2. State_Het read-set coverage (the derivation test — the contract's
#    enforcement: every field the Fortran actually reads must be a column)
# ---------------------------------------------------------------------------

def test_export_covers_statehet_readset():
    cols = het_box_header().split(",")
    statehet = cols[len(TIMELINE_PREFIX):len(cols) - len(TIMELINE_SUFFIX)]
    statehet_lower = {c.lower() for c in statehet}
    required = _required_statehet_columns()
    missing = required - statehet_lower
    assert not missing, (
        f"timeline State_Het columns miss fields the Fortran reads: "
        f"{sorted(missing)}")
    # the excluded members are genuinely read but not scenario state —
    # pin the exclusion so it cannot silently grow
    reads = _transitive_reads()
    assert READSET_EXCLUDED <= reads, (
        "an excluded name is no longer read by the Fortran — prune "
        f"READSET_EXCLUDED: {sorted(READSET_EXCLUDED - reads)}")
    # array members must be FULLY flattened (a partial pHSSA_1-only export
    # would still satisfy the superset check for the scalarized name)
    arrays = _hetstate_arrays()
    for f, dim in arrays.items():
        have = {c for c in statehet_lower if c.startswith(f + "_")}
        if have:
            assert have == {f"{f}_{i}" for i in range(1, dim + 1)}, (
                f"array {f} partially flattened: {sorted(have)}")


# ---------------------------------------------------------------------------
# 3. export wiring in the driver
# ---------------------------------------------------------------------------

def test_het_box_export_wiring():
    src = HET_BOX.read_text()
    assert '"--export-scenario"' in src
    assert "KPP_TIMELINE_HEADER" in src
    assert re.search(r"geos_chem_het_k\s*\(", src), \
        "export k_cld/k_mdl columns must ride GEOS_Chem_Het.geos_chem_het_k"
    # the sole sanctioned instrumented re-run must not write the frozen
    # reference outputs: export mode diverts the solve CSV under the
    # export dir
    assert "EXPORT_DIR" in src


# ---------------------------------------------------------------------------
# 4. join_ic (parse_gckpp) — fixture-based, offline
# ---------------------------------------------------------------------------

JOIN_FIXTURE = {
    # the real export writes EVERY u0 species (most at 0.0) — only the
    # census kpp_only ledger species are legitimately IC-less
    "ic_het.csv": ("species,value_molec_cm3\n"
                   "O3,1.0e12\n"
                   "so2,9.85e9\n"          # case-insensitive join
                   "NO,5.0e11\n"
                   "SALACL,0.0\n"),
    "educt_pin.csv": ("species,value_molec_cm3\n"
                      "SALACL,4.0e8\n"),
    "species_table.csv": ("kpp_index,kpp_name,mw_g\n"
                          "1,O3,48.00\n"
                          "2,SO2,64.00\n"
                          "3,NO,30.00\n"
                          "4,SALACL,\n"
                          "5,LCO,\n"),
    "census.json": {"yaml_only": [], "kpp_only": ["LCO"]},
}


def _write_join_fixture(root):
    scen = root / "scenario"
    gen = root / "gen"
    scen.mkdir(parents=True)
    gen.mkdir()
    (scen / "ic_het.csv").write_text(JOIN_FIXTURE["ic_het.csv"])
    (scen / "educt_pin.csv").write_text(JOIN_FIXTURE["educt_pin.csv"])
    (gen / "species_table.csv").write_text(JOIN_FIXTURE["species_table.csv"])
    (gen / "census.json").write_text(json.dumps(JOIN_FIXTURE["census.json"]))
    return scen, gen


def _run_join(scen, gen):
    return subprocess.run(
        [sys.executable, str(PARSE_GCKPP),
         "--join-ic", str(scen), "--out-dir", str(gen)],
        capture_output=True, text=True)


def test_join_ic_roundtrip(tmp_path):
    scen, gen = _write_join_fixture(tmp_path)
    r = _run_join(scen, gen)
    assert r.returncode == 0, r.stderr

    het_rows = (gen / "ic_het_kpp.csv").read_text().splitlines()
    assert het_rows[0] == "kpp_index,kpp_name,value"
    # all 5 KPP species, in kpp_index order, missing (ledger) -> 0.0
    assert het_rows[1:] == ["1,O3,1.0e12", "2,SO2,9.85e9",
                            "3,NO,5.0e11", "4,SALACL,0.0", "5,LCO,0.0"]
    # the gas IC is the same table with the SO2 seed zeroed
    gas_rows = (gen / "ic_gas_kpp.csv").read_text().splitlines()
    assert gas_rows[1:] == ["1,O3,1.0e12", "2,SO2,0.0",
                            "3,NO,5.0e11", "4,SALACL,0.0", "5,LCO,0.0"]
    ep = (gen / "educt_pin_kpp.csv").read_text().splitlines()
    assert ep == ["kpp_index,kpp_name,value", "4,SALACL,4.0e8"]


def test_join_ic_tampered_name_exits_1(tmp_path):
    # rename one IC species: the unmatched list no longer equals the census
    # yaml_only exception list -> exit 1 (never a silent zero)
    scen, gen = _write_join_fixture(tmp_path)
    (scen / "ic_het.csv").write_text(
        JOIN_FIXTURE["ic_het.csv"].replace("NO,5.0e11", "NOX,5.0e11"))
    r = _run_join(scen, gen)
    assert r.returncode == 1
    assert "NOX" in (r.stderr + r.stdout)


def test_join_ic_missing_kpp_side_exits_1(tmp_path):
    # a species dropped from the table: the IC-side unmatched list drifts
    # off the census yaml_only list (reported under the IC-side spelling)
    # -> exit 1
    scen, gen = _write_join_fixture(tmp_path)
    (gen / "species_table.csv").write_text(
        JOIN_FIXTURE["species_table.csv"].replace("2,SO2,64.00\n", ""))
    r = _run_join(scen, gen)
    assert r.returncode == 1
    assert "so2" in (r.stderr + r.stdout).lower()


def test_join_ic_educt_unmatched_exits_1(tmp_path):
    # every educt must pin a real KPP species — no exceptions list applies
    scen, gen = _write_join_fixture(tmp_path)
    (scen / "educt_pin.csv").write_text(
        JOIN_FIXTURE["educt_pin.csv"].replace("SALACL", "SALACLX"))
    r = _run_join(scen, gen)
    assert r.returncode == 1
    assert "SALACLX" in (r.stderr + r.stdout)


def test_join_ic_real_artifacts(tmp_path):
    """Smoke over the real gen/ artifacts when a prior export ran (skipped
    on a fresh checkout — gen/ is gitignored)."""
    scen = REPO / "kpp_reference_box" / "gen" / "scenario"
    gen = REPO / "kpp_reference_box" / "gen"
    for f in (scen / "ic_het.csv", scen / "educt_pin.csv",
              gen / "species_table.csv", gen / "census.json"):
        if not f.is_file():
            pytest.skip(f"export artifacts absent: {f.name} (run build_phase1.sh het)")
    for name in ("species_table.csv", "census.json"):
        shutil.copyfile(gen / name, tmp_path / name)
    gen = tmp_path
    census = json.loads((gen / "census.json").read_text())
    r = _run_join(scen, gen)
    assert r.returncode == 0, r.stderr
    nspec = census["nspec"]
    het = (gen / "ic_het_kpp.csv").read_text().splitlines()
    assert len(het) == nspec + 1
    assert het[1].startswith("1,")
    gas = (gen / "ic_gas_kpp.csv").read_text().splitlines()
    so2 = [ln for ln in gas if ln.split(",")[1].upper() == "SO2"]
    assert so2 and so2[0].split(",")[2] == "0.0"
    ep = (gen / "educt_pin_kpp.csv").read_text().splitlines()
    assert len(ep) == 10  # header + the 9 prescribed educts
