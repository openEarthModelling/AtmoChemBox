"""Task 1 (kpp-box phase 2): vendored GEOS-Chem 14.8.0 host closure.

Guards the artifacts produced by kpp_reference_box/gen/extract_host_closure.py:

- origin_mechanisms/geoschem_14.8.0_host/   the vendored closure tree
  (byte-identical copies from the local geos-chem tag-14.8.0 shallow clone,
  mirroring upstream relative paths) + NOTES.md provenance
- kpp_reference_box/gen/extract_host_closure.py   the extraction script
  (BFS over the USE/module closure of the two KPP-side entry files)
- kpp_reference_box/host_closure_check.sh   the standalone compile gate

The compile gate itself is NOT run here (it is a gfortran build step, run via
`bash kpp_reference_box/host_closure_check.sh`); these tests pin the static
contract: extraction script present/runnable, closure tree md5-verified
against NOTES.md, provenance fields present, and the KPP-side exclusion rule
(no gckpp_*/rateLawUtilFuncs/fullchem_* tree copies vendored).
"""

import re
import subprocess
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
HOST_DIR = REPO / "origin_mechanisms" / "geoschem_14.8.0_host"
NOTES = HOST_DIR / "NOTES.md"
EXTRACT = REPO / "kpp_reference_box" / "gen" / "extract_host_closure.py"
CHECK_SH = REPO / "kpp_reference_box" / "host_closure_check.sh"

# Machine-parsed md5 table rows in NOTES.md: "<32 hex>  <relative path>".
MD5_ROW = re.compile(r"^([0-9a-f]{32})\s{2}(\S+)$", re.MULTILINE)


def _notes_text():
    assert NOTES.is_file(), f"missing {NOTES} — run extract_host_closure.py"
    return NOTES.read_text(encoding="utf-8")


def _md5_of(path):
    import hashlib

    return hashlib.md5(path.read_bytes()).hexdigest()


def test_extraction_script_exists():
    """The extraction script ships and --help runs without error."""
    assert EXTRACT.is_file(), f"missing {EXTRACT}"
    proc = subprocess.run(
        ["python3", str(EXTRACT), "--help"],
        capture_output=True,
        text=True,
        cwd=REPO,
    )
    assert proc.returncode == 0, proc.stderr
    assert "usage" in proc.stdout.lower()


def test_host_closure_check_script_exists():
    """The standalone compile gate ships and is a bash script."""
    assert CHECK_SH.is_file(), f"missing {CHECK_SH}"
    head = CHECK_SH.read_text(encoding="utf-8").splitlines()[0]
    assert "bash" in head, "host_closure_check.sh must carry a bash shebang"


def test_closure_notes_md5():
    """Every NOTES.md md5 row verifies against the vendored tree (and vice
    versa: no vendored .F90 file escapes the table)."""
    rows = MD5_ROW.findall(_notes_text())
    assert rows, "NOTES.md carries no machine-parseable md5 rows"

    table = {rel: md5 for md5, rel in rows}
    for rel, md5 in table.items():
        f = HOST_DIR / rel
        assert f.is_file(), f"NOTES.md pins {rel} but the file is absent"
        assert _md5_of(f) == md5, f"md5 mismatch for {rel}: tree drifted"

    vendored = sorted(
        str(p.relative_to(HOST_DIR))
        for p in HOST_DIR.rglob("*")
        if p.is_file() and p.suffix in (".F90", ".F", ".h", ".H")
    )
    unlisted = [rel for rel in vendored if rel not in table]
    assert not unlisted, f"vendored Fortran files missing from NOTES.md: {unlisted}"
    # The closure is non-trivial (spec recon worst case ~36 files; classic
    # pruning lands in the 25-35 window) and headed by the two state modules
    # the het machinery needs.
    assert len(vendored) >= 20, f"closure suspiciously small: {len(vendored)} files"
    for must in (
        "Headers/state_chm_mod.F90",
        "Headers/state_met_mod.F90",
        "Headers/species_database_mod.F90",
        "Headers/qfyaml_mod.F90",
    ):
        assert must in table, f"closure lost a deliberate keep: {must}"


def test_notes_provenance_fields():
    """NOTES.md records repo URL, tag, and extraction date."""
    text = _notes_text()
    assert "github.com/geoschem/geos-chem" in text
    assert "14.8.0" in text
    assert re.search(r"\b20\d{2}-\d{2}-\d{2}\b", text), "no ISO extraction date"


def test_no_kpp_side_files_vendored():
    """The KPP-side modules stay out of the host closure (the box has its own
    generated copies; the entry files live in the 14.8.0 family dir)."""
    forbidden = re.compile(
        r"(^|/)(gckpp_|stub_)[^/]*\.F9[05]$|(^|/)"
        r"(rateLawUtilFuncs|fullchem_[A-Za-z]+Funcs)\.F90$"
    )
    vendored = [
        str(p.relative_to(HOST_DIR))
        for p in HOST_DIR.rglob("*.F90")
    ]
    bad = [rel for rel in vendored if forbidden.search(rel)]
    assert not bad, f"KPP-side files vendored into the host closure: {bad}"
