#!/usr/bin/env python3
"""Archived results of the AtmoCantera v1.0 paper: collect, verify, compare.

    python paper_v1.0/scripts/archive.py collect   # copy the current simulation output into data/
                                                  # and rewrite data/MANIFEST.tsv
    python paper_v1.0/scripts/archive.py check     # verify data/ against MANIFEST.tsv
    python paper_v1.0/scripts/archive.py compare   # compare the current simulation output with data/

Layout of the archive (paper_v1.0/data/):

    stratospheric/**                    output of cantera_runner/examples/small_strato/run_all.sh
    fixcit/output/**                    the paper run, kdil = 1.2e-5 and 10 s steps
    fixcit/sensitivity/kdil0/**         same run without dilution (peak table only)
    fixcit/sensitivity/kdil0_dt60/**    same run without dilution and with 60 s steps

``compare`` matches every archived file with a rerun, byte for byte first. A CSV
table whose bytes differ is compared number by number with the relative tolerance
RTOL, for concentrations with the absolute floor CONC_FLOOR (see below). Run
manifests must agree in their settings; other software versions are reported.
The two large tables of the paper run are stored xz-compressed (.csv.xz);
pandas reads them directly with ``pd.read_csv``. MANIFEST.tsv lists every
file with its size and the SHA-256 of its content (of the uncompressed
content for .xz files).
"""
import argparse
import hashlib
import json
import lzma
import re
import shutil
import sys
from pathlib import Path

PAPER = Path(__file__).resolve().parents[1]                 # paper_v1.0/
REPO = PAPER.parent
DATA = PAPER / "data"
MANIFEST = DATA / "MANIFEST.tsv"
EXAMPLES = REPO / "cantera_runner" / "examples"
STRATO_RUN = EXAMPLES / "small_strato" / "output"
FIXCIT_RUNS = EXAMPLES / "fixcit" / "output"

# archive path (below DATA) -> path in the simulation output; None marks a file that
# only exists in the archive. ".csv.xz" files are the compressed form of the run file.
STRATO = "stratospheric"
FIXCIT_FILES = {
    "fixcit/output/all_reaction_rates.csv.xz": "sim_ch3ono_hybrid_dil/all_reaction_rates.csv",
    "fixcit/output/all_species_concentrations.csv.xz": "sim_ch3ono_hybrid_dil/all_species_concentrations.csv",
    "fixcit/output/selected_species_concentrations.csv": "sim_ch3ono_hybrid_dil/selected_species_concentrations.csv",
    "fixcit/output/selected_reaction_rates.csv": "sim_ch3ono_hybrid_dil/selected_reaction_rates.csv",
    "fixcit/output/environment_variables.csv": "sim_ch3ono_hybrid_dil/environment_variables.csv",
    "fixcit/output/peak_ratios.csv": "sim_ch3ono_hybrid_dil/peak_ratios.csv",
    "fixcit/output/run_manifest.json": "sim_ch3ono_hybrid_dil/run_manifest.json",
    "fixcit/output/rpa/avg_rop.csv": "sim_ch3ono_hybrid_dil/rpa/avg_rop.csv",
}
for _scheme in ("core", "extended"):
    for _name in ("edge_list.csv", "top_edges.txt", "flux_graph.dot"):
        FIXCIT_FILES[f"fixcit/output/rpa/{_scheme}/{_name}"] = f"sim_ch3ono_hybrid_dil/rpa/{_scheme}/{_name}"
SENSITIVITY_FILES = ("peak_ratios.csv", "selected_species_concentrations.csv", "run_manifest.json")
SENSITIVITY = {
    "fixcit/sensitivity/kdil0": "sim_ch3ono_hybrid_nodil",
    "fixcit/sensitivity/kdil0_dt60": "sim_ch3ono_hybrid_nodil_dt60",
}
# run_manifest.json entries that differ between two identical runs
VOLATILE_MANIFEST_KEYS = {"created_utc", "file"}


def _content_sha256(path: Path) -> str:
    """SHA-256 of the content: the file itself, or the uncompressed CSV for .csv.xz."""
    h = hashlib.sha256()
    opener = lzma.open if path.name.endswith(".xz") else open
    with opener(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def _manifest_without_volatile(path: Path) -> dict:
    doc = json.loads(Path(path).read_text())
    doc.pop("created_utc", None)
    doc.get("mechanism", {}).pop("file", None)
    return doc


def _make_manifest_portable(path: Path):
    """Rewrite the mechanism path of an archived run manifest relative to the repository."""
    doc = json.loads(path.read_text())
    mechanism = doc.get("mechanism", {})
    mechanism_file = mechanism.get("file")
    if isinstance(mechanism_file, str) and mechanism_file.startswith(str(REPO) + "/"):
        mechanism["file"] = mechanism_file[len(str(REPO)) + 1:]
        path.write_text(json.dumps(doc, indent=2) + "\n")


def collect():
    """Copy the simulation output into the archive and rewrite MANIFEST.tsv."""
    if not STRATO_RUN.is_dir():
        sys.exit(f"not found: {STRATO_RUN}\nrun cantera_runner/examples/small_strato/run_all.sh first")
    if not (FIXCIT_RUNS / "sim_ch3ono_hybrid_dil").is_dir():
        sys.exit(f"not found: {FIXCIT_RUNS / 'sim_ch3ono_hybrid_dil'}\n"
                 "run cantera_runner/examples/fixcit/run_all.sh first")

    # stratospheric: mirror the whole output tree
    target = DATA / STRATO
    target.mkdir(parents=True, exist_ok=True)
    shutil.rmtree(target)
    shutil.copytree(STRATO_RUN, target)

    # FIXCIT paper run: listed files, the two large tables xz-compressed
    for rel, run_rel in FIXCIT_FILES.items():
        src, dst = FIXCIT_RUNS / run_rel, DATA / rel
        dst.parent.mkdir(parents=True, exist_ok=True)
        if dst.name.endswith(".csv.xz"):
            if dst.exists() and dst.stat().st_mtime >= src.stat().st_mtime:
                continue                      # already archived from this version of the file
            tmp = dst.with_suffix(dst.suffix + ".part")
            with open(src, "rb") as fin, lzma.open(tmp, "wb", preset=6) as fout:
                shutil.copyfileobj(fin, fout, 1 << 20)
            tmp.replace(dst)
        else:
            shutil.copy2(src, dst)

    # sensitivity runs: only when they were run
    for rel, run_dir in SENSITIVITY.items():
        for name in SENSITIVITY_FILES:
            src = FIXCIT_RUNS / run_dir / name
            if src.is_file():
                (DATA / rel).mkdir(parents=True, exist_ok=True)
                shutil.copy2(src, DATA / rel / name)

    for manifest in DATA.rglob("run_manifest.json"):
        _make_manifest_portable(manifest)
    write_manifest()


def write_manifest():
    rows = ["path\tbytes\tsha256\tnote"]
    for path in sorted(p for p in DATA.rglob("*") if p.is_file() and p != MANIFEST):
        if path.name.endswith(".xz"):
            note = "xz-compressed CSV; sha256 of the uncompressed content"
        else:
            note = ""
        rows.append(f"{path.relative_to(DATA).as_posix()}\t{path.stat().st_size}\t{_content_sha256(path)}\t{note}")
    MANIFEST.write_text("\n".join(rows) + "\n")
    print(f"{MANIFEST.relative_to(REPO)}: {len(rows) - 1} files, "
          f"{sum(int(r.split(chr(9))[1]) for r in rows[1:]) / 1e6:.1f} MB")


def check():
    """Verify every archived file against MANIFEST.tsv."""
    ok = True
    listed = {}
    for line in MANIFEST.read_text().splitlines()[1:]:
        rel, size, digest, _note = line.split("\t")
        listed[rel] = digest
    for rel, digest in listed.items():
        path = DATA / rel
        if not path.is_file():
            print(f"MISSING  {rel}")
            ok = False
        elif _content_sha256(path) != digest:
            print(f"CHANGED  {rel}")
            ok = False
    extra = [p.relative_to(DATA).as_posix() for p in DATA.rglob("*")
             if p.is_file() and p != MANIFEST and p.relative_to(DATA).as_posix() not in listed]
    for rel in extra:
        print(f"NOT IN MANIFEST  {rel}")
    print(f"{len(listed)} files checked: {'all OK' if ok and not extra else 'see above'}")
    return ok and not extra


# How two tables that are not byte-identical are compared.
#
# A value agrees when it differs by at most RTOL of the largest value of its column.
# The solver integrates with rtol = 1e-8 (run_manifest.json), so two runs of the same
# setup differ at that level as soon as a floating-point detail changes: another pandas
# or numpy version writes a float with other digits (about 1e-16), another scipy or numpy
# version evaluates the interpolated forcing of the chamber experiment slightly
# differently (up to 2.4e-8 seen with scipy 1.18 and numpy 2.5). Anything visible in the
# paper changes a number by more than 1e-4.
RTOL = 1e-6
# The solver integrates with atol = 1e-15, about 2.5e4 molec cm-3 at 101325 Pa and 299 K:
# a concentration below CONC_FLOOR (ten times that, 0.01 ppt) is round-off of the
# integrator, not a result. Differences below it are not judged, neither in the species
# tables nor in the rate of progress of reactions whose reactant stays below it.
CONC_FLOOR = 2.5e5
SPECIES_TABLE = "all_species_concentrations.csv"
_LEFT_SIDE = re.compile(r"^(?:ROP|k)_(?:Rxn_\d+_|J_\d+_)?(?P<left>[^=]+?)(?:<=>|=>|=)")


def _reactants(column: str) -> list[str]:
    """The species on the left-hand side of the reaction named by a rate-table column."""
    match = _LEFT_SIDE.match(column)
    if not match:
        return []
    names = []
    for term in match.group("left").split("+"):
        name = re.sub(r"^\d*\.?\d*", "", term.strip())       # the coefficient: 2HO2 -> HO2
        if name:
            names.append(name)
    return names


def _highest_concentrations(archive: Path, run_file: Path, cache: dict) -> dict | None:
    """Highest concentration of each species in either run, from the species table that
    sits next to a rate table (maxima are taken over both runs)."""
    if archive.parent not in cache:
        import pandas as pd
        table = next((archive.parent / (SPECIES_TABLE + ext) for ext in (".xz", "")
                      if (archive.parent / (SPECIES_TABLE + ext)).is_file()), None)
        run_table = run_file.parent / SPECIES_TABLE
        if table is None or not run_table.is_file():
            cache[archive.parent] = None
        else:
            both = pd.concat([pd.read_csv(table).max(numeric_only=True),
                              pd.read_csv(run_table).max(numeric_only=True)], axis=1)
            cache[archive.parent] = both.max(axis=1).to_dict()
    return cache[archive.parent]


def csv_difference(archive: Path, run_file: Path, floor: float = 0.0,
                   reactants: dict | None = None) -> tuple[str | None, float, int]:
    """Compare two CSV tables number by number.

    Two values agree when they differ by at most ``rtol`` of the larger one plus
    ``rtol`` times the largest value of their column, with ``rtol`` = RTOL, plus
    ``floor`` (CONC_FLOOR for a table of concentrations). With ``reactants`` (the
    highest concentration of each species) the tolerance of a rate-of-progress
    column grows by CONC_FLOOR / (lowest concentration of its reactants), so that
    a reaction of a species the solver does not resolve is not judged; rate
    constants are compared with RTOL alone.

    Returns what differs (None when the tables agree), how close the largest
    difference comes to the tolerance (a fraction: 0.4 = two fifths of it), and
    the number of columns not judged. Used for tables that are not byte-identical.
    """
    import numpy as np
    import pandas as pd

    old, new = pd.read_csv(archive), pd.read_csv(run_file)
    if list(old.columns) != list(new.columns):
        return f"{len(new.columns)} against {len(old.columns)} columns", float("inf"), 0
    if len(old) != len(new):
        return f"{len(new)} against {len(old)} rows", float("inf"), 0
    worst, unjudged = 0.0, 0
    for col in old.columns:
        a, b = new[col], old[col]
        if pd.api.types.is_numeric_dtype(a) and pd.api.types.is_numeric_dtype(b):
            x, y = a.to_numpy(dtype=float), b.to_numpy(dtype=float)
            same_special = (np.array_equal(np.isnan(x), np.isnan(y))
                            and np.array_equal(x == np.inf, y == np.inf)
                            and np.array_equal(x == -np.inf, y == -np.inf))
            if not same_special:
                return f"the NaN or Inf entries in column {col}", float("inf"), unjudged
            finite = np.isfinite(x) & np.isfinite(y)
            if not finite.any():
                continue
            xs, ys = x[finite], y[finite]
            scale, rtol, absolute = np.abs(ys).max(), RTOL, 0.0
            if col.startswith("ROP") and reactants:      # a rate of progress
                present = [reactants[name] for name in _reactants(col) if name in reactants]
                if present and min(present) < CONC_FLOOR:
                    unjudged += 1                     # a reactant the solver never resolved
                    continue
                if present:
                    rtol += CONC_FLOOR / min(present)
            elif floor:                                 # a concentration
                if scale < floor:
                    unjudged += 1                     # a species the solver never resolved
                    continue
                absolute = floor
            delta = np.abs(xs - ys).max()
            tolerance = rtol * scale + absolute
            if not np.allclose(xs, ys, rtol=rtol, atol=tolerance):
                rel = delta / scale if scale else float("inf")
                return f"the numbers in column {col} (relative difference {rel:.3g})", rel, unjudged
            if tolerance:
                worst = max(worst, delta / tolerance)
        elif not (a.astype(str).to_numpy() == b.astype(str).to_numpy()).all():
            return f"the entries in column {col}", float("inf"), unjudged
    return None, worst, unjudged


def _manifest_verdict(archive: Path, run_file: Path) -> str:
    """Compare two run manifests: the settings must agree; software versions are reported."""
    old, new = _manifest_without_volatile(archive), _manifest_without_volatile(run_file)
    old_versions, new_versions = old.pop("software", {}), new.pop("software", {})
    if old != new:
        return "DIFFERENT (settings)"
    if old_versions != new_versions:
        changed = [f"{key} {new_versions[key]} against {old_versions.get(key, 'a version not recorded')}"
                   for key in sorted(set(old_versions) | set(new_versions))
                   if old_versions.get(key) != new_versions.get(key)]
        return "identical (other software versions: " + ", ".join(changed) + ")"
    return "identical"


def _same(archive: Path, run_file: Path, cache: dict) -> tuple[str, float, int]:
    """(verdict, largest difference as a fraction of the tolerance, columns not judged).

    The verdict is 'identical', 'same numbers' (bytes differ, numbers agree),
    'identical (...)' with a note, or 'DIFFERENT (...)'. The other two are 0 for
    byte-identical files.
    """
    if archive.name == "run_manifest.json":
        return _manifest_verdict(archive, run_file), 0.0, 0
    if _content_sha256(archive) == _content_sha256(run_file):
        return "identical", 0.0, 0
    if archive.name.endswith((".csv", ".csv.xz")):
        concentration = "species_concentrations" in archive.name
        try:
            difference, gap, unjudged = csv_difference(
                archive, run_file,
                floor=CONC_FLOOR if concentration else 0.0,
                reactants=_highest_concentrations(archive, run_file, cache) if "rates" in archive.name else None)
        except Exception as error:                  # not readable as a table: the bytes decide
            difference, gap, unjudged = f"the table could not be compared ({error})", float("inf"), 0
        if difference is None:
            return "same numbers", gap, unjudged
        return f"DIFFERENT ({difference})", gap, unjudged
    return "DIFFERENT", float("inf"), 0


def _shown(path: Path) -> str:
    path = Path(path)
    return path.relative_to(REPO).as_posix() if path.is_relative_to(REPO) else str(path)


def _compare_group(title: str, files: dict, run_root: Path, cache: dict) -> tuple[bool, int]:
    """Compare archived files with simulation output; return (all identical, number compared).

    ``files`` maps the archive path (below DATA) to the path below ``run_root``.
    """
    ok, n, missing = True, 0, []
    equal, closest, unjudged = 0, 0.0, 0   # tables not byte-identical; how close the largest
    notes, columns = {}, 0                 # difference came to the tolerance; columns not judged
    for rel in sorted(files):
        run_file = Path(run_root) / files[rel]
        if not run_file.is_file():
            missing.append(Path(files[rel]).as_posix())
            continue
        n += 1
        verdict, gap, skipped = _same(DATA / rel, run_file, cache)
        if verdict == "same numbers":
            equal, closest = equal + 1, max(closest, gap)
            if skipped:
                unjudged, columns = unjudged + skipped, columns + 1
        elif verdict.startswith("identical ("):          # e.g. other software versions
            notes[verdict[len("identical ("):-1]] = notes.get(verdict, 0) + 1
        elif verdict != "identical":
            ok = False
            print(f"  {rel}: {verdict}")
    if n == 0:
        state = "not run"                       # nothing to list: the whole run is missing
    else:
        state = f"{n} files identical" if ok else "DIFFERENT (listed above)"
        if equal:
            state += (f" ({n - equal if ok else 'the rest'} byte for byte; {equal} equal within the "
                      f"tolerance, the largest difference {closest:.2g} of it)")
        if missing:
            state += f"; {len(missing)} not run: {', '.join(missing)}"
    print(f"  {title:32s} {state}")
    for note, count in notes.items():
        print(f"      {count} run manifest{'s' if count > 1 else ''} with {note}")
    if unjudged:
        print(f"      not judged: {unjudged} columns in {columns} of these files, of species that stay "
              f"below the solver's resolution of {CONC_FLOOR:.2g} molec cm-3 and of their reactions")
    return ok, n


def compare(strato_run: Path = STRATO_RUN, fixcit_runs: Path = FIXCIT_RUNS) -> bool:
    """Compare the archived data with the simulation output that exists now."""
    ok, total, cache = True, 0, {}

    print(f"stratospheric output  vs  {_shown(strato_run)}")
    strato = {p.relative_to(DATA): p.relative_to(DATA / STRATO)
              for p in (DATA / STRATO).rglob("*") if p.is_file()}
    same, n = _compare_group("all runs", strato, strato_run, cache)
    ok, total = ok and same, total + n

    print(f"FIXCIT output  vs  {_shown(fixcit_runs)}")
    groups = [("paper run (kdil = 1.2e-5, 10 s)", FIXCIT_FILES)]
    for rel, run_dir in SENSITIVITY.items():
        groups.append((f"sensitivity {rel.split('/')[-1]}",
                       {f"{rel}/{name}": f"{run_dir}/{name}" for name in SENSITIVITY_FILES}))
    for title, files in groups:
        files = {rel: run_rel for rel, run_rel in files.items() if (DATA / rel).is_file()}
        same, n = _compare_group(title, files, fixcit_runs, cache)
        ok, total = ok and same, total + n

    if total == 0:
        print("nothing to compare: no simulation output found - run  bash paper_v1.0/reproduce.sh all")
        return False
    print(f"{'identical' if ok else 'DIFFERENCES FOUND'}: {total} files "
          f"(run_manifest.json without created_utc and mechanism.file)")
    return ok


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("command", choices=["collect", "manifest", "check", "compare"])
    parser.add_argument("--strato-run", default=str(STRATO_RUN))
    parser.add_argument("--fixcit-runs", default=str(FIXCIT_RUNS))
    args = parser.parse_args(argv)
    if args.command == "collect":
        collect()
    elif args.command == "manifest":
        write_manifest()
    elif args.command == "check":
        sys.exit(0 if check() else 1)
    else:
        sys.exit(0 if compare(Path(args.strato_run), Path(args.fixcit_runs)) else 1)


if __name__ == "__main__":
    main()
