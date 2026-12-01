#!/usr/bin/env python3
"""The archive of the paper package, and how a rerun or a redraw is compared with it.

    python scripts/archive.py check
        every archived file against MANIFEST.tsv
    python scripts/archive.py runs [--strato-run DIR] [--fixcit-runs DIR]
        the simulation output that exists now against data/
    python scripts/archive.py figures DIR [--complete]
        the tables and figures redrawn into DIR against the archive
    python scripts/archive.py collect
        copy the simulation output into data/ and rewrite MANIFEST.tsv
    python scripts/archive.py manifest
        rewrite MANIFEST.tsv

The archive is the published content of this directory: data/ (simulation
output), source_data/ (the tables the figures plot) and figures/. MANIFEST.tsv
holds the size and the SHA-256 of every archived file, with paths relative to
this directory.

data/ holds

    stratospheric/**                    output of cantera_runner/examples/small_strato/run_all.sh
    fixcit/output/**                    the paper run, kdil = 1.2e-5 and 10 s steps
    fixcit/sensitivity/kdil0/**         same run without dilution (peak table only)
    fixcit/sensitivity/kdil0_dt60/**    same run without dilution and with 60 s steps

A redraw has the layout of the archive, DIR/source_data and DIR/figures.
``runs`` and ``figures`` compare bytes first. A CSV table whose bytes differ is
compared number by number with the relative tolerance RTOL, for concentrations
with the absolute floor CONC_FLOOR (see below). A PNG whose bytes differ is
compared pixel by pixel. Run manifests must agree in their settings; other
software versions are reported. An archived file that a redraw did not produce
is reported as not redrawn; with --complete that is a failure.
"""
import argparse
import hashlib
import json
import shutil
import sys
from pathlib import Path

PAPER = Path(__file__).resolve().parents[1]
REPO = PAPER.parent
DATA, SOURCE_DATA, FIGURES = (PAPER / name for name in ("data", "source_data", "figures"))
ARCHIVED = (DATA, SOURCE_DATA, FIGURES)
MANIFEST = PAPER / "MANIFEST.tsv"
EXAMPLES = REPO / "cantera_runner" / "examples"
STRATO_RUN = EXAMPLES / "small_strato" / "output"
FIXCIT_RUNS = EXAMPLES / "fixcit" / "output"

STRATO = "stratospheric"
STRATO_FILES = (
    "chapman_ensemble/chapman_ensemble.csv",
    "chapman_constant/run_manifest.json",
    "full_constant/run_manifest.json",
    "full_diurnal/run_manifest.json",
    "full_diurnal/all_species_concentrations.csv",
    "full_diurnal/environment_variables.csv",
)
FIXCIT_FILES = {
    f"fixcit/output/{name}": f"sim_ch3ono_hybrid_dil/{name}"
    for name in ("selected_species_concentrations.csv", "peak_ratios.csv", "run_manifest.json")
}
SENSITIVITY_FILES = ("peak_ratios.csv", "run_manifest.json")
SENSITIVITY = {
    "fixcit/sensitivity/kdil0": "sim_ch3ono_hybrid_nodil",
    "fixcit/sensitivity/kdil0_dt60": "sim_ch3ono_hybrid_nodil_dt60",
}

MANUSCRIPT_FILES = {
    "figures/Fig3.png": "the composite of the manuscript, which no script redraws; its four panels are "
                        "redrawn and compared separately",
    "figures/Fig4.png": "the file of the manuscript, rendered with matplotlib 3.10.8; the redrawn figure "
                        "is in the directory of the redraw",
}


def _content_sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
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

    for name in STRATO_FILES:
        dst = DATA / STRATO / name
        dst.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(STRATO_RUN / name, dst)
    for rel, run_rel in FIXCIT_FILES.items():
        dst = DATA / rel
        dst.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(FIXCIT_RUNS / run_rel, dst)

    for rel, run_dir in SENSITIVITY.items():
        for name in SENSITIVITY_FILES:
            src = FIXCIT_RUNS / run_dir / name
            if src.is_file():
                (DATA / rel).mkdir(parents=True, exist_ok=True)
                shutil.copy2(src, DATA / rel / name)

    for manifest in DATA.rglob("run_manifest.json"):
        _make_manifest_portable(manifest)
    write_manifest()


def archived_files() -> list[Path]:
    """The files of the archive; Python caches are not part of it."""
    return sorted(p for folder in ARCHIVED for p in folder.rglob("*")
                  if p.is_file() and "__pycache__" not in p.parts)


def write_manifest():
    """Rewrite MANIFEST.tsv from the files that are in the archive now."""
    rows = ["path\tbytes\tsha256"]
    for path in archived_files():
        rows.append(f"{path.relative_to(PAPER).as_posix()}\t{path.stat().st_size}\t{_content_sha256(path)}")
    MANIFEST.write_text("\n".join(rows) + "\n")
    print(f"{MANIFEST.relative_to(REPO)}: {len(rows) - 1} files, "
          f"{sum(int(r.split(chr(9))[1]) for r in rows[1:]) / 1e6:.1f} MB")


def check():
    """Verify every archived file against MANIFEST.tsv."""
    ok = True
    listed = {}
    for line in MANIFEST.read_text().splitlines()[1:]:
        rel, size, digest, *_ = line.split("\t")
        path = PAPER / rel
        if not path.is_file():
            print(f"MISSING  {rel}")
            ok = False
        elif _content_sha256(path) != digest:
            print(f"CHANGED  {rel}")
            ok = False
        listed[rel] = digest
    extra = [p.relative_to(PAPER).as_posix() for p in archived_files() if p.relative_to(PAPER).as_posix() not in listed]
    for rel in extra:
        print(f"NOT IN MANIFEST  {rel}")
    print(f"{len(listed)} files checked: {'all OK' if ok and not extra else 'see above'}")
    return ok and not extra


# How two tables that are not byte-identical are compared.
#
# A value agrees when it differs by at most RTOL of the largest value of its column.
# The solver integrates with rtol 1e-8 (1e-4 for the diurnal run, run_manifest.json), so
# two runs of the same setup differ at that level as soon as a floating-point detail
# changes: another pandas
# or numpy version writes a float with other digits (about 1e-16), another scipy or numpy
# version evaluates the interpolated forcing of the chamber experiment slightly
# differently (up to 2.4e-8 seen with scipy 1.18 and numpy 2.5). Anything visible in the
# paper changes a number by more than 1e-4.
RTOL = 1e-6
# The solver applies atol = 1e-15 to mass fractions. For a species with the molecular
# weight of air that is about 2.5e4 molec cm-3 at 101325 Pa and 299 K, so a
# concentration below CONC_FLOOR (ten times that, 0.01 ppt) is round-off of the
# integrator. Comparison ignores differences at this scale in species tables.
CONC_FLOOR = 2.5e5


def csv_difference(archive: Path, run_file: Path, floor: float = 0.0) -> tuple[str | None, float, int]:
    """Compare two CSV tables number by number.

    Two values agree when they differ by at most ``rtol`` of the larger one plus
    ``rtol`` times the largest value of their column, with ``rtol`` = RTOL, plus
    ``floor`` (CONC_FLOOR for a table of concentrations).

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
            if floor:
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


def compare_files(archive: Path, run_file: Path) -> tuple[str, float, int]:
    """(verdict, largest difference as a fraction of the tolerance, columns not judged).

    The verdict is 'identical', 'same numbers' (bytes differ, numbers agree),
    'identical (...)' with a note, or 'DIFFERENT (...)'. The other two are 0 for
    byte-identical files.
    """
    if archive.name == "run_manifest.json":
        return _manifest_verdict(archive, run_file), 0.0, 0
    if _content_sha256(archive) == _content_sha256(run_file):
        return "identical", 0.0, 0
    if archive.suffix == ".csv":
        concentration = "species_concentrations" in archive.name
        try:
            difference, gap, unjudged = csv_difference(
                archive, run_file,
                floor=CONC_FLOOR if concentration else 0.0)
        except Exception as error:                  # not readable as a table: the bytes decide
            difference, gap, unjudged = f"the table could not be compared ({error})", float("inf"), 0
        if difference is None:
            return "same numbers", gap, unjudged
        return f"DIFFERENT ({difference})", gap, unjudged
    return "DIFFERENT", float("inf"), 0


def _shown(path: Path) -> str:
    path = Path(path)
    return path.relative_to(REPO).as_posix() if path.is_relative_to(REPO) else str(path)


def _compare_group(title: str, files: dict, run_root: Path) -> tuple[bool, int]:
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
        verdict, gap, skipped = compare_files(DATA / rel, run_file)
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
        state = "not run"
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
              f"below the solver's resolution of {CONC_FLOOR:.2g} molec cm-3")
    return ok, n


def compare(strato_run: Path = STRATO_RUN, fixcit_runs: Path = FIXCIT_RUNS) -> bool:
    """Compare the archived data with the simulation output that exists now."""
    ok, total = True, 0

    print(f"stratospheric output  vs  {_shown(strato_run)}")
    strato = {p.relative_to(DATA): p.relative_to(DATA / STRATO)
              for p in (DATA / STRATO).rglob("*") if p.is_file()}
    same, n = _compare_group("all runs", strato, strato_run)
    ok, total = ok and same, total + n

    print(f"FIXCIT output  vs  {_shown(fixcit_runs)}")
    groups = [("paper run (kdil = 1.2e-5, 10 s)", FIXCIT_FILES)]
    for rel, run_dir in SENSITIVITY.items():
        groups.append((f"sensitivity {rel.split('/')[-1]}",
                       {f"{rel}/{name}": f"{run_dir}/{name}" for name in SENSITIVITY_FILES}))
    for title, files in groups:
        files = {rel: run_rel for rel, run_rel in files.items() if (DATA / rel).is_file()}
        same, n = _compare_group(title, files, fixcit_runs)
        ok, total = ok and same, total + n

    if total == 0:
        print("nothing to compare: no simulation output found - run  bash AtmoCantera_v1.0_GMD/reproduce.sh all")
        return False
    print(f"{'identical' if ok else 'DIFFERENCES FOUND'}: {total} files "
          f"(run_manifest.json without created_utc and mechanism.file)")
    return ok


def _missing(redrawn: Path, archived: Path) -> str | None:
    """The text of the class 'missing', or None when both files exist."""
    if not redrawn.is_file():
        return "MISSING"
    if not archived.is_file():
        return "NO ARCHIVED COPY"
    return None


def image_verdict(redrawn: Path, archived: Path) -> tuple[str, str]:
    """(class, text) for a PNG: 'identical', 'metadata' (the same picture, other file
    metadata), or 'picture' (a different picture)."""
    if (text := _missing(redrawn, archived)) is not None:
        return "missing", text
    if redrawn.read_bytes() == archived.read_bytes():
        return "identical", "identical"
    how = pixels_differ(redrawn, archived)
    if how == "metadata":
        return "metadata", "DIFFERENT (the picture is the same; only the embedded file metadata differ)"
    return "picture", f"DIFFERENT (the picture differs: {how})"


def pixels_differ(redrawn: Path, archived: Path) -> str:
    """How the pictures of two PNG files differ: 'metadata', or the size, or how many pixels."""
    import numpy as np
    from matplotlib import image as mpimg
    new, old = mpimg.imread(redrawn), mpimg.imread(archived)
    if new.shape != old.shape:
        return f"size {new.shape[1]}x{new.shape[0]} against {old.shape[1]}x{old.shape[0]}"
    delta = np.abs(new - old).max(axis=2)                 # RGBA in [0, 1]
    changed = delta > 0.5 / 255
    if not changed.any():
        return "metadata"
    return f"{100 * changed.mean():.1f} % of the pixels, by at most {255 * delta.max():.0f}/255"


def compare_figures(regenerated: Path, complete: bool = False) -> bool:
    """Compare the tables and figures redrawn into ``regenerated`` with the archive.

    A table or the Graphviz source of Figure 5 that holds something else than
    the archived file fails the comparison, and so does, with ``complete``, an
    archived table that was not redrawn. Images are reported and never fail it:
    a PNG holds the version of the program that wrote it. ``complete`` requires
    tables only; Fig3.png has no script.
    """
    ok = True
    count = {"identical": 0, "same numbers": 0, "same picture": 0, "different": 0, "not redrawn": 0}
    for archived in archived_files():
        rel = archived.relative_to(PAPER).as_posix()
        if not rel.startswith(("source_data/", "figures/")):
            continue
        redrawn, note = Path(regenerated) / rel, MANUSCRIPT_FILES.get(rel, "")
        if not redrawn.is_file():
            count["not redrawn"] += 1
            print(f"  {rel}: not redrawn" + (f" ({note})" if note else ""))
            ok &= not (complete and archived.suffix == ".csv")
            continue
        if archived.suffix == ".png":
            cls, text = image_verdict(redrawn, archived)
            cls = {"identical": "identical", "metadata": "same picture"}.get(cls, "different")
        else:
            text, _gap, _unjudged = compare_files(archived, redrawn)
            cls = {"identical": "identical", "same numbers": "same numbers"}.get(text, "different")
        count[cls] += 1
        if cls != "identical":
            ok &= cls != "different" or archived.suffix == ".png"
            print(f"  {rel}: {text}" + (f" ({note})" if note else ""))
    n = sum(count.values())
    print(f"tables and figures: {count['identical']} of {n} byte-identical, {count['same numbers']} more with the "
          f"same numbers, {count['same picture']} more with the same picture, {count['different']} different, "
          f"{count['not redrawn']} not redrawn ({_shown(SOURCE_DATA.parent)})")
    return ok


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("command", choices=["collect", "manifest", "check", "runs", "figures"])
    parser.add_argument("redrawn", nargs="?", help="figures: the directory a redraw wrote to")
    parser.add_argument("--complete", action="store_true",
                        help="figures: every archived table must have been redrawn (after a full rerun)")
    parser.add_argument("--strato-run", default=str(STRATO_RUN))
    parser.add_argument("--fixcit-runs", default=str(FIXCIT_RUNS))
    args = parser.parse_args(argv)
    if args.command == "collect":
        collect()
    elif args.command == "manifest":
        write_manifest()
    elif args.command == "check":
        sys.exit(0 if check() else 1)
    elif args.command == "runs":
        sys.exit(0 if compare(Path(args.strato_run), Path(args.fixcit_runs)) else 1)
    elif not args.redrawn:
        sys.exit("archive.py figures needs the directory of the redraw")
    else:
        sys.exit(0 if compare_figures(Path(args.redrawn), args.complete) else 1)


if __name__ == "__main__":
    main()
