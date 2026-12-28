#!/usr/bin/env python3
"""The archive of the paper package, and how a rerun or a redraw is compared with it.

    python scripts/archive.py redraw [--strato-run DIR] [--fixcit-run DIR] [--out DIR]
        Figures 3 to 6, from the output of the examples into OUT (default regenerated/)
    python scripts/archive.py check
        every archived file against MANIFEST.tsv
    python scripts/archive.py runs [--strato-run DIR] [--fixcit-runs DIR]
        the simulation output that exists now against data/
    python scripts/archive.py figures DIR [--complete]
        the tables and figures redrawn into DIR against the archive
    python scripts/archive.py collect [DIR]
        the simulation output into data/ and what a redraw into DIR replaced
        into source_data/ and figures/, then MANIFEST.tsv anew
    python scripts/archive.py manifest
        rewrite MANIFEST.tsv

The archive is the published content of this directory: data/ (simulation
output), source_data/ (the tables the figures plot) and figures/. MANIFEST.tsv
holds the size and the SHA-256 of every archived file, with paths relative to
this directory.

data/ holds

    mcm_diurnal/**                      sampled states and timing checkpoints (Sect. 3.3)
    stratospheric/**                    output of cantera_runner/examples/small_strato/run_all.sh
    fixcit/output/**                    the paper run, kdil = 1.2e-5 and 10 s steps
    fixcit/sensitivity/kdil0/**         same run without dilution (peak table only)
    fixcit/sensitivity/kdil0_dt60/**    same run without dilution and with 60 s steps

The runs and the files they write are declared by the examples (case.py of
each) and by the runtime (cantera_runner/cantera_sim/config.py); no name of
theirs is spelled here.

A redraw has the layout of the archive, DIR/source_data and DIR/figures.
``runs`` and ``figures`` compare bytes first. A CSV table whose bytes differ is
compared number by number with the relative tolerance RTOL, for concentrations
with the absolute floor CONC_FLOOR (see below). A PNG whose bytes differ is
compared pixel by pixel. Run manifests must agree in their settings; other
software versions are reported. An archived file that a redraw did not produce
is reported as not redrawn; with --complete that is a failure.

``collect`` takes from a redraw only files the archive already holds, and
never the three files of the manuscript.
"""
import argparse
from functools import cache
import hashlib
import json
import shutil
import sys
from pathlib import Path
from types import SimpleNamespace

PAPER = Path(__file__).resolve().parents[1]
REPO = PAPER.parent
DATA, SOURCE_DATA, FIGURES = (PAPER / name for name in ("data", "source_data", "figures"))
ARCHIVED = (DATA, SOURCE_DATA, FIGURES)
MANIFEST = PAPER / "MANIFEST.tsv"
REGENERATED = PAPER / "regenerated"

# The archive's own names.
STRATO = "stratospheric"
FIXCIT_IN_ARCHIVE = {
    "paper": "fixcit/output",
    "no-dilution": "fixcit/sensitivity/kdil0",
    "no-dilution-60s": "fixcit/sensitivity/kdil0_dt60",
}

MANUSCRIPT_FILES = {
    "figures/Fig3.png": "the composite of the manuscript, which no script redraws; its four panels are "
                        "redrawn and compared separately",
    "figures/Fig4.png": "the manuscript image; compare the paired concentrations before plotting",
    "figures/Fig5.png": "the file of the manuscript, rendered with matplotlib 3.10.8; the redrawn figure "
                        "is in the directory of the redraw",
}


@cache
def example_files():
    """Where the examples write, and which of their files the archive holds.

    The runs and the files they write are declared by case.py of each example
    and by the runtime (cantera_runner/cantera_sim/config.py). They are looked
    up on first use, so that check and manifest run without the runtime.

    strato_run, fixcit_runs   where the examples write when they run from the repository
    fixcit_paper              the directory of the FIXCIT paper run
    strato_files              paths below data/stratospheric
    fixcit_files              archive path below data/ -> file in the paper run
    sensitivity               archive directory below data/ -> directory of the run
    sensitivity_files         the files of a sensitivity run the archive may hold
    """
    from cantera_runner.cantera_sim.config import ENVIRONMENT_FILE, OUTPUT_FILES, RUN_MANIFEST
    from cantera_runner.examples.fixcit import case as fixcit
    from cantera_runner.examples.small_strato import case as strato

    return SimpleNamespace(
        strato_run=strato.OUTPUT,
        fixcit_runs=fixcit.OUTPUT_ROOT,
        fixcit_paper=fixcit.PAPER.directory,
        all_rates=OUTPUT_FILES["all_rates"],
        manifest=RUN_MANIFEST,
        strato_files=(
            f"{strato.ENSEMBLE}/{strato.ENSEMBLE_TABLE}",
            *(f"{name}/{RUN_MANIFEST}" for name in strato.RUNS),
            f"{strato.FULL_DIURNAL}/{OUTPUT_FILES['all_species']}",
            f"{strato.FULL_DIURNAL}/{ENVIRONMENT_FILE}",
        ),
        fixcit_files={f"{FIXCIT_IN_ARCHIVE['paper']}/{name}": f"{fixcit.PAPER.output}/{name}"
                      for name in (OUTPUT_FILES["selected_species"], fixcit.PEAK_RATIOS_TABLE, RUN_MANIFEST)},
        sensitivity={FIXCIT_IN_ARCHIVE[name]: run.output
                     for name, run in (("no-dilution", fixcit.NO_DILUTION),
                                       ("no-dilution-60s", fixcit.NO_DILUTION_60S))},
        sensitivity_files=(fixcit.PEAK_RATIOS_TABLE, RUN_MANIFEST),
    )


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


def collect(redrawn: Path = REGENERATED):
    """Copy the simulation output into the archive, and what a redraw replaced, then rewrite MANIFEST.tsv.

    From ``redrawn`` only files the archive already holds are taken (see
    copy_redrawn). Without a redraw the tables and figures stay as they are.
    """
    files = example_files()
    if not files.strato_run.is_dir():
        sys.exit(f"not found: {files.strato_run}\nrun cantera_runner/examples/small_strato/run_all.sh first")
    if not files.fixcit_paper.is_dir():
        sys.exit(f"not found: {files.fixcit_paper}\nrun cantera_runner/examples/fixcit/run_all.sh first")

    for name in files.strato_files:
        dst = DATA / STRATO / name
        dst.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(files.strato_run / name, dst)
    for rel, run_rel in files.fixcit_files.items():
        dst = DATA / rel
        dst.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(files.fixcit_runs / run_rel, dst)

    for rel, run_dir in files.sensitivity.items():
        for name in files.sensitivity_files:
            src = files.fixcit_runs / run_dir / name
            if src.is_file():
                (DATA / rel).mkdir(parents=True, exist_ok=True)
                shutil.copy2(src, DATA / rel / name)

    if Path(redrawn).is_dir():
        print(f"{copy_redrawn(Path(redrawn))} redrawn tables and figures taken into the archive")
    else:
        print(f"no redraw in {redrawn}: the tables and figures of the archive stay as they are "
              "(python scripts/archive.py redraw)")

    for manifest in DATA.rglob(files.manifest):
        _make_manifest_portable(manifest)
    write_manifest()


def copy_redrawn(redrawn: Path) -> int:
    """Copy the tables and figures of a redraw into the archive; return how many were taken.

    Only a file the archive already holds is replaced, and never one of the
    three files of the manuscript (MANUSCRIPT_FILES). Anything else in the
    redraw, a PDF or an SVG, is not added.
    """
    copied = 0
    for archived in archived_files():
        rel = archived.relative_to(PAPER).as_posix()
        if rel.startswith("source_data/fig4_"):
            # Keep the fixed experimental archive and its derived tables together.
            continue
        if rel.startswith(("source_data/", "figures/")) and rel not in MANUSCRIPT_FILES:
            source = Path(redrawn) / rel
            if source.is_file():
                shutil.copy2(source, archived)
                copied += 1
    return copied


def redraw(strato_run: Path = None, fixcit_run: Path = None, out: Path = None, mcm_run: Path = None):
    """Draw Figures 3 to 6 into OUT from the output of the examples, starting from an empty directory.

    Figure 4 uses the MCM archive unless --mcm-run is set.
    Figure 3 comes from the Chapman + NOx runs and Figure 5 from the FIXCIT
    paper run. Figure 6 is computed from the rate table of that run when the
    table exists, and drawn from the archived edge table otherwise. Without
    arguments the runs are those of the examples and OUT is regenerated/.

    Each figure is drawn with the rcParams a script meets that runs alone:
    Figure 3 changes them for its panels, and that must not reach Figure 5.
    """
    import matplotlib as mpl

    import fig3
    import fig4
    import fig5
    import fig6

    files = example_files()
    strato_run = Path(strato_run or files.strato_run)
    fixcit_run = Path(fixcit_run or files.fixcit_paper)
    out = Path(out or REGENERATED)
    rates = fixcit_run / files.all_rates
    shutil.rmtree(out, ignore_errors=True)
    with mpl.rc_context():
        fig3.make(out, strato_run)
    with mpl.rc_context():
        fig4.make(out, (mcm_run or DATA / "mcm_diurnal") / "ensemble")
    with mpl.rc_context():
        fig5.make(out, fixcit_run)
    with mpl.rc_context():
        fig6.make(out, rates if rates.is_file() else None)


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
    if archive.name == example_files().manifest:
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


def compare_mcm(run: Path) -> bool:
    """Require the full ensemble. Timings are measurements, not regression targets."""
    from cantera_runner.examples.mcm_diurnal import report

    base = DATA / "mcm_diurnal"
    for group, file, keys in (
        ("ensemble", "settings.json", ("seed", "n_latin_hypercube", "sampled_bounds_ppbv", "checkpoint_times_s")),
        ("timing", "manifest.json", ("days", "trials", "initial_ppbv")),
    ):
        expected = json.loads((base / group / file).read_text())
        actual = json.loads((run / group / file).read_text())
        for key in (*keys, "solar_grid_s", "maximum_internal_step_s", "rtol_and_atol_ppbv",
                    "temperature_K", "pressure_Pa", "water_fraction", "oxygen_fraction",
                    "latitude_deg", "declination_deg"):
            if actual[key] != expected[key]:
                raise ValueError(f"{group}: different {key}")
    times = report.day_one_seconds(run / "timing")
    print(f"First-day median integration times (s, five trials each): {times}")
    files = {p.relative_to(DATA): p.relative_to(base) for p in (base / "ensemble").rglob("*.csv")}
    ok, n = _compare_group("MCM ensemble", files, run)
    if not ok or n != len(files):
        return False
    _, pairs = report.figure_tables(run / "ensemble")
    largest = max(abs(p["delta_ppbv"]) for p in pairs)
    print(f"{len(pairs)} paired concentrations, maximum absolute difference {largest:.6g} ppbv")
    return True


def compare(strato_run: Path = None, fixcit_runs: Path = None) -> bool:
    """Compare the archived data with the simulation output that exists now."""
    files = example_files()
    strato_run = Path(strato_run or files.strato_run)
    fixcit_runs = Path(fixcit_runs or files.fixcit_runs)
    ok, total = True, 0

    print(f"stratospheric output  vs  {_shown(strato_run)}")
    strato = {p.relative_to(DATA): p.relative_to(DATA / STRATO)
              for p in (DATA / STRATO).rglob("*") if p.is_file()}
    same, n = _compare_group("all runs", strato, strato_run)
    ok, total = ok and same, total + n

    print(f"FIXCIT output  vs  {_shown(fixcit_runs)}")
    groups = [("paper run (kdil = 1.2e-5, 10 s)", files.fixcit_files)]
    for rel, run_dir in files.sensitivity.items():
        groups.append((f"sensitivity {rel.split('/')[-1]}",
                       {f"{rel}/{name}": f"{run_dir}/{name}" for name in files.sensitivity_files}))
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
    # The archive uses 8-bit PNGs. Compare all channels, including alpha,
    # without materialising two full floating-point images and a delta array.
    from functools import reduce
    from PIL import Image, ImageChops

    with Image.open(redrawn) as new, Image.open(archived) as old:
        if new.size != old.size:
            return f"size {new.width}x{new.height} against {old.width}x{old.height}"
        delta = ImageChops.difference(new.convert("RGBA"), old.convert("RGBA"))
        histogram = reduce(ImageChops.lighter, delta.split()).histogram()
        count = new.width * new.height
    changed = count - histogram[0]
    if not changed:
        return "metadata"
    largest = max(i for i, n in enumerate(histogram) if n)
    return f"{100 * changed / count:.1f} % of the pixels, by at most {largest}/255"


def compare_figures(regenerated: Path, complete: bool = False) -> bool:
    """Compare the tables and figures redrawn into ``regenerated`` with the archive.

    A table or the Graphviz source of Figure 6 that holds something else than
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
    parser.add_argument("command", choices=["redraw", "collect", "manifest", "check", "runs", "figures"])
    parser.add_argument("redrawn", nargs="?", default=None,
                        help="figures: the directory a redraw wrote to (needed); collect: the same "
                             "(default regenerated/)")
    parser.add_argument("--out", default=None, help="redraw: where the figures go (default regenerated/)")
    parser.add_argument("--complete", action="store_true",
                        help="figures: every archived table must have been redrawn (after a full rerun)")
    parser.add_argument("--strato-run", default=None,
                        help="runs, redraw: the output of the Chapman + NOx runs (default: where the example writes)")
    parser.add_argument("--mcm-run", type=Path, help="redraw or verify an MCM ensemble and timing run")
    parser.add_argument("--fixcit-runs", default=None,
                        help="runs: the directory that holds the runs of the FIXCIT example (default: as above)")
    parser.add_argument("--fixcit-run", default=None,
                        help="redraw: the paper run of the FIXCIT example (default: as above)")
    args = parser.parse_args(argv)
    if args.command == "redraw":
        redraw(Path(args.strato_run) if args.strato_run else None,
               Path(args.fixcit_run) if args.fixcit_run else None,
               Path(args.out) if args.out else None, args.mcm_run)
    elif args.command == "collect":
        collect(Path(args.redrawn) if args.redrawn else REGENERATED)
    elif args.command == "manifest":
        write_manifest()
    elif args.command == "check":
        sys.exit(0 if check() else 1)
    elif args.command == "runs" and args.mcm_run:
        sys.exit(0 if compare_mcm(args.mcm_run) else 1)
    elif args.command == "runs":
        sys.exit(0 if compare(Path(args.strato_run) if args.strato_run else None,
                              Path(args.fixcit_runs) if args.fixcit_runs else None) else 1)
    elif not args.redrawn:
        sys.exit("archive.py figures needs the directory of the redraw")
    else:
        sys.exit(0 if compare_figures(Path(args.redrawn), args.complete) else 1)


if __name__ == "__main__":
    main()
