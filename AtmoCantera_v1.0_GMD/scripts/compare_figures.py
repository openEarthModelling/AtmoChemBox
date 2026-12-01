#!/usr/bin/env python3
"""Compare redrawn figures and source tables with the archived ones.

    python AtmoCantera_v1.0_GMD/scripts/compare_figures.py [REGENERATED] [ARCHIVE]

REGENERATED defaults to AtmoCantera_v1.0_GMD/regenerated/figures and ARCHIVE to
AtmoCantera_v1.0_GMD/figures; reproduce.sh runs this after `figures` and `all`.

The exit status is 1 if a source table or the Graphviz source of Figure 5
holds something else than the archived file or was not produced. A source
table that is not byte-identical is compared number by number with the relative
tolerance of archive.RTOL: other pandas, numpy or scipy versions write a float
with other digits or evaluate the interpolated forcing slightly differently.

Images do not change the exit status: a PNG holds the version of the program
that wrote it, so two files with the same picture differ in their bytes. For
images that are not byte-identical the pixels are compared as well and the
result says whether the picture itself differs. PDF files are not compared
(they carry the creation time).
"""
import sys
from pathlib import Path

PAPER = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(Path(__file__).resolve().parent))
from archive import csv_difference  # noqa: E402  (the same directory)

PANELS = ("Fig3a_chapman_steady_state", "Fig3b_leighton_ratio", "Fig3c_o3_diurnal", "Fig3d_nox_diurnal")

# (redrawn file, archived file, note printed when the two differ); the paths are
# relative to REGENERATED and ARCHIVE
DATA = [
    ("Fig4_source.csv", "source_data/Fig4_source.csv", ""),
    ("fig_6_flux_graph_data.csv", "source_data/fig_6_flux_graph_data.csv", ""),
    ("Fig5.dot", "images/Fig5.dot", "the Graphviz source of Figure 5"),
]
DATA += [(f"source_data/fig_4_{i}_data.csv",) * 2 + ("",)
         for i in ("1_chapman_ss", "2_leighton", "3_o3_diurnal", "4_nox_diurnal")]
IMAGES = [
    ("Fig4.png", "Fig4.png", ""),
    ("Fig5.png", "Fig5.png", ""),
]
IMAGES += [(f"images/{p}.png",) * 2 + ("",) for p in PANELS]
IMAGES.append((
    "Fig3.png", "Fig3.png",
    "the composite of the four panels above, which are compared separately and are "
    "identical; the manuscript's PNG is about 5 % smaller in canvas than the composite "
    "compose_fig4.py writes",
))


def _missing(redrawn: Path, archived: Path) -> str | None:
    """The text of the class 'missing', or None when both files exist."""
    if not redrawn.is_file():
        return "MISSING"
    if not archived.is_file():
        return "NO ARCHIVED COPY"
    return None


def table_verdict(redrawn: Path, archived: Path) -> tuple[str, str]:
    """(class, text): 'identical', 'numbers' (same numbers, other digits), 'missing' or 'different'."""
    if (text := _missing(redrawn, archived)) is not None:
        return "missing", text
    if redrawn.read_bytes() == archived.read_bytes():
        return "identical", "identical"
    difference = "the file content"
    if redrawn.suffix == ".csv":
        try:
            difference, _largest, _unjudged = csv_difference(archived, redrawn)
        except Exception as error:                  # not readable as a table: the bytes decide
            difference = f"the table could not be compared ({error})"
        if difference is None:
            return "numbers", "same numbers (equal within the relative tolerance)"
    return "different", f"DIFFERENT ({difference})"


def image_verdict(redrawn: Path, archived: Path) -> tuple[str, str]:
    """(class, text) for a PNG: as for tables, plus 'metadata' and 'picture'."""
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


def _shown(path: Path) -> str:
    return path.relative_to(PAPER.parent).as_posix() if path.is_relative_to(PAPER.parent) else str(path)


def report(title: str, files: list, regenerated: Path, archive: Path, verdict) -> int:
    """Print what is not identical and a summary; return the number of files that differ."""
    results = []
    for redrawn, archived, note in files:
        cls, text = verdict(regenerated / redrawn, archive / archived)
        results.append((cls, text, redrawn, note))
    for cls, text, name, note in results:
        if cls not in ("identical", "numbers", "metadata"):
            print(f"  {name}: {text}" + (f"\n      ({note})" if note else ""))
    count = {c: sum(r[0] == c for r in results)
             for c in ("identical", "numbers", "metadata", "picture", "different", "missing")}
    n, where = len(results), _shown(archive)
    if verdict is image_verdict:
        print(f"{title}: {count['identical']} of {n} byte-identical, {count['metadata']} more with the same "
              f"picture but other file metadata, {count['picture']} with a different picture"
              + (f", {count['missing']} missing" if count["missing"] else "") + f" ({where})")
        return 0
    print(f"{title}: {count['identical']} of {n} identical"
          + (f"; {count['numbers']} more equal in their numbers but not byte-identical" if count["numbers"] else "")
          + f" ({where})")
    return count["different"] + count["missing"]


def main(argv=None) -> int:
    argv = sys.argv[1:] if argv is None else argv
    regenerated = Path(argv[0]) if argv else PAPER / "regenerated" / "figures"
    archive = Path(argv[1]) if len(argv) > 1 else PAPER / "figures"
    if not regenerated.is_dir():
        print(f"nothing redrawn yet: {regenerated} does not exist")
        return 1
    bad = report("source tables and Figure 5 layout", DATA, regenerated, archive, table_verdict)
    report("images", IMAGES, regenerated, archive, image_verdict)
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
