#!/usr/bin/env python3
"""Extract the GEOS-Chem 14.8.0 "classic-pruned" host-module closure.

Phase-2 of the KPP standalone box (kpp-box-phase2, Task 1).  The box computes
heterogeneous rate constants (K_MT / K_CLD / K_MDL / every gamma) with the
REAL GEOS-Chem host Fortran; this script vendors the host modules that the
two KPP-side entry files depend on, from the local read-only shallow clone
(kpp_reference_box/geos_chem_src/, tag 14.8.0) into
origin_mechanisms/geoschem_14.8.0_host/ (mirroring upstream relative paths,
byte-identical copies), plus a NOTES.md provenance file with per-file md5.

Closure definition (BFS, recomputed on every run):
  seeds   = the USE statements of the two KPP-side entry files
            origin_mechanisms/geoschem_14.8.0/fullchem/fullchem_HetStateFuncs.F90
            origin_mechanisms/geoschem_14.8.0/fullchem/fullchem_SulfurChemFuncs.F90
  step    = follow every USE <module> (resolved via a MODULE <name> scan of
            the clone) and every #include "x.h" (resolved by basename)
  exclude = KPP-side modules: gckpp_* plus rateLawUtilFuncs /
            fullchem_RateLawFuncs / fullchem_HetStateFuncs /
            fullchem_SulfurChemFuncs / fullchem_AutoReduceFuncs (the box
            builds its own md5-gated gckpp_1480/ copies and consumes the two
            entry files from the 14.8.0 family dir; tree copies under KPP/
            are never vendored)
  extras  = Pressure_Mod (GeosUtil/pressure_mod.F90) — outside the USE
            closure of the seeds but required by the phase-2 glue driver
            (GET_PCENTER for the Set_Kpp_GridBox_Values semantics; spec
            recon records it as a known additional dependency)

The BFS is over RAW text (no preprocessing), so it is the all-branch worst
case: modules USEd only inside #ifdef MAPL_ESMF / MODEL_GEOS / MODEL_CESM /
FASTJX branches are entered too and their files kept.  Modules that resolve
NOWHERE in the tree (MAPL / ESMF / pflogger / Cloud-J externals) are
expected to be ifdef-only — that is exactly what host_closure_check.sh
proves by compiling the closure with no MAPL/CESM/GCHP macros defined.
Anything unresolved OUTSIDE the known external set aborts the extraction.

Pruning is therefore compile-driven, not BFS-driven: the closure that ships
is the BFS set, and host_closure_check.sh (zero -D start, + -DFASTJX, see
its header) compiles every file to .o.  The final macro set and the gckpp
.mod seam are recorded in NOTES.md and in the check script's header.

Idempotent: re-running rebuilds the output dir from scratch.  The output dir
is the ONLY writable location under origin_mechanisms/.
"""

from __future__ import annotations

import argparse
import datetime
import hashlib
import re
import shutil
import subprocess
import sys
from collections import deque
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]

DEFAULT_SRC = REPO / "kpp_reference_box" / "geos_chem_src"
DEFAULT_OUT = REPO / "origin_mechanisms" / "geoschem_14.8.0_host"

# The KPP-side entry files whose USE closure defines the seed set (consumed
# read-only from the 14.8.0 family dir — the canonical vendored copies).
DEFAULT_SEEDS = (
    REPO / "origin_mechanisms" / "geoschem_14.8.0" / "fullchem"
    / "fullchem_HetStateFuncs.F90",
    REPO / "origin_mechanisms" / "geoschem_14.8.0" / "fullchem"
    / "fullchem_SulfurChemFuncs.F90",
)

UPSTREAM_URL = "https://github.com/geoschem/geos-chem"
UPSTREAM_TAG = "14.8.0"

# KPP-side modules: the box generates/keeps its own copies (gckpp_1480/ from
# the pinned KPP 3.5.0 dist; the *Funcs/rateLawUtilFuncs files from the
# 14.8.0 family dir).  Never vendored here.
KPP_SIDE_MODULES = frozenset(
    {
        "ratelawutilfuncs",
        "fullchem_ratelawfuncs",
        "fullchem_hetstatefuncs",
        "fullchem_sulfurchemfuncs",
        "fullchem_autoreducefuncs",
    }
)


def is_kpp_side(module: str) -> bool:
    return module.startswith("gckpp_") or module in KPP_SIDE_MODULES


# Modules referenced by closure files but defined NOWHERE in the geos-chem
# tree: MAPL/ESMF plumbing (only inside #ifdef MAPL_ESMF / MODEL_GEOS /
# MODEL_CESM branches, which the classic build never defines) plus the
# Cloud-J core (an external repo in the classic build — see the FASTJX note
# in host_closure_check.sh).  An unresolved module outside this set is an
# extraction error (upstream layout changed).
KNOWN_EXTERNAL_MODULES = frozenset(
    {
        "mapl_errorhandlingmod",
        "mapl3g_generic",
        "mapl_mod",
        "esmf",
        "pflogger",
        "cam_abortutils",
        "units",
        "cldj_cmn_mod",  # Cloud-J external (classic links CloudJ_Core)
    }
)
KNOWN_EXTERNAL_INCLUDES = frozenset({"MAPL.h", "MAPL_Generic.h"})

# Provenance labels for the unresolved-externals section of NOTES.md.
EXTERNAL_WHY = {
    "mapl_mod": "MAPL (GCHP; #ifdef MAPL_ESMF / MODEL_GEOS branches)",
    "mapl_errorhandlingmod": "MAPL (GCHP; #ifdef MAPL_ESMF branches)",
    "mapl3g_generic": "MAPL3 (GCHP; #ifdef MAPL3 branches)",
    "esmf": "ESMF (GCHP; #ifdef MAPL_ESMF / USE_ESMF branches)",
    "pflogger": "pflogger (GCHP; #ifdef MAPL_ESMF branches)",
    "cam_abortutils": "CESM shared infra (#ifdef MODEL_CESM branches)",
    "units": "CESM/CCPP shared infra (#ifdef MODEL_CESM branches)",
    "cldj_cmn_mod": "Cloud-J external repo (classic links CloudJ_Core; "
    "absent from the geos-chem tree — see the FASTJX note below)",
}

# Host modules vendored beyond the seed USE-closure (documented extras).
EXTRA_MODULES = ("pressure_mod",)

MODULE_RE = re.compile(
    r"^\s*MODULE\s+([A-Za-z_]\w*)\s*$", re.IGNORECASE | re.MULTILINE
)
USE_RE = re.compile(
    r"^\s*USE\s+[,:]?\s*([A-Za-z_]\w*)", re.IGNORECASE | re.MULTILINE
)
INCLUDE_RE = re.compile(
    r'^\s*#include\s*[<"]([^">]+)[">]', re.IGNORECASE | re.MULTILINE
)
FORTRAN_SUFFIXES = (".F90", ".F", ".h", ".H", ".h90")


def scan_tree(src: Path):
    """Return (module -> [relpaths], all relpaths) over the clone."""
    module_map: dict[str, list[str]] = {}
    all_files: list[str] = []
    for path in sorted(src.rglob("*")):
        if not path.is_file() or any(".git" in p for p in path.parts):
            continue
        rel = path.relative_to(src).as_posix()
        all_files.append(rel)
        if path.suffix not in FORTRAN_SUFFIXES:
            continue
        text = path.read_text(encoding="utf-8", errors="replace")
        for m in MODULE_RE.finditer(text):
            name = m.group(1).lower()
            if name == "procedure":  # MODULE PROCEDURE interface bodies
                continue
            module_map.setdefault(name, []).append(rel)
    return module_map, all_files


def resolve_module(module: str, module_map: dict[str, list[str]]) -> str | None:
    """Pick the canonical defining file for a module.

    Preference: repo-native host dirs (Headers/ > GeosUtil/ > GeosCore/ etc.)
    over KPP/ (KPP/ carries per-mechanism duplicates + stubs; a host file
    requiring one is reported, never vendored), over APM/GeosRad radiation
    bundles, and Headers/charpak_mod over the identical NcdfUtil copy.
    """
    if module not in module_map:
        return None
    def key(rel: str) -> tuple[int, str]:
        rank = 0
        if rel.startswith("KPP/"):
            rank += 100
        if rel.startswith(("APM/", "GeosRad/")):
            rank += 50
        if rel.startswith("NcdfUtil/"):
            rank += 10
        return rank, rel
    return sorted(module_map[module], key=key)[0]


def bfs_closure(seeds, src: Path, module_map, all_files):
    """All-branch USE/#include BFS from the seed files.  Returns
    (closure relpaths, kpp_side_hits, unresolved_modules, unresolved_includes).
    """
    closure: set[str] = set()
    kpp_side: list[str] = []
    unresolved_mods: dict[str, list[str]] = {}
    unresolved_incs: set[str] = set()
    seen_modules: set[str] = set()
    queue: deque = deque(("seed", str(s)) for s in seeds)

    while queue:
        kind, item = queue.popleft()
        if kind in ("seed", "file"):
            if kind == "file":
                if item in closure:
                    continue
                closure.add(item)
                path = src / item
            else:
                path = Path(item)
            text = path.read_text(encoding="utf-8", errors="replace")
            for m in USE_RE.finditer(text):
                queue.append(("module", m.group(1).lower()))
            for m in INCLUDE_RE.finditer(text):
                queue.append(("include", m.group(1)))
        elif kind == "module":
            module = item
            if module in seen_modules:
                continue
            seen_modules.add(module)
            if is_kpp_side(module):
                kpp_side.append(module)
                continue
            resolved = resolve_module(module, module_map)
            if resolved is None:
                unresolved_mods.setdefault(module, []).append("?")
            elif resolved.startswith("KPP/"):
                # Host file hard-requires a module whose only definition
                # lives under KPP/ — recorded (and must stay empty for this
                # mechanism), never vendored.
                kpp_side.append(f"{module} ({resolved})")
            else:
                queue.append(("file", resolved))
        elif kind == "include":
            name = item
            hits = [f for f in all_files if f.rsplit("/", 1)[-1] == name]
            if not hits:
                unresolved_incs.add(name)
                continue
            for rel in sorted(hits):
                queue.append(("file", rel))

    return sorted(closure), sorted(set(kpp_side)), unresolved_mods, sorted(
        unresolved_incs
    )


def md5_of(path: Path) -> str:
    return hashlib.md5(path.read_bytes()).hexdigest()


def git_describe(src: Path) -> str:
    try:
        out = subprocess.run(
            ["git", "-C", str(src), "describe", "--tags"],
            capture_output=True,
            text=True,
            check=True,
        )
        return out.stdout.strip()
    except subprocess.CalledProcessError:
        return f"{UPSTREAM_TAG} (shallow clone: tag not reachable)"


def build_notes(
    closure: list[str],
    md5_table: list[tuple[str, str]],
    kpp_side: list[str],
    unresolved_mods,
    unresolved_incs,
    tag: str,
    today: str,
    extra_files: list[str],
    total_lines: int,
) -> str:
    lines = []
    add = lines.append
    add("# GEOS-Chem 14.8.0 host closure (classic-pruned) — vendored copy")
    add("")
    add("- Upstream repo: %s" % UPSTREAM_URL)
    add("- Upstream tag:  %s (clone git-describe: `%s`)" % (UPSTREAM_TAG, tag))
    add(
        "- Extracted:     %s by `kpp_reference_box/gen/extract_host_closure.py`"
        % today
    )
    add(
        "- Extraction source (READ-ONLY, not part of the build): "
        "`kpp_reference_box/geos_chem_src/` (shallow clone of the tag above)"
    )
    add(
        "- Files are byte-identical copies; the md5 table below pins every "
        "file. `tests/test_host_closure.py::test_closure_notes_md5` verifies "
        "the tree against this table."
    )
    add("")
    add("## Closure definition")
    add("")
    add(
        "BFS over the USE/#include closure of the two KPP-side entry files "
        "(consumed from `origin_mechanisms/geoschem_14.8.0/fullchem/`, not "
        "vendored here):"
    )
    add("- `fullchem_HetStateFuncs.F90` (MODULE fullchem_HetStateFuncs)")
    add("- `fullchem_SulfurChemFuncs.F90` (MODULE fullchem_SulfurChemFuncs)")
    add("")
    add(
        "%d vendored Fortran files (%d lines total%s). The spec recon's "
        "worst-case estimate was 36 files; the difference is the KPP-side "
        "files it counted (entry files + gckpp_* + rateLawUtilFuncs), which "
        "the box already owns."
        % (
            len(md5_table),
            total_lines,
            ", incl. extras" if extra_files else "",
        )
    )
    if extra_files:
        add("")
        add("Documented extras beyond the seed USE-closure:")
        for rel in extra_files:
            add("- `%s` — GET_PCENTER, needed by the phase-2 glue driver "
                "(Set_Kpp_GridBox_Values semantics; spec recon \"known "
                "additional dependency\")" % rel)
    add("")
    add("## KPP-side modules excluded (the box has its own copies)")
    add("")
    for name in kpp_side:
        add("- `%s`" % name)
    add("")
    add(
        "No host file in this closure hard-requires a module defined only "
        "under `KPP/` (the list above is the KPP-side set the BFS stepped "
        "over, all of them reached only through the two entry files)."
    )
    add("")
    add("## Unresolved externals (all inside #ifdef branches classic never takes)")
    add("")
    add("Modules referenced but defined nowhere in the geos-chem tree:")
    for name in sorted(unresolved_mods):
        why = EXTERNAL_WHY.get(name, "external (ifdef-only)")
        add("- `%s` — %s" % (name, why))
    if unresolved_incs:
        add("")
        add("Includes not present in the tree: %s"
            % ", ".join("`%s`" % n for n in unresolved_incs))
    add("")
    add(
        "These resolve only under `-DMAPL_ESMF` / `-DUSE_ESMF` / "
        "`-DMODEL_GEOS` / `-DMODEL_CESM`-style builds (or via the external "
        "Cloud-J repo the classic superproject links). None of those macros "
        "is defined here — see the compile-gate notes below."
    )
    add("")
    add("## Compile gate (`kpp_reference_box/host_closure_check.sh`)")
    add("")
    add(
        "- Macro set: `-DFASTJX` ONLY. Zero -D start errored on exactly one "
        "file: `Headers/phot_container_mod.F90` takes `USE Cldj_Cmn_Mod` "
        "unless FASTJX is defined — Cldj_Cmn_Mod is the Cloud-J external, "
        "absent from the geos-chem tree. `-DFASTJX` switches that single "
        "USE to the in-tree `Headers/CMN_FJX_MOD.F90`. The switch is "
        "inert for the box: the PhotContainer type is ifdef-free and "
        "`Init_Phot_Container` (the only FASTJX-sensitive routine) is "
        "never called. No other closure file references FASTJX."
    )
    add(
        "- gckpp seam: `Headers/state_chm_mod.F90`, "
        "`Headers/state_diag_mod.F90` and `Headers/species_database_mod.F90` "
        "USE gckpp_Parameters / gckpp_Monitor at compile time (classic "
        "compiles Headers against KPP_FirstPass the same way). The check "
        "script therefore compiles the three gckpp modules from "
        "`kpp_reference_box/gckpp_1480/` (md5-gated, phase-1 artifact) "
        "into a private mod dir first; without that directory it falls "
        "back to tolerating ONLY `gckpp_*.mod`-missing failures."
    )
    add(
        "- No config header ships: no closure file `#include`s anything "
        "outside `#ifdef MAPL_ESMF` branches (no `define.h` dependency; "
        "verified by the extraction BFS include scan)."
    )
    add("- Precision: NO `USE_REAL8` — fp stays 4-byte, which is exactly "
        "the classic 14.8.0 default (verified: neither the GCClassic "
        "superproject nor the geos-chem classic CMake path defines "
        "USE_REAL8 at tag 14.8.0).")
    add("")
    add("## md5 table")
    add("")
    add("<!-- machine-parsed by tests/test_host_closure.py: "
        "\"<md5>  <relative path>\" rows -->")
    add("")
    for md5, rel in md5_table:
        add("%s  %s" % (md5, rel))
    add("")
    return "\n".join(lines)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(
        description="Vendor the GEOS-Chem 14.8.0 host-module closure "
        "(BFS from the two KPP-side entry files) into "
        "origin_mechanisms/geoschem_14.8.0_host/."
    )
    ap.add_argument(
        "--src",
        type=Path,
        default=DEFAULT_SRC,
        help="shallow clone of geos-chem tag 14.8.0 (read-only source)",
    )
    ap.add_argument(
        "--out",
        type=Path,
        default=DEFAULT_OUT,
        help="output dir (the only writable spot under origin_mechanisms/)",
    )
    ap.add_argument(
        "--seed",
        action="append",
        type=Path,
        default=None,
        dest="seeds",
        help="entry file (repeatable; default: the two fullchem *Funcs files)",
    )
    ap.add_argument(
        "--dry-run",
        action="store_true",
        help="print the closure without writing anything",
    )
    args = ap.parse_args(argv)

    src: Path = args.src
    if not src.is_dir():
        print(f"ERROR: extraction source missing: {src}", file=sys.stderr)
        return 2
    seeds = list(args.seeds) if args.seeds else list(DEFAULT_SEEDS)
    for s in seeds:
        if not s.is_file():
            print(f"ERROR: seed file missing: {s}", file=sys.stderr)
            return 2

    module_map, all_files = scan_tree(src)
    closure, kpp_side, unresolved_mods, unresolved_incs = bfs_closure(
        seeds, src, module_map, all_files
    )

    # Hard-requires of KPP-tree modules by HOST files must be reported
    # loudly (expected to stay empty for this mechanism/freeze).
    hard_kpp = [n for n in kpp_side if " (" in n]
    if hard_kpp:
        print("ERROR: host files hard-require modules defined only under "
              "KPP/ (do NOT vendor; report upstream):", file=sys.stderr)
        for n in hard_kpp:
            print(f"  - {n}", file=sys.stderr)
        return 3

    # Documented extras (outside the seed USE-closure).
    extra_files = []
    for module in EXTRA_MODULES:
        rel = resolve_module(module, module_map)
        if rel is None:
            print(f"ERROR: extra module {module} not found in tree",
                  file=sys.stderr)
            return 3
        if rel not in closure:
            closure.append(rel)
            extra_files.append(rel)
    closure = sorted(set(closure))

    # Unresolved modules must all be the known ifdef-only externals.
    bad_mods = sorted(set(unresolved_mods) - KNOWN_EXTERNAL_MODULES)
    bad_incs = sorted(set(unresolved_incs) - KNOWN_EXTERNAL_INCLUDES)
    if bad_mods or bad_incs:
        print("ERROR: modules/includes unresolved outside the known "
              "external set — upstream layout changed:", file=sys.stderr)
        for n in bad_mods:
            print(f"  module: {n}", file=sys.stderr)
        for n in bad_incs:
            print(f"  include: {n}", file=sys.stderr)
        return 3

    tag = git_describe(src)
    today = datetime.date.today().isoformat()
    total_lines = sum(
        len((src / rel).read_text(encoding="utf-8", errors="replace")
            .splitlines())
        for rel in closure
    )

    if args.dry_run:
        print(f"closure: {len(closure)} files (extras: {extra_files})")
        for rel in closure:
            print(f"  {rel}")
        print(f"kpp-side stepped over: {kpp_side}")
        print(f"unresolved (known externals): {sorted(unresolved_mods)} "
              f"{unresolved_incs}")
        return 0

    # ---- vendor: rebuild the output tree from scratch ----------------------
    out: Path = args.out
    if out.exists():
        shutil.rmtree(out)
    md5_table = []
    for rel in closure:
        dst = out / rel
        dst.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(src / rel, dst)
        got = md5_of(dst)
        want = md5_of(src / rel)
        assert got == want, f"copy not byte-identical: {rel}"
        md5_table.append((got, rel))
    md5_table.sort(key=lambda t: t[1])

    notes = build_notes(
        closure, md5_table, kpp_side, unresolved_mods, unresolved_incs,
        tag, today, extra_files, total_lines,
    )
    (out / "NOTES.md").write_text(notes + "\n", encoding="utf-8")

    print(f"vendored {len(md5_table)} files -> {out}")
    print(f"extras beyond seed USE-closure: {[r for r in extra_files]}")
    print(f"NOTES.md written ({len(md5_table)} md5 rows)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
