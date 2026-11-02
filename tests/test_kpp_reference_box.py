"""Offline structural tests for kpp_reference_box/ (Phase-0 smoke, Task 3).

These pin the *layout* of the KPP reference box, not its behavior: the box run
itself is ``bash kpp_reference_box/build_and_smoke.sh`` (network + srun, run
manually — see kpp_reference_box/README.md).  Everything here stays offline:
plain file-system reads plus one ``git ls-files`` subprocess call into the
local index.  No gfortran, no curl, no Slurm.

What each test guards, against which drift:

- ``test_vendored_files_present``  — the 4 vendored upstream files (Task 1)
  exist, are non-empty, and still look like what we vendored (the driver opens
  with ``PROGRAM Main``; the Beijing sample opens with its record count).
- ``test_gitignored_paths_covered``  — ``build/`` (assembly + compile site),
  ``gckpp/`` (download cache) and ``output/`` never enter git, and the shared
  Fortran glob patterns mask stray artifacts.  This is the spec's anti-goal
  guard ("build/ 进 git / 生成码进 git 就做错了").
- ``test_script_pins_upstream``  — ``build_and_smoke.sh`` still pins
  KPP-Standalone @858cf1cb, still runs the box through ``srun -c 1 --mem=2G``
  (cluster rule: even a seconds-scale single step goes through Slurm), and
  still assembles the 3 rate/shared files from
  ``origin_mechanisms/geoschem_14.5.0/`` (single source of truth — no copy of
  them lives in git).
- ``test_readme_documents_provenance``  — the README carries the provenance
  contract: the pinned upstream commit, the 8/9 md5-consistency conclusion
  with origin_mechanisms, the SulfurChemFuncs-does-not-compile note, and the
  Phase-1 (14.8.0) preview.
- ``test_phase1_script_pins_kpp_tag``  — Phase-1 Task 1: ``build_phase1.sh``
  pins the KPP dist at v3.5.0 via ``PINNED_KPP_TAG`` + the api.github.com
  tarball URL, stages the three 14.8.0 origin mechanism files by their
  repo-relative paths, and carries the Slurm run string for the later box
  subcommands (cluster rule; ``gen`` itself only compiles).
- ``test_phase1_gitignore_covers_generated``  — the Phase-1 generated/cache
  dirs (``kpp_dist/``, ``gckpp_1480/``, ``gen/``, ``build_phase1/``) are
  gitignored and absent from the git index — KPP dist and generated gckpp
  code never enter git.
"""

import subprocess
from pathlib import Path

BOX = Path(__file__).resolve().parents[1] / "kpp_reference_box"


def test_vendored_files_present():
    # driver/kpp_standalone.F90, driver/kpp_standalone_init.F90, driver/Makefile,
    # samples/Beijing_L1_20190701_0040.txt 均存在且非空;
    # kpp_standalone.F90 首行含 "PROGRAM Main";sample 首行为 "60"
    vendored = [
        BOX / "driver" / "kpp_standalone.F90",
        BOX / "driver" / "kpp_standalone_init.F90",
        BOX / "driver" / "Makefile",
        BOX / "samples" / "Beijing_L1_20190701_0040.txt",
    ]
    for path in vendored:
        assert path.is_file(), f"missing vendored file: {path}"
        assert path.stat().st_size > 0, f"vendored file is empty: {path}"

    first_driver_line = (BOX / "driver" / "kpp_standalone.F90").read_text(
        encoding="utf-8", errors="replace"
    ).splitlines()[0]
    assert "PROGRAM Main" in first_driver_line

    first_sample_line = (
        BOX / "samples" / "Beijing_L1_20190701_0040.txt"
    ).read_text(encoding="utf-8", errors="replace").splitlines()[0]
    assert first_sample_line == "60"


def test_gitignored_paths_covered():
    # BOX/.gitignore 含 /build/ /gckpp/ /output/ *.o *.mod *.exe 六个模式
    # 且 gckpp/、build/、output/ 当前不在 git 索引中(subprocess git ls-files 为空)
    gitignore = (BOX / ".gitignore").read_text(encoding="utf-8")
    patterns = ["/build/", "/gckpp/", "/output/", "*.o", "*.mod", "*.exe"]
    for pattern in patterns:
        assert pattern in gitignore, f".gitignore missing pattern: {pattern}"

    repo_root = BOX.parent
    tracked = subprocess.run(
        ["git", "ls-files", "--",
         "kpp_reference_box/gckpp", "kpp_reference_box/build",
         "kpp_reference_box/output"],
        cwd=repo_root, capture_output=True, text=True, check=True,
    ).stdout
    assert tracked.strip() == "", (
        f"generated/cache dirs must not be tracked, git ls-files said:\n{tracked}"
    )


def test_script_pins_upstream():
    # build_and_smoke.sh 含 PINNED_SHA=858cf1cb91b97aa72027cfb443e1341f4fd866e9
    # 含 "srun -c 1 --mem=2G"、origin_mechanisms/geoschem_14.5.0 的 3 个文件名
    script = (BOX / "build_and_smoke.sh").read_text(encoding="utf-8")

    assert "PINNED_SHA=858cf1cb91b97aa72027cfb443e1341f4fd866e9" in script
    assert "srun -c 1 --mem=2G" in script
    assert "origin_mechanisms/geoschem_14.5.0" in script
    for rate_file in (
        "fullchem_RateLawFuncs.F90",
        "rateLawUtilFuncs.F90",
        "commonIncludeVars.H",
    ):
        assert rate_file in script, f"script no longer assembles {rate_file}"


def test_readme_documents_provenance():
    # README 含 @858cf1cb、"8/9"(md5 一致性结论)、"SulfurChemFuncs"(不参与编译说明)、
    # Phase-1 预告关键词 "14.8.0"
    readme = (BOX / "README.md").read_text(encoding="utf-8")

    assert "@858cf1cb" in readme
    assert "8/9" in readme
    assert "SulfurChemFuncs" in readme
    assert "14.8.0" in readme


def test_phase1_script_pins_kpp_tag():
    # build_phase1.sh 含 PINNED_KPP_TAG=v3.5.0、api.github.com tarball URL、
    # atoms.kpp/fullchem.kpp/fullchem.eqn 三个 origin 相对路径、srun -c 1 --mem=2G
    # (gen 只编译不走 Slurm;srun 串是后续 gas/het 盒子运行路径的占位,须真实在场)
    script = (BOX / "build_phase1.sh").read_text(encoding="utf-8")

    assert "PINNED_KPP_TAG=v3.5.0" in script
    assert "https://api.github.com/repos/KineticPreProcessor/KPP/tarball/" in script
    assert "origin_mechanisms/geoschem_14.8.0/fullchem/fullchem.kpp" in script
    assert "origin_mechanisms/geoschem_14.8.0/fullchem/fullchem.eqn" in script
    assert "origin_mechanisms/geoschem_14.8.0/atoms.kpp" in script
    assert "srun -c 1 --mem=2G" in script


def test_phase1_gitignore_covers_generated():
    # .gitignore 含 /kpp_dist/ /gckpp_1480/ /gen/ /build_phase1/
    # 且这四个目录 git ls-files 为空(KPP dist 与生成码永不进 git)
    gitignore = (BOX / ".gitignore").read_text(encoding="utf-8")
    for pattern in ("/kpp_dist/", "/gckpp_1480/", "/gen/", "/build_phase1/"):
        assert pattern in gitignore, f".gitignore missing pattern: {pattern}"

    repo_root = BOX.parent
    tracked = subprocess.run(
        ["git", "ls-files", "--",
         "kpp_reference_box/kpp_dist", "kpp_reference_box/gckpp_1480",
         "kpp_reference_box/gen", "kpp_reference_box/build_phase1"],
        cwd=repo_root, capture_output=True, text=True, check=True,
    ).stdout
    assert tracked.strip() == "", (
        f"phase-1 generated/cache dirs must not be tracked, "
        f"git ls-files said:\n{tracked}"
    )
