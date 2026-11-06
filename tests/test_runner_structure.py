# tests/test_runner_structure.py — julia_runner 结构门（分析报告 2026-11-05，plan Task 1/5）。
#
# 扫描 Julia 源码文本，钉死两条收敛不变量：
#   1. mech 解析只有一个规范实现（BoxCore.find_mech_yaml）——任何
#      `function mech_yaml(` 都是 2026-11-01 收敛时漏掉的残余副本
#      （当时 worker.jl / boxcore_fidelity.jl 已 include BoxCore 却各自保留了一份）。
#   2. mech→photolysis 表后缀映射（load_jtable / load_solar 共用）只定义一次
#      —— 模块级 const PHOTO_TABLE_SUFFIX，不再有两处局部 p_suffix 字典。
# 排除另一线程（chemjulia）在飞目录：julia_runner/chemjulia_env/ 与 julia_runner/scripts/。

import re
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]


def _jl_sources():
    files = [p for p in (REPO / "julia_runner").rglob("*.jl")]
    files += [
        REPO / "webapp" / "worker" / "worker.jl",
        *sorted((REPO / "tests" / "julia").glob("*.jl")),
    ]
    return [
        p for p in files
        if "chemjulia_env" not in p.parts and "scripts" not in p.parts
    ]


def test_no_residual_mech_yaml_copies():
    # find_mech_yaml 只许存在于 BoxCore.jl；任何 `function mech_yaml(` 都是残余副本
    offenders = []
    for f in _jl_sources():
        src = f.read_text(encoding="utf-8")
        if "function mech_yaml(" in src:
            offenders.append(str(f.relative_to(REPO)))
    assert offenders == []
    box = (REPO / "julia_runner" / "src" / "BoxCore.jl").read_text(encoding="utf-8")
    assert "function find_mech_yaml(" in box  # the one canonical resolver


def test_photo_table_suffix_defined_once():
    box = (REPO / "julia_runner" / "src" / "BoxCore.jl").read_text(encoding="utf-8")
    assert box.count("PHOTO_TABLE_SUFFIX = Dict") == 1
    assert "p_suffix = Dict(" not in box
    # the 5 geoschem freeze variants share the _geoschem table set
    for mech in ("geoschem_fullchem_tuvx", "geoschem_fullchem_het",
                 "geoschem_fullchem_tuvx_1480", "geoschem_fullchem_het_1480",
                 "geoschem_fullchem_het_1480_unstripped"):
        assert f'"{mech}"' in box


def test_het_box_scenario_extraction():
    """Task 4: het_box.jl carries no scenario machine — it moved verbatim to
    the scenarios shard (prescribed_scenario / so2mp_scenario / scenario_fun
    / relhum_t + the T0/C_AIR/PPB constants + the KPP timeline header
    constants; stage ②b: that shard rides module GEOS_Chem_State, hosted by
    GEOS_Chem_Het), and het_row_dump.jl includes the module directly instead
    of including the driver as a library.  Stage ②a (2026-11-05) moved the
    serialization FUNCTIONS (kpp_dump_row! and helpers) on to het/layer.jl."""
    scen = REPO / "julia_runner" / "src" / "GEOS_Chem" / "state" / "scenarios.jl"
    assert scen.is_file(), "GEOS_Chem/state/scenarios.jl shard missing"
    scen_src = scen.read_text(encoding="utf-8")
    box = (REPO / "julia_runner" / "drivers" / "het_box.jl").read_text(encoding="utf-8")
    for fn in ("prescribed_scenario", "so2mp_scenario", "scenario_fun",
               "relhum_t"):
        # both definition forms: `function f(` and assignment `f(args) =`
        assert re.search(rf"^(function {fn}\(|{fn}\([^)]*\) +=)", scen_src, re.M), fn
        assert f"function {fn}(" not in box, f"{fn} still defined in het_box.jl"
    # the timeline serialization functions live in the layer shard since
    # stage ②a (2026-11-05); the header CONSTANTS stay in the scenarios
    # shard (the test_kpp_phase1_export.py path contract)
    layer_src = (REPO / "julia_runner" / "src" / "GEOS_Chem" / "het" / "layer.jl").read_text(encoding="utf-8")
    assert re.search(r"^function kpp_dump_row!\(", layer_src, re.M)
    assert "function kpp_dump_row!(" not in box
    # module include chain (stage ②b, 2026-11-05): the scenarios shard rides
    # the STATE chain — module GEOS_Chem_State — which GEOS_Chem_Het.jl hosts
    # at the top of its shard chain, before every het shard
    state_root = (REPO / "julia_runner" / "src" / "GEOS_Chem" / "GEOS_Chem_State.jl").read_text(encoding="utf-8")
    assert 'include("state/scenarios.jl")' in state_root
    mod = (REPO / "julia_runner" / "src" / "GEOS_Chem" / "GEOS_Chem_Het.jl").read_text(encoding="utf-8")
    assert 'include("state/scenarios.jl")' not in mod       # stripped by ②b
    assert "module GEOS_Chem_State" in state_root
    assert mod.count('include(joinpath(@__DIR__, "GEOS_Chem_State.jl"))') == 1
    assert mod.index('include(joinpath(@__DIR__, "GEOS_Chem_State.jl"))') < \
        mod.index('include("het/kernels.jl")')
    assert "using .GEOS_Chem_State" in mod
    # the driver aliases the moved constants and reaches the KPP table
    # module-qualified
    assert "const T0    = GEOS_Chem_Het.T0" in box
    assert "GEOS_Chem_Het.KPP_TIMELINE_HEADER" in box
    # het_row_dump no longer includes the driver as a library
    dump = (REPO / "julia_runner" / "drivers" / "het_row_dump.jl").read_text(encoding="utf-8")
    assert 'include(joinpath(@__DIR__, "het_box.jl"))' not in dump
    assert "GEOS_Chem_Gas.jl" in dump and "GEOS_Chem_Het.jl" in dump


def test_statechain_semantic_shards():
    """Task 5: statechain.jl splits into SEMANTIC shards, one per SET_SO2
    segment family — ① met, ②+③ ions, ④ hplus, ⑤/⑤b/⑤c halides, and (ruling:
    the brief pre-dates fix ②'s segment ⑥) ⑥ so2-gammas + the composition
    capstone.  Stage ②b (2026-11-05): the eight state shards form module
    GEOS_Chem_State, hosted by GEOS_Chem_Het.jl; the export surface is
    unchanged — statechain(sc, c) stays the one exported chain symbol (from
    GEOS_Chem_State, re-exported by GEOS_Chem_Het)."""
    state = REPO / "julia_runner" / "src" / "GEOS_Chem" / "state"
    assert not (state / "statechain.jl").exists(), "old single-file statechain remains"
    shards = ("met", "ions", "hplus", "halides", "so2_chain")
    for s in shards:
        assert (state / f"{s}.jl").is_file(), f"{s}.jl missing"
    root = (REPO / "julia_runner" / "src" / "GEOS_Chem" / "GEOS_Chem_Het.jl").read_text(encoding="utf-8")
    # include chain in segment order, each shard exactly once (in the STATE
    # root since stage ②b — the shards moved out of the het root wholesale,
    # relative order preserved)
    state_root = (REPO / "julia_runner" / "src" / "GEOS_Chem" / "GEOS_Chem_State.jl").read_text(encoding="utf-8")
    assert "module GEOS_Chem_State" in state_root
    pos = [state_root.index(f'include("state/{s}.jl")') for s in shards]
    assert pos == sorted(pos)
    for s in shards:
        assert state_root.count(f'include("state/{s}.jl")') == 1
    # stage ②a (2026-11-05): the SET_SO2 solved-core substrate shard —
    # included exactly once, INSIDE the state chain; stage ②b keeps the
    # consumer invariant host-side: the whole State chain (aq_chain inside)
    # is hosted BEFORE its het/kcld.jl consumer
    assert state_root.count('include("state/aq_chain.jl")') == 1
    assert state_root.index('include("state/aq_chain.jl")') < \
        state_root.index('include("state/halides.jl")')
    # the full 8-shard State chain in the plan order (common → aq_chain →
    # met → ions → hplus → halides → so2_chain → scenarios), each once
    chain = ("common", "aq_chain") + shards + ("scenarios",)
    pos8 = [state_root.index(f'include("state/{s}.jl")') for s in chain]
    assert pos8 == sorted(pos8)
    for s in chain:
        assert state_root.count(f'include("state/{s}.jl")') == 1
    # ——— stage ②b: the Het root HOSTS the State module and strips the state
    # includes; the het chain keeps its own order; the private substrate the
    # law shards consume (and the module-qualified downstream surface) is
    # bound by one explicit import statement ————————————————————————————————
    for s in chain:
        assert f'include("state/{s}.jl")' not in root
    assert root.count('include(joinpath(@__DIR__, "GEOS_Chem_State.jl"))') == 1
    assert root.index('include(joinpath(@__DIR__, "GEOS_Chem_State.jl"))') < \
        root.index('include("het/kcld.jl")')
    het_chain = ("kernels", "gammas", "terms", "uptake", "kmt", "kcld",
                 "so2mp", "parse", "layer")
    hpos = [root.index(f'include("het/{s}.jl")') for s in het_chain]
    assert hpos == sorted(hpos)
    for s in het_chain:
        assert root.count(f'include("het/{s}.jl")') == 1
    imp = root[root.index("import .GEOS_Chem_State:"):]
    imp = imp[:imp.index("\n\n")]
    for nm in ("ODE_X", "KPP_STATEHET_COLS", "KPP_TIMELINE_HEADER", "T0", "P0",
               "C_AIR", "PPB", "_SURF_IDX", "_surface", "_safe_div",
               "_is_safe_div", "_reactodiff_corr", "_kcl_chain",
               "_set_so2_open", "statechain_met", "statechain_so2_gammas",
               "kCO21", "dkFA", "CaCO3_precip", "_ssa_conc", "_l2g_halide"):
        assert re.search(rf"\b{re.escape(nm)}\b", imp), \
            f"{nm} missing from the GEOS_Chem_State import list"
    # hosting-contract note in both root headers
    assert "HOSTING CONTRACT" in state_root, "GEOS_Chem_State.jl header note"
    assert "HOSTING CONTRACT" in root or "hosting contract" in root, \
        "GEOS_Chem_Het.jl header note"
    # the State module re-export surface (GEOS_Chem_Het re-exports via using)
    for nm in ("HetScenario", "HET_SURFACES", "with_overrides", "statechain",
               "prescribed_scenario", "so2mp_scenario", "scenario_fun",
               "relhum_t", "state_scenario", "deplete_scenario"):
        assert nm in state_root[state_root.index("\nexport "):], \
            f"{nm} not exported from GEOS_Chem_State"
    # capstone rides the chain tail (so2), the one exported symbol
    so2 = (state / "so2_chain.jl").read_text(encoding="utf-8")
    assert "function statechain(sc::HetScenario, c)" in so2
    # segment content landed in the right shard
    assert "function statechain_met(" in (state / "met.jl").read_text(encoding="utf-8")
    assert "function statechain_ions(" in (state / "ions.jl").read_text(encoding="utf-8")
    assert "function get_hplus(" in (state / "hplus.jl").read_text(encoding="utf-8")
    assert "function statechain_halides(" in (state / "halides.jl").read_text(encoding="utf-8")
    assert "function statechain_so2_gammas(" in so2


def test_byte_partition_claim_retired():
    """Task 5: the 2026-11-01 stage-b concatenation claim ('shards reproduce
    the pre-split file exactly') is retired — scenarios.jl/statechain_* broke
    it by design; the golden suites are the gate now."""
    for f in [REPO / "julia_runner" / "src" / "GEOS_Chem" / "GEOS_Chem_Het.jl",
              REPO / "julia_runner" / "src" / "GEOS_Chem" / "GEOS_Chem_Gas.jl",
              REPO / "julia_runner" / "src" / "WRF_Chem" / "WRF_Chem.jl",
              REPO / "julia_runner" / "README.md"]:
        text = f.read_text(encoding="utf-8")
        assert "byte-partition" not in text, f
        assert "reproduces the pre-split" not in text, f


def test_het_host_jl_and_scenario_constructors():
    """Driver-kit refactor Task 3 (C1+C2): the named state/deplete scenario
    constructors — the 2-arg statechain closures het_box.jl built inline and
    het_row_dump.jl copied verbatim — now live ONCE in the scenarios shard
    (state/scenarios.jl, stage ②b: exported from GEOS_Chem_State and
    re-exported by GEOS_Chem_Het), and the het handler composition has its
    single home het/host.jl: a plain include file, NOT a module (the drivers
    include it after BOTH law modules — GEOS_Chem_Het cannot host it without
    breaking the standalone load the golden suites pin)."""
    host = REPO / "julia_runner" / "src" / "GEOS_Chem" / "host.jl"
    assert host.is_file(), "GEOS_Chem/host.jl missing"
    host_src = host.read_text(encoding="utf-8")
    assert "geos_chem_het_handlers" in host_src
    assert "het_box_handlers() = merge(" in host_src
    # C1: both named constructors defined in the scenarios shard
    scen_src = (REPO / "julia_runner" / "src" / "GEOS_Chem" / "state" / "scenarios.jl").read_text(encoding="utf-8")
    for fn in ("state_scenario", "deplete_scenario"):
        # assignment definition form (same regex family as the extraction pin above)
        assert re.search(rf"^{fn}\([^)]*\) +=", scen_src, re.M), fn
    # ... and both carried by the module's export statement
    mod = (REPO / "julia_runner" / "src" / "GEOS_Chem" / "GEOS_Chem_Het.jl").read_text(encoding="utf-8")
    export_stmt = mod[mod.index("\nexport "):]
    export_stmt = export_stmt[:export_stmt.index("\n\n")]
    for fn in ("state_scenario", "deplete_scenario"):
        assert fn in export_stmt, f"{fn} not exported"


def test_photolysis_shared_core_zero_coupling():
    """Photolysis shared-core stage 3 (2026-11-06, branch shared-photolysis):
    the GEOS_Chem ↔ WRF_Chem module coupling is gone — photolysis rides the
    shared top-level module src/Photolysis.jl (module PhotolysisCore, one
    deliberate deviation from the plan sketch: the module identifier must not
    be `Photolysis`, or the module binding shadows the struct at every
    entry point).  The gate pins four invariants:
      (i)   no cross-family string references: `WRF_Chem` nowhere under
            src/GEOS_Chem/, `GEOS_Chem` nowhere under src/WRF_Chem/;
      (ii)  both family roots reach the shared core the same way — the
            `isdefined(...PhotolysisCore)` preload guard + the
            `import ..PhotolysisCore:` line;
      (iii) src/Photolysis.jl exists, declares `module PhotolysisCore`,
            defines `struct Photolysis` and exports both surface names;
      (iv)  no include path crosses the family boundary (../WRF_Chem from
            the GEOS tree or ../GEOS_Chem from the WRF tree) — subsumed by
            (i) textually, kept for its own error message.
    Plus the rename-completeness pin: the pre-refactor struct name
    `WRF_Chem_Photolysis` appears in no Julia source (code trees only)."""
    geos_dir = REPO / "julia_runner" / "src" / "GEOS_Chem"
    wrf_dir = REPO / "julia_runner" / "src" / "WRF_Chem"
    # (i) cross-family strings — headers/comments included, so a doc mention
    # of the other family re-trips the gate (the de-host must be total)
    for f in geos_dir.rglob("*.jl"):
        src = f.read_text(encoding="utf-8")
        assert "WRF_Chem" not in src, f"stale WRF_Chem reference in {f.relative_to(REPO)}"
    for f in wrf_dir.rglob("*.jl"):
        src = f.read_text(encoding="utf-8")
        assert "GEOS_Chem" not in src, f"stale GEOS_Chem reference in {f.relative_to(REPO)}"
    # (ii) both family roots: preload guard + import, in that order
    for root_name, root_path in (("GEOS_Chem_Gas.jl", geos_dir / "GEOS_Chem_Gas.jl"),
                                 ("WRF_Chem.jl", wrf_dir / "WRF_Chem.jl")):
        src = root_path.read_text(encoding="utf-8")
        guard = "isdefined(parentmodule(@__MODULE__), :PhotolysisCore)"
        assert guard in src, f"{root_name}: preload guard missing"
        assert "import ..PhotolysisCore: Photolysis, photolysis_handler" in src, \
            f"{root_name}: shared-core import missing"
        assert src.index(guard) < src.index("import ..PhotolysisCore:"), \
            f"{root_name}: guard must precede the import"
    # (iii) the shared core itself
    core = REPO / "julia_runner" / "src" / "Photolysis.jl"
    assert core.is_file(), "src/Photolysis.jl missing"
    core_src = core.read_text(encoding="utf-8")
    assert "module PhotolysisCore" in core_src        # NOT `module Photolysis` (shadowing)
    assert "struct Photolysis <: AbstractKinetics" in core_src
    assert re.search(r"^export Photolysis, photolysis_handler", core_src, re.M)
    # (iv) no include path crosses the family boundary
    for f in geos_dir.rglob("*.jl"):
        assert "../WRF_Chem" not in f.read_text(encoding="utf-8"), f.relative_to(REPO)
    for f in wrf_dir.rglob("*.jl"):
        assert "../GEOS_Chem" not in f.read_text(encoding="utf-8"), f.relative_to(REPO)
    # rename completeness: the old struct name is gone from every Julia source
    for f in _jl_sources():
        assert "WRF_Chem_Photolysis" not in f.read_text(encoding="utf-8"), \
            f"stale WRF_Chem_Photolysis in {f.relative_to(REPO)}"
