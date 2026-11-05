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
    GeosHetRates' scenarios shard (prescribed_scenario / so2mp_scenario /
    scenario_fun / relhum_t + the T0/C_AIR/PPB constants + the KPP timeline
    header constants), and het_row_dump.jl includes the module directly
    instead of including the driver as a library.  Stage ②a (2026-11-05)
    moved the serialization FUNCTIONS (kpp_dump_row! and helpers) on to
    het/layer.jl."""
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
    # module include chain wires the shard (after so2mp.jl, before parse.jl)
    mod = (REPO / "julia_runner" / "src" / "GEOS_Chem" / "GEOS_Chem_Het.jl").read_text(encoding="utf-8")
    assert 'include("state/scenarios.jl")' in mod
    assert mod.index('include("het/so2mp.jl")') < mod.index('include("state/scenarios.jl")') \
        < mod.index('include("het/parse.jl")')
    # the driver aliases the moved constants and reaches the KPP table
    # module-qualified
    assert "const T0    = GeosHetRates.T0" in box
    assert "GeosHetRates.KPP_TIMELINE_HEADER" in box
    # het_row_dump no longer includes the driver as a library
    dump = (REPO / "julia_runner" / "drivers" / "het_row_dump.jl").read_text(encoding="utf-8")
    assert 'include(joinpath(@__DIR__, "het_box.jl"))' not in dump
    assert "GEOS_Chem_Gas.jl" in dump and "GEOS_Chem_Het.jl" in dump


def test_statechain_semantic_shards():
    """Task 5: statechain.jl splits into SEMANTIC shards, one per SET_SO2
    segment family — ① met, ②+③ ions, ④ hplus, ⑤/⑤b/⑤c halides, and (ruling:
    the brief pre-dates fix ②'s segment ⑥) ⑥ so2-gammas + the composition
    capstone.  The export surface is unchanged: statechain(sc, c) stays the
    one exported symbol."""
    state = REPO / "julia_runner" / "src" / "GEOS_Chem" / "state"
    assert not (state / "statechain.jl").exists(), "old single-file statechain remains"
    shards = ("met", "ions", "hplus", "halides", "so2_chain")
    for s in shards:
        assert (state / f"{s}.jl").is_file(), f"{s}.jl missing"
    root = (REPO / "julia_runner" / "src" / "GEOS_Chem" / "GEOS_Chem_Het.jl").read_text(encoding="utf-8")
    # include chain in segment order, each shard exactly once
    pos = [root.index(f'include("state/{s}.jl")') for s in shards]
    assert pos == sorted(pos)
    for s in shards:
        assert root.count(f'include("state/{s}.jl")') == 1
    # stage ②a (2026-11-05): the SET_SO2 solved-core substrate shard —
    # included exactly once, BEFORE its het/kcld.jl consumer
    assert root.count('include("state/aq_chain.jl")') == 1
    assert root.index('include("state/aq_chain.jl")') < \
        root.index('include("het/kcld.jl")')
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
    het_row_dump.jl copied verbatim — now live ONCE in GeosHetRates'
    het/scenarios.jl (exported), and the het handler composition has its
    single home het/host.jl: a plain include file, NOT a module (the drivers
    include it after BOTH law modules — GeosHetRates cannot host it without
    breaking the standalone load the golden suites pin)."""
    host = REPO / "julia_runner" / "src" / "GEOS_Chem" / "host.jl"
    assert host.is_file(), "GEOS_Chem/host.jl missing"
    host_src = host.read_text(encoding="utf-8")
    assert "geos_het_handlers" in host_src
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
