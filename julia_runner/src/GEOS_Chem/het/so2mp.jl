
# ═════════════════════════════════════════════════════════════════════════════
# Families gc-het-so2-mp + gc-het-cloud-mdl — the 14.8.0 SO2 multiphase
# rows (P4, 2026-11-01).  Fortran ground truth:
#   HMSDecomp / HMSOxidation   fullchem_RateLawFuncs.F90 :1174-1193 — the
#                              bodies are `k = H%KaqHMS` / `k = H%KaqHMS2`
#                              verbatim: PURE scenario-param passthrough
#   KaqHMS / KaqHMS2           fullchem_HetStateFuncs.F90 :717-731 — the
#                              AEROSOL multiphase channel:
#                                KaqHMS  = 3.6e3·exp(−15.09·tref)·Kw1/Hplus_a   [1/s]
#                                KaqHMS2 = 2.65e8·exp(−5.03·tref)·dOH
#                              [cm³/molec/s]  (tref = 298.15/T − 1; NO 0.7 and
#                              AEROSOL H⁺ — NOT the K_CLD(5) cloud twin
#                              AQCHEM_SO2 :3566, which carries ×0.7 and cloud
#                              H⁺; the two channels are not interchangeable)
#   K_MDL / Cloud_CH2O_MDL     fullchem_SulfurChemFuncs.F90 :3793-3857 — the
#                              one BARE-name het rate (CH2O → MDL, methanediol
#                              in-cloud condensation; Nguyen et al. 2023
#                              S21/S24/S25)
# YAML shape: BOTH families are FLAT (no het-params block) — so2-mp carries
# top-level `function` + `kparam`, cloud-mdl carries `type` only (mirrors the
# Python contract tests/test_het_so2_mp_params.py).
# ═════════════════════════════════════════════════════════════════════════════

"""
    GEOS_Chem_So2MP(function_name, kparam)

The `gc-het-so2-mp` kinetics law — HMSDecomp (`kparam = :KaqHMS`, order 1,
`HMS => SO2 + CH2O + LHMSMP`) and HMSOxidation (`:KaqHMS2`, order 3,
`HMS + OH + SO2 => …`).  The law itself is PURE scenario-param passthrough:
the Fortran bodies read `H%KaqHMS`/`H%KaqHMS2` with no further arithmetic, so
`geos_chem_het_k` returns the scenario value and the RHS is one default-0
parameter (`k_{j}_khms`) times mass action × the ODE fold (order 3 →
ODE_X²; order-1 rows are fold-exempt).  The DERIVATION lives scenario-side
(fullChem_SetStateHet's aerosol channel :717-731) — see HetScenario.KaqHMS.
needs_T = false: no T enters the lowered RHS (the scenario derives KaqHMS at
its own T).
"""
struct GEOS_Chem_So2MP <: AbstractKinetics
    function_name::String
    kparam::Symbol               # :KaqHMS | :KaqHMS2 — the HetScenario field
end

ChemMechSim.needs_T(::GEOS_Chem_So2MP) = false

"""
    GEOS_Chem_CloudMDL(function_name)

The `gc-het-cloud-mdl` kinetics law — K_MDL, the closed-form Cloud_CH2O_MDL
(fullchem_SulfurChemFuncs.F90 :3793-3857): CH2O's in-cloud conversion to
methanediol.  `geos_chem_het_k` = `_k_mdl` (the Fortran's named-variable flow:
LWC-gated yield Y_MDL, SafeDiv MDL/(CH2O+MDL) ratio, the S24 nonneg clamp,
the S25 FC/TAUC fold); the RHS is one default-0 parameter `k_{j}_kmdl` times
mass action (order 1 — no ODE fold).  needs_T = false: T enters only through
the tick-resolved yield, never the lowered RHS.

GATE-COUPLED (2026-11-04, fix ① — docs/het_parity_closeout_design.md §3;
retires the former DEVIATION block): the Fortran computes K_MDL INSIDE the
monolithic SET_SO2 entry gate (the IF at :1078 closes at :1578; the call
sits at :1404, and the entry zeroing `K_MDL = 0.0_fp` :1033 keeps it 0 when
the gate fails — the KPP deplete box's SO₂ exhaustion closes the chain
there, hour 11 onward).  The Julia refresh — BOTH `geos_chem_het_k` and the
`_row_plan` closure the layer refreshes through (layer.jl applies plan
closures, it never calls `geos_chem_het_k`) — returns exactly 0.0 unless
`_set_so2_open` (state/aq_chain.jl; the same five conjuncts `_kcl_chain` tests)
holds.  `_k_mdl` itself is unchanged — the frozen Python contract
`eval_k_mdl` stays the PURE closed form (the gate is Julia scenario-layer
semantics).  Scope guard: ONLY K_MDL is gated — the flat `gc-het-so2-mp`
passthrough (KaqHMS/KaqHMS2) stays ungated; its Fortran home is
SetHetState's AEROSOL channel (fullchem_HetStateFuncs.F90 :717-731),
OUTSIDE the SET_SO2 gate.
"""
struct GEOS_Chem_CloudMDL <: AbstractKinetics
    function_name::String
end

ChemMechSim.needs_T(::GEOS_Chem_CloudMDL) = false

const MDL_TAUC = 3600.0          # s — cloud lifetime (Cloud_CH2O_MDL :3798)
const MDL_F_AG = 0.664           # f_MDL_ag, the non-processed yield share (:3803)

"""
    _k_mdl(sc, c) -> k [s⁻¹]

Cloud_CH2O_MDL transcription: Y_MDL = 0 when LWC ≤ 0 (the :3826 guard),
else SafeDiv((1−FC)·0.664 + 1/(1.38e-5·e^(6242/T)·T·LWC),
1 + (1+0.0391·e^(−208/T))/(5.39e-7·e^(6034/T)·T·LWC)); ratio =
SafeDiv([MDL], [CH2O]+[MDL], 0); Y′ = max(0, Y − (1−Y)·ratio) (the S24
clamp — MDL already formed suppresses further net conversion); K = Y′·FC/3600
(S25: FC enters BOTH the yield and the final fold, so K is not plain ∝ FC).
"""
function _k_mdl(sc::HetScenario, c)
    lwc = sc.LWC
    y = 0.0
    if lwc > 0.0
        ynum = (1.0 - sc.CldFr) * MDL_F_AG +
               1.0 / (1.38e-5 * exp(6242.0 / sc.T) * sc.T * lwc)
        yden = 1.0 + (1.0 + 0.0391 * exp(-208.0 / sc.T)) /
                      (5.39e-7 * exp(6034.0 / sc.T) * sc.T * lwc)
        y = _safe_div(ynum, yden, 0.0)
    end
    ratio = _safe_div(get(c, "MDL", 0.0),
                      get(c, "CH2O", 0.0) + get(c, "MDL", 0.0), 0.0)
    return max(0.0, y - (1.0 - y) * ratio) * (sc.CldFr / MDL_TAUC)
end

function ChemMechSim.symbolic_rate(kin::GEOS_Chem_So2MP, rx::ReactionData,
                                   ctx::ChemMechSim.RateCtx)
    want = kin.kparam === :KaqHMS ? 1 : 3
    ctx.order == want || error(
        "symbolic_rate(GEOS_Chem_So2MP): ", kin.function_name, " equation order ",
        "is ", want, "; got ", ctx.order)
    # ODE unit fold: order-3 HMSOxidation ×X²; the order-1 HMSDecomp is exempt
    fold = want == 3 ? ODE_X^2 : 1.0
    return _rp(Symbol("k_", ctx.j, "_khms")) * fold *
           ChemMechSim._mass_action(rx.reactants, ctx.cvar)
end

function ChemMechSim.symbolic_rate(kin::GEOS_Chem_CloudMDL, rx::ReactionData,
                                   ctx::ChemMechSim.RateCtx)
    ctx.order == 1 || error(
        "symbolic_rate(GEOS_Chem_CloudMDL): K_MDL is order 1 (CH2O => MDL); got ",
        ctx.order)
    return _rp(Symbol("k_", ctx.j, "_kmdl")) *
           ChemMechSim._mass_action(rx.reactants, ctx.cvar)
end

function _row_plan(kin::GEOS_Chem_So2MP, j::Int)
    return Pair{Symbol,Any}[Symbol("k_", j, "_khms") =>
                            ((sc, c) -> getproperty(sc, kin.kparam))]
end

function _row_plan(kin::GEOS_Chem_CloudMDL, j::Int)
    # ★ routed through geos_chem_het_k (NOT bare _k_mdl): the layer refreshes via
    # these plan closures (layer.jl :119-121/:140/:147), never geos_chem_het_k —
    # a bare form here would leave the BOX ungated while the dump (which
    # does call geos_chem_het_k) reads 0, and desync the fixture decomposition
    # invariant (plan-refreshed symbolic == geos_chem_het_k) in gate-closed states
    return Pair{Symbol,Any}[Symbol("k_", j, "_kmdl") =>
                            ((sc, c) -> geos_chem_het_k(kin, sc, c))]
end

"""Passthrough (the Fortran body is `k = H%KaqHMS[2]`): the scenario value
verbatim — a default-0 scenario gives the structural zero."""
geos_chem_het_k(kin::GEOS_Chem_So2MP, sc::HetScenario, c) = getproperty(sc, kin.kparam)

"""Gated refresh (fix ①): gate-off is the Fortran's structural `K_MDL = 0`
(entry zeroing SCF:1033 — the only assignment, :1404, sits inside the
SET_SO2 IF).  Callers inheriting automatically: het_row_dump.jl's dump
loop, het_box.jl's export k_mdl timeline column, both K_MDL testsets."""
geos_chem_het_k(kin::GEOS_Chem_CloudMDL, sc::HetScenario, c) =
    _set_so2_open(sc, c) ? _k_mdl(sc, c) : 0.0
