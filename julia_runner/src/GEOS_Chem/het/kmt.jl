
# ═════════════════════════════════════════════════════════════════════════════
# GEOS_Chem_KMT — the gc-het-sulfate-seasalt family (6 rows, K_MT(1..6))
# ═════════════════════════════════════════════════════════════════════════════

"""
    GEOS_Chem_KMT(function_name, index, mw_species, mw, surface, gamma, educt, div_o3
            [, state_educt])

The `gc-het-sulfate-seasalt` kinetics law — SO2/HCl/HNO3 uptake on alkaline
sea salt (fullchem_SulfurAqChem, hand-authored K_MT_TABLE in
parsers/rate_registry/het_k_mt.py).  Same RHS shape as GEOS_Chem_HetUptake
(direction A step 2): the `ars_l1k` resistor lives IN the RHS over named
default-0 scenario parameters; the refresh tick resolves the EFFECTIVE γ
(design §4.1 — not an opaque k_j), with kIIR1Ltd's two lifetime floors
(HET_MIN_LIFE = 1e-3 s) expressed as a γ cap:

    γ_eff = min(γ_row, γ_max),  k_target = HET_MIN_RATE·min(1, [educt]/[gas])
    γ_max = 2.749064e-4·srMw/(√T·(A/k_target − r/Dfkg))    (if A/k_target > r/Dfkg)

(Ars_L1k is monotone in γ, so capping γ at the value that reproduces
k_target is exact; an unreachable target leaves γ_row).  Gates:
educt_conc[educt] > 0.1 (molec/cm³) and, on the div_o3 rows, [O3] > 1e10 —
else γ_eff = 0 and the resistor's γ < 1e-30 guard gives the structural
zero.  `educt` (SALAAL/SALCAL) is environmentalized exactly like the
uptake second-order educts: prescribed via HetScenario.educt_conc, never a
state reactant.  `div_o3` rows (SO2+O3) keep O3 in the equation (order 2)
and fold 1/[O3] per tick (`k_{j}_o3inv`, itself 0 when the O3 gate fails —
avoids 0·Inf = NaN), preserving the Fortran's ÷C(ind_O3) mass action.

`state_educt` (fix ④, 2026-11-04 — the `--keep-educts` freeze variant
`state-second-order:` schema): the KEEPER flavor — the educt STAYS a state
reactant of the equation (order 2; the div_o3 rows order 3, O3 and educt
both in the mass action, the original `- SALAAL/- SALCAL` product token
netting ν=2 educt consumption in the ODE).  KPP parity: RCONST is the BARE
kII (÷[O3] on the div_o3 rows — gckpp_Rates :452-457) and the row rate is
RCONST × the full mass action; the whole fold (gates, γ_row resistor,
kIIR1Ltd floors) resolves per refresh tick into `k_{j}_K2` reading cE from
the STATE (`_state_kii`), the RHS lowering
`k_{j}_K2 · [k_{j}_o3inv] · ODE_X^(order-1) · mass_action` — the same shape
the P2 halide gas-educt keepers ride.
"""
struct GEOS_Chem_KMT <: AbstractKinetics
    function_name::String
    index::Int                 # K_MT(1..6) — diagnostics parity
    mw_species::String         # SO2 / HCl / HNO3 (the limiting gas)
    mw::Float64
    surface::Int               # bin index: SSA = 11 (SALAAL), SSC = 12 (SALCAL)
    gamma::Float64             # the row's uptake coefficient (per-ROW constant)
    educt::String              # SALAAL / SALCAL — educt_conc key (prescribed)
    div_o3::Bool               # SO2+O3 rows: RHS folds k_{j}_o3inv = 1/[O3]
    state_educt::Bool          # fix ④ keeper flavor: educt is a state reactant
end

# back-compat: the option-B (prescribed) construction — the tests build
# GEOS_Chem_KMT directly with 8 args, and the flavor flag rides YAML only
GEOS_Chem_KMT(function_name, index, mw_species, mw, surface, gamma, educt, div_o3) =
    GEOS_Chem_KMT(function_name, index, mw_species, mw, surface, gamma, educt,
            div_o3, false)

ChemMechSim.needs_T(::GEOS_Chem_KMT) = true

"""The educt concentration the row sees: prescribed (option B —
HetScenario.educt_conc) or the STATE tracer (fix ④ keeper — the same c
the ODE evolves; SulfurAqChem's own gate reads C(ind_SALAAL/SALCAL), a
state read, so the keeper matches the Fortran gate exactly)."""
_kmt_cE(kin::GEOS_Chem_KMT, sc::HetScenario, c) =
    kin.state_educt ? get(c, kin.educt, 0.0) :
                      get(sc.educt_conc, kin.educt, 0.0)

"""The refresh tick's γ_eff (design §4.1) — see the GEOS_Chem_KMT docstring."""
function _kmt_gamma(kin::GEOS_Chem_KMT, sc::HetScenario, c)
    cE = _kmt_cE(kin, sc, c)
    cE <= 0.1 && return 0.0                     # SulfurAqChem div-by-zero guard
    kin.div_o3 && get(c, "O3", 0.0) <= 1.0e10 && return 0.0
    cgas = get(c, kin.mw_species, 0.0)
    area, radius = _surface(sc, kin.surface)
    srMw = sqrt(kin.mw)
    dfkg = (9.45e17 / sc.NUMDEN) * sqrt(sc.T) * sqrt(3.472e-2 + 1.0 / (srMw * srMw))
    # zero gas → k_target unreachable → no cap (Julia's 1/0.0 = Inf gives
    # A/Inf = Inf, s < 0 below) — matches the Fortran IEEE semantics
    k_target = 1.0e3 * (cgas > 0.0 ? min(1.0, cE / cgas) : Inf)
    s = area / k_target - radius / dfkg
    g = kin.gamma
    s > 0.0 && (g = min(g, 2.749064e-4 * srMw / (sqrt(sc.T) * s)))
    return g
end

"""
    _state_kii(kin::GEOS_Chem_KMT, sc, c) -> kII

The BARE second-order row constant of a keeper K_MT row (fix ④): gates →
`Ars_L1k(area, radius, γ_row, srMw)` → `kIIR1Ltd(c_gas, cE_state, k_ex)`
— the verbatim SulfurAqChem :220/:235/:250/:273/:288/:303 fold with cE from
the STATE.  This is KPP's RCONST body (before the ÷[O3] of the div_o3 rows,
which rides the RHS's own `k_{j}_o3inv` factor): the row rate is kII × the
full mass action, educt included.  The kIIR1Ltd floors are exact here (no
γ-cap needed — the whole fold resolves per tick), so this direct path and
the γ-cap path agree (pinned by the tests)."""
function _state_kii(kin::GEOS_Chem_KMT, sc::HetScenario, c)
    cE = _kmt_cE(kin, sc, c)
    cE <= 0.1 && return 0.0                     # SALAAL/SALCAL_gt_0_1 gate
    kin.div_o3 && get(c, "O3", 0.0) <= 1.0e10 && return 0.0
    area, radius = _surface(sc, kin.surface)
    k_ex = ars_l1k(sc, area, radius, kin.gamma, sqrt(kin.mw))
    return kiir1_ltd(get(c, kin.mw_species, 0.0), cE, k_ex)
end

function ChemMechSim.symbolic_rate(kin::GEOS_Chem_KMT, rx::ReactionData,
                                   ctx::ChemMechSim.RateCtx)
    if kin.state_educt
        # fix ④ keeper: the whole fold resolves per tick into k_{j}_K2 (no
        # inline resistor, no ctx.T read — mirrors the P2 halide keepers);
        # order 3 on the div_o3 rows (gas + educt + O3 in the mass action,
        # k_{j}_o3inv = 1/[O3] CGS), order 2 otherwise — the CGS row
        # constant carries ODE_X^(order-1) (the ★ P3 unit fold)
        want = kin.div_o3 ? 3 : 2
        ctx.order == want || error(
            "symbolic_rate(GEOS_Chem_KMT): keeper K_MT order is ", want,
            " (educt stays a state reactant; div-o3 rows keep O3 and the ",
            "educt); got ", ctx.order, " on ", kin.function_name, "(",
            kin.index, ")")
        j = ctx.j
        k = _rp(Symbol("k_", j, "_K2")) * ODE_X^(want - 1)
        kin.div_o3 && (k = k * _rp(Symbol("k_", j, "_o3inv")))
        return k * ChemMechSim._mass_action(rx.reactants, ctx.cvar)
    end
    ctx.T === nothing && error(
        "symbolic_rate(GEOS_Chem_KMT): the resistor needs the T parameter, but ",
        "the box has none (", kin.function_name, ")")
    want = kin.div_o3 ? 2 : 1
    ctx.order == want || error(
        "symbolic_rate(GEOS_Chem_KMT): K_MT order is ", want, " after the option-B ",
        "freeze (educts are scenario concentrations; div-o3 rows keep O3); ",
        "got ", ctx.order, " on ", kin.function_name, "(", kin.index, ")")
    j = ctx.j
    k = _ars_sym(_rp(_area_name(kin.surface)), _rp(_radi_name(kin.surface)),
                 _rp(Symbol("k_", j, "_g1")), sqrt(kin.mw), ctx.T,
                 _rp(:het_NUMDEN))
    kin.div_o3 && (k = k * _rp(Symbol("k_", j, "_o3inv")))
    # div-o3 rows are order 2 (O3 stays a state reactant): fold the CGS k
    # with ODE_X^(2-1); the plain order-1 rows need no fold
    kin.div_o3 && (k = k * ODE_X)
    return k * ChemMechSim._mass_action(rx.reactants, ctx.cvar)
end

function _row_plan(kin::GEOS_Chem_KMT, j::Int)
    out = Pair{Symbol,Any}[]
    if kin.state_educt
        # keeper: k_K2 is the bare CGS kII (RCONST parity); the div_o3 rows
        # keep the shared k_{j}_o3inv factor (0 on the O3 gate — avoids
        # 0·Inf = NaN); no inline-resistor params
        push!(out, Symbol("k_", j, "_K2") => ((sc, c) -> _state_kii(kin, sc, c)))
        kin.div_o3 && push!(out, Symbol("k_", j, "_o3inv") => ((sc, c) ->
            begin
                o3 = get(c, "O3", 0.0)
                o3 <= 1.0e10 ? 0.0 : 1.0 / o3
            end))
        return out
    end
    push!(out, Symbol("k_", j, "_g1") => ((sc, c) -> _kmt_gamma(kin, sc, c)))
    kin.div_o3 && push!(out, Symbol("k_", j, "_o3inv") => ((sc, c) ->
        begin
            o3 = get(c, "O3", 0.0)
            o3 <= 1.0e10 ? 0.0 : 1.0 / o3
        end))
    push!(out, _area_name(kin.surface) =>
          ((sc, c) -> _surface(sc, kin.surface)[1]))
    push!(out, _radi_name(kin.surface) =>
          ((sc, c) -> _surface(sc, kin.surface)[2]))
    push!(out, :het_NUMDEN => ((sc, c) -> sc.NUMDEN))
    return out
end

"""Direct Fortran-transcription evaluation (the tests' reference path).
Prescribed rows: gates → k_ex = Ars_L1k(γ_row) → kIIR1Ltd·[educt] → ÷[O3]
on the div_o3 rows — the POST-STRIP row constant, the same quantity the γ
path yields.  Keeper rows (fix ④): the BARE kII with the ÷[O3] applied —
KPP's RCONST exactly (gckpp_Rates :452-457; the educt mass action rides
the equation, NOT the constant) — the Julia tests pin both against their
Fortran references."""
function geos_chem_het_k(kin::GEOS_Chem_KMT, sc::HetScenario, c)
    if kin.state_educt
        kin.div_o3 || return _state_kii(kin, sc, c)
        o3 = get(c, "O3", 0.0)
        o3 <= 1.0e10 && return 0.0   # the gate zeroes before any divide (no 0/0)
        return _state_kii(kin, sc, c) / o3
    end
    cE = get(sc.educt_conc, kin.educt, 0.0)
    cE <= 0.1 && return 0.0
    o3 = get(c, "O3", 0.0)
    kin.div_o3 && o3 <= 1.0e10 && return 0.0
    area, radius = _surface(sc, kin.surface)
    k_ex = ars_l1k(sc, area, radius, kin.gamma, sqrt(kin.mw))
    k = kiir1_ltd(get(c, kin.mw_species, 0.0), cE, k_ex) * cE
    kin.div_o3 && (k = k / o3)
    return k
end
