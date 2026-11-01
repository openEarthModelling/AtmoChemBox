
# ═════════════════════════════════════════════════════════════════════════════
# GeosKMT — the gc-het-sulfate-seasalt family (6 rows, K_MT(1..6))
# ═════════════════════════════════════════════════════════════════════════════

"""
    GeosKMT(function_name, index, mw_species, mw, surface, gamma, educt, div_o3)

The `gc-het-sulfate-seasalt` kinetics law — SO2/HCl/HNO3 uptake on alkaline
sea salt (fullchem_SulfurAqChem, hand-authored K_MT_TABLE in
parsers/rate_registry/het_k_mt.py).  Same RHS shape as GeosHetUptake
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
"""
struct GeosKMT <: AbstractKinetics
    function_name::String
    index::Int                 # K_MT(1..6) — diagnostics parity
    mw_species::String         # SO2 / HCl / HNO3 (the limiting gas)
    mw::Float64
    surface::Int               # bin index: SSA = 11 (SALAAL), SSC = 12 (SALCAL)
    gamma::Float64             # the row's uptake coefficient (per-ROW constant)
    educt::String              # SALAAL / SALCAL — HetScenario.educt_conc key
    div_o3::Bool               # SO2+O3 rows: RHS folds k_{j}_o3inv = 1/[O3]
end

ChemMechSim.needs_T(::GeosKMT) = true

"""The refresh tick's γ_eff (design §4.1) — see the GeosKMT docstring."""
function _kmt_gamma(kin::GeosKMT, sc::HetScenario, c)
    cE = get(sc.educt_conc, kin.educt, 0.0)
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

function ChemMechSim.symbolic_rate(kin::GeosKMT, rx::ReactionData,
                                   ctx::ChemMechSim.RateCtx)
    ctx.T === nothing && error(
        "symbolic_rate(GeosKMT): the resistor needs the T parameter, but ",
        "the box has none (", kin.function_name, ")")
    want = kin.div_o3 ? 2 : 1
    ctx.order == want || error(
        "symbolic_rate(GeosKMT): K_MT order is ", want, " after the option-B ",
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

function _row_plan(kin::GeosKMT, j::Int)
    out = Pair{Symbol,Any}[]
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

"""Direct Fortran-transcription evaluation (the tests' reference path):
gates → k_ex = Ars_L1k(area, radius, γ_row, srMw) → kIIR1Ltd·[educt] →
÷[O3] on the div_o3 rows.  Returns the POST-STRIP row constant, the same
quantity the γ path yields — the Julia test pins their agreement."""
function geos_het_k(kin::GeosKMT, sc::HetScenario, c)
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
