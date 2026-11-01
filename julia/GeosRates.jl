# GeosRates.jl — GEOS-Chem fullchem gas-phase rate-law family for ChemMechSim,
# as a STANDALONE extension module (the WrfRates.jl pattern: no ChemMechSim
# source file is modified). Lives in the kpp-cantera-converter_geoschem
# repository; loads into any unmodified ChemMechSim via
#
#     include("GeosRates.jl"); using .GeosRates
#     mech = load_mechanism("../mechanisms/geoschem_14.5.0/geoschem_fullchem_tuvx.yaml";
#                           rate_type_handlers = geos_rate_handlers())
#
# == Module dependency choice ==============================================
# geoschem_fullchem_tuvx.yaml mixes the six gc-* custom-rate rows with 177
# wrf-photolysis rows and 1 native three-body row (O + O2 + M => O3 + M; the
# 2026-10-29 chemmechsim-dialect re-freeze keeps catalyst rows verbatim, so
# the 110 converted three-body rows of the old freeze are plain arrhenius
# now), whose handlers (WrfPhotolysis + the three-body/falloff parser
# overrides) live in WrfRates.jl.
# Rather than making every caller include two modules in the right order, this
# module HOSTS WrfRates internally (include + using, exactly what wrf_box.jl
# does) and geos_rate_handlers() returns merge(wrf_rate_handlers(), gc_dict):
# callers pass ONE handler table. The hosted WrfRates surface is re-exported
# (WrfPhotolysis, wrf_rate_handlers, ...) so stage-3 drivers can identify
# photolysis reactions as `rx.kinetics isa GeosRates.WrfPhotolysis`.
# Consequence: do NOT also include WrfRates.jl separately in the same session —
# it would mint a second, distinct WrfRates module (and re-apply its documented
# _parse_terms method replacement).
#
# == Expected handler census (frozen YAML, geoschem_fullchem_tuvx.yaml) =====
#   gc-troe-branch    95   (54 branch: GC_NIT 21 + GC_ALK 21 + GC_RO2NO_A2 6
#                           + GC_RO2NO_B2 6; 41 plain: GCJPLPR_aa 1 + _aba 7
#                           + _abab 24 + _abcabc 3 + GC_PAN_abab 2 + GC_PAN_acac 4)
#   gc-jpl            13   (9 eq GCJPLEQ_acabab + 4 ac GCJPLAC_ababac)
#   gc-rational-M     14   (12 GC_EPO_a + 1 GC_GLYXNO3_ac + 1 GC_DMSOH_acac)
#   gc-arr-mobius     10   (4 GC_ISO1/2 + 2 GC_TBRANCH_1 + 2 GC_GLYCOH + 2 GC_HACOH)
#   gc-ho2ho2          1   (GC_HO2HO2_acac)
#   gc-tunneling-plus  2   (TUNPLUS_abcde)
#   plus 177 wrf-photolysis (hosted), 652 native arrhenius, 1 three-body.
#
# == Units / conventions (kpp_cantera_converter/parsers/rate_registry/CLAUDE.md,
#    the binding schema contract) ===========================================
#   * YAML units block: {length: cm, time: s, quantity: molec,
#     activation-energy: K}. KPP parameters are CGS (cm, molec, s) with Ea in
#     Kelvin (GEOS-Chem R = 1 — never double-convert; θ is materialized in K
#     and exp(-θ/T) closes over T in K).
#   * The bath [M] is the runtime total number density, taken as
#     ChemMechSim._meff(ctx, Dict()) (sum over all species, α = 1) — no
#     explicit M in any gc-* equation.
#   * Every A-factor is converted at load time via convert_afactor with its own
#     physical order (NOT necessarily the reaction order — the branch-mode Troe
#     cores and the eq-mode association run at fixed orders; see per-struct
#     docs). The per-order CGS→SI factor is X^(order-1) with X = 6.02214076e17
#     (N_A/1e6); conc (molec/cm³ → mol/m³) is factor X^-1 = convert_afactor at
#     order 0.
#   * `scale` (all classes, default 1.0) multiplies the FINAL k — the KPP
#     trailing-scalar hoist (e.g. GC_PAN_abab(...)*0.67d0 rows).
#   * Negative intermediate values are evaluated AS-IS where intended (branch
#     numerators can go negative; `clamp: max0` / `clamp-num` apply max(·,0) /
#     min(·,1) only where the row says so). A `negative-A` flag on a row is
#     metadata only — the formula is exact already.
#   * Troe broadening uses the row's explicit N (Fortran fexp exponent); the
#     classic 0.75-1.27·log10(Fc) substitution is NEVER re-derived (GC_PAN rows
#     carry N = 1.4140560065060288 pre-expanded by the extractor).
#   * Numeric counterparts `geos_k(...)` are the single-definition formulas for
#     stage-3 golden tests (canonical m-mol-s units, same structs the YAML
#     handlers build).
#
# Fortran ground truth: origin_mechanisms/geoschem_14.5.0/fullchem_RateLawFuncs.F90
# (GC_ISO*, GC_EPO_a, GC_PAN_*, GC_NIT/GC_ALK, GC_HO2HO2_acac, GC_TBRANCH_1,
# GC_DMSOH_acac, GC_GLYXNO3_ac, GC_GLYCOH_*, GC_HACOH_*, GC_RO2NO_A2/B2_aca,
# GCJPLEQ_acabab, GCJPLPR_aa/aba/abab/abcabc, GCJPLAC_ababac, TUNPLUS_abcde).

module GeosRates

using DynamicQuantities: @u_str
import ChemMechSim
using ChemMechSim: AbstractKinetics, SpeciesID, ReactionData, convert_afactor

# Host the WRF family: wrf-photolysis rows + the default-efficiency-aware
# three-body/falloff parser overrides this mechanism also needs. (See the
# module-dependency note in the header — one include, one handler table.)
include(joinpath(@__DIR__, "WrfRates.jl"))
using .WrfRates
import .WrfRates: WrfPhotolysis, WrfArrLimit, wrf_rate_handlers, wrf_k

export GcTroeBranch, GcJpl, GcRationalM, GcArrMobius, GcHo2ho2, GcTunnelingPlus,
       geos_rate_handlers, geos_k
# Re-export the hosted WRF surface so callers never need a second include.
export WrfPhotolysis, WrfArrLimit, wrf_rate_handlers, wrf_k

# log10(Pr) guard: identical role to WrfRates._WRF_PR_FLOOR — Pr is a positive
# ratio by construction; the floor keeps the broadening factor smooth (F ≈ Fc)
# if a solver overshoot ever drives a trace concentration negative.
const _GC_PR_FLOOR = 1.0e-30

# —— canonical Arrhenius limit (T_ref-normalized, Ea in Kelvin) —————————————

"`GcArrLimit(A, b, Ea, Tref)`: k(T) = A·(T/Tref)^b·exp(−Ea/T); A already in
canonical m-mol-s units for its physical order, Ea in Kelvin (KPP R = 1)."
struct GcArrLimit
    A::Float64
    b::Float64
    Ea::Float64
    Tref::Float64
end

(k::GcArrLimit)(T::Real) = k.A * (T / k.Tref)^k.b * exp(-k.Ea / T)

"Symbolic A·(T/Tref)^b·exp(−θ/T); `ord` is the limit's OWN physical order
(not necessarily ctx.order — see the per-class docs). Param names mirror
WrfRates' `k_{j}{tag}_A/_theta` convention, plus an explicit Tref param."
function _gc_limit_sym(ctx, tag::String, lim::GcArrLimit, ord::Real)
    A    = ChemMechSim.rate_param(Symbol("k_", ctx.j, tag, "_A"), lim.A,
                                  ChemMechSim._k_unit(ord, 0.0))
    θ    = ChemMechSim.rate_param(Symbol("k_", ctx.j, tag, "_theta"), lim.Ea, u"K")
    Tref = ChemMechSim.rate_param(Symbol("k_", ctx.j, tag, "_Tref"), lim.Tref, u"K")
    return A * (ctx.T / Tref)^lim.b * exp(-θ / ctx.T)
end

"Shared Troe1 core (contract formula): high·Pr/(1+Pr)·Fc^(1/(1+(log10(Pr)/N)²)).
 Generic over Float64 (geos_k) and symbolic Nums (symbolic_rate)."
_gc_troe1(high, Pr, Fc::Float64, N::Float64) =
    high * (Pr / (1 + Pr)) * Fc^(1 / (1 + (log10(Pr) / N)^2))

# —— rate-law structs ————————————————————————————————————————————————————————

"""
    GcTroeBranch(mode, low, high, Fc, N, scale, branch, D, arr_A, arr_c, arr_x0, arr_y0, clamp_max0)

`gc-troe-branch` — the shared Troe1 core plus (branch mode) a k_arr·S/(K+D)
chemical-branch selector. Fortran: GCJPLPR_aa/aba/abab/abcabc, GC_PAN_abab/acac
(plain), GC_NIT, GC_ALK, GC_RO2NO_A2/B2_aca (branch).

* plain mode: k = Troe1(low, high, Fc, N), Pr = low(T)·[M]/high(T).
  Dimensional roles: low is one order ABOVE the reaction (low·[M] has the
  reaction order — true for the order-2 association rows AND the order-1
  abcabc/PAN_abab decomposition rows), high is AT the reaction order.
* branch mode (reactant order 2, asserted): the K/D core runs in the s⁻¹ family
  — low·[M] → s⁻¹ (low converted AT order 2), high and D are s⁻¹ constants
  (order-1 conversion, numerically identity), k_arr = arr_A·(arr_x0 −
  T·arr_y0)·exp(arr_c/T) carries the order-2 unit. S = K if branch = "K" else D;
  k = k_arr·S/(K + D); clamp_max0 applies max(k, 0) (GC_NIT/GC_ALK rows).

Branch fields (branch, D, arr_*, clamp_max0) are unused in plain mode.
"""
struct GcTroeBranch <: AbstractKinetics
    mode::String            # "plain" | "branch"
    low::GcArrLimit
    high::GcArrLimit
    Fc::Float64
    N::Float64
    scale::Float64
    branch::String          # "K" | "D" ("" in plain mode)
    D::Float64              # s⁻¹-family constant (branch mode)
    arr_A::Float64          # order-2 (branch mode)
    arr_c::Float64          # K, enters exp(+arr_c/T)
    arr_x0::Float64
    arr_y0::Float64
    clamp_max0::Bool
end

"""
    GcJpl(mode, low, high, Fc, N, back_A, back_c, act_A, act_c, scale)

`gc-jpl` — Troe1 core with an equilibrium or activation modifier. Fortran:
GCJPLEQ_acabab (eq), GCJPLAC_ababac (ac).

Both modes run their Troe1 over the ASSOCIATION channel at fixed physical
orders: low order 3 (cm⁶ molec⁻² s⁻¹), high order 2 (cm³ molec⁻¹ s⁻¹) — for the
eq rows the written reaction is order 1 (a decomposition), hence low at
ctx.order+2 / high at ctx.order+1; for the ac rows it is order 2 (low at
ctx.order+1, high at ctx.order).

* eq: k = Troe1/(back_A·exp(back_c/T)) — forward association divided by the
  backward rate. back_A is the equilibrium-constant family conc⁻¹ (cm³/molec →
  m³/mol, factor X = convert_afactor order 2), so k closes at s⁻¹.
* ac: k = act_A·exp(act_c/T)·(1 − Troe1/high(T)) — activation path competing
  with the termolecular association; act at the reaction order.
"""
struct GcJpl <: AbstractKinetics
    mode::String            # "eq" | "ac"
    low::GcArrLimit
    high::GcArrLimit
    Fc::Float64
    N::Float64
    back_A::Float64         # eq mode: conc⁻¹ (SI)
    back_c::Float64         # eq mode: K, enters exp(+back_c/T)
    act_A::Float64          # ac mode: order-2 (SI)
    act_c::Float64          # ac mode: K, enters exp(+act_c/T)
    scale::Float64
end

"""
    GcRationalM(family, num0, num0c, num1, num1c, den0, den0d, den1, den1d, scale)

`gc-rational-M` — k = (Σ num0·exp(num0c/T) + [M]·Σ num1·exp(num1c/T)) /
(Σ den0·exp(den0d/T) + [M]·Σ den1·exp(den1d/T)), empty slots omitted. Fortran:
GC_EPO_a, GC_GLYXNO3_ac, GC_DMSOH_acac. Each slot list holds up to 2 parallel
(coeff, exponent) terms (DMSOH's 2-term den0 is the only 2-term slot used).

Every family's slots live in DIFFERENT dimensional families, so the per-slot
CGS→SI conversion is family-pinned (reactant order 2, asserted):

  family          | num0      | num1      | den0        | den1
  ----------------|-----------|-----------|-------------|----------
  GC_EPO_a        | rate ord2 | rate ord3 | dimensionless | conc⁻¹
  GC_GLYXNO3_ac   | rate ord1 | rate ord2 | conc        | dimensionless
  GC_DMSOH_acac   | rate ord3 | rate ord3 | dimensionless | dimensionless

E.g. GLYXNO3's den0 = 3.5e18 is a CONCENTRATION (molec/cm³ → mol/m³, factor
X⁻¹ = convert_afactor order 0) while its den1 = 0.419 is dimensionless; EPO's
den1 = 4.77e-21 is conc⁻¹ (factor X) against a dimensionless den0 = 1. The
handler dispatches on `family`; an unknown family is a loud error (a new family
needs a new slot table, not a silent default).
"""
struct GcRationalM <: AbstractKinetics
    family::String
    num0::Vector{Float64};  num0c::Vector{Float64}
    num1::Vector{Float64};  num1c::Vector{Float64}
    den0::Vector{Float64};  den0d::Vector{Float64}
    den1::Vector{Float64};  den1d::Vector{Float64}
    scale::Float64
end

"""
    GcArrMobius(A, c, u0, u1, v0, v1, X_A, X_gamma, X_delta, X_eps, clamp_num, branch, scale)

`gc-arr-mobius` — k = A·exp(c/T)·clamp_num((u0 + u1·X)/(v0 + v1·X)) with the
Möbius "X" factor X = X_A·exp(X_gamma·T + X_delta/T + X_eps/T³). Fortran:
GC_ISO1/GC_ISO2 (X-eps = 1e8 tunneling term; X = (d0/f0)·exp((e0−g0)/T)·exp(1e8/T³),
channels via u0/u1), GC_TBRANCH_1_acac (k = a0·exp(c0/T)/(1 + k1) with k1 the
VERBATIM Fortran k1 = a1·exp(c1/T): u0 = v0 = v1 = 1, u1 = 0 — the denominator
is 1 + X, never 1 + a1·X), GC_GLYCOH_A/B_a and GC_HACOH_A/B_ac
(X = C·exp(−T/Θ); A channels clamp-num = max0 on the numerator, B channels
min1 = the Fortran 1 − max(1 − X, 0)).

X is dimensionless and kept in FILE units (CGS-as-written — TBRANCH's k1 is an
order-2 CGS constant competing against a literal 1.0, so converting it would
corrupt the ratio); only A is converted (order 2). `branch` is channel metadata
("1"/"2"/"A"/"B"), `clamp_num` ∈ "" | "max0" | "min1".
"""
struct GcArrMobius <: AbstractKinetics
    A::Float64
    c::Float64              # K, enters exp(+c/T)
    u0::Float64; u1::Float64
    v0::Float64; v1::Float64
    X_A::Float64            # dimensionless, file units
    X_gamma::Float64        # K⁻¹
    X_delta::Float64        # K
    X_eps::Float64          # K³
    clamp_num::String       # "" | "max0" | "min1"
    branch::String          # channel metadata
    scale::Float64
end

"""
    GcHo2ho2(a0, c0, a1, c1, w_A, w_c, h2o, scale)

`gc-ho2ho2` — GC_HO2HO2_acac (frozen schema, the one 2 HO2 ⇒ H2O2 + O2 row):
k = (a0·exp(c0/T) + a1·exp(c1/T)·[M]) · (1 + w_A·exp(w_c/T)·[H2O]).
The water enhancement constants are hardcoded in the Fortran body (not YAML
keys): w_c = 2200 K and w_A = 1.4e-21 cm³/molec → m³/mol (conc⁻¹, factor X =
convert_afactor order 2), folded at load. [H2O] is read from the gas state
(mole-fraction × number density at runtime) — no explicit H2O reactant. a0 at
order 2, a1 at order 3 (the [M] limb).
"""
struct GcHo2ho2 <: AbstractKinetics
    a0::Float64; c0::Float64
    a1::Float64; c1::Float64
    w_A::Float64            # conc⁻¹ (SI)
    w_c::Float64            # K (2200)
    h2o::SpeciesID
    scale::Float64
end

"""
    GcTunnelingPlus(a0, b0, c0, d0, e0, scale)

`gc-tunneling-plus` — TUNPLUS_abcde (frozen schema, the two HPALD 1,5-H-shift
rows): k = max(a0·(d0 + T·e0)·exp(b0/T)·exp(c0/T³), 0). Unimolecular (order 1,
asserted): every parameter is numerically identical in CGS and SI (the s⁻¹
conversion factor is 1), so all fields stay raw.
"""
struct GcTunnelingPlus <: AbstractKinetics
    a0::Float64             # s⁻¹
    b0::Float64             # K, enters exp(b0/T) (negative on both rows)
    c0::Float64             # K³, the 1e8 tunneling term
    d0::Float64             # dimensionless
    e0::Float64             # K⁻¹
    scale::Float64
end

# —— needs_T (all six are T-dependent; declared explicitly like WrfRates) ————

ChemMechSim.needs_T(::Union{GcTroeBranch,GcJpl,GcRationalM,GcArrMobius,GcHo2ho2,
                            GcTunnelingPlus}) = true

# —— numeric evaluation (canonical SI; single-definition formulas for tests) —

"Numeric k(T, M) [m³/mol/s or s⁻¹ per the row's order]; M in mol/m³."
function geos_k(kin::GcTroeBranch, T::Real, M::Real)
    if kin.mode == "plain"
        Pr = max(kin.low(T) * M / kin.high(T), _GC_PR_FLOOR)
        k  = _gc_troe1(kin.high(T), Pr, kin.Fc, kin.N)
    else
        Pr = max(kin.low(T) * M / kin.high(T), _GC_PR_FLOOR)   # low·[M] → s⁻¹ family
        K  = _gc_troe1(kin.high(T), Pr, kin.Fc, kin.N)
        S  = kin.branch == "K" ? K : kin.D
        k_arr = kin.arr_A * (kin.arr_x0 - T * kin.arr_y0) * exp(kin.arr_c / T)
        k  = k_arr * S / (K + kin.D)
        kin.clamp_max0 && (k = max(k, 0.0))
    end
    return kin.scale * k
end

function geos_k(kin::GcJpl, T::Real, M::Real)
    Pr    = max(kin.low(T) * M / kin.high(T), _GC_PR_FLOOR)
    assoc = _gc_troe1(kin.high(T), Pr, kin.Fc, kin.N)
    if kin.mode == "eq"
        return kin.scale * assoc / (kin.back_A * exp(kin.back_c / T))
    else
        return kin.scale * kin.act_A * exp(kin.act_c / T) * (1 - assoc / kin.high(T))
    end
end

function geos_k(kin::GcRationalM, T::Real, M::Real)
    s(v, e, hasM) = begin
        acc = 0.0
        for i in eachindex(v)
            acc += v[i] * exp(e[i] / T)
        end
        hasM ? acc * M : acc
    end
    num = s(kin.num0, kin.num0c, false) + s(kin.num1, kin.num1c, true)
    den = s(kin.den0, kin.den0d, false) + s(kin.den1, kin.den1d, true)
    return kin.scale * num / den
end

function geos_k(kin::GcArrMobius, T::Real)
    X   = kin.X_A * exp(kin.X_gamma * T + kin.X_delta / T + kin.X_eps / T^3)
    num = kin.u0 + kin.u1 * X
    kin.clamp_num == "max0" && (num = max(num, 0.0))
    kin.clamp_num == "min1" && (num = min(num, 1.0))
    return kin.scale * kin.A * exp(kin.c / T) * num / (kin.v0 + kin.v1 * X)
end

"`c` maps SpeciesID → concentration [mol/m³] (supplies [H2O])."
function geos_k(kin::GcHo2ho2, T::Real; M::Real, c::AbstractDict)
    base = kin.a0 * exp(kin.c0 / T) + kin.a1 * exp(kin.c1 / T) * M
    return kin.scale * base * (1 + kin.w_A * exp(kin.w_c / T) * c[kin.h2o])
end

geos_k(kin::GcTunnelingPlus, T::Real) =
    kin.scale * max(kin.a0 * (kin.d0 + T * kin.e0) * exp(kin.b0 / T) * exp(kin.c0 / T^3), 0.0)

# —— symbolic lowering (extensions of ChemMechSim.symbolic_rate) ————————————

function ChemMechSim.symbolic_rate(kin::GcTroeBranch, rx::ReactionData, ctx::ChemMechSim.RateCtx)
    ctx.T === nothing && error("symbolic_rate(GcTroeBranch): T-dependent but no T parameter.")
    M = ChemMechSim._meff(ctx, Dict{SpeciesID,Float64}())
    if kin.mode == "plain"
        lowU  = _gc_limit_sym(ctx, "_low",  kin.low,  ctx.order + 1)
        highU = _gc_limit_sym(ctx, "_high", kin.high, ctx.order)
        Pr = max(lowU * M / highU, _GC_PR_FLOOR)
        k  = _gc_troe1(highU, Pr, kin.Fc, kin.N)
    else
        ctx.order == 2 || error("symbolic_rate(GcTroeBranch branch): the s⁻¹-family ",
                                "K/D core is pinned to reactant order 2; got ", ctx.order)
        lowU  = _gc_limit_sym(ctx, "_low",  kin.low,  ctx.order)        # ×[M] → s⁻¹
        highU = _gc_limit_sym(ctx, "_high", kin.high, ctx.order - 1)   # s⁻¹ family
        Pr = max(lowU * M / highU, _GC_PR_FLOOR)
        K  = _gc_troe1(highU, Pr, kin.Fc, kin.N)
        A   = ChemMechSim.rate_param(Symbol("k_", ctx.j, "_arr_A"), kin.arr_A,
                                     ChemMechSim._k_unit(ctx.order, 0.0))
        θ   = ChemMechSim.rate_param(Symbol("k_", ctx.j, "_arr_theta"), -kin.arr_c, u"K")
        y0  = ChemMechSim.rate_param(Symbol("k_", ctx.j, "_arr_y0"), kin.arr_y0, u"K^-1")
        karr = A * (kin.arr_x0 - ctx.T * y0) * exp(-θ / ctx.T)
        S = kin.branch == "K" ? K : kin.D
        k = karr * S / (K + kin.D)
        kin.clamp_max0 && (k = max(k, 0.0))
    end
    return kin.scale * k * ChemMechSim._mass_action(rx.reactants, ctx.cvar)
end

function ChemMechSim.symbolic_rate(kin::GcJpl, rx::ReactionData, ctx::ChemMechSim.RateCtx)
    ctx.T === nothing && error("symbolic_rate(GcJpl): T-dependent but no T parameter.")
    # Association-channel core at fixed physical orders 3/2 (per-class doc).
    lowU  = _gc_limit_sym(ctx, "_low",  kin.low,  3)
    highU = _gc_limit_sym(ctx, "_high", kin.high, 2)
    M  = ChemMechSim._meff(ctx, Dict{SpeciesID,Float64}())
    Pr = max(lowU * M / highU, _GC_PR_FLOOR)
    assoc = _gc_troe1(highU, Pr, kin.Fc, kin.N)
    if kin.mode == "eq"
        ctx.order == 1 || error("symbolic_rate(GcJpl eq): decomposition rows are order 1; got ",
                                ctx.order)
        backA = ChemMechSim.rate_param(Symbol("k_", ctx.j, "_back_A"), kin.back_A,
                                       1 / ChemMechSim.ChemUnits.conc)   # K_eq family: conc⁻¹
        θb    = ChemMechSim.rate_param(Symbol("k_", ctx.j, "_back_theta"), -kin.back_c, u"K")
        k = assoc / (backA * exp(-θb / ctx.T))
    else
        ctx.order == 2 || error("symbolic_rate(GcJpl ac): activation rows are order 2; got ",
                                ctx.order)
        actA = ChemMechSim.rate_param(Symbol("k_", ctx.j, "_act_A"), kin.act_A,
                                      ChemMechSim._k_unit(2, 0.0))
        θa   = ChemMechSim.rate_param(Symbol("k_", ctx.j, "_act_theta"), -kin.act_c, u"K")
        k = actA * exp(-θa / ctx.T) * (1 - assoc / highU)
    end
    return kin.scale * k * ChemMechSim._mass_action(rx.reactants, ctx.cvar)
end

# gc-rational-M slot roles: per-family dimensional table (struct docstring).
const _GC_RAT_ROLES = Dict{String,NTuple{4,Symbol}}(
    "GC_EPO_a"      => (:rate2,  :rate3, :plain, :conc_inv),
    "GC_GLYXNO3_ac" => (:rate1,  :rate2, :conc,  :plain),
    "GC_DMSOH_acac" => (:rate3,  :rate3, :plain, :plain),
)

"Param unit for a gc-rational-M slot role."
_gc_role_unit(::Val{:rate1})    = ChemMechSim._k_unit(1, 0.0)
_gc_role_unit(::Val{:rate2})    = ChemMechSim._k_unit(2, 0.0)
_gc_role_unit(::Val{:rate3})    = ChemMechSim._k_unit(3, 0.0)
_gc_role_unit(::Val{:conc})     = ChemMechSim.ChemUnits.conc
_gc_role_unit(::Val{:conc_inv}) = 1 / ChemMechSim.ChemUnits.conc

"Load-time CGS→SI value conversion for a slot role (struct docstring table)."
_gc_role_convert(v::Float64, ctx, ::Val{:rate1})    = convert_afactor(v, ctx, 1)
_gc_role_convert(v::Float64, ctx, ::Val{:rate2})    = convert_afactor(v, ctx, 2)
_gc_role_convert(v::Float64, ctx, ::Val{:rate3})    = convert_afactor(v, ctx, 3)
# order-0 factor is exactly molec/cm³ → mol/m³ (X⁻¹); order-2 factor is conc⁻¹ (X).
_gc_role_convert(v::Float64, ctx, ::Val{:conc})     = convert_afactor(v, ctx, 0)
_gc_role_convert(v::Float64, ctx, ::Val{:conc_inv}) = convert_afactor(v, ctx, 2)
_gc_role_convert(v::Float64, ctx, ::Val{:plain})    = v

"Symbolic Σ coeff_i·exp(exp_i/T) (+ nothing else); role picks param-vs-plain."
function _gc_slot_sum(ctx, tag::String, coeffs::Vector{Float64}, exps::Vector{Float64}, role::Symbol)
    length(coeffs) == length(exps) ||
        error("geos_rates: slot ", tag, " has ", length(coeffs), " coefficients but ",
              length(exps), " exponents")
    isempty(coeffs) && return 0.0
    s = 0.0
    for i in eachindex(coeffs)
        θ = ChemMechSim.rate_param(Symbol("k_", ctx.j, tag, "_", i, "_th"), -exps[i], u"K")
        term = exp(-θ / ctx.T)
        if role === :plain
            s += coeffs[i] * term
        else
            p = ChemMechSim.rate_param(Symbol("k_", ctx.j, tag, "_", i, "_A"), coeffs[i],
                                       _gc_role_unit(Val(role)))
            s += p * term
        end
    end
    return s
end

function ChemMechSim.symbolic_rate(kin::GcRationalM, rx::ReactionData, ctx::ChemMechSim.RateCtx)
    ctx.T === nothing && error("symbolic_rate(GcRationalM): T-dependent but no T parameter.")
    ctx.order == 2 || error("symbolic_rate(GcRationalM): slot orders are family-pinned to ",
                            "reactant order 2; got ", ctx.order)
    roles = get(_GC_RAT_ROLES, kin.family, nothing)
    roles === nothing && error("symbolic_rate(GcRationalM): unknown family \"", kin.family,
                               "\" — add its slot table before use")
    M = ChemMechSim._meff(ctx, Dict{SpeciesID,Float64}())
    num = _gc_slot_sum(ctx, "_n0", kin.num0, kin.num0c, roles[1]) +
          M * _gc_slot_sum(ctx, "_n1", kin.num1, kin.num1c, roles[2])
    den = _gc_slot_sum(ctx, "_d0", kin.den0, kin.den0d, roles[3]) +
          M * _gc_slot_sum(ctx, "_d1", kin.den1, kin.den1d, roles[4])
    return kin.scale * (num / den) * ChemMechSim._mass_action(rx.reactants, ctx.cvar)
end

function ChemMechSim.symbolic_rate(kin::GcArrMobius, rx::ReactionData, ctx::ChemMechSim.RateCtx)
    ctx.T === nothing && error("symbolic_rate(GcArrMobius): T-dependent but no T parameter.")
    ctx.order == 2 || error("symbolic_rate(GcArrMobius): pinned to reactant order 2; got ",
                            ctx.order)
    A  = ChemMechSim.rate_param(Symbol("k_", ctx.j, "_A"), kin.A, ChemMechSim._k_unit(2, 0.0))
    θc = ChemMechSim.rate_param(Symbol("k_", ctx.j, "_theta"), -kin.c, u"K")
    g  = ChemMechSim.rate_param(Symbol("k_", ctx.j, "_Xgamma"), kin.X_gamma, u"K^-1")
    d  = ChemMechSim.rate_param(Symbol("k_", ctx.j, "_Xdelta"), kin.X_delta, u"K")
    e3 = ChemMechSim.rate_param(Symbol("k_", ctx.j, "_Xeps"), kin.X_eps, u"K^3")
    X   = kin.X_A * exp(g * ctx.T + d / ctx.T + e3 / ctx.T^3)   # dimensionless, file units
    num = kin.u0 + kin.u1 * X
    kin.clamp_num == "max0" && (num = max(num, 0.0))
    kin.clamp_num == "min1" && (num = min(num, 1.0))
    return kin.scale * A * exp(-θc / ctx.T) * (num / (kin.v0 + kin.v1 * X)) *
           ChemMechSim._mass_action(rx.reactants, ctx.cvar)
end

function ChemMechSim.symbolic_rate(kin::GcHo2ho2, rx::ReactionData, ctx::ChemMechSim.RateCtx)
    ctx.T === nothing && error("symbolic_rate(GcHo2ho2): T-dependent but no T parameter.")
    ctx.order == 2 || error("symbolic_rate(GcHo2ho2): pinned to reactant order 2; got ",
                            ctx.order)
    a0 = ChemMechSim.rate_param(Symbol("k_", ctx.j, "_a0_A"), kin.a0, ChemMechSim._k_unit(2, 0.0))
    θ0 = ChemMechSim.rate_param(Symbol("k_", ctx.j, "_a0_theta"), -kin.c0, u"K")
    a1 = ChemMechSim.rate_param(Symbol("k_", ctx.j, "_a1_A"), kin.a1, ChemMechSim._k_unit(3, 0.0))
    θ1 = ChemMechSim.rate_param(Symbol("k_", ctx.j, "_a1_theta"), -kin.c1, u"K")
    w  = ChemMechSim.rate_param(Symbol("k_", ctx.j, "_w_A"), kin.w_A,
                                1 / ChemMechSim.ChemUnits.conc)  # conc⁻¹: the 1.4e-21 water factor
    θw = ChemMechSim.rate_param(Symbol("k_", ctx.j, "_w_theta"), -kin.w_c, u"K")
    M  = ChemMechSim._meff(ctx, Dict{SpeciesID,Float64}())
    base = a0 * exp(-θ0 / ctx.T) + a1 * exp(-θ1 / ctx.T) * M
    return kin.scale * base * (1 + w * exp(-θw / ctx.T) * ctx.cvar[kin.h2o]) *
           ChemMechSim._mass_action(rx.reactants, ctx.cvar)
end

function ChemMechSim.symbolic_rate(kin::GcTunnelingPlus, rx::ReactionData, ctx::ChemMechSim.RateCtx)
    ctx.T === nothing && error("symbolic_rate(GcTunnelingPlus): T-dependent but no T parameter.")
    ctx.order == 1 || error("symbolic_rate(GcTunnelingPlus): unimolecular rows are order 1; got ",
                            ctx.order)
    a0 = ChemMechSim.rate_param(Symbol("k_", ctx.j, "_A"), kin.a0, ChemMechSim._k_unit(1, 0.0))
    θb = ChemMechSim.rate_param(Symbol("k_", ctx.j, "_theta"), -kin.b0, u"K")
    θ3 = ChemMechSim.rate_param(Symbol("k_", ctx.j, "_theta3"), -kin.c0, u"K^3")
    e0 = ChemMechSim.rate_param(Symbol("k_", ctx.j, "_e0"), kin.e0, u"K^-1")
    kraw = a0 * (kin.d0 + ctx.T * e0) * exp(-θb / ctx.T) * exp(-θ3 / ctx.T^3)
    return kin.scale * max(kraw, 0.0) * ChemMechSim._mass_action(rx.reactants, ctx.cvar)
end

# —— YAML handlers ——————————————————————————————————————————————————————————

# Keys every gc-* row may carry that are NOT rate parameters: the loader reads
# equation/duplicate itself; order/note/negative-A are emitted metadata. `scale`
# is a contract key (all classes) read below.
const _GC_CONTAINER_KEYS = ["equation", "order", "type", "duplicate", "note", "scale",
                            "negative-A"]

# Per-class parameter allowlists (keys beyond _GC_CONTAINER_KEYS; anything else
# on a row is a loud error, so a schema drift cannot load silently).
const _TROE_KEYS = ["mode", "family", "low-A", "low-b", "low-Ea", "low-Tref",
                    "high-A", "high-b", "high-Ea", "high-Tref", "Fc", "N",
                    "branch", "D", "arr-A", "arr-c", "arr-x0", "arr-y0", "clamp"]
const _JPL_KEYS  = ["mode", "family", "low-A", "low-b", "low-Ea", "low-Tref",
                    "high-A", "high-b", "high-Ea", "high-Tref", "Fc", "N",
                    "back-A", "back-c", "act-A", "act-c"]
const _RAT_KEYS  = ["family", "num0", "num0c", "num1", "num1c", "den0", "den0d",
                    "den1", "den1d"]
const _MOB_KEYS  = ["family", "A", "c", "u0", "u1", "v0", "v1",
                    "X-A", "X-gamma", "X-delta", "X-eps", "branch", "clamp-num"]

"Loud unknown-key guard: a row carrying anything outside keys ∪ allowed errors."
function _gc_keys(rxn, allowed::Vector{String})
    bad = sort!(setdiff!(String.(collect(keys(rxn))), union(_GC_CONTAINER_KEYS, allowed)))
    isempty(bad) || error("geos_rates: \"$(rxn["equation"])\" (type $(rxn["type"])) carries ",
                          "unknown key(s): ", join(bad, ", "))
end

_gc_req(rxn, key) = begin
    haskey(rxn, key) || error("geos_rates: \"$(rxn["equation"])\" (type $(rxn["type"])) is ",
                              "missing required key \"", key, "\"")
    return rxn[key]
end
_gc_f(rxn, key)        = Float64(_gc_req(rxn, key))
_gc_fopt(rxn, key, dflt) = haskey(rxn, key) ? Float64(rxn[key]) : Float64(dflt)
# `branch` is emitted as a plain string for GLYCOH/HACOH ("A"/"B") but as a
# ScientificFloat-formatted scalar for the ISO channels (1.0000e+00/2.0000e+00,
# which YAML.jl parses as Float64) — coerce either way; metadata only.
_gc_sopt(rxn, key, dflt) = haskey(rxn, key) ? string(rxn[key]) : String(dflt)

"String-validate an enum-ish optional key against its allowed values."
function _gc_enum(rxn, key, allowed::Vector{String})
    v = _gc_sopt(rxn, key, "")
    v in allowed || error("geos_rates: \"$(rxn["equation"])\" has invalid $key=\"", v,
                          "\" (allowed: ", join(allowed, "|"), ")")
    return v
end

_gc_fvec(rxn, key) = begin
    haskey(rxn, key) || return Float64[]
    v = rxn[key]
    v isa AbstractVector || error("geos_rates: \"$(rxn["equation"])\" key \"", key,
                                  "\" must be a list")
    return Float64.(v)
end

"""
    geos_rate_handlers() -> Dict{String,Function}

Handlers for the converter's GEOS-Chem gas reaction types, for
`load_mechanism(path; rate_type_handlers=geos_rate_handlers())`. Returns the
six gc-* parsers MERGED OVER wrf_rate_handlers() — the mechanism also hosts
wrf-photolysis and default-efficiency three-body rows, so this ONE table loads
the whole file (gc-* entries win on any key collision; none exists today).
YAML `units:` conversions are applied here per the class docs — file units are
CGS molec/cm³/s with Ea in K (KPP R = 1, kept in Kelvin).
"""
function geos_rate_handlers()
    D = Dict{String,Function}()

    D["gc-troe-branch"] = function (rxn, reactants, name_to_id, ctx)
        _gc_keys(rxn, _TROE_KEYS)
        ord  = sum(values(reactants))
        mode = String(_gc_req(rxn, "mode"))
        mode in ("plain", "branch") ||
            error("geos_rates: \"$(rxn["equation"])\" mode must be plain|branch, got \"", mode, "\"")
        scale = _gc_fopt(rxn, "scale", 1.0)
        if mode == "plain"
            any(k -> haskey(rxn, k), ("branch", "D", "arr-A", "arr-c", "arr-x0", "arr-y0", "clamp")) &&
                error("geos_rates: \"$(rxn["equation"])\" is plain mode but carries branch-mode keys")
            low  = GcArrLimit(convert_afactor(_gc_f(rxn, "low-A"),  ctx, ord + 1),
                              _gc_f(rxn, "low-b"), _gc_f(rxn, "low-Ea"),
                              _gc_fopt(rxn, "low-Tref", 300.0))
            high = GcArrLimit(convert_afactor(_gc_f(rxn, "high-A"), ctx, ord),
                              _gc_f(rxn, "high-b"), _gc_f(rxn, "high-Ea"),
                              _gc_fopt(rxn, "high-Tref", 300.0))
            return GcTroeBranch(mode, low, high, _gc_f(rxn, "Fc"), _gc_f(rxn, "N"),
                                scale, "", 0.0, 0.0, 0.0, 1.0, 0.0, false)
        else
            ord == 2 || error("geos_rates: gc-troe-branch \"$(rxn["equation"])\" branch mode ",
                              "is pinned to reactant order 2 (s⁻¹-family K/D core); got ", ord)
            _gc_enum(rxn, "branch", ["K", "D"]) == "" &&
                error("geos_rates: \"$(rxn["equation"])\" branch mode requires branch: K|D")
            clamp_max0 = _gc_enum(rxn, "clamp", ["", "max0"]) == "max0"
            low  = GcArrLimit(convert_afactor(_gc_f(rxn, "low-A"),  ctx, ord),
                              _gc_f(rxn, "low-b"), _gc_f(rxn, "low-Ea"),
                              _gc_fopt(rxn, "low-Tref", 300.0))
            high = GcArrLimit(convert_afactor(_gc_f(rxn, "high-A"), ctx, ord - 1),
                              _gc_f(rxn, "high-b"), _gc_f(rxn, "high-Ea"),
                              _gc_fopt(rxn, "high-Tref", 300.0))
            return GcTroeBranch(mode, low, high, _gc_f(rxn, "Fc"), _gc_f(rxn, "N"), scale,
                                String(_gc_req(rxn, "branch")), _gc_f(rxn, "D"),
                                convert_afactor(_gc_f(rxn, "arr-A"), ctx, ord),
                                _gc_f(rxn, "arr-c"),
                                _gc_fopt(rxn, "arr-x0", 1.0), _gc_fopt(rxn, "arr-y0", 0.0),
                                clamp_max0)
        end
    end

    D["gc-jpl"] = function (rxn, reactants, name_to_id, ctx)
        _gc_keys(rxn, _JPL_KEYS)
        ord  = sum(values(reactants))
        mode = String(_gc_req(rxn, "mode"))
        scale = _gc_fopt(rxn, "scale", 1.0)
        # Association-channel core: fixed physical orders 3/2 (per-class doc).
        low  = GcArrLimit(convert_afactor(_gc_f(rxn, "low-A"),  ctx, 3),
                          _gc_f(rxn, "low-b"), _gc_f(rxn, "low-Ea"),
                          _gc_fopt(rxn, "low-Tref", 300.0))
        high = GcArrLimit(convert_afactor(_gc_f(rxn, "high-A"), ctx, 2),
                          _gc_f(rxn, "high-b"), _gc_f(rxn, "high-Ea"),
                          _gc_fopt(rxn, "high-Tref", 300.0))
        Fc, N = _gc_f(rxn, "Fc"), _gc_f(rxn, "N")
        if mode == "eq"
            ord == 1 || error("geos_rates: gc-jpl \"$(rxn["equation"])\" eq mode rows are ",
                              "unimolecular (order 1); got ", ord)
            any(k -> haskey(rxn, k), ("act-A", "act-c")) &&
                error("geos_rates: \"$(rxn["equation"])\" eq mode carries ac-mode keys")
            back_A = convert_afactor(_gc_f(rxn, "back-A"), ctx, 2)   # conc⁻¹: cm³/molec → m³/mol
            return GcJpl(mode, low, high, Fc, N, back_A, _gc_f(rxn, "back-c"),
                         0.0, 0.0, scale)
        elseif mode == "ac"
            ord == 2 || error("geos_rates: gc-jpl \"$(rxn["equation"])\" ac mode rows are ",
                              "bimolecular (order 2); got ", ord)
            any(k -> haskey(rxn, k), ("back-A", "back-c")) &&
                error("geos_rates: \"$(rxn["equation"])\" ac mode carries eq-mode keys")
            act_A = convert_afactor(_gc_f(rxn, "act-A"), ctx, ord)
            return GcJpl(mode, low, high, Fc, N, 0.0, 0.0, act_A, _gc_f(rxn, "act-c"), scale)
        else
            error("geos_rates: gc-jpl \"$(rxn["equation"])\" mode must be eq|ac, got \"", mode, "\"")
        end
    end

    D["gc-rational-M"] = function (rxn, reactants, name_to_id, ctx)
        _gc_keys(rxn, _RAT_KEYS)
        ord = sum(values(reactants))
        ord == 2 || error("geos_rates: gc-rational-M \"$(rxn["equation"])\" slot orders are ",
                          "family-pinned to order 2; got ", ord)
        fam = String(_gc_req(rxn, "family"))
        roles = get(_GC_RAT_ROLES, fam, nothing)
        roles === nothing && error("geos_rates: gc-rational-M \"$(rxn["equation"])\" family \"",
                                   fam, "\" has no slot table (known: ",
                                   join(sort(collect(keys(_GC_RAT_ROLES))), ", "), ")")
        conv(v, role) = _gc_role_convert(Float64(v), ctx, Val(role))
        num0 = conv.(_gc_fvec(rxn, "num0"), Ref(roles[1]))
        num1 = conv.(_gc_fvec(rxn, "num1"), Ref(roles[2]))
        den0 = conv.(_gc_fvec(rxn, "den0"), Ref(roles[3]))
        den1 = conv.(_gc_fvec(rxn, "den1"), Ref(roles[4]))
        return GcRationalM(fam, num0, _gc_fvec(rxn, "num0c"), num1, _gc_fvec(rxn, "num1c"),
                           den0, _gc_fvec(rxn, "den0d"), den1, _gc_fvec(rxn, "den1d"),
                           _gc_fopt(rxn, "scale", 1.0))
    end

    D["gc-arr-mobius"] = function (rxn, reactants, name_to_id, ctx)
        _gc_keys(rxn, _MOB_KEYS)
        ord = sum(values(reactants))
        ord == 2 || error("geos_rates: gc-arr-mobius \"$(rxn["equation"])\" is pinned to ",
                          "reactant order 2; got ", ord)
        clamp_num = _gc_enum(rxn, "clamp-num", ["", "max0", "min1"])
        return GcArrMobius(convert_afactor(_gc_f(rxn, "A"), ctx, ord), _gc_f(rxn, "c"),
                           _gc_f(rxn, "u0"), _gc_f(rxn, "u1"), _gc_f(rxn, "v0"), _gc_f(rxn, "v1"),
                           _gc_f(rxn, "X-A"), _gc_f(rxn, "X-gamma"),
                           _gc_f(rxn, "X-delta"), _gc_f(rxn, "X-eps"),
                           clamp_num,
                           _gc_sopt(rxn, "branch", ""), _gc_fopt(rxn, "scale", 1.0))
    end

    D["gc-ho2ho2"] = function (rxn, reactants, name_to_id, ctx)
        _gc_keys(rxn, ["a0", "c0", "a1", "c1"])
        ord = sum(values(reactants))
        ord == 2 || error("geos_rates: gc-ho2ho2 \"$(rxn["equation"])\" is pinned to ",
                          "reactant order 2; got ", ord)
        haskey(name_to_id, "H2O") ||
            error("geos_rates: gc-ho2ho2 \"$(rxn["equation"])\" needs species H2O in the phase")
        # Fortran-hardcoded water factor: 1.4e-21 cm³/molec (conc⁻¹), 2200 K.
        w_A = convert_afactor(1.4e-21, ctx, 2)
        return GcHo2ho2(convert_afactor(_gc_f(rxn, "a0"), ctx, ord), _gc_f(rxn, "c0"),
                        convert_afactor(_gc_f(rxn, "a1"), ctx, ord + 1), _gc_f(rxn, "c1"),
                        w_A, 2200.0, name_to_id["H2O"], _gc_fopt(rxn, "scale", 1.0))
    end

    D["gc-tunneling-plus"] = function (rxn, reactants, name_to_id, ctx)
        _gc_keys(rxn, ["a0", "b0", "c0", "d0", "e0"])
        ord = sum(values(reactants))
        ord == 1 || error("geos_rates: gc-tunneling-plus \"$(rxn["equation"])\" is unimolecular ",
                          "(order 1); got ", ord)
        return GcTunnelingPlus(_gc_f(rxn, "a0"), _gc_f(rxn, "b0"), _gc_f(rxn, "c0"),
                               _gc_f(rxn, "d0"), _gc_f(rxn, "e0"),
                               _gc_fopt(rxn, "scale", 1.0))
    end

    return merge(wrf_rate_handlers(), D)   # gc-* wins on collision (none today)
end

end # module GeosRates
