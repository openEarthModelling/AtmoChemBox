# log10(Pr) guard: identical role to the WRF family's Pr floor (_WRF_PR_FLOOR) — Pr is a positive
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
the WRF family's `k_{j}{tag}_A/_theta` convention, plus an explicit Tref param."
function _gc_limit_sym(ctx, tag::String, lim::GcArrLimit, ord::Real)
    A    = ChemMechSim.rate_param(Symbol("k_", ctx.j, tag, "_A"), lim.A,
                                  ChemMechSim._k_unit(ord, 0.0))
    θ    = ChemMechSim.rate_param(Symbol("k_", ctx.j, tag, "_theta"), lim.Ea, u"K")
    Tref = ChemMechSim.rate_param(Symbol("k_", ctx.j, tag, "_Tref"), lim.Tref, u"K")
    return A * (ctx.T / Tref)^lim.b * exp(-θ / ctx.T)
end

"Shared Troe1 core (contract formula): high·Pr/(1+Pr)·Fc^(1/(1+(log10(Pr)/N)²)).
 Generic over Float64 (geos_chem_k) and symbolic Nums (symbolic_rate)."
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

# —— needs_T (all six are T-dependent; declared explicitly, as the WRF family does) ————

ChemMechSim.needs_T(::Union{GcTroeBranch,GcJpl,GcRationalM,GcArrMobius,GcHo2ho2,
                            GcTunnelingPlus}) = true

# —— numeric evaluation (canonical SI; single-definition formulas for tests) —

"Numeric k(T, M) [m³/mol/s or s⁻¹ per the row's order]; M in mol/m³."
function geos_chem_k(kin::GcTroeBranch, T::Real, M::Real)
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

function geos_chem_k(kin::GcJpl, T::Real, M::Real)
    Pr    = max(kin.low(T) * M / kin.high(T), _GC_PR_FLOOR)
    assoc = _gc_troe1(kin.high(T), Pr, kin.Fc, kin.N)
    if kin.mode == "eq"
        return kin.scale * assoc / (kin.back_A * exp(kin.back_c / T))
    else
        return kin.scale * kin.act_A * exp(kin.act_c / T) * (1 - assoc / kin.high(T))
    end
end

function geos_chem_k(kin::GcRationalM, T::Real, M::Real)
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

function geos_chem_k(kin::GcArrMobius, T::Real)
    X   = kin.X_A * exp(kin.X_gamma * T + kin.X_delta / T + kin.X_eps / T^3)
    num = kin.u0 + kin.u1 * X
    kin.clamp_num == "max0" && (num = max(num, 0.0))
    kin.clamp_num == "min1" && (num = min(num, 1.0))
    return kin.scale * kin.A * exp(kin.c / T) * num / (kin.v0 + kin.v1 * X)
end

"`c` maps SpeciesID → concentration [mol/m³] (supplies [H2O])."
function geos_chem_k(kin::GcHo2ho2, T::Real; M::Real, c::AbstractDict)
    base = kin.a0 * exp(kin.c0 / T) + kin.a1 * exp(kin.c1 / T) * M
    return kin.scale * base * (1 + kin.w_A * exp(kin.w_c / T) * c[kin.h2o])
end

geos_chem_k(kin::GcTunnelingPlus, T::Real) =
    kin.scale * max(kin.a0 * (kin.d0 + T * kin.e0) * exp(kin.b0 / T) * exp(kin.c0 / T^3), 0.0)

