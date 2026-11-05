# log10(Pr<0) = NaN would kill the step. Pr is a positive ratio by construction;
# the floor keeps the broadening factor smooth (F ≈ Fc) at the degenerate end.
const _WRF_PR_FLOOR = 1.0e-30

# —— canonical Arrhenius limit (A referenced to 300 K) ————————————————————————
"""`WRF_Chem_ArrLimit(A, b, EaK)`: k(T) = A·(T/300)^b·exp(−EaK/T); A in canonical m-mol-s
units for its physical order, EaK in Kelvin (the KPP/WRF R=1 convention)."""
struct WRF_Chem_ArrLimit
    A::Float64
    b::Float64
    EaK::Float64
end

(k::WRF_Chem_ArrLimit)(T::Real) = k.A * (T / 300.0)^k.b * exp(-k.EaK / T)

"Symbolic A·(T/T_ref)^b·exp(−θ/T) with unit-bearing params; `ord` = the limit's
physical order. The exponent b is a PLAIN number (Symbolics has no Num^Symbol)."
function _wrf_limit_sym(ctx, tag::String, lim::WRF_Chem_ArrLimit, ord::Real, Tref)
    A = ChemMechSim.rate_param(Symbol("k_", ctx.j, tag, "_A"), lim.A, ChemMechSim._k_unit(ord, 0.0))
    θ = ChemMechSim.rate_param(Symbol("k_", ctx.j, tag, "_theta"), lim.EaK, u"K")
    return A * (ctx.T / Tref)^lim.b * exp(-θ / ctx.T)
end

# —— rate-law structs —————————————————————————————————————————————————————————

"""
    WRF_Chem_TroeFc(low, high, Fc, N)

Fixed-center Troe falloff: k = kinf·Pr/(1+Pr)·Fc^(1/(1+(log10(Pr)/N)²)),
Pr = k0(T)·[M]/kinf(T), [M] = total concentration. Covers RJPL/RALKE/TROE/TROEE/
TROEMS/TROEEMS/JPL_TROE/FALL (N=1), F2 (N=CN), usr23, usr24.
"""
struct WRF_Chem_TroeFc <: AbstractKinetics
    low::WRF_Chem_ArrLimit
    high::WRF_Chem_ArrLimit
    Fc::Float64
    N::Float64
end

"""
    WRF_Chem_ChemAct(low, high, Fc, act, act_kinf, N)

Troe falloff PLUS a chemical-activation limb (racm_soa_vbs k57 / racm_soa_vbs_het
k63, CO+OH[+M]): k = kinf·Pr/(1+Pr)·F(Pr) + kact(T)/(1+Pr_act)·F(Pr_act) with the
same fixed-center broadening F(x) = Fc^(1/(1+(log10(x)/N)²)), Pr = k0(T)·[M]/kinf(T),
Pr_act = kact(T)·[M]/kinf_act(T). The activation numerator carries NO [M] — the
Fortran folds it into Pr_act only (kinf_T' = 2.9e9·(300/T)^-6.1/[M]) — unlike the
textbook k0[M]/(1+Pr)·F form: the activation-channel rate constant is first-order
at zero pressure (→ kact) and vanishes at high pressure (→ 0).
"""
struct WRF_Chem_ChemAct <: AbstractKinetics
    low::WRF_Chem_ArrLimit        # k0: Troe low-pressure limit (canonical order+1)
    high::WRF_Chem_ArrLimit       # kinf: Troe high-pressure limit (canonical order)
    Fc::Float64
    act::WRF_Chem_ArrLimit        # kact: activation numerator, an order-2 rate constant
    act_kinf::WRF_Chem_ArrLimit   # kinf_act: activation ratio denominator (canonical s⁻¹)
    N::Float64
end

"""
    WRF_Chem_Dransfield(beta, k0, k0b, kinf, Tc)

TROE2 — Dransfield et al. 1999 real-Troe for OH+NO2(+M):
k0t = k0·(T/300)^k0b; bcrit = β·[M]·k0t/kinf; Trat = T/Tc;
dN = sign(0.1 − 0.26058·Trat, 1 − bcrit); N = 0.75 + 0.55155·Trat;
Bx = (log10(bcrit) − 0.12)/(N + dN); F = exp(−Trat/(1+Bx²));
k = k0t·(β·[M]/(1+bcrit))·F.
"""
struct WRF_Chem_Dransfield <: AbstractKinetics
    beta::Float64
    k0::Float64
    k0b::Float64
    kinf::Float64
    Tc::Float64
end

"EP2/RHNO3/RK_HO_HNO3/usr5: k = a0·e^(−c0/T) + [a3·e^(−c3/T)·M]/(1 + a3·e^(−c3/T)·M/(a2·e^(−c2/T)))."
struct WRF_Chem_EP2 <: AbstractKinetics
    a0::Float64; c0::Float64
    a2::Float64; c2::Float64
    a3::Float64; c3::Float64
end

"EP3/RK_2HO2/usr8/N2O5+H2O: k = a1·(T/300)^b1·e^(−c1/T) + a2·(T/300)^b2·e^(−c2/T)·[bath]."
struct WRF_Chem_EP3 <: AbstractKinetics
    a1::Float64; b1::Float64; c1::Float64
    a2::Float64; b2::Float64; c2::Float64
    bath::Union{SpeciesID,Nothing}
end

"CBMZ peroxy() matrix row: factor = Σ_J A_KJ·e^(+B_KJ/T)·[X_J] (negative activation)."
struct WRF_Chem_Peroxy <: AbstractKinetics
    row::Int
    species::Vector{SpeciesID}
    adiag::Vector{Float64}
    bdiag::Vector{Float64}
    a13::Union{Float64,Nothing}
    b13::Union{Float64,Nothing}
end

"Keff: k = A0·e^(−B0/T)·(T/300)^C0 · (y1·w + y2·(1−w)), w = [NUME]/([NUME]+[DEN]+ε)."
struct WRF_Chem_Keff <: AbstractKinetics
    A0::Float64; B0::Float64; C0::Float64
    y1::Float64; y2::Float64
    nume::SpeciesID; den::SpeciesID
end

"Keff2: k = C0·(y1·w + y2·(1−w)) — branch weight without an Arrhenius factor (T-free)."
struct WRF_Chem_Keff2 <: AbstractKinetics
    C0::Float64; y1::Float64; y2::Float64
    nume::SpeciesID; den::SpeciesID
end

"vbs_yield × prefactor: k = prefactor·(αhi·B + αlo·(1−B))·mw_ratio (T-free)."
struct WRF_Chem_VbsYield <: AbstractKinetics
    prefactor::Float64
    alpha_hi::Float64; alpha_lo::Float64; mw_ratio::Float64
    nume::SpeciesID; den::SpeciesID
end

"""
    WRF_Chem_Usr9H2O(ko, ko_ea, kinf, kinf_ea, fc, fc_ea, h2o)

usr9 — HO2+HO2+H2O with the inverse-water factor (EXTERNAL-ENV input: the rate reads
the H2O concentration at eval time): k = (ko·e^(−ko_ea/T) + kinf·e^(−kinf_ea/T)·[M]) ·
(1/[H2O] + fc·e^(−fc_ea/T)). The Fortran `if (c_h2o > 0)` guard is honored by the
driver holding [H2O] > 0.
"""
struct WRF_Chem_Usr9H2O <: AbstractKinetics
    ko::Float64; ko_ea::Float64
    kinf::Float64; kinf_ea::Float64
    fc::Float64; fc_ea::Float64
    h2o::SpeciesID
end

"RHO2HO2 / usr_HO2_HO2 (Christensen 2002): k = (rx1·e^(−rx1_ea/T) + rx2·e^(−rx2_ea/T)·[M]) · (1 + rx3·e^(−rx3_ea/T)·[H2O])."
struct WRF_Chem_Ho2Ho2H2O <: AbstractKinetics
    rx1::Float64; rx1_ea::Float64
    rx2::Float64; rx2_ea::Float64
    rx3::Float64; rx3_ea::Float64
    h2o::SpeciesID
end

"k46 — T-only rational Arrhenius: k = k0·e^(−k0_ea/T) + k2k3/(k2+k3)."
struct WRF_Chem_K46 <: AbstractKinetics
    k0::Float64; k0_ea::Float64
    k2::Float64; k2_ea::Float64
    k3::Float64; k3_ea::Float64
end

"""
    WRF_Chem_Photolysis(channels, cap, A)

WRF host photolysis: metadata (name => scale pairs; cap = NaN when uncapped) with ONE
materialized s⁻¹ A-parameter (generic paramspec protocol) that the box driver updates.
Default A = 0 — no J data lives in the KPP tree; J values are scenario inputs.
"""
struct WRF_Chem_Photolysis <: AbstractKinetics
    channels::Vector{Pair{String,Float64}}
    cap::Float64
    A::Float64
end

"Sigmoid branching (MCM/WRF Elrod pairs): k = A·e^(B/T)·σ, σ = 1/(1 + C·e^(D/T)); complement selects (1−σ)."
struct SigmoidBranching <: AbstractKinetics
    A::Float64
    B::Float64
    C::Float64
    D::Float64
    is_complement::Bool
end

"""
    TunnelingArrhenius(A, b, Ea, C)

MCM 1,5-H-shift unimolecular rates (e.g. CISOPAO2 => C5HPALD1 + HO2):
k = A·T^b·exp(−Ea/T)·exp(C/T³) — the trailing factor is the MCM quantum-tunneling
correction `EXP(1.0E8/TEMP**3)`; Ea in K, C in K³, A in CGS s⁻¹ (order-1, X⁰ fold).
"""
struct TunnelingArrhenius <: AbstractKinetics
    A::Float64
    b::Float64
    Ea::Float64
    C::Float64
end

