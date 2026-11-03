
# ═════════════════════════════════════════════════════════════════════════════
# Kernel 5 — the Schwartz-γ halide templates (P2, 2026-10-31)
# fullchem_RateLawFuncs.F90 :868-2542.  All share the reactive-uptake
# resistor γ = 1/(1/α + 1/gb), gb = 4·R_LBAR·T·H_X·l_r·k_tot/cavg · corr;
# several return BRANCH OUTPUTS (halide/S(IV) shares of k_tot) that the
# branch grammar multiplies into the row.  The Fortran's un-guarded 0/0
# branch shares are folded with _safe_div(·,·,0) here — float-equivalent
# because γ = 0 zeroes the term downstream (ars guard / cloud gate).
# ═════════════════════════════════════════════════════════════════════════════

"Thermal speed [cm/s] for MW [g/mol] at T [K] — the EIGHT_RSTARG_T idiom."
_cavg(mw::Float64, T::Float64) =
    sqrt(8.0 * RSTARG * T / (pi * (mw * 1.0e-3))) * 100.0

"""
    br2_yield(br_over_cl) -> Y [1]

`Br2_Yield` (fullchem_RateLawFuncs.F90:1490): `Y = clamp(0.41·log10(r) +
2.25, 0, 0.9)`, Y = 0 at r ≤ 0.  The call sites switch on r vs 5e-4: above,
the branch is a fixed hi value (0.9/0.1); at or below, the yield curve (or
1−Y for the 1-minus form).
"""
br2_yield(br_over_cl::Float64) =
    br_over_cl > 0.0 ? clamp(0.41 * log10(br_over_cl) + 2.25, 0.0, 0.9) : 0.0

"""
    gam_clno2(sc, radius, ph, c_cl, c_br) -> (γ, brCl, brBr)

`Gam_ClNO2` (:868) — ClNO2 + Br⁻/Cl⁻ reactive uptake on sea salt/cloud.  The
"pH" input is an H⁺ concentration [mol/L]: `ph >= 2.0` ZEROES the Cl⁻ path.
k_tot = 0 → all outputs 0.  ★ The `ph:`-wired scenario fields carry pH VALUES
(the Fortran members pHCloud/pHSSA, ⑤b 2026-11-03): the Fortran call sites
pass those members here raw, so this cutoff runs on the pH value — cloud
pH ≈ 3.04 kills the cloud Cl path, the unfilled-AteAeropH box's pHSSA = 0
keeps the surface path open.  `ph` only gates; the rate carries c_cl/c_br.
"""
function gam_clno2(sc::HetScenario, radius::Float64, ph::Float64,
                   c_cl::Float64, c_br::Float64)
    cavg = _cavg(81.45, sc.T)                       # MW(ClNO2) [g/mol]
    h_x = 4.5e-2 * CON_ATM_BAR                      # Henry [M/bar]
    k_cl = ph >= 2.0 ? 0.0 : 1.0e7 * c_cl
    k_br = (1.01e-1 / (h_x * h_x * 1.0e-5)) * c_br
    k_tot = k_cl + k_br
    (gamma, br_cl, br_br) = (0.0, 0.0, 0.0)
    if k_tot > 0.0
        l_r = sqrt(1.0e-5 / k_tot)
        gb = 4.0 * R_LBAR * sc.T * h_x * l_r * k_tot / cavg
        gb *= _reactodiff_corr(radius, l_r)
        gamma = 1.0 / (1.0 / 0.01 + 1.0 / gb)
        br_cl = k_cl / k_tot
        br_br = k_br / k_tot
    end
    return gamma, br_cl, br_br
end

"""
    gam_clno3_aer(sc, c_br) -> (γ, brBr)

`Gam_ClNO3_Aer` (:1095) — liquid ClNO3 on sea salt: k_tot = 1.2e5² + 1e12·[Br⁻]
(always > 0), NO ReactoDiff_Corr (radius-free).
"""
function gam_clno3_aer(sc::HetScenario, c_br::Float64)
    cavg = _cavg(97.45, sc.T)
    k_br = 1.0e12 * c_br
    k_tot = 1.2e5^2 + k_br
    gb = 4.0 * R_LBAR * sc.T * sqrt(k_tot * 5.0e-6) / cavg
    gamma = 1.0 / (1.0 / 0.108 + 1.0 / gb)
    return gamma, k_br / k_tot
end

"""
    gam_clno3_ice(sc) -> (γ, brHCl, brHBr, brH2O)

`Gam_ClNO3_Ice` (:1135) — ClNO3 on ice, θ coverages from the scenario
(HCl/HBr/HNO3_theta).  NO k_tot guard (γ = g1+g2+g3 > 0 always; the
Fortran's `1.0/0.5` is 2 — the "twenty" comment there is wrong).
"""
function gam_clno3_ice(sc::HetScenario)
    cavg = _cavg(97.45, sc.T)
    g1 = 0.24 * sc.HCl_theta
    g2 = 0.56 * sc.HBr_theta
    h2os = 1.0e15 - 3.0 * 2.7e14 * sc.HNO3_theta
    kks = 4.0 * 5.2e-17 * exp(2032.0 / sc.T)
    g3 = 1.0 / (2.0 + cavg / (kks * h2os))
    gamma = g1 + g2 + g3
    return gamma, g1 / gamma, g2 / gamma, g3 / gamma
end

"""
    gam_hobr_aer(sc, radius, hp, c_cl, c_br) -> γ

`Gam_HOBr_Aer` (:1505) — HOBr on acidified sea salt; H⁺ double-clamped
(Hp1 ∈ [1e-9,1e-6], Hp2 ∈ [1e-6,1e-2] — the HOBr+Cl⁻ and HOBr+Br⁻ paths
probe different pH windows).  Henry: 1.3e3·exp(4000·(1/T − 1/298)).  k_tot
= 0 → 0.
"""
function gam_hobr_aer(sc::HetScenario, radius::Float64, hp::Float64,
                      c_cl::Float64, c_br::Float64)
    h_x = (1.3e3 * CON_ATM_BAR) * exp(4000.0 * (1.0 / sc.T - INV_T298))
    cavg = _cavg(96.91, sc.T)
    hp1 = clamp(hp, 1.0e-9, 1.0e-6)
    hp2 = clamp(hp, 1.0e-6, 1.0e-2)
    k_cl = 2.3e10 * c_cl * hp1
    k_br = 1.6e10 * c_br * hp2
    k_tot = k_cl + k_br
    gamma = 0.0
    if k_tot > 0.0
        l_r = sqrt(1.4e-5 / k_tot)
        gb = 4.0 * R_LBAR * sc.T * h_x * l_r * k_tot / cavg
        gb *= _reactodiff_corr(radius, l_r)
        gamma = 1.0 / (1.0 / 0.6 + 1.0 / gb)
    end
    return gamma
end

"""
    gam_hobr_cld(sc) -> (γ, k_cl, k_br, k_hso3, k_so3, k_tot)

`Gam_HOBr_Cld` (:1553) — HOBr in cloud: halide + S(IV) reactive uptake over
the cloud liquid radius (rLiq).  The raw k terms come back for the branch
grammar (brHalide = (k_Cl+k_Br)/k_tot etc., safe-divided by the caller).
"""
function gam_hobr_cld(sc::HetScenario)
    h_x = (1.3e3 * CON_ATM_BAR) * exp(4000.0 * (1.0 / sc.T - INV_T298))
    cavg = _cavg(96.91, sc.T)
    hp1 = clamp(sc.H_conc_lCl, 1.0e-9, 1.0e-6)
    hp2 = clamp(sc.H_conc_lCl, 1.0e-6, 1.0e-2)
    k_cl = 2.3e10 * sc.Cl_conc_Cld * hp1
    k_br = 1.6e10 * sc.Br_conc_Cld * hp2
    k_hso3 = 2.6e7 * sc.HSO3_aq
    k_so3 = 5.0e9 * sc.SO3_aq
    k_tot = k_cl + k_br + k_hso3 + k_so3
    gamma = 0.0
    if k_tot > 0.0
        l_r = sqrt(1.4e-5 / k_tot)
        gb = 4.0 * R_LBAR * sc.T * h_x * l_r * k_tot / cavg
        gb *= _reactodiff_corr(sc.rLiq, l_r)
        gamma = 1.0 / (1.0 / 0.6 + 1.0 / gb)
    end
    return gamma, k_cl, k_br, k_hso3, k_so3, k_tot
end

"""
    gam_hobr_ice(sc) -> (γ, brHCl, brHBr)

`Gam_HOBr_Ice` (:1607) — HOBr on ice: γ = 0.25·θ(HCl) +
4.8e-4·exp(1240/T)·θ(HBr); branches guarded by γ > 0.
"""
function gam_hobr_ice(sc::HetScenario)
    g_hcl = 0.25 * sc.HCl_theta
    g_hbr = 4.8e-4 * exp(1240.0 / sc.T) * sc.HBr_theta
    gamma = g_hcl + g_hbr
    gamma > 0.0 || return 0.0, 0.0, 0.0
    return gamma, g_hcl / gamma, g_hbr / gamma
end

"""
    gam_hocl_cld(sc) -> (γ, brCl, brSO3)

`Gam_HOCl_Cld` (:2072) — HOCl in cloud: Cl⁻ (k = 1.5e4·H⁺·[Cl⁻], the Fortran
spells the field H_Conc_LCL) + S(IV) (k = 2.8e5·[TSO3]) over rLiq.  Henry:
6.5e2·exp(5900·(1/T − 1/298)).  k_tot = 0 → all outputs 0.
"""
function gam_hocl_cld(sc::HetScenario)
    k_cl = 1.5e4 * sc.H_conc_lCl * sc.Cl_conc_Cld
    k_so3 = 2.8e5 * sc.TSO3_aq
    k_tot = k_cl + k_so3
    (gamma, br_cl, br_so3) = (0.0, 0.0, 0.0)
    if k_tot > 0.0
        cavg = _cavg(52.45, sc.T)
        h_x = (6.5e2 * CON_ATM_BAR) * exp(5900.0 * (1.0 / sc.T - INV_T298))
        l_r = sqrt(2.0e-5 / k_tot)
        gb = 4.0 * R_LBAR * sc.T * h_x * l_r * k_tot / cavg
        gb *= _reactodiff_corr(sc.rLiq, l_r)
        gamma = 1.0 / (1.0 / 0.8 + 1.0 / gb)
        br_cl = k_cl / k_tot
        br_so3 = k_so3 / k_tot
    end
    return gamma, br_cl, br_so3
end

"""
    gam_hocl_aer(sc, radius, hp, c_cl) -> γ

`Gam_HOCl_Aer` (:2119) — HOCl on acidified sea salt: the K_TER·hp·cl form of
gam_hocl_cld with its own l_r (no guard — c_cl ≤ 0 returns 0 EARLY).
"""
function gam_hocl_aer(sc::HetScenario, radius::Float64, hp::Float64,
                      c_cl::Float64)
    c_cl > 0.0 || return 0.0
    cavg = _cavg(52.45, sc.T)
    h_x = (6.5e2 * CON_ATM_BAR) * exp(5900.0 * (1.0 / sc.T - INV_T298))
    k_ter = 1.5e4
    l_r = sqrt(2.0e-5 / (k_ter * hp * c_cl))
    gb = 4.0 * R_LBAR * sc.T * h_x * l_r * k_ter * hp * c_cl / cavg
    gb *= _reactodiff_corr(radius, l_r)
    return 1.0 / (1.0 / 0.8 + 1.0 / gb)
end
