
# ═════════════════════════════════════════════════════════════════════════════
# Kernel 1 — Ars_L1k (rateLawUtilFuncs.F90:77)
# ═════════════════════════════════════════════════════════════════════════════

"""
    ars_l1k(sc, area, radius, gamma, srMw) -> k [s⁻¹]

First-order loss rate on a wet surface (Jacob 2000 resistor model):
`k = area / (radius/Dfkg + 2.749064e-4·srMw/(gamma·√T))` with the gas-phase
diffusion coefficient `Dfkg = (9.45e17/NUMDEN)·√T·√(3.472e-2 + 1/srMw²)`.
γ < 1e-30 or radius < 1e-30 → 0.  srMw = √(MW [g/mol]).
"""
function ars_l1k(sc::HetScenario, area::Float64, radius::Float64,
                 gamma::Float64, srMw::Float64)
    (gamma < 1.0e-30 || radius < 1.0e-30) && return 0.0
    dfkg = (9.45e17 / sc.NUMDEN) * sqrt(sc.T) *
           sqrt(3.472e-2 + 1.0 / (srMw * srMw))
    return area / (radius / dfkg + 2.749064e-4 * srMw / (gamma * sqrt(sc.T)))
end

# ═════════════════════════════════════════════════════════════════════════════
# Kernel 1b — kIIR1Ltd (rateLawUtilFuncs.F90:98), the `second-order` flag
# ═════════════════════════════════════════════════════════════════════════════

"""
    kiir1_ltd(concGas, concEduct, kI) -> kII [cm³/molec/s]

`kIIR1Ltd` — turn a 1st-order uptake kI into the 2nd-order row constant with
the gas reactant limiting and the educt "abundant":  concEduct < 1 → 0;
kII = kI/concEduct, floored so neither reactant's lifetime drops under
HET_MIN_LIFE (1e-3 s).
"""
function kiir1_ltd(concGas::Float64, concEduct::Float64, kI::Float64)
    concEduct < 1.0 && return 0.0
    _is_safe_div(concGas * kI, concEduct) || return 0.0
    kIGas = kI
    kIEduct = kIGas * concGas / concEduct
    kII = kIGas / concEduct
    if kIGas > 0.0
        # the Fortran divides DIRECTLY (IEEE: 1/0.0 = +Inf, no exception):
        # zero gas makes kIEduct 0 → lifeB = Inf → both lifetime floors are
        # false and kII keeps kI/concEduct.  A 0-valued SafeDiv alternate
        # would instead trip the educt floor — the gas_zero divergence found
        # with the K_MT port (2026-10-31; flux-invisible, k-visible).
        # Both floor branches divide by values > 0 when they fire (concEduct
        # ≥ 1; lifeB < HET_MIN_LIFE with kI > 0 forces concGas > 0).
        lifeA = 1.0 / kIGas
        lifeB = 1.0 / kIEduct
        if lifeA < lifeB && lifeA < HET_MIN_LIFE
            kII = HET_MIN_RATE / concEduct
        elseif lifeB < HET_MIN_LIFE
            kII = HET_MIN_RATE / concGas
        end
    end
    return kII
end

# ═════════════════════════════════════════════════════════════════════════════
# Kernel 2 — CloudHet (rateLawUtilFuncs.F90:142)
# ═════════════════════════════════════════════════════════════════════════════

# _safe_div lives in common.jl (the Fortran SafeDiv with the base-2
# exponent-difference guards).  A simpler b == 0 redefinition here had been
# silently CLOBBERING it since before the stage-b split (last definition
# wins) — removed 2026-11-01; the two differ only at |ediff| extremes no
# sampled state reaches (the full suite pins value equality).

"""
    cloud_het(sc, srMw, gamLiq, gamIce, brLiq, brIce) -> kHet [s⁻¹]

Entrainment-limited grid-average cloud uptake (Holmes et al. 2019): in-cloud
loss frequencies kI (liquid + ice, in-cloud area = aLiq/CldFr resp. aIce/CldFr)
diluted into the grid through the exact expression
`kHet = kI·branch/(1 + 1/xx)`, `xx = (ff−kk−1)/2 + √(1+ff²+kk²+2ff+2kk−2ff·kk)/2`,
kk = kI·tauc (tauc = 3600 s), ff = min(CldFr/ClearFr, 1e30).  CldFr < 1e-4 or
aLiq+aIce ≤ 0 → 0; zero branch (brLiq=brIce=0 or both areas zero) → 0.
"""
function cloud_het(sc::HetScenario, srMw::Float64, gamLiq::Float64,
                   gamIce::Float64, brLiq::Float64, brIce::Float64)
    (sc.CldFr < 1.0e-4 || sc.aLiq + sc.aIce <= 0.0) && return 0.0
    kI = 0.0; kIb = 0.0
    if brLiq > 0.0
        area = _safe_div(sc.aLiq, sc.CldFr, 0.0)
        if area > 0.0
            ktmp = ars_l1k(sc, area, sc.rLiq, gamLiq, srMw)
            kI += ktmp; kIb += ktmp * brLiq
        end
    end
    if brIce > 0.0
        area = _safe_div(sc.aIce, sc.CldFr, 0.0)
        if area > 0.0
            ktmp = ars_l1k(sc, area, sc.rIce, gamIce, srMw)
            kI += ktmp; kIb += ktmp * brIce
        end
    end
    branch = _safe_div(kIb, kI, 0.0)
    (!(branch > 0.0)) && return 0.0
    kk = kI * 3600.0
    ff = min(_safe_div(sc.CldFr, sc.ClearFr, 1.0e30), 1.0e30)
    xx = (ff - kk - 1.0) / 2.0 +
         sqrt(1.0 + ff * ff + kk * kk + 2.0 * ff + 2.0 * kk - 2.0 * ff * kk) / 2.0
    xx = max(xx, 0.0)
    kHet = kI / (1.0 + _safe_div(1.0, xx, 1.0e30))
    return kHet * branch
end

# ═════════════════════════════════════════════════════════════════════════════
# Kernel 3 — reactive gammas
# ═════════════════════════════════════════════════════════════════════════════

"coth(x) = (1+exp(−2x))/(1−exp(−2x)) — rateLawUtilFuncs.F90:419."
_coth(x::Float64) = ((y = exp(-2.0 * x); (1.0 + y) / (1.0 - y)))

"ReactoDiff_Corr(radius, l) (rateLawUtilFuncs.F90:434): COTH(x)−1/x for
x = radius/l, with the x>1000 → 1 and x<0.1 → x/3 short-circuits."
function _reactodiff_corr(radius::Float64, l::Float64)
    x = radius / l
    x > 1000.0 && return 1.0
    x < 0.1 && return x / 3.0
    return _coth(x) - 1.0 / x
end

"""
    gam_no3(sc, aArea, aRadi, aWater, c_x, mw) -> gamma [1]

`Gam_NO3` (fullchem_RateLawFuncs.F90:2982) — Schwartz bulk reactive uptake of
NO3 on salts/water: `γ = 1/(1/α + 1/gb)` with α = 1.3e-2, gb = 4RT·H_X·l_r·
k_tot/cavg · corr.  Inputs: aArea [cm²/cm³], aRadi [cm], aWater [µg/m³],
c_x = halide concentration [mol/L], mw = NO3 MW [g/mol].
"""
function gam_no3(sc::HetScenario, aArea::Float64, aRadi::Float64,
                 aWater::Float64, c_x::Float64, mw::Float64)
    vol = aArea * aRadi * 1.0e-3 / 3.0                 # L/cm³ air
    waterc = aWater / 18.0e12 / vol                    # mol/L aerosol
    m_x = mw * 1.0e-3                                  # kg/mol
    cavg = sqrt(8.0 * RSTARG * sc.T / (pi * m_x)) * 1.0e2   # cm/s
    k_tot = 2.76e6 * c_x + 23.0 * waterc
    gamma = 0.0
    if k_tot > 0.0
        h_x = 0.6 * CON_ATM_BAR                        # M/bar
        l_r = sqrt(1.0e-5 / k_tot)
        gb = 4.0 * R_LBAR * sc.T * h_x * l_r * k_tot / cavg
        gb *= _reactodiff_corr(aRadi, l_r)
        gamma = 1.0 / (1.0 / 1.3e-2 + 1.0 / gb)
    end
    return gamma
end

"""
    gam_o3_br(sc, radius, c_br, c_o3, mw) -> gamma [1]

`Gamma_O3_Br` (fullchem_RateLawFuncs.F90:3198) — O3 + Br⁻ surface + bulk
uptake: `γ = gs + gb`; gs is the Langmuir-Hinshelwood surface term
`4·k_s·[Br⁻_surf]·K_lang·N_max/(cavg·(1+K_lang·[O3]))`, gb the bulk term
`4RT·H(O3)(T)·l_r·k_b(T)·[Br⁻]/cavg · corr`.  c_br [mol/L], c_o3 gas
concentration [molec/cm³], radius [cm], mw = O3 MW [g/mol].  c_br ≤ 0 → 0.
"""
function gam_o3_br(sc::HetScenario, radius::Float64, c_br::Float64,
                   c_o3::Float64, mw::Float64)
    (!(c_br > 0.0)) && return 0.0
    k0_o3 = 1.1e-2 * CON_ATM_BAR                       # M/bar (Henry)
    h_x = k0_o3 * exp(2300.0 * (1.0 / sc.T - INV_T298))
    m_x = mw * 1.0e-3
    cavg = sqrt(8.0 * RSTARG * sc.T / (pi * m_x)) * 100.0
    nmax = 3.0e14                                      # /cm²
    klangc = 1.0e-13                                   # cm³
    k_s = 1.0e-16                                      # cm²/s
    c_br_surf = min(3.41e14 * c_br, nmax)              # /cm²
    gs = 4.0 * k_s * c_br_surf * klangc * nmax /
         (cavg * (1.0 + klangc * c_o3))
    k_b = 6.3e8 * exp(-4.45e3 / sc.T)                  # M⁻¹ s⁻¹
    d_l = 8.9e-6                                       # cm²/s
    l_r = sqrt(d_l / (k_b * c_br))
    gb = 4.0 * R_LBAR * sc.T * h_x * l_r * k_b * c_br / cavg
    gb *= _reactodiff_corr(radius, l_r)
    return gb + gs
end

"""
    gam_epox(sc, srMw, do_scale) -> gamma [1]

`EpoxUptkGamma` (fullchem_RateLawFuncs.F90:3305, Gaston et al. 2014) —
3-resistance IEPOX uptake on tropospheric sulfate:
`γ = 1/(val1 + val2 + val3)` with val1 the gas-phase diffusion term, val2 =
1/α (α = 0.1), val3 the particle-phase reaction term; zero unless
kPart ≥ 1e-8.  `do_scale` divides γ by 30 when H⁺ > 8e-5 (Riedel 2015 —
true only for HMML rows).  Reads sulfate area/radius from the scenario.
"""
function gam_epox(sc::HetScenario, srMw::Float64, do_scale::Bool)
    sul = _SURF_IDX["SUL"]
    k_hplus, k_nuc, k_hso4 = 3.6e-2, 2.0e-4, 7.3e-4
    hstar = 1.7e7                                      # M/atm
    diff_n2o5 = 1.0e-1                                 # cm²/s
    macoeff = 1.0e-1
    aervol = sc.xArea[sul] * sc.xRadi[sul] / 3.0       # cm³/cm³
    xmms = sqrt(2.117e8 * sc.T / (srMw * srMw))        # cm/s
    kpart = k_hplus * sc.H_PLUS +
            k_nuc * sc.H_PLUS * (sc.NO3_molal + sc.SO4_molal) +
            k_hso4 * sc.HSO4_molal
    val1 = sc.xRadi[sul] * xmms / (4.0 * diff_n2o5)
    val2 = 1.0 / macoeff
    valtmp = 0.0
    if sc.xArea[sul] > 0.0 && xmms > 0.0
        valtmp = 4.0 * RGASLATM * sc.T * aervol * hstar * kpart /
                 (sc.xArea[sul] * xmms)
    end
    val3 = valtmp > 0.0 ? 1.0 / valtmp : 0.0
    gamma = 0.0
    kpart >= 1.0e-8 && (gamma = 1.0 / (val1 + val2 + val3))
    gamma < 0.0 && (gamma = 0.0)
    do_scale && sc.H_PLUS > 8.0e-5 && (gamma = gamma / 30.0)
    return gamma
end

# ═════════════════════════════════════════════════════════════════════════════
# Kernel 4 — N2O5_InorgOrg (fullchem_RateLawFuncs.F90:2697) + ClNO2_BT (:2852)
# ═════════════════════════════════════════════════════════════════════════════

"""
    n2o5_inorgorg(sc, geometry, c_nit, c_cl, mw) -> (gamma, Y_ClNO2, Rp, SA)

`N2O5_InorgOrg` (Bertram & Thornton 2009 core + McDuffie 2018 organic
coating).  `geometry = "SNA_ORG"` reads the inorganic core from the ACL
surface (aClVol, aClRadi) with the ORC coating; `"SSC"` uses the coarse
sea-salt bin wet (xVol/xH2O/xRadi of SSC).  c_nit/c_cl are the aerosol
nitrate / educt-chloride gas concentrations [molec/cm³] (C(ind_NIT)/
C(ind_SALACL) resp. C(ind_NITs)/C(ind_SALCCL), fixed by the geometry).
Returns γ, the ClNO2 yield Y_ClNO2, the particle radius Rp [cm], and the
total surface area SA [cm²/cm³].
"""
function n2o5_inorgorg(sc::HetScenario, geometry::String, c_nit::Float64,
                       c_cl::Float64, mw::Float64)
    kh, k3k2b, beta, delta = 5.1e1, 4.0e-2, 1.15e6, 1.3e-1
    haq, daq = 5.0e3, 1.0e-9               # mol/m³/atm, m²/s (Antilla/Riemer)
    one_third = 1.0 / 3.0
    if geometry == "SNA_ORG"
        vol_inorg, vol_org = sc.aClVol, sc.xVol[_SURF_IDX["ORC"]]
        h2o_inorg, h2o_org = sc.xH2O[_SURF_IDX["SUL"]], sc.xH2O[_SURF_IDX["ORC"]]
        rcore = sc.aClRadi
    elseif geometry == "SSC"
        vol_inorg, vol_org = sc.xVol[_SURF_IDX["SSC"]], 0.0
        h2o_inorg, h2o_org = sc.xH2O[_SURF_IDX["SSC"]], 0.0
        rcore = sc.xRadi[_SURF_IDX["SSC"]]
    else
        error("geos_het_rates: n2o5_inorgorg: unknown geometry \"", geometry, "\"")
    end
    vol_total = vol_inorg + vol_org
    h2o_total = h2o_inorg + h2o_org
    vol_ratio_dry = _safe_div(max(vol_inorg - h2o_inorg, 0.0),
                              max(vol_total - h2o_total, 0.0), 0.0)
    rp = _safe_div(rcore, vol_ratio_dry^one_third, rcore)
    l = rp - rcore                                       # coating thickness
    m_n2o5 = mw * 1.0e-3                                 # kg/mol
    speed = sqrt(8.0 * RSTARG * sc.T / (pi * m_n2o5))    # m/s
    m_h2o = h2o_total / 18.0 / vol_total * 1000.0        # mol/L
    m_nit = c_nit / vol_total / AVO * 1000.0             # mol/L
    m_cl  = c_cl / vol_total / AVO * 1000.0              # mol/L
    # organic shell (McDuffie 2018): eps from the O:C ratio + RH
    ocratio = ((sc.OMOC_POA + sc.OMOC_OPOA) / 2.0 - 1.17) / 1.29
    eps = 1.5e-1 * ocratio + 1.6e-3 * sc.RELHUM
    if l <= 0.0
        gamma_coat = 0.0
    else
        gamma_coat = (4.0 * RGASLATM * sc.T * 1.0e-3 * eps * haq * daq *
                      rcore / 100.0) / (speed * l / 100.0 * rp / 100.0)
    end
    sa = 3.0 * vol_total / rp                            # cm²/cm³
    # inorganic core (Bertram & Thornton 2009, McDuffie 2018 fit)
    if m_h2o < 0.1
        gamma_core = 0.005
    else
        speed *= 1.0e2                                  # cm/s
        a_fac = min((4.0 * vol_total) / (speed * sa) * kh, 3.2e-8)
        k2f = delta * m_h2o < 1.0e-2 ? beta * (delta * m_h2o) :
                                        beta * (1.0 - exp(-delta * m_h2o))
        gamma_core = a_fac * k2f *
            (1.0 - 1.0 / (1.0 + _safe_div(k3k2b * m_h2o, m_nit, 1.0e30)))
    end
    # resistances in series; γ = 0 if the core blocks and a coat exists
    if gamma_coat <= 0.0
        gamma = gamma_core
    elseif gamma_core <= 0.0
        gamma = 0.0
    else
        gamma = 1.0 / (1.0 / gamma_core + 1.0 / gamma_coat)
    end
    # ClNO2 yield (Bertram & Thornton 2009)
    k2k3 = 1.0 / 4.5e2
    if m_h2o < 0.1
        y_clno2 = m_cl > 1.0e-3 ? 1.0 : 0.0
    else
        y_clno2 = 1.0 / (1.0 + k2k3 * _safe_div(m_h2o, m_cl, 1.0e30))
    end
    return gamma, y_clno2, rp, sa
end
