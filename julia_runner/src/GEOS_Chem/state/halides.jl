# ═════════════════════════════════════════════════════════════════════════════
# Segment ⑤ — the halide / sea-salt derivation chain ("gap3 for halides",
# 2026-11-03).  HSF = fullchem_HetStateFuncs.F90 (14.8.0).  Both source
# subroutines run UNCONDITIONALLY in SetStateHet (Get_Theta_Ice HSF:800,
# Halide_Conc HSF:803), OUTSIDE the SET_SO2 gate — the capstone therefore
# applies this segment in BOTH branches.  Driver order (kpp_box_driver.F90
# :71-73): the sulfur rates (SET_SO2) run BEFORE SetStateHet, so a gate-on
# tick's pHCloud write (SCF:1259, -log10(HPLUS)) is what SetStateHet's
# H_conc_LCl = 10^(-pHCloud) (HSF:213) reads — same tick, no lag.
# ═════════════════════════════════════════════════════════════════════════════

"""    _ssa_conc(n_x, surf_area, r_w) -> conc_x [mol/L]

Get_Halide_SsaConc verbatim (HSF:1155-1199): V_tot = (surf_area·r_w/3)·1e-3
[L(liq)/cm³(air)], the V_tot ≤ 1e-20 out-of-cloud skip → 0, then
conc_x = max((n_x/AVO)/V_tot, 0)."""
function _ssa_conc(n_x::Float64, surf_area::Float64, r_w::Float64)
    V_tot = (surf_area * r_w / 3.0) * 1.0e-3             # HSF:1187
    V_tot <= 1.0e-20 && return 0.0                       # HSF:1191
    return max((n_x / AVO) / V_tot, 0.0)                 # HSF:1197
end

"""    statechain_halides(sc, c) -> NamedTuple

Segment ⑤ of the derivation chain — the sea-salt halide composition family
the pinned-state per-row dump (2026-11-03) proved is 100 % of the KPP-vs-
Julia het divergence: the kernels are exact, Julia froze this family's
scenario literals at t=0.  Transcribed verbatim from HSF (SetStateHet's
unconditional blocks):

  f_Alk / gates  HSF:216-231 — f_Alk = clamp(SafeDiv(SALxAL, SALx), 0, 1),
                 is_Alk = |f_Alk| > 0.01, f_Acid = 1 − f_Alk.  ★ The
                 denominators SALA/SALC are chain-only DB species the box
                 glue never fills (ruling B) → Species%Conc ≡ 0 → SafeDiv
                 alt → f_Alk = 0 → BOTH families ACID from t=0 — the box
                 artifact the dump pinned (SSC_is_Acid K=1 vs J=0 was the
                 70×/24× hour-1 suppression on the BrSALC rows).
  AteAeropH      HSF:209-212 — pHSSA(:) = State_Chm%AteAeropH, never filled
                 by the box glue → 0: H_conc_SSA = 10⁰ = 1 mol/L and
                 Gam_ClNO2's H⁺ slot receives 0 (Cl path open, the pH ≥ 2
                 cutoff never trips).  Same artifact class as KaqHMS's
                 pH_a = 0 (§6.5 ruling (a)).  H_conc_SSC is hardcoded
                 10⁻⁵ (HSF:216).
  halide concs   HSF:996-1017 — Get_Halide_SsaConc on the ACL surface for
                 the fine bin (Br-/Cl- from BrSALA/SALACL), surface bin 12
                 for coarse (BrSALC/SALCCL) — the same `_surface` accessors
                 the uptake kernels use.
  Br/Cl ratios   HSF:1030-1038 — only when the Cl conc > 0; the entry
                 zeroing (HSF:930-944) makes the else-branch 0, not
                 previous-tick.
  frac_SALACL    HSF:1047-1053 — SALACL / (SALACL + NIT + SO4), 0 on zero
                 denominator.
  thetas         Get_Theta_Ice (HSF:842-884, called with state gases
                 HSF:800) — Langmuir competitive adsorption for HNO3/HCl,
                 the 4.14e-10·HBr^0.88 power law (capped at 1).

NOT ported here: the Get_Halide_CldConc cloud family (Br/Cl_conc_Cld,
frac_*_Cld*, Br_over_Cl_Cld, the derived cloud geometry) — that is
segment ⑤b (`statechain_cld`) — and the HSO3/SO3 cloud speciation reads,
formerly deferred, now segment ⑤c (`statechain_siv`, fix ③ 2026-11-04).
The ⑤-era phCloud semantic seam (Fortran passes the pH VALUE into
Gam_ClNO2's H⁺ slot; Julia's field was H⁺-semantic) is CLOSED by ⑤b:
`phCloud` now carries the pH value everywhere (see common.jl).

Species reads go through merge(educt_conc, chain_conc, c) — state wins;
the six prescribed reservoirs (SALACL/SALCCL/SALAAL/SALCAL/BrSALA/BrSALC)
fall back to `educt_conc` (live in the deplete closure, prescribed in
state mode), the chain-only species to `chain_conc`, everything else to 0.
`H_conc_lCl` is NOT set here — it is 10^(-pHCloud) (HSF:213) on THIS
tick's pHCloud, so the capstone sets it in BOTH branches (gate-on on the
fresh −log10(h), gate-off 10⁰ = 1.0 on the entry-zeroed member)."""
function statechain_halides(sc::HetScenario, c)
    hal = merge(sc.educt_conc, sc.chain_conc, c)   # state wins
    g(nm) = get(hal, nm, 0.0)

    # — f_Alk / acid-alkaline gates (HSF:216-231) ————————————————
    f_Alk_SSA = clamp(_safe_div(g("SALAAL"), g("SALA"), 0.0), 0.0, 1.0)
    f_Alk_SSC = clamp(_safe_div(g("SALCAL"), g("SALC"), 0.0), 0.0, 1.0)
    SSA_is_Alk = abs(f_Alk_SSA) > 0.01
    SSC_is_Alk = abs(f_Alk_SSC) > 0.01

    # — the AteAeropH artifact family (HSF:209-216) —————————————
    phSSA = 0.0                     # State_Chm%AteAeropH, never filled
    H_conc_SSA = 10.0^(-phSSA)      # = 1 mol/L — the box artifact
    H_conc_SSC = 1.0e-5             # hardcoded 10^-5 (HSF:216)

    # — halide concs in sea salt (HSF:996-1017) ————————————————————
    aclA, aclR = _surface(sc, ACL_IDX)              # fine bin (ACL)
    sscA, sscR = _surface(sc, 12)                   # coarse bin
    Br_conc_SSA = _ssa_conc(g("BrSALA"), aclA, aclR)
    Br_conc_SSC = _ssa_conc(g("BrSALC"), sscA, sscR)
    Cl_conc_SSA = _ssa_conc(g("SALACL"), aclA, aclR)
    Cl_conc_SSC = _ssa_conc(g("SALCCL"), sscA, sscR)

    # — Br⁻/Cl⁻ ratios (HSF:1030-1038, entry-zeroed :930-944) ————
    Br_over_Cl_SSA = Cl_conc_SSA > 0.0 ? Br_conc_SSA / Cl_conc_SSA : 0.0
    Br_over_Cl_SSC = Cl_conc_SSC > 0.0 ? Br_conc_SSC / Cl_conc_SSC : 0.0

    # — SALACL share of the fine-bin ClNO3 channel (HSF:1047-1053) —
    fs_den = g("SALACL") + g("NIT") + g("SO4")
    frac_SALACL = fs_den > 0.0 ? g("SALACL") / fs_den : 0.0

    # — ice-surface coverages (Get_Theta_Ice HSF:842-884) —————————
    KLangC1 = (7.5e-5 * exp(4585.0 / sc.T)) / 2.7e14
    KLangC2 = (1.3e-5 * exp(4600.0 / sc.T)) / 3.0e14
    th_den = 1.0 + KLangC1 * g("HNO3") + KLangC2 * g("HCl")
    HNO3_theta = KLangC1 * g("HNO3") / th_den
    HCl_theta = KLangC2 * g("HCl") / th_den
    HBr_theta = min(4.14e-10 * g("HBr")^0.88, 1.0)

    return (f_Alk_SSA = f_Alk_SSA, f_Alk_SSC = f_Alk_SSC,
            f_Acid_SSA = 1.0 - f_Alk_SSA, f_Acid_SSC = 1.0 - f_Alk_SSC,
            SSA_is_Alk = SSA_is_Alk, SSC_is_Alk = SSC_is_Alk,
            SSA_is_Acid = !SSA_is_Alk, SSC_is_Acid = !SSC_is_Alk,
            phSSA1 = phSSA, phSSA2 = phSSA,
            H_conc_SSA = H_conc_SSA, H_conc_SSC = H_conc_SSC,
            Br_conc_SSA = Br_conc_SSA, Br_conc_SSC = Br_conc_SSC,
            Cl_conc_SSA = Cl_conc_SSA, Cl_conc_SSC = Cl_conc_SSC,
            Br_over_Cl_SSA = Br_over_Cl_SSA, Br_over_Cl_SSC = Br_over_Cl_SSC,
            frac_SALACL = frac_SALACL,
            HNO3_theta = HNO3_theta, HCl_theta = HCl_theta,
            HBr_theta = HBr_theta)
end

# ═════════════════════════════════════════════════════════════════════════════
# Segment ⑤b — the CLOUD halide family (Cld_Params + Henry + Get_Halide_
# CldConc + the Br/Cl split, 2026-11-03).  The residual half of the pinned-
# state dump's fix: after ⑤ the O3uptkByBrSAL* rows still ran 0.4-0.6× and
# ClNO2uptkByBrS* 0.15-0.2× — all three consume the cloud composition
# members this segment derives.  Call order in SetStateHet: Cld_Params
# (HSF:790) → Get_Theta_Ice (:800) → Halide_Conc (:803) — all UNCONDITIONAL,
# outside the SET_SO2 gate, so the capstone applies ⑤b in BOTH branches
# with the branch's OWN pHCloud (driver order :71-73: SET_SO2 ran first —
# gate-on ticks read the fresh −log10(HPLUS) write, gate-off ticks the
# SCF:1006-1007 entry zeroing pHCloud = 0).
# ═════════════════════════════════════════════════════════════════════════════

# henry_mod.F90 module constants (:53-55) — Henry's own set, NOT the
# GET_HPLUS/AQCHEM families above (three constant sets, never unified)
const HENRY_TREF = 298.15             # [K]
const HENRY_R    = 8.3144598          # [J K⁻¹ mol⁻¹]
const HENRY_ATM  = 101.325            # [kPa] (upstream's "[mPa (!)]" is wrong)

"""    _calc_kh(K0, CR, TK) -> KH [mol/(L·atm)]

CALC_KH verbatim (henry_mod.F90:111, on the module constants :53-55):
`KH = K0·exp(CR·(1/TK − 1/298.15))·R·TK/ATM`.  ★ K0 == 0 is the hard-fail
early return (:104-108): RC = −999, KH = −999, no abort — callers that
never check RC (SetStateHet's gamma chain, HSF:612) see the −999 flow
through.  Shared by ⑤b's `_l2g_halide` and ⑥'s gamma_SO2 chain (the one
Fortran home, henry_mod.F90 — extract 2026-11-04; bit-identical to the
former inline copies)."""
_calc_kh(K0::Float64, CR::Float64, TK::Float64) =
    K0 == 0.0 ? -999.0 :
    K0 * exp(CR * (1.0 / TK - 1.0 / HENRY_TREF)) * HENRY_R * TK / HENRY_ATM

"""    _calc_heff(pKa, pH, KH) -> HEFF [mol/(L·atm)]

CALC_HEFF verbatim (henry_mod.F90:199-202): HEFF = KH, dissociation boost
`(1 + 10^(pH−pKa))` only when `pH > 0 ∧ pKa > −100` (negative pKa allowed,
missing values −999 skipped)."""
function _calc_heff(pKa::Float64, pH::Float64, KH::Float64)
    HEFF = KH
    if pH > 0.0 && pKa > -100.0
        HEFF = KH * (1.0 + 10.0^(pH - pKa))
    end
    return HEFF
end

"""    _l2g_halide(K0, CR, pKa, TK, H2OLIQ, pH) -> L2G [1]

Compute_L2G_Local (HSF:1214-1276) = CALC_KH (henry_mod.F90:111) → CALC_HEFF
(:199-202) → L2G = HEFF·H2OLIQ, verbatim (through the shared `_calc_kh`/
`_calc_heff`, extracted 2026-11-04 — bit-identical arithmetic).  ★ The
pH > 0 gate is the box-relevant one: gate-off ticks carry pHCloud = 0 (the
SCF entry zeroing), and Calc_Heff's `pH > 0` test FAILS → NO dissociation
boost (HEFF = KH) — the halide cloud concs collapse to the plain-Henry
value, exactly the Fortran's gate-off arithmetic."""
function _l2g_halide(K0::Float64, CR::Float64, pKa::Float64, TK::Float64,
                     H2OLIQ::Float64, pH::Float64)
    return _calc_heff(pKa, pH, _calc_kh(K0, CR, TK)) * H2OLIQ   # HSF:1271
end

"""    statechain_cld(sc, c, pH_cloud) -> NamedTuple

Segment ⑤b — the cloud geometry + in-cloud halide composition family,
transcribed verbatim (validated to 16 digits against the K dump's pin row,
2026-11-03):

  Cld_Params     rateLawUtilFuncs.F90:281-417 — condensate volumes
                 VLiq = QL·AD/DENS_LIQ/vAir, VIce likewise (DENS 1e-3 /
                 0.91e-3 kg/cm³); rLiq marine 1e-3 (the box is 100 % ocean:
                 glue :318-319 FRLAND=0/FROCEAN=1 → the CLDR_MARI branch);
                 rIce Heymsfield-2014 3-branch α/β on T (:400-409), rIce =
                 0.5·α·exp(β·(T−273.15))/1e4; areas ALiq = 3·VLiq/rLiq,
                 aIce = 3·VIce/rIce·2.25 (Schmitt & Heymsfield's 9×
                 cross-section).  vAir = AIRVOL·1e6 = 1e6 cm³ (glue :331,
                 the 1 m³ box); AD = State_Met%AD = the glue-derived AIRDEN
                 (= segment ①'s `_airden`).  No-cloud exit (QL+QI ≤ 0 ∨
                 CLDF ≤ 0, :340-348): rLiq = 6e-4 CONT (the exit branch
                 ignores marine/land), rIce = 38.5e-4, areas 0.
  halide concs   Get_Halide_CldConc (HSF:1070-1141) — V_tot = SafeDiv(VLiq,
                 H%CldFr(clamped), 0) (the VIce/T2L line :1108 is commented
                 out upstream); V_tot < 1e-20 → both concs 0; per halide:
                 L2G → F_L = L2G/(1+L2G) → conc = F_L·total/(V_tot·AVO·1e-3)
                 [mol/L], with Cl⁻ (K0=1.0, CR=9000, pKa=−6.3) and Br⁻
                 (K0=0.75, CR=10200, pKa=−9.0) and totals HBr = C(HBr) +
                 0.7·C(BrSALA) + C(BrSALC) / HCl = C(HCl) + 0.7·C(SALACL) +
                 C(SALCCL) (HSF:949-950).
  the split      HSF:928-942 zero every member at ENTRY (so a failed guard
                 leaves 0, not a previous value), then Br/Cl_conc_CldG/A/C
                 = conc·component/denom only when denom > 0 (:957-971);
                 totals unconditional (:974-975); fracs and Br_over_Cl_Cld
                 guarded on their totals (:978-989, :1034-1035).

`pH_cloud` is THIS tick's pHCloud the Fortran member holds when Halide_Conc
runs (the capstone passes gate-on −log10(h) / gate-off 0.0).  NOT ported:
the HSO3/SO3 cloud speciation reads (SetStateHet :197-201) — formerly
deferred, now segment ⑤c (`statechain_siv`, fix ③ 2026-11-04)."""
function statechain_cld(sc::HetScenario, c, pH_cloud::Float64)
    hal = merge(sc.educt_conc, sc.chain_conc, c)   # state wins (as ⑤)
    g(nm) = get(hal, nm, 0.0)

    # — Cld_Params (rateLawUtilFuncs.F90:281-417) ————————————————————————
    airden = _airden(sc)                    # State_Met%AD (glue :329)
    VLiq = 0.0
    if sc.QL + sc.QICE <= 0.0 || sc.CldFr <= 0.0
        rLiq = 6.0e-4                       # CLDR_CONT (:317, exit branch)
        rIce = 38.5e-4                      # CLDR_ICE (:323)
        aLiq = 0.0
        aIce = 0.0
    else
        rLiq = 1.0e-3                       # CLDR_MARI (:320; marine box)
        VLiq = sc.QL * airden / 1.0e-3 / 1.0e6        # :374 (DENS_LIQ, vAir 1e6)
        VIce = sc.QICE * airden / 0.91e-3 / 1.0e6     # :375 (DENS_ICE)
        aLiq = 3.0 * VLiq / rLiq                       # :376
        if sc.T < 202.0                                # :400-409
            alpha, beta = 83.3, 0.0184
        elseif sc.T < 217.0
            alpha, beta = 9.1744e4, 0.117
        else
            alpha, beta = 308.4, 0.0152
        end
        rIce = 0.5 * alpha * exp(beta * (sc.T - 273.15)) / 1.0e4   # :412
        aIce = 3.0 * VIce / rIce * 2.25                            # :415
    end

    # — Halide_Conc entry zeroing (HSF:928-942) ——————————————————————————
    BrC_CldG = BrC_CldA = BrC_CldC = 0.0
    ClC_CldG = ClC_CldA = ClC_CldC = 0.0
    Br_conc = Cl_conc = 0.0
    # — Get_Halide_CldConc (HSF:1070-1141) ————————————————————————————————
    cldfr = min(max(sc.CldFr, 0.0), 1.0)    # H%CldFr (:175)
    V_tot = _safe_div(VLiq, cldfr, 0.0)     # :1109-1110
    if V_tot >= 1.0e-20                     # :1113 (else concs stay 0)
        HBr_tot = g("HBr") + 0.7 * g("BrSALA") + g("BrSALC")     # :949
        HCl_tot = g("HCl") + 0.7 * g("SALACL") + g("SALCCL")     # :950
        L2G = _l2g_halide(1.0, 9000.0, -6.3, sc.T, V_tot, pH_cloud)  # :1126
        F_L = L2G / (1.0 + L2G)
        Cl_conc = F_L * HCl_tot / (V_tot * AVO * 1.0e-3)            # :1131
        L2G = _l2g_halide(7.5e-1, 10200.0, -9.0, sc.T, V_tot, pH_cloud)  # :1134
        F_L = L2G / (1.0 + L2G)
        Br_conc = F_L * HBr_tot / (V_tot * AVO * 1.0e-3)            # :1139
    end
    # — the split (HSF:957-971; unconditional over the possibly-0 concs) —
    denom = g("HBr") + 0.7 * g("BrSALA") + g("BrSALC")
    if denom > 0.0
        BrC_CldG = Br_conc * g("HBr") / denom
        BrC_CldA = Br_conc * 0.7 * g("BrSALA") / denom
        BrC_CldC = Br_conc * g("BrSALC") / denom
    end
    denom = g("HCl") + 0.7 * g("SALACL") + g("SALCCL")
    if denom > 0.0
        ClC_CldG = Cl_conc * g("HCl") / denom
        ClC_CldA = Cl_conc * 0.7 * g("SALACL") / denom
        ClC_CldC = Cl_conc * g("SALCCL") / denom
    end
    # totals (:974-975) — unconditional
    Br_conc_Cld = BrC_CldA + BrC_CldC + BrC_CldG
    Cl_conc_Cld = ClC_CldA + ClC_CldC + ClC_CldG
    # fracs (:978-989) + Br/Cl (:1034-1035), guarded → entry-zeroed 0
    frac_Br_CldA = frac_Br_CldC = frac_Br_CldG = 0.0
    frac_Cl_CldA = frac_Cl_CldC = frac_Cl_CldG = 0.0
    Br_over_Cl_Cld = 0.0
    if Br_conc_Cld > 0.0
        frac_Br_CldA = BrC_CldA / Br_conc_Cld
        frac_Br_CldC = BrC_CldC / Br_conc_Cld
        frac_Br_CldG = BrC_CldG / Br_conc_Cld
    end
    if Cl_conc_Cld > 0.0
        frac_Cl_CldA = ClC_CldA / Cl_conc_Cld
        frac_Cl_CldC = ClC_CldC / Cl_conc_Cld
        frac_Cl_CldG = ClC_CldG / Cl_conc_Cld
    end
    if Cl_conc_Cld > 0.0
        Br_over_Cl_Cld = Br_conc_Cld / Cl_conc_Cld
    end

    return (aLiq = aLiq, rLiq = rLiq, aIce = aIce, rIce = rIce,
            Br_conc_Cld = Br_conc_Cld, Cl_conc_Cld = Cl_conc_Cld,
            frac_Br_CldA = frac_Br_CldA, frac_Br_CldC = frac_Br_CldC,
            frac_Br_CldG = frac_Br_CldG, frac_Cl_CldA = frac_Cl_CldA,
            frac_Cl_CldC = frac_Cl_CldC, frac_Cl_CldG = frac_Cl_CldG,
            Br_over_Cl_Cld = Br_over_Cl_Cld)
end

# ═════════════════════════════════════════════════════════════════════════════
# Segment ⑤c — the HSO3⁻/SO3²⁻ cloud speciation family (fix ③, 2026-11-04;
# docs/het_parity_closeout_design.md §5).  The ⑤/⑤b docstrings deferred
# exactly these reads; with the cloud composition live the residual HOBr
# family (dump rows 0.89-1.07, HOBrUptkByBrSALA 1.09-1.14× over 0.5-4 h)
# traced to the PLACEHOLDER literals this segment replaces: Gam_HOBr_Cld's
# k_tot = k_Cl+k_Br+2.6e7·HSO3_aq+5.0e9·SO3_aq (RLF:1734-1738) ran with
# 3e-6/5e-8 mol/L placeholders (~78+250 s⁻¹) where the real deplete t=0
# state carries ~7.5e-9/5.5e-13 (~0.18+2.8e-3 s⁻¹) — k_tot inflated ~19×,
# deflating every branch ratio and thinning the resistor for ALL six
# CloudHet-inline HOBr rows, and Gam_HOCl_Cld's k_SO3 = 2.8e5·TSO3_aq
# (RLF:2235) likewise for the HOCl cloud rows.
# ═════════════════════════════════════════════════════════════════════════════

"""
    statechain_siv(sc, c) -> (HSO3_aq, SO3_aq, TSO3_aq, frac_HSO3_aq,
                              frac_SO3_aq, HSO3m, SO3mm)

Segment ⑤c — the seven S(IV) cloud members SetStateHet derives from the
SET_SO2/sulfate chain (the fix ③ family; SCF =
fullchem_SulfurChemFuncs.F90, HSF = fullchem_HetStateFuncs.F90, both
14.8.0):

  HSO3_aq /    SCF:1010-1011 entry-init 1e-32 UNCONDITIONALLY, then the
  SO3_aq       gate-open writeback (:1575-1576) of AQCHEM_SO2's HSO3aq =
               SIV·XHSO3 / SO3aq = SIV·XSO3 (:3363/:3366) over SIV =
               FHCSO2·XSO2g·SO2·P (:3359) — every input already lives in
               `_kcl_chain` (state/aq_chain.jl), whose extended return carries
               SIV/hso3/so3.  Gate-off keeps the 1e-32 entry values (the
               VERBATIM convention, chosen over the equivalent design-doc
               "0": SetStateHet's consumers run on them either way and
               1e-32 is what State_Chm actually holds).
  TSO3_aq      HSF:199 — HSO3_aq + SO3_aq, unconditional.
  frac_*_aq    HSF:200-201 — SafeDiv(x, TSO3_aq, 0): exactly 0.5/0.5 on
               the gate-off 1e-32 pair, ~0.99994/6e-5 at the deplete t=0
               pin (pH 3.04 → HSO3⁻ dominates).
  HSO3m /      HSF:763-787 — SafeDiv(SafeDiv(x_aq·1e-3·AVO·QL·AIRDEN·
  SO3mm        1e-3, CLDF, 0), C(ind_SO2), 0), also unconditional (it
               runs on the 1e-32 entry values when the gate was off —
               ~1e-18 scale, numerically inert).  The inner quotient is
               x_aq·1e-3·AVO·LWC on the scenario's LWC carrier (segment
               ①'s QL·AIRDEN·1e-3/CLDF form — the same SafeDiv by the
               cloud fraction; ≤1 ulp off the HSF inline association).

Consumers (NO template edits — all already wired): Gam_HOBr_Cld reads
HSO3_aq/SO3_aq raw into k_tot and every branch denominator (RLF:1698-1750;
all six CloudHet-inline HOBr rows' kIIR1Ltd folds :1838/:1901/:1961/:2021/
:2081/:2141, plus HOBrUptkByHSO3m/SO3mm's brLiq :2168/:2201), Gam_HOCl_Cld
reads TSO3_aq (RLF:2235), the HOCl SO2 rows branch on frac_*_aq (:2471/
:2500) and multiply the HSO3m/SO3mm tail after kIIR1Ltd (:2479/:2508) —
gammas.jl/terms.jl/uptake.jl resolve them from the scenario per tick.

Precondition: `sc` carries the gate-consistent members — phCloud (gate-on
−log10(h) / gate-off 0.0) and the ①-derived LWC — exactly what the capstone
passes; `_kcl_chain` re-tests the entry gate on them (gate-on it always
reopens: pH ≥ 1 > 0, LWC > 1e-20, SO2 v/v > 1e-20).  `c` is the state dict
[molec/cm³] the refresh walk hands the scenario closure."""
function statechain_siv(sc::HetScenario, c)
    ch = _kcl_chain(sc, c)
    so2c = get(c, "SO2", 0.0)                # C(ind_SO2) (HSF:771/:785)
    # gate-off: State_Chm holds the SCF:1010-1011 entry values — SetStateHet
    # derives every member on them regardless (all copies UNCONDITIONAL)
    hso3 = ch === nothing ? 1.0e-32 : ch.hso3
    so3  = ch === nothing ? 1.0e-32 : ch.so3
    tso3 = hso3 + so3                                          # HSF:199
    f_hso3 = _safe_div(hso3, tso3, 0.0)                        # HSF:200
    f_so3  = _safe_div(so3, tso3, 0.0)                         # HSF:201
    hso3m = _safe_div(hso3 * 1.0e-3 * AVO * sc.LWC, so2c, 0.0) # HSF:763-772
    so3mm = _safe_div(so3 * 1.0e-3 * AVO * sc.LWC, so2c, 0.0)  # HSF:777-786
    return (HSO3_aq = hso3, SO3_aq = so3, TSO3_aq = tso3,
            frac_HSO3_aq = f_hso3, frac_SO3_aq = f_so3,
            HSO3m = hso3m, SO3mm = so3mm)
end

