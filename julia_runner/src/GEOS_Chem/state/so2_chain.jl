# ═════════════════════════════════════════════════════════════════════════════
# Segment ⑥ — the gamma_SO2 derivation chain (fix ②, 2026-11-04; design doc
# docs/het_parity_closeout_design.md §4).  Same Fortran home as ⑤/⑤b
# (SetStateHet's AEROSOL channel): the five SO2uptkBy* uptake γ's, each a
# resistor model γ = 1/(1/MACOEFF + val2/val3) over Henry partitioning,
# aqueous S(IV) speciation, ionic-strength corrections and the Fuchs
# ReactoDiff_Corr — transcribed verbatim from HSF.
# ═════════════════════════════════════════════════════════════════════════════

# ★ BOX gas constants — the KPP box fills gckpp's FOUR_RGASLATM_T /
# EIGHT_RSTARG_T from ITS OWN literals (kpp_box_driver.F90:189-190,
# fill_met_globals :1026-1027; t0_hetrow_dump.F90:86-87), NOT
# physconstants (RSTARG 8.3144598) and NOT common.jl (RSTARG 8.31446 /
# RGASLATM 8.206e-2 — 3.7e-4 rel off the box values; reusing them would
# miss every gamma mirror).  Segment-local, per the two-constant-sets
# doctrine (§2 item 3): a third Fortran home, its own literals.
const BOX_RGASLATM_L = 8.2057e-2     # [L·atm/(mol·K)] — FOUR_RGASLATM_T/4/T
const BOX_RSTARG_L   = 8.3145        # [J/(mol·K)]     — EIGHT_RSTARG_T/8/T
# the glue's PMID_DRY rides PhysConstants RSTARG (kpp_box_host_glue.F90:327-
# 328) — ★ deliberately NOT statechain_met's common.jl RSTARG (8.31446,
# 2.4e-8 rel): two Fortran homes again.  SIV_a ∝ PATM.
const GLUE_RSTARG    = 8.3144598
const R_HSF          = 0.08205       # HSF:147 local R [atm·L/(mol·K)]
const INV_T297_HSF   = 1.0 / 297.0   # HSF:148 Inv_T297 (kTMI6/kTMI7)
const KSP_FEOH3_HSF  = 2.6e-38       # HSF:164 KspFeOH3
const KSP_MNOH2_HSF  = 1.6e-13       # HSF:165 KspMnOH2
# species-database Henry constants (glue ruling C, kpp_box_host_glue.F90:
# 258-269 pushes SpcData Henry_K0/CR into HENRY_K0/CR).  ★ NO2 carries NO
# Henry_K0/CR in the 14.8.0 species_database.yml ⇒ the glue fills 0 ⇒
# CALC_KH's K0==0 early return gives KH_NO2 = −999 (henry_mod.F90:104-108),
# and HSF:612 NEVER checks RC — the −999 flows into gamma_NO2 verbatim,
# which comes out NEGATIVE so Ars_L1k's signed γ<1e-30 guard zeroes the
# row (KPP r_887 = 0 at every state).  Transcribed as-is; inventing a
# Henry constant for NO2 would leave a wrong nonzero row.
const HENRY_K0_H2O2_HSF = 8.3e4
const HENRY_CR_H2O2_HSF = 7400.0
const HENRY_K0_O3_HSF   = 1.01325e-2
const HENRY_CR_O3_HSF   = 2800.0
const HENRY_K0_NO2_HSF  = 0.0        # absent in the DB — the −999 trap
const HENRY_CR_NO2_HSF  = 0.0
const MW_SO2_G          = 64.04      # species_database.yml SO2 MW_g

"""    statechain_so2_gammas(sc, c) -> (gamma_SO2_TMI, gamma_SO2_H2O2,
                                      gamma_SO2_O3, gamma_SO2_NO2,
                                      gamma_SO2_CH2O)

Segment ⑥ — the five SO2uptkBy* uptake γ's, HSF:290-749 verbatim (consumer
fullchem_RateLawFuncs.F90:1195-1315 = RCONST 884-888; the YAML rows' γ refs
resolve these scenario fields at refresh tick).  Every γ is the resistor
form `1/(val1 + val2/val3)`: val1 = 1/MACOEFF (mass accommodation), val2 =
speed/((4·R·H)·√(D_a·kchem)) (gas+Henry film), val3 = ReactoDiff_Corr
(AeroRadi(SUL), √(D_a/kchem)) (Fuchs sphere correction) — each family's
own kchem:

  TMI   HSF:428-493 — kTMI6·Hplus_a^-0.74·(MnII_a·FeIII_a) (pH ≤ 4.2
        branch; kTMI7·Hplus_a^0.67 else), ionic ff 10^(-4√I/(1+√I));
        HEFF = the same inline HCSO2_a formula as :255-257 (the :463-465
        K0/CR/pKa reads are dead — recomputed before use)
  H2O2  HSF:495-552 — (kH2O2·Hplus_a·HSO3aq_a)/(1+13·Hplus_a) [M⁻¹s⁻¹],
        kH2O2 on 1/298.0 (:507 — ★ NOT 298.15), ff the Cai A/B/Beta form;
        ★ val1H2O2 = 1/MACOEFF_SO2 (:504 — SO2's coefficient, not
        H2O2's; numerically equal, transcribed verbatim); KH via CALC_KH
        (species DB 8.3e4/7400) → CALC_HEFF(pKa 11.75) — pH_a = 0 fails
        the pH>0 gate ⇒ NO boost, HEFF = KH; the l_r/val3 terms use
        D_aSO2 (the SO2 diffusivity), not a peroxide one
  O3    HSF:554-599 — (KO0·SO2aq_a + kO1·HSO3aq_a + kO2·SO3aq_a)·
        (1+1.94·IONIC_cMAX), plain KH_O3 (CALC_KH, DB 1.01325e-2/2800 —
        no CALC_HEFF), D_aO3 = 1.10e-2·exp(−1896/T)
  NO2   HSF:601-644 — kNO2·SIV_a (kNO2 = 2.0e6 on the pH<5 branch;
        1.67e7 above 5.8, linear between), KH_NO2 = −999 (see the const
        block) ⇒ γ < 0 ⇒ the row's Ars_L1k γ<1e-30 guard zeroes it
  CH2O  HSF:646-714 — (k9·HSO3aq_a + k10·SO3aq_a)·ff (Cai form),
        KH_CH2O = 2.5·exp(21.6·tref) inline; Khc1 (:679) is computed and
        never used — dead, noted for line correspondence

Shared aqueous frame (HSF:243-308): the AQCHEM-form tref = 298.15/T−1 and
Ks1/Ks2/HCSO2_a locals (1.30e-2/6.75, 6.31e-8/5.05, 1.22/10.55 — the same
VALUES as state/aq_chain.jl's `_kcl_chain` set but HSF's own home, so function-LOCAL
here, shadowing nothing: the module-level Ks1/Ks2 are the GET_HPLUS set),
HEFF_a, the S(IV) speciation fractions XSO2aq/XHSO3/XSO3 (:267-269),
SIV_a = HEFF_a·XSO2g_a·H%SO2·PATM (:281) with H%SO2 = C(SO2)·CNVFAC (:237,
the glue isomorphism) and PATM on the glue's PhysConstants RSTARG (:264 —
GLUE_RSTARG above).

★ Frame artifacts (the KPP box IS the comparison target — derive, don't
replay; each collapses a whole block, all documented §6.5-style):
  pH_a = 0     AteAeropH never filled (:161) ⇒ Hplus_a = 1 mol/L,
               hydroxide = 1e-14 (:162-163) — the same class as ⑤'s
               H_conc_SSA and the capstone's KaqHMS h_a; CALC_HEFF boost
               OFF, kNO2 pH<5 branch, kchemTMI pH≤4.2 branch, H2O2
               denominator 1+13 = 14
  ALWC = 0     AteAeroH2O never filled (:272-278, µg/m³ → m³/m³ ×1e-12;
               the timeline's aWater/xH2O columns are different arrays)
               ⇒ the ENTIRE aerosol Fe/Mn block (:310-425) is skipped by
               its ALWC>0 guards ⇒ MnII_a = FeIII_a = 0 ⇒ kchemTMI = 0 ⇒
               gamma_TMI = 1/(1/0.11) = MACOEFF_SO2 exactly; also
               XSO2g_a = 1.  The block is transcribed in full under its
               guards (PM2.5 dust 0.546·bin4 + Cai Mn_nat 3.0e-3 — ★ NOT
               segment ③'s all-bins/Fe÷50 SET_SO2 family; pFe via
               chain_conc) so a future filled AteAeroH2O lights it up.
               `MnII = Mn_d` (:413) reads a never-assigned local and
               stores nowhere — dead upstream, not ported.
  SO2 < 0      Julia-only robustness clamp on SIV_a (max(·,0)) — the
               Rodas5P zero-crossing at fuel exhaustion; the kchem = 0
               SafeDiv branch's own limits, NOT a Fortran path (KPP's SO2
               never goes negative; its SQRT(negative) would be NaN)
  IONIC_a = 0  AteIONIC never filled (:298) ⇒ every ionic-strength ff is
               exactly 1 (caps transcribed anyway: aMAX 1, eMAX 5,
               cMAX 1.2, bMAX 16)
  speed        √(EIGHT_RSTARG_T/(π·M_SO2))·100 on the BOX literals
               (BOX_RSTARG_L; M_SO2 = 64.04e-3), NOT common.jl RSTARG

Domain: the five H%gamma_SO2_* members are written UNCONDITIONALLY
(HSF:745-749 — SetStateHet, outside the SET_SO2 gate), so the capstone
applies this segment in BOTH branches.  The RH≥50 gate at :736-742 guards
ONLY the State_Chm%GammaSO2 EXPORT (a diagnostic the box never reads) —
deliberately NOT ported; the rows carry their own `rh>=50` YAML gate.

Validated against the KPP pinned-state dump (2026-11-04): at the pin state
(T 298, NUMDEN 2.4627323169656582e19, SO2 9.850929109191465e9, SUL/ORC
2e-7/5e-7 cm²/cm³, r 0.8e-5 cm) the chain gives γ_TMI = 1/(1/0.11),
γ_H2O2 ≈ 5.8157e-7, γ_O3 ≈ 2.8581e-14, γ_NO2 ≈ −8.2520e-9, γ_CH2O ≈
5.1375e-22 — reproducing ALL five KPP RCONST pin rates (r_886 5.7738279061970966e-04,
r_884 3.2427751079456192e-19, r_885 1.5936582528542024e-26, r_887 0,
r_888 2.8646286086837995e-34) to ≤3e-9 rel."""
function statechain_so2_gammas(sc::HetScenario, c)
    TK = sc.T
    # — the frame's degenerate host inputs (see docstring) ——————————————
    pH_a = 0.0                                   # AteAeropH never filled
    Hplus_a = 10.0^(-pH_a)                       # :162 — exactly 1 mol/L
    hydroxide = 10.0^(-14.0 + pH_a)              # :163 — exactly 1e-14
    ALWC = 0.0                                   # AteAeroH2O never filled
    IONIC_a = 0.0                                # AteIONIC never filled
    # — shared aqueous frame (HSF:243-308) ————————————————————————————————
    tref = 298.15 / TK - 1.0                     # T298_over_TK_m1 (:245)
    Ks1 = 1.30e-2 * exp(6.75 * tref)             # :250 (HSF locals — NOT
    Ks2 = 6.31e-8 * exp(5.05 * tref)             # :251  the GET_HPLUS set)
    HCSO2_a = 1.22 * exp(10.55 * tref)           # :255
    HEFF_a = HCSO2_a * (1.0 + Ks1 / Hplus_a + Ks1 * Ks2 / (Hplus_a * Hplus_a))
    airden = _airden(sc)                         # State_Met%AIRDEN (glue)
    PATM = airden * GLUE_RSTARG * TK * 10.0 / AIRMW_GEOS / 1013.25   # :264
    cnvfac = 1.0e3 * AIRMW_GEOS / (airden * AVO) # :160
    SO2_vv = get(c, "SO2", 0.0) * cnvfac         # H%SO2 (:237)
    XSO2g_a = 1.0 / (1.0 + HEFF_a * R_HSF * TK * ALWC)                # :280
    SIV_a = HEFF_a * XSO2g_a * SO2_vv * PATM     # :281
    # ★ Julia-side robustness guard (documented deviation, 2026-11-04):
    # SO2_vv tracks the LIVE tracer, and Rodas5P crosses zero at fuel
    # exhaustion (the pre-fix deplete box ended at SO2 = −7.5e3 — a solver
    # artifact ~12 orders under the 1.22e9 state); a negative SIV_a would
    # make every kchemH2O2/O3/NO2/CH2O negative and sqrt() throw where the
    # Fortran's own SQRT(negative-real) path yields NaN — a state the KPP
    # reference never visits (its SO2 stays ≥ +1.7e-6).  Clamping SIV_a at
    # 0 reproduces the Fortran's own kchem = 0 SafeDiv branch (no gas SO2
    # → no aqueous S(IV) → γ = macoeff-only), the continuous limit.
    SIV_a = max(SIV_a, 0.0)
    XSO2aq_a = 1.0 / (1.0 + Ks1 / Hplus_a + Ks1 * Ks2 / (Hplus_a * Hplus_a))
    XHSO3_a = 1.0 / (1.0 + Hplus_a / Ks1 + Ks2 / Hplus_a)             # :268
    XSO3_a = 1.0 / (1.0 + Hplus_a / Ks2 + Hplus_a * Hplus_a / (Ks1 * Ks2))
    HSO3aq_a = SIV_a * XHSO3_a                   # :284 [M]
    SO3aq_a = SIV_a * XSO3_a                     # :287 [M]
    SO2aq_a = SIV_a * XSO2aq_a                   # :288 [M]
    # — constants shared by the five resistors (HSF:290-308) ————————————
    MACOEFF_SO2 = 0.11                           # :291
    MACOEFF_NO2 = 2.0e-4                         # :292
    MACOEFF_O3 = 2.0e-3                          # :293
    MACOEFF_CH2O = 0.04                          # :295
    M_SO2 = MW_SO2_G * 1.0e-3                    # :301 = :460
    four_rglatm = 4.0 * BOX_RGASLATM_L * TK      # FOUR_RGASLATM_T (box)
    speed = sqrt(8.0 * BOX_RSTARG_L * TK / (pi * M_SO2)) * 100.0      # :302
    D_aSO2 = 1.32e-5                             # :305 = :466
    D_aO3 = 1.10e-2 * exp(-1896.0 / TK)          # :306
    D_aNO2 = 2.0e-5                              # :307
    D_aCH2O = 1.52e-6                            # :308
    xR_SUL = sc.xRadi[_SURF_IDX["SUL"]]          # AeroRadi(SUL) (:485 …)

    # — aerosol Fe/Mn block (HSF:320-425): every dissolved branch sits —
    #   behind an ALWC > 0 guard, so the box frame (ALWC = 0) skips them
    #   all — MnII_a = FeIII_a = 0, gamma_TMI's aqueous term 0.  PM2.5
    #   dust (:320-329 — bins 1-3 + 0.546·bin4, DSTbin1's MW_g — the same
    #   DB value as ③'s MW_DST_G), Cai Mn_nat (:339 — 3.0e-3 of dust, NOT
    #   segment ③'s Fe/50), pFe via chain_conc (:342-347, ruling B — the
    #   same read as ③ :150; AD/AIRVOL = AIRDEN in the box). ————————————
    _conc = merge(sc.chain_conc, c)              # chain-only species (③'s
    g(nm) = get(_conc, nm, 0.0)                  #   ruling-B pattern)
    DUST_PM25 = (g("DSTbin1") + g("DSTbin2") + g("DSTbin3") +
                  g("DSTbin4") * 0.546) * 1.0e15 * MW_DST_G / AVO
    Fe_nat = DUST_PM25 * 35.0e-3                 # :334
    Mn_nat = DUST_PM25 * 3.0e-3                  # :339 (Cai et al.)
    Fe_ant = get(sc.chain_conc, "pFe", 0.0) * cnvfac * 1.0e12 * airden /
             (AIRMW_GEOS / MW_PFE_G)             # :342-347
    Mn_ant = Fe_ant / 10.0                       # :351 (code /10)
    Mn_tot = Mn_ant + Mn_nat                     # :354
    Fe_tot = Fe_ant + Fe_nat                     # :355 (unused downstream)
    Mn_d_a = 0.0                                 # :363
    MnII_max = 0.0                               # :312
    if ALWC > 0.0                                # :364 — dead in the box
        MnII_max = Mn_tot * 1.0e-9 / 54.94 / ALWC * 1.0e-3
        MnII_max = MnII_max * 0.5                # :367-368
        Mn_d_a = min(KSP_MNOH2_HSF / hydroxide^2, MnII_max)   # :370-373
    end
    Fe_d_a = 0.0                                 # :378
    FeIII_max = 0.0                              # :312
    if ALWC > 0.0                                # :379 — dead in the box
        Fe_d_ant_a = Fe_ant * 1.0e-9 / MW_PFE_G / ALWC * 1.0e-3
        Fe_d_nat_a = Fe_nat * 1.0e-9 / MW_PFE_G / ALWC * 1.0e-3
        FeIII_max = (Fe_d_ant_a * 0.1) + (Fe_d_nat_a * 0.1)   # :395 (★ the
        if sc.SUNCOS > 0.0                       #  solubility split is NOT
            FeIII_max = FeIII_max * 0.1          #  ③'s 10 %/1 % — both 0.1)
        else
            FeIII_max = FeIII_max * 0.9          # :397-405
        end
        Fe_d_a = min(KSP_FEOH3_HSF / hydroxide^3, FeIII_max)  # :407-408
    end
    MnII_a = Mn_d_a                              # :414
    FeIII_a = Fe_d_a                             # :415

    # — resistor shared pieces ————————————————————————————————————————————
    inv_tk = 1.0 / TK                            # :244 Inv_TK
    # gamma = 1/(val1 + val2/val3), Fortran's own SafeDiv chain (:492-493)
    resistor(val1, val2, val3) =
        _safe_div(1.0, val1 + _safe_div(val2, val3, 0.0), 0.0)
    val2(speed, fourRH, kchem) =                 # :477-478 form
        _safe_div(speed, (fourRH) * sqrt(D_aSO2 * kchem), 0.0)

    # — TMI (HSF:428-493) —————————————————————————————————————————————————
    val1TMI = 1.0 / MACOEFF_SO2                  # :432
    IONIC_aMAX = min(IONIC_a, 1.0)               # :434-437
    ff = 10.0^(-4.0 * (sqrt(IONIC_aMAX) / (1.0 + sqrt(IONIC_aMAX))))  # :443
    kTMI6 = 3.72e7 * exp(-8431.6 * (inv_tk - INV_T297_HSF))            # :448
    kTMI7 = 2.51e13 * exp(-8431.6 * (inv_tk - INV_T297_HSF))           # :449
    if pH_a <= 4.2                               # :451 (the box branch)
        kchemTMI = kTMI6 * Hplus_a^(-0.74) * (MnII_a * FeIII_a)
    else
        kchemTMI = kTMI7 * Hplus_a^0.67 * (MnII_a * FeIII_a)
    end
    kchemTMI = kchemTMI * ff                     # :458
    HEFF = HCSO2_a * (1.0 + Ks1 / Hplus_a + Ks1 * Ks2 / (Hplus_a * Hplus_a))
    dummy = _safe_div(D_aSO2, kchemTMI, 0.0)     # :479
    l_r = sqrt(dummy)
    val3TMI = l_r > 0.0 ? _reactodiff_corr(xR_SUL, l_r) : 0.0          # :483
    gammaTMI = resistor(val1TMI, val2(speed, four_rglatm * HEFF, kchemTMI),
                        val3TMI)

    # — H2O2 (HSF:495-552) ————————————————————————————————————————————————
    IONIC_eMAX = min(IONIC_a, 5.0)               # :498-501
    val1H2O2 = 1.0 / MACOEFF_SO2                 # ★ :504 — SO2's macoeff
    kH2O2 = 7.45e7 * exp(-4430.0 * (inv_tk - 1.0 / 298.0))  # :506 (298.0!)
    kchemH2O2 = (kH2O2 * Hplus_a * HSO3aq_a) / (1.0 + 13.0 * Hplus_a)
    A = 0.509; B = 0.17; Beta = 0.18             # :512-514
    ff = 10.0^(-(2.0 * A * sqrt(IONIC_eMAX)) / (1.0 + B * sqrt(IONIC_eMAX)) +
               2.0 * Beta * IONIC_eMAX)          # :515-517
    kchemH2O2 = kchemH2O2 * ff                   # :519
    dummy = _safe_div(D_aSO2, kchemH2O2, 0.0)    # :522 (★ D_aSO2 here)
    l_r = sqrt(dummy)
    val3H2O2 = l_r > 0.0 ? _reactodiff_corr(xR_SUL, l_r) : 0.0          # :526
    KH_H2O2 = _calc_kh(HENRY_K0_H2O2_HSF, HENRY_CR_H2O2_HSF, TK)        # :536
    HEFF_H2O2 = _calc_heff(11.75, pH_a, KH_H2O2) # :539 — pH 0: no boost
    gammaH2O2 = resistor(val1H2O2,
                         val2(speed, four_rglatm * HEFF_H2O2, kchemH2O2),
                         val3H2O2)

    # — O3 (HSF:554-599) —————————————————————————————————————————————————
    IONIC_cMAX = min(IONIC_a, 1.2)               # :557-560
    val1O3 = 1.0 / MACOEFF_O3                    # :563
    KH_O3 = _calc_kh(HENRY_K0_O3_HSF, HENRY_CR_O3_HSF, TK)              # :569
    KO0 = 2.40e4                                 # :571
    kO1 = 3.49e12 * exp(-4.83e3 / TK)            # :572
    kO2 = 7.32e14 * exp(-4.03e3 / TK)            # :573
    # :575 — HSF writes the expression as (KO0·SO2aq) + (KO1·HSO3aq) +
    # (KO2·SO3aq); Fortran is case-INsensitive, so its KO1/KO2 are the
    # kO1/kO2 above and KO0 is a distinct live constant on the SO2aq term
    # (validated at the KPP pin: the KO0-live form reproduces r_885 to
    # 2.9e-9 rel, a hypothetical dead-KO0 form is off 11.5×).
    kchemO3 = (KO0 * SO2aq_a) + (kO1 * HSO3aq_a) + (kO2 * SO3aq_a)      # :575
    ff = 1.0 + 1.94 * IONIC_cMAX                 # :578-579 (b1 = 1.94)
    kchemO3 = kchemO3 * ff
    dummy = _safe_div(D_aO3, kchemO3, 0.0)       # :585
    l_r = sqrt(dummy)
    val3O3 = l_r > 0.0 ? _reactodiff_corr(xR_SUL, l_r) : 0.0            # :589
    val2O3 = _safe_div(speed,
                       (four_rglatm * KH_O3) * sqrt(D_aO3 * kchemO3), 0.0)
    gammaO3 = resistor(val1O3, val2O3, val3O3)

    # — NO2 (HSF:601-644) —————————————————————————————————————————————————
    val1NO2 = 1.0 / MACOEFF_NO2                  # :606
    KH_NO2 = _calc_kh(HENRY_K0_NO2_HSF, HENRY_CR_NO2_HSF, TK)  # −999     :612
    if pH_a < 5.0                                # :614 (the box branch)
        kNO2 = 2.0e6
    elseif pH_a > 5.8
        kNO2 = 1.67e7
    else                                         # :620-622 (unreachable
        kNO2 = 2.0e6 + (pH_a - 5.0) * (1.67e7 - 2.0e6) / (5.8 - 5.0)
    end
    kchemNO2 = kNO2 * SIV_a                      # :625
    dummy = _safe_div(D_aNO2, kchemNO2, 0.0)     # :630
    l_r = sqrt(dummy)
    val3NO2 = l_r > 0.0 ? _reactodiff_corr(xR_SUL, l_r) : 0.0           # :634
    val2NO2 = _safe_div(speed,
                        (four_rglatm * KH_NO2) * sqrt(D_aNO2 * kchemNO2),
                        0.0)                     # :628 — negative (−999)
    gammaNO2 = resistor(val1NO2, val2NO2, val3NO2)

    # — CH2O (HSF:646-714) ————————————————————————————————————————————————
    IONIC_bMAX = min(IONIC_a, 16.0)              # :651-654
    val1CH2O = 1.0 / MACOEFF_CH2O                # :656
    KH_CH2O = 2.5 * exp(21.6 * tref)             # :660
    Khc1 = 2.53e3 * exp(13.48 * tref)            # :679 — computed, never
    #   used (the HCHO-diol equilibrium ratio, dead upstream; line ref)
    k9 = 7.9e2 * exp(-4.9e3 / TK)                # :683
    k10 = 2.5e7 * exp(-1.8e3 / TK)               # :684
    kchemCH2O = (k9 * HSO3aq_a) + (k10 * SO3aq_a) # :685
    A = 0.509; B = 0.17; Beta = 0.18             # :688-690
    ff = 10.0^(-(2.0 * A * sqrt(IONIC_bMAX)) / (1.0 + B * sqrt(IONIC_bMAX)) +
               2.0 * Beta * IONIC_bMAX)          # :691-693
    kchemCH2O = kchemCH2O * ff                   # :695
    dummy = _safe_div(D_aCH2O, kchemCH2O, 0.0)   # :700
    l_r = sqrt(dummy)
    val3CH2O = l_r > 0.0 ? _reactodiff_corr(xR_SUL, l_r) : 0.0          # :704
    val2CH2O = _safe_div(speed,
                         (four_rglatm * KH_CH2O) * sqrt(D_aCH2O * kchemCH2O),
                         0.0)
    gammaCH2O = resistor(val1CH2O, val2CH2O, val3CH2O)

    return (gamma_SO2_TMI = gammaTMI, gamma_SO2_H2O2 = gammaH2O2,
            gamma_SO2_O3 = gammaO3, gamma_SO2_NO2 = gammaNO2,
            gamma_SO2_CH2O = gammaCH2O)          # HSF:745-749 (both gates)
end

# ═════════════════════════════════════════════════════════════════════════════
# The composition capstone — Gap 3 Task 4 (2026-11-03).  Exported.
# ═════════════════════════════════════════════════════════════════════════════

"""    statechain(sc, c) -> HetScenario

The SET_SO2 state-derivation chain composed: segments ①-④ applied to a
base scenario against the per-tick state dict `c` [molec/cm³] — the layer
refresh's own read, so `(t, c) -> statechain(sc_base, c)` is the intended
seam use (scenario_applier's 2-arg arity).

Gate — the SET_SO2 entry gate (SCF:1078-1085), the same predicate
`_kcl_chain` re-tests downstream on the OVERRIDDEN scenario: FC > 1e-4 ∧
T > 258 ∧ LWC(①) > 1e-20 ∧ SO2·(1/NUMDEN) > MINDAT_VV.  The ①-DERIVED
LWC is gated, not `sc.LWC`; there is no `h > 0` term here (h is what the
gate-ON branch computes — the Fortran tests the SO2 v/v floor before it
ever solves for pH).  Gate OFF → phCloud = 0.0 (SCF's UNCONDITIONAL entry
zeroing :1006-1007 — falsifies the earlier previous-tick-persistence
reading of SCF:1081-1085; the K dump pins pHCloud = 0 at the gate-off
hours) and H_conc_lCl = 1.0 = 10⁰ on it; MnII/FeIII keep base (SET_SO2
writes them gate-on only and the zeroing list spares them — persistence
is genuinely theirs), but LWC carries the ①-derived value: a dry QL≈0
drives it ≤1e-20, closing `_kcl_chain`'s consumer gate (state/aq_chain.jl) → the
six K_CLD rows are structurally zero — faithful to the Fortran's
unconditional K_CLD entry zeroing (SCF:1006-1034).  Gate ON → ② ions →
③ metals → ④ the GET_HPLUS Newton with SO2_AfterSS = SO2·CNVFAC passed
through the `SO2` KEYWORD (the c4 ruling — SO2 is a state tracer, read
from `c` exactly as `_kcl_chain` reads it) — then phCloud = −log10(h)
(SCF:1259) and the derived cloud fields override the base.  Segments ⑤
(halides), ⑤b (cloud family), ⑤c (the HSO3⁻/SO3²⁻ speciation members,
fix ③) and ⑥ (the five SO2uptkBy* γ's) apply in BOTH branches — their
Fortran home is SetStateHet, unconditional (see their docstrings).  ⑤c
runs on the gate-consistent intermediate (phCloud/LWC overridden, the
values the refresh-time `_kcl_chain` closures re-derive on the returned
scenario); gate-off it lands on the SCF:1010-1011 entry values (1e-32,
fracs exactly 0.5 — inert, never the placeholder literals).

KaqHMS/KaqHMS2 derive in BOTH branches — their Fortran home is SetHetState's
AEROSOL channel (fullchem_HetStateFuncs.F90 :717-731), which sits OUTSIDE
the SET_SO2 gate:  KaqHMS = KHMS(T)·Kw1(T)/Hplus_a (:724),  KaqHMS2 =
KHMS2(T)·dOH with dOH = 10^(−14+pH_a)/RHO_num (:163, :730-731), over the
file's precomputed T298_over_TK_m1 = 298.15/T − 1 (the same AQCHEM-tref
form aq_chain.jl's KHMS/Kw1/KHMS2 carry; NOT the GET_HPLUS exp(D·(1/T − 1/298))
set above).  ★ pH_a = State_Chm%AteAeropH, which the KPP box closure NEVER
fills: pH_a = 0 → Hplus_a = 1 mol/L, hydroxide = 1e-14 — the documented
artifact, spec §6.5 ruling (a); real aerosol pH is Gap 4.  At the t=0
oracle state (T = 298) this yields KaqHMS = 3.5325e-11 / KaqHMS2 =
1.0733e-25 — the host_t0_rates.csv archive values, NOT the het_box driver's
so2mp literals (3.6e-7 / 1.08e-21), which assumed pH_a = 4.  RHO_num =
State_Met%AIRNUMDEN (:159) — the scenario's NUMDEN carrier."""
function statechain(sc::HetScenario, c)
    met = statechain_met(sc)                      # ① LWC/AIRDEN/P_atm
    so2 = get(c, "SO2", 0.0)                      # state read, like _kcl_chain
    # — KaqHMS/KaqHMS2, both branches (AEROSOL channel, outside the gate) —
    tref = 298.15 / sc.T - 1.0                    # T298_over_TK_m1 (:718)
    KHMS  = 3.6e3 * exp(-15.09 * tref)
    Kw1   = 1.0e-14 * exp(-22.51 * tref)
    KHMS2 = 2.65e8 * exp(-5.03 * tref)
    pH_a = 0.0                                    # AteAeropH never filled (§6.5 a)
    Hplus_a   = 10.0^(-pH_a)                      # :162 — exactly 1 mol/L
    hydroxide = 10.0^(-14.0 + pH_a)               # :163 — exactly 1e-14
    dOH = hydroxide / sc.NUMDEN                   # :730 (RHO_num = NUMDEN, :159)
    KaqHMS  = KHMS * (Kw1 / Hplus_a)              # :724
    KaqHMS2 = KHMS2 * dOH                         # :731
    # — ⑤ halide/sea-salt composition, both branches (HSF:800/:803,
    #   outside the SET_SO2 gate — see statechain_halides) ————————————
    hal = statechain_halides(sc, c)
    # — ⑥ the five SO2uptkBy* uptake γ's, both branches (HSF:745-749,
    #   SetHetState-domain — outside the SET_SO2 gate; the RH≥50 export
    #   gate :736-742 is NOT ported, the rows carry their own YAML gate —
    #   see statechain_so2_gammas) ————————————————————————————————————————
    gam = statechain_so2_gammas(sc, c)
    # — the SET_SO2 entry gate (SCF:1078-1085) on the ①-derived LWC ————
    if sc.CldFr > 1.0e-4 && sc.T > 258.0 && met.LWC > 1.0e-20 &&
       so2 * (1.0 / sc.NUMDEN) > MINDAT_VV
        ions = statechain_ions(sc, c, met.LWC)    # ② the ten ion inputs
        mets = statechain_metals(sc, ions.DUST)   # ③ Mn(II) / Fe(III)
        cnvfac = 1.0e3 * AIRMW_GEOS / (met.AIRDEN * AVO)   # SCF:1024
        h = get_hplus(met.P_atm, sc.T, met.LWC, ions;     # ④ the Newton
                      SO2 = so2 * cnvfac)         # SO2_AfterSS (:1026, keyword)
        # pHCloud = −log10(HPLUS) — SCF:1259 verbatim, the write SetStateHet
        # reads same-tick (driver :71-73); H_conc_lCl = 10^(−pHCloud) (HSF:
        # 213) — the Fortran's full round trip, kept bit-for-bit.
        pH_cloud = -log10(h)
        cld = statechain_cld(sc, c, pH_cloud)   # ⑤b on the gate-on pH
        # ⑤c the S(IV) speciation members on the gate-consistent scenario
        # (_kcl_chain re-opens on the derived phCloud/LWC — the same values
        # the refresh-time closures see on the returned scenario)
        siv = statechain_siv(with_overrides(sc; phCloud = pH_cloud,
                                            LWC = met.LWC), c)
        return with_overrides(sc; LWC = met.LWC, phCloud = pH_cloud,
                              MnII = mets.MnII, FeIII = mets.FeIII,
                              KaqHMS = KaqHMS, KaqHMS2 = KaqHMS2,
                              hal..., cld..., gam..., siv...,
                              H_conc_lCl = 10.0^(-pH_cloud))
    else
        # LWC carries the ①-derived value even gate-off: a dry QL≈0 makes it
        # ≤1e-20, closing `_kcl_chain`'s consumer gate (state/aq_chain.jl,
        # sc.LWC > 1e-20 conjunct) → the six K_CLD rows structurally zero —
        # faithful to the Fortran's unconditional entry zeroing of K_CLD on
        # the early return
        # (SCF:1006-1034, `K_CLD = 0.0_fp` :1032).  phCloud = 0.0: SCF's
        # UNCONDITIONAL entry zeroing (:1006-1007 `State_Chm%pHCloud = 0`,
        # `HPlusCloud = 0`) — the gate-off member is 0, NOT the previous
        # tick's value (the pre-⑤b persistence claim was wrong; K dump pins
        # pHCloud = 0 at 24/96 h).  H_conc_lCl = 10⁰ = 1 (HSF:213 on the
        # zeroed member).  MnII/FeIII keep base — SET_SO2 writes them only
        # gate-on and the entry zeroing does NOT list them, so previous-tick
        # persistence is genuinely theirs.
        cld = statechain_cld(sc, c, 0.0)        # ⑤b on the entry-zeroed pH
        # ⑤c on the same members: SetStateHet's S(IV) copies/derivations are
        # UNCONDITIONAL (HSF:197-201/:763-787), so the SCF:1010-1011 entry
        # values (1e-32/1e-32, fracs exactly 0.5, HSO3m/SO3mm ~1e-18-scale
        # inert) flow through — phCloud = 0 fails _kcl_chain's own gate, the
        # segment's gate-off arm
        siv = statechain_siv(with_overrides(sc; phCloud = 0.0,
                                            LWC = met.LWC), c)
        return with_overrides(sc; LWC = met.LWC, phCloud = 0.0,
                              KaqHMS = KaqHMS, KaqHMS2 = KaqHMS2,
                              hal..., cld..., gam..., siv..., H_conc_lCl = 1.0)
    end
end
