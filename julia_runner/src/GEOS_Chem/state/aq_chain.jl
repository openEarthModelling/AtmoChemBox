# ═════════════════════════════════════════════════════════════════════════════
# The SET_SO2 solved core — R_AQ / MINDAT_VV / the single-source entry gate
# `_set_so2_open` / the §1.5 equilibrium chain `_kcl_chain`.  Split verbatim
# from het/kcld.jl (restructure stage ②a, 2026-11-05): aqueous physics BOTH
# sides consume — the law-side tick glue that stays in het/kcld.jl
# (_kcl_param / _KCL_ROW_PARAMS / GEOS_Chem_KCld / geos_chem_het_k) and the
# state-derivation chain (state/halides.jl ⑤c, state/so2_chain.jl ⑥).  The
# Fortran shares the same layer: AQCHEM_SO2 is solved once inside SET_SO2
# and its products feed the State_Chm writeback and the K_CLD/K_MDL
# assembly alike (SCF:1353/:1575/:1355).
# ═════════════════════════════════════════════════════════════════════════════

const R_AQ      = 0.08205       # atm·L/(mol·K) — AQCHEM_SO2 :3272 (≠ RGASLATM)
const MINDAT_VV = 1.0e-20       # SET_SO2 SO2 floor [v/v] (MINDAT, :933)

"""
Single-source SET_SO2 entry-gate predicate (fix ①, 2026-11-04,
docs/het_parity_closeout_design.md §3): the monolithic IF of
fullchem_SulfurChemFuncs.F90 :1078-1085 (opens :1078, closes :1578) —
FC > 1e-4 ∧ SO2 v/v > MINDAT (:933; v/v = [molec/cm³]·CNVFAC =
·/NUMDEN) ∧ T > 258 (:1083, the DEFAULT build — LUO_WETDEP's :1081
237.0 is never unified, two-constant-sets doctrine) ∧ LWC > 1e-20,
plus phCloud > 0 — not a Fortran conjunct but the gate-off MARKER:
SCF:1007 entry-zeroes pHCloud unconditionally and the gate-on branch
always writes the solved −log10(HPLUS) (:1259), so 0 marks gate-off
(the rationale above).  Both Fortran consumers sit INSIDE that IF —
K_CLD (:1032 zeroing, :1355 assembly) and K_MDL (:1033 zeroing, :1404
call, gated in so2mp.jl) — so they share this one predicate.
Arithmetic verbatim from the former inline form (cnv first, so2
second) so statechain-derived scenarios (derived LWC/phCloud, called
on the OVERRIDDEN scenario at refresh time) give bit-identical
booleans.
"""
function _set_so2_open(sc::HetScenario, c)
    cnv = 1.0 / sc.NUMDEN                      # CNVFAC⁻¹ (specific volume)
    so2 = get(c, "SO2", 0.0)
    sc.CldFr > 1.0e-4 && sc.T > 258.0 && sc.LWC > 1.0e-20 &&
        sc.phCloud > 0.0 &&                    # gate-off marker (SCF:1007)
        so2 * cnv > MINDAT_VV
end

"""
The §1.5 equilibrium chain resolved at one tick (shared by every row's
plan closure and geos_chem_het_k): gate → the full AQCHEM_SO2 intermediate
set.  Returns `nothing` when the entry gate fails — every parameter
refreshes to 0.  Chain field names ARE the parameter names minus the
`het_` prefix (the `_row_plan` mapping relies on it).  Fix ③
(2026-11-04, docs/het_parity_closeout_design.md §5) appends the S(IV)
speciation members SIV/hso3/so3 (AQCHEM_SO2 :3359/:3363/:3366) — the
statechain's ⑤c segment assembles the HetState-level HSO3_aq family
from them; additive fields, no existing row parameter reads them.
"""
function _kcl_chain(sc::HetScenario, c)
    cnv = 1.0 / sc.NUMDEN                      # CNVFAC⁻¹ (specific volume)
    so2 = get(c, "SO2", 0.0)  # the SO2_AfterSS call argument (SCF:1353)
    h = 10.0^(-sc.phCloud)   # H⁺ from the pH-value member (HSF:213 form)
    _set_so2_open(sc, c) || return nothing
    T, P, LWC, FC = sc.T, sc.P_atm, sc.LWC, sc.CldFr
    RT = R_AQ * T
    tref = 298.15 / T - 1.0
    Ks1  = 1.30e-2 * exp(6.75 * tref)
    Ks2  = 6.31e-8 * exp(5.05 * tref)
    XSO2aq = 1.0 / (1.0 + Ks1 / h + Ks1 * Ks2 / (h * h))
    XHSO3  = 1.0 / (1.0 + h / Ks1 + Ks2 / h)
    XSO3   = 1.0 / (1.0 + h / Ks2 + h * h / (Ks1 * Ks2))
    HCSO2  = 1.22 * exp(10.55 * tref)
    FHCSO2 = HCSO2 * (1.0 + Ks1 / h + Ks1 * Ks2 / (h * h))
    XSO2g  = 1.0 / (1.0 + FHCSO2 * RT * LWC)
    KH2O2   = 6.31e14 * exp(-4760.0 / T)
    Kh1     = 2.20e-12 * exp(-12.52 * tref)
    HCH2O2  = 7.45e4 * exp(22.21 * tref)
    FHCH2O2 = HCH2O2 * (1.0 + Kh1 / h)
    XH2O2g  = 1.0 / (1.0 + FHCH2O2 * RT * LWC)
    KO0  = 2.40e4
    KO1  = 3.49e12 * exp(-4830.0 / T)
    KO2  = 7.32e14 * exp(-4030.0 / T)
    HCO3 = 1.13e-2 * exp(8.51 * tref)
    XO3g = 1.0 / (1.0 + HCO3 * RT * LWC)
    KHCHO1 = 7.9e2 * exp(-16.44 * tref)
    KHCHO2 = 2.5e7 * exp(-6.04 * tref)
    KHMS   = 3.6e3 * exp(-15.09 * tref)
    KHMS2  = 2.65e8 * exp(-5.03 * tref)
    Khc1    = 2.53e3 * exp(13.48 * tref)
    Kw1     = 1.0e-14 * exp(-22.51 * tref)
    HCHCHO  = 2.5 * exp(21.6 * tref)
    XCH2Og  = 1.0 / (1.0 + HCHCHO * (1.0 + Khc1) * RT * LWC)
    metcat  = 750.0 * sc.MnII + 2600.0 * sc.FeIII + 1.0e10 * sc.MnII * sc.FeIII
    # S(IV) speciation, AQCHEM_SO2 verbatim (fix ③): SIV = FHCSO2·XSO2g·
    # SO2·P (:3359; SO2 the v/v argument, P [atm] the PATM carrier), HSO3aq
    # = SIV·XHSO3 (:3363), SO3aq = SIV·XSO3 (:3366) — the source of truth
    # for State_Chm%HSO3_aq/SO3_aq (writeback :1575-1576), which SetStateHet
    # copies into the HetState members Gam_HOBr_Cld/Gam_HOCl_Cld consume
    # (RLF:1734-1735/:2235) — see statechain.jl segment ⑤c.
    SIV = FHCSO2 * XSO2g * (so2 * cnv) * P
    return (KH2O2=KH2O2, Ks1=Ks1, FHCH2O2=FHCH2O2, HCSO2=HCSO2,
            XH2O2g=XH2O2g, XSO2g=XSO2g, P=P, LWC=LWC, RT=RT, FC=FC,
            CNVFAC=cnv, KO0=KO0, KO1=KO1, KO2=KO2, XSO2aq=XSO2aq,
            XHSO3=XHSO3, XSO3=XSO3, FHCSO2=FHCSO2, HCO3=HCO3, XO3g=XO3g,
            metcat=metcat, KHCHO1=KHCHO1, KHCHO2=KHCHO2, HCHCHO=HCHCHO,
            XCH2Og=XCH2Og, KHMS=KHMS, KHMS2=KHMS2, Kw1=Kw1, Hinv=1.0 / h,
            SIV=SIV, hso3=SIV * XHSO3, so3=SIV * XSO3)
end
