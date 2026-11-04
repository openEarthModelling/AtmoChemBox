
# ═════════════════════════════════════════════════════════════════════════════
# Family gc-het-aqueous — K_CLD(1..6): in-cloud S(IV) chemistry (P3)
# ═════════════════════════════════════════════════════════════════════════════

"""
    GeosKCld(function_name, index)

The `gc-het-aqueous` kinetics law — K_CLD(index), in-cloud aqueous S(IV)
chemistry (AQCHEM_SO2, fullchem_SulfurChemFuncs.F90 :3272 + the K_CLD
assembly :1355; P3 of the three-family design).  het-params carry ONLY
`index` (a flat top-level reaction key — no het-params block): every
coefficient is a family literal in the kernel.  Unlike the uptake
families there is no γ and no resistor — an aqueous reactor is not
surface uptake.  The RHS keeps the six product formulas themselves over
~29 SHARED default-0 scenario parameters (one mint per quantity —
Symbolics name identity; design §4.1: the tick resolves the
intermediates, not k_j), and the refresh tick resolves the §1.5
equilibrium chain (dissociation → effective Henry → gas fractions;
closed algebra, no pH iteration — the ~1500-line SET_SO2 Newton solve is
scenario-ized into HetScenario fields) into those parameters.
needs_T = false (the halide state-second-order precedent): all
complexity is invisible to the ODE and every knob is one inspectable
physical quantity.

Scenario inputs: T, P_atm, LWC (in-cloud liquid water [m³ H₂O/m³ air]),
FC = CldFr, cloud pH = phCloud (a pH VALUE — the State_Chm member's
semantics, 2026-11-03 ⑤b; H⁺ = 10^(-phCloud) enters the chain below),
MnII/FeIII [mol/L], NUMDEN (CNVFAC = 1/NUMDEN — the Fortran's
1e3·AIRMW/(AIRDEN·AVO), ideal-gas equivalent).
Entry gate (SET_SO2 :1078-1085; off → the WHOLE family is structurally zero —
every chain parameter refreshes to 0 and the product formulas fold the
zero, exactly the Fortran's K_CLD = 0): FC > 1e-4, SO2 > MINDAT (1e-20
v/v), T > 258 K, LWC > 1e-20, plus phCloud > 0 — the Fortran's own
gate-off MARKER (SCF:1007 entry-zeroes pHCloud = 0, and gate-on always
writes the solved −log10(HPLUS) :1259, so pHCloud = 0 with a live cloud
is a state the host never produces).  Under the pre-⑤b H⁺-semantic
field this guard read `h > 0`, which doubled as the division guard; h =
10^(-phCloud) is positive for every finite pH, so the marker reading is
the only content left.

Row forms (native orders 2/2/1/2/1/3 — no freeze strips; R = 0.08205
atm·L/(mol·K), AQCHEM_SO2's own :3272 parameter, NOT the module's
RGASLATM = 0.08206):

```
 1  SO2 + H2O2 = SO4      KH2O2·Ks1·FHCH2O2·HCSO2·XH2O2g·XSO2g·P·LWC·RT·FC·CNVFAC
 2  SO2 + O3   = SO4      (KO0·XSO2aq+KO1·XHSO3+KO2·XSO3)·FHCSO2·XSO2g·P·HCO3·XO3g·LWC·RT·FC·CNVFAC
 3  SO2        = SO4      FHCSO2·XSO2g·metcat·LWC·RT·FC          [1/s — no P, no CNVFAC]
 4  CH2O + SO2 = HMS      (KHCHO1·XHSO3+KHCHO2·XSO3)·FHCSO2·XSO2g·P·HCHCHO·XCH2Og·LWC·RT·FC·CNVFAC
 5  HMS        = SO2+CH2O 0.7·KHMS·Kw1·H⁺⁻·FC                    [1/s]
 6  HMS+OH+SO2 = 2SO4+…   1e-19·0.7·KHMS2·FC·k_{j}_so2inv        (÷[SO2] compensates the equation's
                          SO2 mass action — SDE 2023-10-21; so2inv is 0 when the SO2 gate fails,
                          avoiding 0·Inf = NaN)
```

Two design-doc abbreviations the Fortran does NOT make (found by
transcription, 2026-10-31): KaqH2O2 carries plain HCSO2 (not FHCSO2),
and KaqHCHO carries the HCHO Henry factors P·HCHCHO·XCH2Og.
"""
struct GeosKCld <: AbstractKinetics
    function_name::String
    index::Int                  # K_CLD(1..6) — selects the row formula
end

ChemMechSim.needs_T(::GeosKCld) = false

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
plan closure and geos_het_k): gate → the full AQCHEM_SO2 intermediate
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

# one plan closure's value: 0 when the gate is off (the structural zero
# every row's product formula folds)
_kcl_param(sc::HetScenario, c, f::Symbol) =
    (ch = _kcl_chain(sc, c); ch === nothing ? 0.0 : getproperty(ch, f))

# which shared parameters each row's RHS reads — the plan mints exactly
# these (a name the walk misses errors loudly at refresh; the layer
# dedups the shared ones across rows)
const _KCL_ROW_PARAMS = (
    (:het_KH2O2, :het_Ks1, :het_FHCH2O2, :het_HCSO2, :het_XH2O2g, :het_XSO2g,
     :het_P, :het_LWC, :het_RT, :het_FC, :het_CNVFAC),                     # 1
    (:het_KO0, :het_KO1, :het_KO2, :het_XSO2aq, :het_XHSO3, :het_XSO3,
     :het_FHCSO2, :het_XSO2g, :het_P, :het_HCO3, :het_XO3g, :het_LWC,
     :het_RT, :het_FC, :het_CNVFAC),                                       # 2
    (:het_FHCSO2, :het_XSO2g, :het_metcat, :het_LWC, :het_RT, :het_FC),    # 3
    (:het_KHCHO1, :het_KHCHO2, :het_XHSO3, :het_XSO3, :het_FHCSO2, :het_XSO2g,
     :het_P, :het_HCHCHO, :het_XCH2Og, :het_LWC, :het_RT, :het_FC,
     :het_CNVFAC),                                                         # 4
    (:het_KHMS, :het_Kw1, :het_Hinv, :het_FC),                             # 5
    (:het_KHMS2, :het_FC),                                                 # 6 (+ so2inv)
)

function ChemMechSim.symbolic_rate(kin::GeosKCld, rx::ReactionData,
                                   ctx::ChemMechSim.RateCtx)
    want = (2, 2, 1, 2, 1, 3)[kin.index]
    ctx.order == want || error(
        "symbolic_rate(GeosKCld): K_CLD(", kin.index, ") equation order is ",
        want, " (native — no freeze strips in this family); got ", ctx.order)
    j = ctx.j
    p = _rp
    # ODE unit fold (ODE_X): order-2 rows (1/2/4) ×X, row 6 (order 3) ×X²;
    # the order-1 metal/HMS rows (3, 5) are exempt — k_CGS ≡ k_SI
    fold = want == 2 ? ODE_X : want == 3 ? ODE_X^2 : 1.0
    if kin.index == 1
        k = p(:het_KH2O2) * p(:het_Ks1) * p(:het_FHCH2O2) * p(:het_HCSO2) *
            p(:het_XH2O2g) * p(:het_XSO2g) * p(:het_P) * p(:het_LWC) *
            p(:het_RT) * p(:het_FC) * p(:het_CNVFAC)
    elseif kin.index == 2
        k = (p(:het_KO0) * p(:het_XSO2aq) + p(:het_KO1) * p(:het_XHSO3) +
             p(:het_KO2) * p(:het_XSO3)) * p(:het_FHCSO2) * p(:het_XSO2g) *
            p(:het_P) * p(:het_HCO3) * p(:het_XO3g) * p(:het_LWC) *
            p(:het_RT) * p(:het_FC) * p(:het_CNVFAC)
    elseif kin.index == 3
        k = p(:het_FHCSO2) * p(:het_XSO2g) * p(:het_metcat) * p(:het_LWC) *
            p(:het_RT) * p(:het_FC)
    elseif kin.index == 4
        k = (p(:het_KHCHO1) * p(:het_XHSO3) + p(:het_KHCHO2) * p(:het_XSO3)) *
            p(:het_FHCSO2) * p(:het_XSO2g) * p(:het_P) * p(:het_HCHCHO) *
            p(:het_XCH2Og) * p(:het_LWC) * p(:het_RT) * p(:het_FC) *
            p(:het_CNVFAC)
    elseif kin.index == 5
        k = 0.7 * p(:het_KHMS) * p(:het_Kw1) * p(:het_Hinv) * p(:het_FC)
    else
        k = 1.0e-19 * 0.7 * p(:het_KHMS2) * p(:het_FC) *
            p(Symbol("k_", j, "_so2inv"))
    end
    return k * fold * ChemMechSim._mass_action(rx.reactants, ctx.cvar)
end

function _row_plan(kin::GeosKCld, j::Int)
    out = Pair{Symbol,Any}[]
    for s in _KCL_ROW_PARAMS[kin.index]
        f = Symbol(String(s)[5:end])                # het_X ↔ chain field X
        push!(out, s => ((sc, c) -> _kcl_param(sc, c, f)))
    end
    # row 6: the ÷[SO2] compensation (0 on gate-off avoids 0·Inf = NaN;
    # gate-on guarantees SO2 > MINDAT, so the division is safe)
    kin.index == 6 && push!(out, Symbol("k_", j, "_so2inv") => ((sc, c) ->
        _kcl_chain(sc, c) === nothing ? 0.0 : 1.0 / get(c, "SO2", 0.0)))
    return out
end

"""Direct Fortran-transcription evaluation (the tests' reference path):
gate → AQCHEM_SO2 intermediates → the K_CLD(index) assembly (:1355).
Row 6 divides by [SO2] molec/cm³ exactly as the Fortran does."""
function geos_het_k(kin::GeosKCld, sc::HetScenario, c)
    ch = _kcl_chain(sc, c)
    ch === nothing && return 0.0
    i = kin.index
    if i == 1
        return ch.KH2O2 * ch.Ks1 * ch.FHCH2O2 * ch.HCSO2 * ch.XH2O2g *
               ch.XSO2g * ch.P * ch.LWC * ch.RT * ch.FC * ch.CNVFAC
    elseif i == 2
        return (ch.KO0 * ch.XSO2aq + ch.KO1 * ch.XHSO3 + ch.KO2 * ch.XSO3) *
               ch.FHCSO2 * ch.XSO2g * ch.P * ch.HCO3 * ch.XO3g *
               ch.LWC * ch.RT * ch.FC * ch.CNVFAC
    elseif i == 3
        return ch.FHCSO2 * ch.XSO2g * ch.metcat * ch.LWC * ch.RT * ch.FC
    elseif i == 4
        return (ch.KHCHO1 * ch.XHSO3 + ch.KHCHO2 * ch.XSO3) * ch.FHCSO2 *
               ch.XSO2g * ch.P * ch.HCHCHO * ch.XCH2Og * ch.LWC * ch.RT *
               ch.FC * ch.CNVFAC
    elseif i == 5
        return 0.7 * ch.KHMS * ch.Kw1 * ch.Hinv * ch.FC
    else
        return 1.0e-19 * 0.7 * ch.KHMS2 * ch.FC / get(c, "SO2", 0.0)
    end
end

"""Single-source gate predicate (geos_het_k short-circuit + the symbolic
side's k_{j}_on refresh value)."""
function _gate_on(gate::String, sc::HetScenario)
    gate == "troposphere"  && return !sc.stratBox
    gate == "stratosphere" && return sc.stratBox
    gate == "rh>=35"       && return sc.RELHUM >= CRITRH
    gate == "rh>=50"       && return sc.RELHUM >= RH_50
    error("geos_het_rates: unknown gate \"", gate, "\"")
end

_gates_on(kin::GeosHetUptake, sc::HetScenario) =
    all(_gate_on(g, sc) for g in kin.gates)

