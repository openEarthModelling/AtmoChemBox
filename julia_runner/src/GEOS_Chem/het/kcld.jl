
# ═════════════════════════════════════════════════════════════════════════════
# Family gc-het-aqueous — K_CLD(1..6): in-cloud S(IV) chemistry (P3)
# ═════════════════════════════════════════════════════════════════════════════

"""
    GEOS_Chem_KCld(function_name, index)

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
struct GEOS_Chem_KCld <: AbstractKinetics
    function_name::String
    index::Int                  # K_CLD(1..6) — selects the row formula
end

ChemMechSim.needs_T(::GEOS_Chem_KCld) = false

# R_AQ / MINDAT_VV / _set_so2_open / _kcl_chain moved VERBATIM to
# state/aq_chain.jl (restructure stage ②a, 2026-11-05 — the SET_SO2 solved
# core that the state-derivation chain consumes too); the module root
# includes that shard BEFORE this one.  What remains here is the law-side
# tick glue consuming the relocated chain.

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

function ChemMechSim.symbolic_rate(kin::GEOS_Chem_KCld, rx::ReactionData,
                                   ctx::ChemMechSim.RateCtx)
    want = (2, 2, 1, 2, 1, 3)[kin.index]
    ctx.order == want || error(
        "symbolic_rate(GEOS_Chem_KCld): K_CLD(", kin.index, ") equation order is ",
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

function _row_plan(kin::GEOS_Chem_KCld, j::Int)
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
function geos_chem_het_k(kin::GEOS_Chem_KCld, sc::HetScenario, c)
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

"""Single-source gate predicate (geos_chem_het_k short-circuit + the symbolic
side's k_{j}_on refresh value)."""
function _gate_on(gate::String, sc::HetScenario)
    gate == "troposphere"  && return !sc.stratBox
    gate == "stratosphere" && return sc.stratBox
    gate == "rh>=35"       && return sc.RELHUM >= CRITRH
    gate == "rh>=50"       && return sc.RELHUM >= RH_50
    error("geos_het_rates: unknown gate \"", gate, "\"")
end

_gates_on(kin::GEOS_Chem_HetUptake, sc::HetScenario) =
    all(_gate_on(g, sc) for g in kin.gates)

