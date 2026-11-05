# ═════════════════════════════════════════════════════════════════════════════
# The SET_SO2 state-derivation chain — segment ① (met: LWC/AIRDEN/P_atm),
# segment ② (the ten ion-balance inputs), segment ③ (transition metals) and
# segment ④ (GET_HPLUS, the cloud-water pH Newton solve).  Gap 3 Tasks 2-3
# (2026-11-03); SCF = origin_mechanisms/geoschem_14.8.0/fullchem/
# fullchem_SulfurChemFuncs.F90 (the real-Fortran reference box drives these
# same lines per tick — see docs/kpp_box_phase2_het_derivation_chain.md §3).
# Task 4 adds the composition capstone `statechain(sc, c)` — the one symbol
# exported from this shard.  Segment ⑤ (`statechain_halides`, 2026-11-03,
# the pinned-state dump's fix) adds the halide/sea-salt family and segment
# ⑤b (`statechain_cld`) the cloud family (geometry + in-cloud halides +
# the pHCloud pH-value semantics) from fullchem_HetStateFuncs.F90; ⑤c
# (`statechain_siv`, fix ③ 2026-11-04) appends the HSO3⁻/SO3²⁻ cloud
# speciation members.  See their docstrings.
# ═════════════════════════════════════════════════════════════════════════════
#
# 2026-11-05 semantic split (the 2026-11-01 stage-b concatenation
# constraint is retired; golden suites are the gate): segment ① lives here
# — ②③ statechain_ions.jl, ④ statechain_hplus.jl, ⑤/⑤b/⑤c
# statechain_halides.jl, ⑥+capstone statechain_so2.jl.

"""AIRDEN [kg air/m³] on the scenario's NUMDEN — the glue isomorphism
(kpp_reference_box/gas_box/kpp_box_host_glue.F90:303-310): the box's
State_Met%AIRDEN is derived from the SAME numden the chemistry runs on
(airden = numden·1e3·AIRMW/AVO), which is what makes SCF:1024's
CNVFAC = 1e3·AIRMW/(AIRDEN·AVO) collapse to C/NUMDEN (to fp rounding).
The Julia seam has no State_Met — NUMDEN is the air-density carrier."""
_airden(sc::HetScenario) = sc.NUMDEN * 1.0e3 * AIRMW_GEOS / AVO

"""    statechain_met(sc) -> (LWC, AIRDEN, P_atm)

Segment ① of the SET_SO2 state-derivation chain — the meteorological
inputs SCF computes at entry (the Julia seam derives each from HetScenario
fields instead of State_Met):

  AIRDEN  SCF:1023 RHO = State_Met%AIRDEN — via the glue isomorphism on
          NUMDEN (`_airden`)
  P_atm   SCF:1040 PATM = PMID_DRY[hPa]/(ATM·1e-2), ATM = 101325 Pa; the
          box's PMID_DRY is ideal gas on the same AIRDEN (glue :327-328:
          AIRDEN·RSTARG·T·10/AIRMW [hPa])
  LWC     SCF:1053-1072, the DEFAULT wetdep branch (the box defines no
          QQ3D — no LUO_WETDEP): grid LWC = QL·AIRDEN·1e-3
          [m³ H₂O/m³ air], forced ≥ 0 (QL can be negative, :1064), then
          SafeDiv by FC for the IN-CLOUD value (:1072 — sulfate chemistry
          runs at in-cloud LWC; products re-multiply FC downstream).

Pure derivation — no gate.  The SET_SO2 entry gate (SCF:1078-1085) is the
assembly's concern (later task), as in the Fortran, which computes ② only
inside it."""
function statechain_met(sc::HetScenario)
    airden = _airden(sc)
    # SCF:1040 + glue :327-328: PATM [atm] = (AIRDEN·RSTARG·T·10/AIRMW)/(ATM·1e-2)
    P_atm = airden * RSTARG * sc.T * 10.0 / AIRMW_GEOS / 1013.25
    # SCF:1053-1072 (default branch :1056/:1060): QL[kg/kg]·AIRDEN[kg/m³]·1e-3,
    # max(0,·) :1064, SafeDiv(LWC, FC, 0) :1072 — Fortran-exact _safe_div
    LWC = _safe_div(max(0.0, sc.QL * airden * 1.0e-3), sc.CldFr, 0.0)
    return (LWC = LWC, AIRDEN = airden, P_atm = P_atm)
end
