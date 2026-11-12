"""WRF-Chem KPP rate-function registry.

Registers the rate functions used by WRF-Chem's KPP mechanisms into the shared
``REGISTRY``. Bodies are transcribed 1:1 from:

- ``chem/KPP/kpp/kpp-2.1/util/WRF_conform/WRFUserRateLaws.f90`` (shared laws:
  ARR, ARR2, TROE, TROEE, THERMAL_T2, FALL, F2, EP2, EP3)
- mechanism-local ``#INLINE F90_RATES`` blocks (nmhc9.def: RJPL, RALKE, TROE2,
  RHNO3, RHO2HO2, RCH3OOHOH; cbmz_*.def: ARR3, ARR3MS, TROEMS, TROEEMS, k46,
  RK_*, peroxy; mozart*.def: JPL_TROE, usr*, Keff, Keff2)

Sign conventions (verified against the Fortran):
- WRF ARR/ARR2/ARR3: ``k = A*exp(-B/T)`` -> Ea = +B in K (GEOS-Chem GCARR_ac flips
  the sign; do not mix them up).
- Fixed-Fc Troe family -> ``wrf-troe-fc`` custom rates (exact; Cantera's Troe
  cannot express a constant Fcent with N=1). A TROEE-type outer Arrhenius factor
  is absorbed into BOTH falloff limits — Pr = k0*M/kinf is invariant, so this is
  exact.
- RJPL(...)/(f*exp(g/TEMP)) equilibrium dissociations (preprocessor-emitted
  RJPLEQ) divide both limits by f*exp(g/T): A/f, Ea+g — also exact.

Targets that ChemMechSim.jl evaluates via ``wrf_chem_handlers()``:
wrf-troe-fc, wrf-chem-act, wrf-dransfield, wrf-ep2, wrf-ep3, wrf-peroxy, wrf-keff,
wrf-keff2, wrf-vbs-yield, wrf-usr9, wrf-ho2ho2-h2o, wrf-k46, wrf-photolysis.
"""

from __future__ import annotations

import math

from .base import GCRateFunction, REGISTRY


# ---------------------------------------------------------------------------
# helpers
# ---------------------------------------------------------------------------

def _arr(A: float, b: float, Ea: float) -> dict:
    return {"cantera_type": "arrhenius", "A": A, "b": b, "Ea": Ea}


def _troe_fc(low_a, low_b, low_ea, high_a, high_b, high_ea, fc, n=1.0) -> dict:
    return {
        "cantera_type": "custom-rate",
        "class": "wrf-troe-fc",
        "low-A": low_a, "low-b": low_b, "low-Ea": low_ea,
        "high-A": high_a, "high-b": high_b, "high-Ea": high_ea,
        "Fc": fc, "N": n,
    }


def _raw(args: list[float | None], raw_args) -> list[str]:
    """Species-name arguments as strings (empty string for missing raw args)."""
    if raw_args is None:
        return [""] * len(args)
    return [str(a).strip() for a in raw_args]


# ---------------------------------------------------------------------------
# shared WRF_conform laws (WRFUserRateLaws.f90)
# ---------------------------------------------------------------------------

def _extract_arr(args, raw_args=None, coef=1.0):
    """ARR(a,b,c,T): k = a*exp(-b/T)*(T/300)^c -> A'=a*300^-c, b'=c, Ea=b."""
    a, b, c = args[0], args[1], args[2]
    return _arr(a * (300.0 ** (-c)), c, b)


def _extract_arr2(args, raw_args=None, coef=1.0):
    """ARR2/ARR3(a,b,T): k = a*exp(-b/T) -> A=a, b=0, Ea=b."""
    return _arr(args[0], 0.0, args[1])


def _extract_thermal_t2(args, raw_args=None, coef=1.0):
    """THERMAL_T2(c,d,T): k = T^2*c*exp(-d/T) -> A=c, b=2, Ea=d."""
    return _arr(args[0], 2.0, args[1])


def _extract_troe(args, raw_args=None, coef=1.0):
    """TROE(k0_300,n,kinf_300,m,T,cair): (300/T)^n limits, Fc=0.6 fixed, N=1."""
    k0, n, kinf, m = args[0], args[1], args[2], args[3]
    return _troe_fc(k0, -n, 0.0, kinf, -m, 0.0, 0.6)


def _extract_troee(args, raw_args=None, coef=1.0):
    """TROEE(A,B,k0_300,n,kinf_300,m,T,cair): A*exp(-B/T)*TROE — absorb into limits."""
    a, b, k0, n, kinf, m = args[:6]
    return _troe_fc(k0 * a, -n, b, kinf * a, -m, b, 0.6)


def _extract_troems(args, raw_args=None, coef=1.0):
    """TROEMS(k0_300,n,kinf_300,m,T,C_M): (T/300)^n limits (cbmz sign), Fc=0.6, N=1."""
    k0, n, kinf, m = args[0], args[1], args[2], args[3]
    return _troe_fc(k0, n, 0.0, kinf, m, 0.0, 0.6)


def _extract_troeems(args, raw_args=None, coef=1.0):
    """TROEEMS(A,B,k0_300,n,kinf_300,m,T,C_M): A*exp(-B/T)*TROEMS."""
    a, b, k0, n, kinf, m = args[:6]
    return _troe_fc(k0 * a, n, b, kinf * a, m, b, 0.6)


def _extract_fall(args, raw_args=None, coef=1.0):
    """FALL(a0,b0,c0,a1,b1,c1,cf,T,cair): k0=a0*exp(-b0/T)*(T/300)^c0*cair."""
    a0, b0, c0, a1, b1, c1, cf = args[:7]
    return _troe_fc(a0, c0, b0, a1, c1, b1, cf)


def _extract_f2(args, raw_args=None, coef=1.0):
    """F2/FALL2(...,cf,cn,T,cair): FALL with broadening exponent N=cn."""
    a0, b0, c0, a1, b1, c1, cf, cn = args[:8]
    return _troe_fc(a0, c0, b0, a1, c1, b1, cf, cn)


def _extract_jpl_troe(args, raw_args=None, coef=1.0):
    """JPL_TROE(k0_300,n,kinf_300,m,base,T,cair): explicit-Fc Troe."""
    k0, n, kinf, m, base = args[:5]
    return _troe_fc(k0, -n, 0.0, kinf, -m, 0.0, base)


def _extract_ep2(args, raw_args=None, coef=1.0):
    """EP2(a0,c0,a2,c2,a3,c3,T,cair): a0*e^-c0/T + a3*e^-c3/T*M/(1+.../a2*e^-c2/T)."""
    a0, c0, a2, c2, a3, c3 = args[:6]
    return {"cantera_type": "custom-rate", "class": "wrf-ep2",
            "a0": a0, "c0": c0, "a2": a2, "c2": c2, "a3": a3, "c3": c3}


def _extract_ep3(args, raw_args=None, coef=1.0):
    """EP3(a1,c1,a2,c2,T,cair): a1*e^-c1/T + a2*e^-c2/T*M."""
    a1, c1, a2, c2 = args[:4]
    return {"cantera_type": "custom-rate", "class": "wrf-ep3",
            "a1": a1, "b1": 0.0, "c1": c1, "a2": a2, "b2": 0.0, "c2": c2, "bath": ""}


# ---------------------------------------------------------------------------
# nmhc9.def mechanism-local laws
# ---------------------------------------------------------------------------

def _extract_rjpl(args, raw_args=None, coef=1.0):
    """RJPL(k0300,q,ku300,r,M,T): (T/300)^-q low limit, Fc=0.6 fixed, N=1."""
    k0300, q, ku300, r = args[0], args[1], args[2], args[3]
    return _troe_fc(k0300, -q, 0.0, ku300, -r, 0.0, 0.6)


def _extract_rjpleq(args, raw_args=None, coef=1.0):
    """RJPLEQ(k0300,q,ku300,r,M,T,f,g): RJPL(...)/(f*exp(g/T)) — limits divided by
    f*exp(g/T): A/f, Ea+g (exact; Pr invariant). M/T are non-numeric placeholders."""
    k0300, q, ku300, r = args[0], args[1], args[2], args[3]
    f, g = args[6], args[7]
    return _troe_fc(k0300 / f, -q, g, ku300 / f, -r, g, 0.6)


def _extract_ralke(args, raw_args=None, coef=1.0):
    """RALKE(k0300,q,ku,Fc,M,T): (T/300)^-q low, T-free high, explicit Fc."""
    k0300, q, ku, fc = args[0], args[1], args[2], args[3]
    return _troe_fc(k0300, -q, 0.0, ku, 0.0, 0.0, fc)


def _extract_troe2(args, raw_args=None, coef=1.0):
    """TROE2(M,T,beta,k0,k0e,kinf,Tc): Dransfield 1999 real-Troe."""
    _m, _t, beta, k0, k0e, kinf, tc = args[:7]
    return {"cantera_type": "custom-rate", "class": "wrf-dransfield",
            "beta": beta, "k0": k0, "k0-b": k0e, "kinf": kinf, "Tc": tc}


def _extract_rhno3(args, raw_args=None, coef=1.0):
    """RHNO3(M,T): k0+k2*k3M/(k2+k3M), nmhc9-def constants (Brown 1999/JPL2000)."""
    return {"cantera_type": "custom-rate", "class": "wrf-ep2",
            "a0": 2.4e-14, "c0": -460.0,
            "a2": 2.7e-17, "c2": -2199.0,
            "a3": 6.5e-34, "c3": -1335.0}


def _extract_rho2ho2(args, raw_args=None, coef=1.0):
    """RHO2HO2(M,H2O,T): (RX1+RX2*M)*(1+RX3*H2O), Christensen et al. 2002."""
    return {"cantera_type": "custom-rate", "class": "wrf-ho2ho2-h2o",
            "rx1": 1.5e-12, "rx1-ea": -19.0,
            "rx2": 1.7e-33, "rx2-ea": -1000.0,
            "rx3": 1.4e-21, "rx3-ea": -2200.0, "h2o": "H2O"}


def _extract_rch3oooh(args, raw_args=None, coef=1.0):
    """RCH3OOHOH(T): 3.8D-12*exp(200/T)."""
    return _arr(3.8e-12, 0.0, 200.0)


def _extract_j(args, raw_args=None, coef=1.0):
    """j(Pj_<channel>): WRF host photolysis channel, optional scalar multiplier."""
    raw = _raw(args, raw_args)
    channel = raw[0] if raw and raw[0] else "Pj_unknown"
    scale = coef if coef is not None else 1.0
    return {"cantera_type": "custom-rate", "class": "wrf-photolysis",
            "channels": [{"name": channel, "scale": float(scale)}]}


def _extract_wrfphotcap(args, raw_args=None, coef=1.0):
    """wrfphotcap(cap, scale, channel): min(cap, scale*j(CH)) — preprocessor-emitted."""
    cap, scale, channel = args[0], args[1], _raw(args, raw_args)[2]
    return {"cantera_type": "custom-rate", "class": "wrf-photolysis",
            "channels": [{"name": channel, "scale": float(scale)}],
            "cap": float(args[0])}


def _extract_wrfh2o(args, raw_args=None, coef=1.0):
    """wrfh2o(x, y): x + y*[H2O] water-additive rate constant (nmhc9 r42)."""
    return {"cantera_type": "custom-rate", "class": "wrf-ep3",
            "a1": args[0], "b1": 0.0, "c1": 0.0,
            "a2": args[1], "b2": 0.0, "c2": 0.0, "bath": "H2O"}


# ---------------------------------------------------------------------------
# cbmz_bb.def / cbmz_mosaic.def mechanism-local laws
# ---------------------------------------------------------------------------

_PEROX_A = [2.5e-13, 6.8e-14, 2.9e-12, 8.0e-12, 1.0e-12,
            5.3e-16, 3.1e-14, 3.1e-14, 3.1e-14, 3.1e-14]
_PEROX_B = [190.0, 0.0, 500.0, 0.0, 0.0, 1980.0, 1000.0, 1000.0, 1000.0, 1000.0]


def _extract_peroxy(args, raw_args=None, coef=1.0):
    """peroxy(K,X1..X10,TEMP,C_M): 10x10 RO2 cross-reaction matrix row.

    A_IJ = 2*sqrt(A_II*A_JJ), B_IJ = (B_II+B_JJ)/2, JPL override pair
    (1,3)/(3,1) = (1.3e-12, 640). Row factor = sum_J A_KJ*exp(-B_KJ/T)*[X_J].
    Species names come from the callsite's raw arguments.

    The evaluated rate is mass-action(reactants) x that factor — one extra
    concentration — so the true total order is sum(nu)+1. The row declares it
    via ``kinetic-order: {X_K: 2.0}`` (ChemMechSim >= 1.5 maps it onto the
    A-factor unit conversion). nu(X_K) = 1 in every real row, so the fixed
    power 2.0 is right for any row arity; the Julia handler guards the
    sum(nu)+1 invariant and rejects pathological shapes loudly.
    """
    raw = _raw(args, raw_args)
    row = int(args[0])
    species = [raw[j] for j in range(1, 11)]
    return {"cantera_type": "custom-rate", "class": "wrf-peroxy",
            "row": row,
            **{f"x{j + 1}": species[j] for j in range(10)},
            "a-diag": list(_PEROX_A), "b-diag": list(_PEROX_B),
            "a13": 1.3e-12, "b13": 640.0,
            "kinetic-order": {species[row - 1]: 2.0}}


def _extract_arr3ms(args, raw_args=None, coef=1.0):
    """ARR3MS(a0,b0,T,C_M): C_M*a0*(T/300)^-b0 — pure third-body Arrhenius."""
    a0, b0 = args[0], args[1]
    return {"cantera_type": "three-body", "A": a0, "b": -b0, "Ea": 0.0}


def _extract_rk_ho_hno3(args, raw_args=None, coef=1.0):
    """RK_HO_HNO3(T,C_M): k1 + C_M*k2/(1 + C_M*k2/k3), hardcoded k's."""
    return {"cantera_type": "custom-rate", "class": "wrf-ep2",
            "a0": 7.2e-15, "c0": -785.0,
            "a2": 4.1e-16, "c2": -1440.0,
            "a3": 1.9e-33, "c3": -725.0}


def _extract_rk_2ho2(args, raw_args=None, coef=1.0):
    """RK_2HO2(T,C_M): k1 + C_M*k2."""
    return {"cantera_type": "custom-rate", "class": "wrf-ep3",
            "a1": 2.3e-13, "b1": 0.0, "c1": -600.0,
            "a2": 1.7e-33, "b2": 0.0, "c2": -1000.0, "bath": ""}


def _extract_rk_2ho2_h2o(args, raw_args=None, coef=1.0):
    """RK_2HO2_H2O(T,C_M): (k1 + C_M*k2)*k3 = k1*k3 + C_M*k2*k3 (EP3 shape)."""
    return {"cantera_type": "custom-rate", "class": "wrf-ep3",
            "a1": 2.3e-13 * 1.4e-21, "b1": 0.0, "c1": -(600.0 + 2200.0),
            "a2": 1.7e-33 * 1.4e-21, "b2": 0.0, "c2": -(1000.0 + 2200.0), "bath": ""}


def _extract_rk_co_ho(args, raw_args=None, coef=1.0):
    """RK_CO_HO(T,C_M): 1.5e-13*(1 + 8.18e-23*T*C_M) — T-linear M term (b2=1).

    b2=1 is evaluated as (T/300)^1 in the canonical form, so the A carries a
    compensating ×300.
    """
    return {"cantera_type": "custom-rate", "class": "wrf-ep3",
            "a1": 1.5e-13, "b1": 0.0, "c1": 0.0,
            "a2": 1.5e-13 * 8.18e-23 * 300.0, "b2": 1.0, "c2": 0.0, "bath": ""}


def _extract_k46(args, raw_args=None, coef=1.0):
    """k46(T,C_M): k0 + k2*k3/(k2+k3), T-only rational-Arrhenius (C_M unused)."""
    return {"cantera_type": "custom-rate", "class": "wrf-k46",
            "k0": 7.2e-15, "k0-ea": -785.0,
            "k2": 4.1e-16, "k2-ea": -1440.0,
            "k3": 1.9e-33, "k3-ea": -725.0}


# ---------------------------------------------------------------------------
# mozart*.def mechanism-local laws
# ---------------------------------------------------------------------------

def _extract_keff(args, raw_args=None, coef=1.0):
    """Keff(a0,b0,c0,T,X1,X2,y1,y2): Arrhenius * NUME/DEN NOx-branching weight."""
    a0, b0, c0, y1, y2 = args[0], args[1], args[2], args[6], args[7]
    return {"cantera_type": "custom-rate", "class": "wrf-keff",
            "A0": a0, "B0": b0, "C0": c0, "y1": y1, "y2": y2,
            "nume": "NUME", "den": "DEN"}


def _extract_keff2(args, raw_args=None, coef=1.0):
    """Keff2(c0,X1,X2,y1,y2): C0 * NUME/DEN NOx-branching weight."""
    return {"cantera_type": "custom-rate", "class": "wrf-keff2",
            "C0": args[0], "y1": args[3], "y2": args[4],
            "nume": "NUME", "den": "DEN"}


def _extract_usr5(args, raw_args=None, coef=1.0):
    """usr5(T,C_M): 2.4e-14*e^{460/T} + Lindemann(k0=6.5e-34*e^{1335/T}*M, kinf=2.7e-17*e^{2199/T})."""
    return {"cantera_type": "custom-rate", "class": "wrf-ep2",
            "a0": 2.4e-14, "c0": -460.0,
            "a2": 2.7e-17, "c2": -2199.0,
            "a3": 6.5e-34, "c3": -1335.0}


def _extract_usr8(args, raw_args=None, coef=1.0):
    """usr8(T,C_M): 1.5e-13*(1 + 6e-7*kB*C_M*T), kB=1.38044e-16 erg/K (CGS).

    b2=1 is evaluated as (T/300)^1 in the canonical form → the A carries ×300.
    """
    return {"cantera_type": "custom-rate", "class": "wrf-ep3",
            "a1": 1.5e-13, "b1": 0.0, "c1": 0.0,
            "a2": 1.5e-13 * 6.0e-7 * 1.38044e-16 * 300.0, "b2": 1.0, "c2": 0.0, "bath": ""}


def _extract_usr9(args, raw_args=None, coef=1.0):
    """usr9(T,C_M,c_h2o): (ko + kinf*M)*(1/[H2O] + fc*e^{-2200/T}).

    The [H2O] factor is an external-environment input (fixed water vapor); the
    Fortran ``if (c_h2o > 0)`` guard is honored by holding [H2O] > 0 at runtime.
    """
    return {"cantera_type": "custom-rate", "class": "wrf-usr9",
            "ko": 2.3e-13, "ko-ea": -600.0,
            "kinf": 1.7e-33, "kinf-ea": -1000.0,
            "fc": 1.4e-21, "fc-ea": -2200.0, "h2o": "H2O"}


def _extract_zero(args, raw_args=None, coef=1.0):
    """usr16/usr17/usr17a/usr26: wet-deposition placeholders returning 0.0."""
    return _arr(0.0, 0.0, 0.0)


# ---------------------------------------------------------------------------
# rtdat_ae_so2 (cb05_sorg_vbs_aq R198: SO2 => SULF): the eqn rate is a BARE
# Fortran variable — rtdat_ae_so2 = RTDAT_AE(ISO2), filled at runtime by
# chem/aerorate_so2.F as a first-order aerosol-surface loss rate
#   RS = sum over sections AREA / (R/D + 4/(v*gamma))   [1/s]
# with gamma_SO2 = 1e-4 (median value, Jacob 2000), v the mean molecular
# speed, D the T/P-scaled gas diffusivity, and AREA/DPCTR from the host
# aerosol size distribution. It depends on the aerosol loading, so no closed
# form in (T, M) exists: registered as a fixed placeholder k = 0.0 (the
# equivalent of WRF's IAERORATE=0 switch). Supply the host value as a
# scenario input where aerosol uptake matters.
# ---------------------------------------------------------------------------

def _extract_rtdat_ae_so2(args, raw_args=None, coef=1.0):
    """rtdat_ae_so2: bare host-injected variable; fixed placeholder k = 0.0."""
    return _arr(0.0, 0.0, 0.0)


# ---------------------------------------------------------------------------
# rc_n2o5 (radm2/radm2sorg R44: N2O5 = 2 HNO3): the eqn rate is a BARE Fortran
# variable, computed HOST-side each step in
# chem/KPP/inc/radm2/kpp_mechd_ibu_radm2.inc (identical wiring in
# inc/radm2sorg/kpp_mechd_ibu_radm2sorg.inc) and passed back into
# Update_RCONST as an extra argument:
#   rh = moist(i,k,j,P_QV) / qvs                      (clamped to [0, 1])
#   rc_n2o5 = 1 / (3.6e4*exp(-(rh/0.28)**2.8) + 300)  [1/s]
# — the RADM2 relative-humidity parameterization for N2O5 heterogeneous
# hydrolysis on wet aerosol. It depends on the host humidity state, so no
# closed form in (T, M) exists: registered as a fixed placeholder k = 0.0
# (the equivalent of WRF's IAERORATE=0 switch). Supply the host formula as a
# scenario input where N2O5 uptake matters.
# ---------------------------------------------------------------------------

def _extract_rc_n2o5(args, raw_args=None, coef=1.0):
    """rc_n2o5: bare host-injected variable; fixed placeholder k = 0.0."""
    return _arr(0.0, 0.0, 0.0)


# ---------------------------------------------------------------------------
# vbs_yield (mozart_mosaic_4bin_aq.def): Murphy-Pandis 2009 / Tsimpidi 2010 /
# Ahmadov 2012 4-bin x 9-precursor yield tables, transcribed from the Fortran DATA
# block. Callsites pass table-index VARIABLES (vbs_<prec>, vbs_c<star>); the
# naming maps to (voc_idx, bin_idx) directly.
# ---------------------------------------------------------------------------

_VBS_VOC = {"vbs_alk4": 1, "vbs_alk5": 2, "vbs_ole1": 3, "vbs_ole2": 4,
            "vbs_aro1": 5, "vbs_aro2": 6, "vbs_isop": 7, "vbs_sesq": 8,
            "vbs_terp": 9}
_VBS_BIN = {"vbs_c1": 1, "vbs_c10": 2, "vbs_c100": 3, "vbs_c1000": 4}
_VBS_MW = [120.0, 150.0, 120.0, 120.0, 150.0, 150.0, 136.0, 250.0, 180.0]
# index [voc][bin-1]  (bins: c1, c10, c100, c1000)
_VBS_ALPHA_LO = [
    [0.0000, 0.0750, 0.0000, 0.0000],
    [0.0000, 0.3000, 0.0000, 0.0000],
    [0.0045, 0.0090, 0.0600, 0.2250],
    [0.0225, 0.0435, 0.1290, 0.3750],
    [0.0750, 0.2250, 0.3750, 0.5250],
    [0.0750, 0.3000, 0.3750, 0.5250],
    [0.0090, 0.0300, 0.0150, 0.0000],
    [0.0750, 0.1500, 0.7500, 0.9000],
    [0.1073, 0.0918, 0.3587, 0.6075],
]
_VBS_ALPHA_HI = [
    [0.0000, 0.0375, 0.0000, 0.0000],
    [0.0000, 0.1500, 0.0000, 0.0000],
    [0.0008, 0.0045, 0.0375, 0.1500],
    [0.0030, 0.0255, 0.0825, 0.2700],
    [0.0030, 0.1650, 0.3000, 0.4350],
    [0.0015, 0.1950, 0.3000, 0.4350],
    [0.0003, 0.0225, 0.0150, 0.0000],
    [0.0750, 0.1500, 0.7500, 0.9000],
    [0.0120, 0.1215, 0.2010, 0.5070],
]


def _extract_vbs_yield(args, raw_args=None, coef=1.0):
    """vbs_yield(nume, den, voc_vec, bin_vec) * coef: NOx-branching VBS yield rate.

    yield = (alphahi[B] + alphalo[B]*(1-B)) * dens_ratio * mw_prec/250 with
    dens_ratio = 1.5/1.5 = 1; B = nume/(nume+den+1e-35). The scalar multiplier
    (e.g. 5.4e-11) arrives as *coef*.
    """
    raw = _raw(args, raw_args)
    voc_name = raw[2].lower() if len(raw) > 2 else ""
    bin_name = raw[3].lower() if len(raw) > 3 else ""
    voc = _VBS_VOC.get(voc_name)
    bin_idx = _VBS_BIN.get(bin_name)
    if voc is None or bin_idx is None:
        raise ValueError(
            f"vbs_yield: cannot map index variables ({raw[2:]!r}) to table indices")
    return {"cantera_type": "custom-rate", "class": "wrf-vbs-yield",
            "prefactor": float(coef),
            "alpha-hi": _VBS_ALPHA_HI[voc - 1][bin_idx - 1],
            "alpha-lo": _VBS_ALPHA_LO[voc - 1][bin_idx - 1],
            "mw-ratio": _VBS_MW[voc - 1] / 250.0,
            "nume": "NUME", "den": "DEN"}


def _extract_usr23(args, raw_args=None, coef=1.0):
    """usr23(T,C_M): SO2+OH, CAM-Chem 2018 — fixed-Fc=0.6/N=1 Troe, kinf=1.5e-12."""
    return _troe_fc(3.0e-31, -3.3, 0.0, 1.5e-12, 0.0, 0.0, 0.6)


def _extract_usr24(args, raw_args=None, coef=1.0):
    """usr24(T,C_M): DMS+OH quenching by 0.21*M, F=1.

    1.7e-42*e^{7810/T}*0.21*M / (1 + 5.5e-31*e^{7460/T}*0.21*M). The denominator has
    no /kinf, so in the kinf*Pr/(1+Pr) form Pr must equal y = 5.5e-31*e^{7460/T}*0.21M:
    k0_eff = 0.21*1.7e-42*e^{7810/T} (= y*kinf), kinf = (1.7e-42/5.5e-31)*e^{350/T} —
    exact.
    """
    return _troe_fc(0.21 * 1.7e-42, 0.0, -7810.0, 1.7e-42 / 5.5e-31, 0.0, -350.0, 1.0)


# ---------------------------------------------------------------------------
# registration
# ---------------------------------------------------------------------------

# ---------------------------------------------------------------------------
# crimech / cri_mosaic_* locals
# ---------------------------------------------------------------------------

def _extract_kmt_iupac(args, raw_args=None, coef=1.0):
    """KMT_IUPAC(k0_300,n,kinf_300,m,Fc,T,cair) — crimech.def #INLINE (Atkinson
    2004 explicit form): k0_T = k0*(300/T)^n*cair, kinf_T = kinf*(300/T)^m,
    F_exp = Fc^(1/(1+(log10(k_ratio)/Nint)^2)) with the STANDARD IUPAC
    broadening exponent Nint = 0.75 - 1.27*log10(Fc) (not the WRF-conform N=1)."""
    k0, n, kinf, m, fc = args[:5]
    return _troe_fc(k0, -n, 0.0, kinf, -m, 0.0, fc, 0.75 - 1.27 * math.log10(fc))


def _extract_kmt_oh_no(args, raw_args=None, coef=1.0):
    """KMT_OH_NO(T,C_M) — OH+NO[+M], crimech.def #INLINE: hardcoded falloff
    k0 = 7.4e-31*(300/T)^2.4, kinf = 3.3e-11*(300/T)^0.3 with the
    TEMPERATURE-DEPENDENT broadening factor Fc = exp(-T/1420). Encoded as the
    native Cantera falloff whose Troe
      F_cent = (1-A)*exp(-T/T3) + A*exp(-T/T1) + exp(-T2/T)
    at A = 0, T3 = 1420, T1 = T2 = 1e30 (sentinel exp(-1e30/T) underflows to
    exactly 0) reproduces Fc = exp(-T/1420) exactly."""
    return {
        "cantera_type": "falloff",
        "low": {"A": 7.4e-31, "b": -2.4, "Ea": 0.0},
        "high": {"A": 3.3e-11, "b": -0.3, "Ea": 0.0},
        "Troe": {"A": 0.0, "T3": 1420.0, "T1": 1e30, "T2": 1e30},
    }


def _extract_iupac_ch3sch3(args, raw_args=None, coef=1.0):
    """iupac_ch3sch3(a2,b2,a3,b3,cin_o2,T) — DMS+OH, crimech.def #INLINE
    (IUPAC preferred values): tr = 1 + ARR2(a3,b3,T)*cin_o2;
    k = ARR2(a2,b2,T)*cin_o2/tr. The single callsite passes
    cin_o2 = C_M*0.2, so with x = ARR2(a3,b3,T)*0.2*M
    k = ARR2(a2,b2,T) * x/(1+x) = kinf*Pr/(1+Pr) — an exact Lindemann falloff
    with kinf = ARR2(a2,b2,T) (fold the 0.2 O2 fraction into the low limit)."""
    a2, b2, a3, b3 = args[:4]
    return {
        "cantera_type": "falloff",
        "low": {"A": a3 * 0.2, "b": 0.0, "Ea": b3},
        "high": {"A": a2, "b": 0.0, "Ea": b2},
    }


def _extract_usr_o_o2(args, raw_args=None, coef=1.0):
    """usr_O_O2(T) — O+O2+M third-body k, t1_mozcart.def: 6.0e-34*(T/300)^-2.4.
    The row's explicit M reactant supplies the third body (order 3)."""
    return _arr(6.0e-34 * 300.0 ** 2.4, -2.4, 0.0)


def _extract_usr_o_o_m(args, raw_args=None, coef=1.0):
    """usr_O_O_M(T) — t1_mozcart.def: 2.76e-34*exp(+720/T)."""
    return _arr(2.76e-34, 0.0, -720.0)


def _extract_usr_ch3coch3_oh(args, raw_args=None, coef=1.0):
    """usr_CH3COCH3_OH(T) — acetone+OH, t1_mozcart.def:
    3.82e-11*exp(-2000/T) + 1.33e-13. A sum of two Arrhenius terms: returned
    as two mass-action-equivalent channel rows (same protocol as racm's
    split CO+OH sum)."""
    return [
        _arr(3.82e-11, 0.0, 2000.0),
        _arr(1.33e-13, 0.0, 0.0),
    ]


# t1_mozcart CESM "*_M" thermal-decomposition rows: the Fortran divides TROEE
# (or a 1/T Arrhenius) by C_M and the row carries the explicit M reactant —
# the products cancel, so the registered law is the M-free form and the
# preprocess strips the equation-side M tokens.

def _extract_usr_mco3_no2(args, raw_args=None, coef=1.0):
    """usr_MCO3_NO2(T,C_M) = 1.1e-11*300/(T*C_M): after M cancellation
    k = 3.3e-9/T."""
    return _arr(1.1e-11 * 300.0, -1.0, 0.0)


def _extract_usr_mpan_m(args, raw_args=None, coef=1.0):
    """usr_MPAN_M(T,C_M) = 1.2221e17*300*exp(-14000/T)/(T*C_M): after M
    cancellation k = 3.6663e19*T^-1*exp(-14000/T)."""
    return _arr(1.2221e17 * 300.0, -1.0, 14000.0)


def _extract_usr_ho2no2_m(args, raw_args=None, coef=1.0):
    """usr_HO2NO2_M(T,C_M) = TROEE(4.76e26,10900,1.8e-31,3.2,4.7e-12,1.4)/C_M:
    TROEE with the outer Arrhenius absorbed into both limits (Pr invariant);
    the /C_M cancels the row's explicit M reactant."""
    a, b, k0, n, kinf, m = 4.76e26, 10900.0, 1.8e-31, 3.2, 4.7e-12, 1.4
    return _troe_fc(k0 * a, -n, b, kinf * a, -m, b, 0.6)


def _extract_usr_pan_m(args, raw_args=None, coef=1.0):
    """usr_PAN_M(T,C_M) = TROEE(1.111e28,14000,8.5e-29,6.5,1.1e-11,0)/C_M."""
    a, b, k0, n, kinf, m = 1.111e28, 14000.0, 8.5e-29, 6.5, 1.1e-11, 0.0
    return _troe_fc(k0 * a, -n, b, kinf * a, -m, b, 0.6)


def _extract_usr_pbznit_m(args, raw_args=None, coef=1.0):
    """usr_PBZNIT_M(T,C_M) = TROEE(1.111e28,14000,9.7e-29,5.6,9.3e-12,0)/C_M."""
    a, b, k0, n, kinf, m = 1.111e28, 14000.0, 9.7e-29, 5.6, 9.3e-12, 0.0
    return _troe_fc(k0 * a, -n, b, kinf * a, -m, b, 0.6)


def _extract_usr_n2o5_m(args, raw_args=None, coef=1.0):
    """usr_N2O5_M(T,C_M) = TROEE(3.333e26,10900,2.2e-30,4.4,1.4e-12,0.7)/C_M."""
    a, b, k0, n, kinf, m = 3.333e26, 10900.0, 2.2e-30, 4.4, 1.4e-12, 0.7
    return _troe_fc(k0 * a, -n, b, kinf * a, -m, b, 0.6)


# ---------------------------------------------------------------------------
# t1_mozcart usr_*_aer: first-order heterogeneous uptake over the host aerosol
# size distribution —
#   k = sum_i AREA_i / (0.5*D_i/dg + 4/(c_X*sqrt(T)*gamma_X))   [1/s]
# (dg = 0.1 um; per-species gamma and c_X = (0.992-1.40)e3*sqrt(T) are
# hardcoded in t1_mozcart.def #INLINE). AREA_i/D_i are the WRF host aerosol
# arrays (aero_srf_area(:), aero_diam(:)) with no KPP-visible value — no
# closed form in (T, M) exists: registered as fixed placeholders k = 0.0
# (the equivalent of WRF's IAERORATE=0 switch, the RTDAT_AE_SO2/RC_N2O5
# protocol). Supply the host formula as a scenario input where aerosol
# uptake matters.
# ---------------------------------------------------------------------------

def _extract_usr_aer_placeholder(args, raw_args=None, coef=1.0):
    """usr_*_aer: host-aerosol-state uptake; documented fixed placeholder k=0."""
    return _arr(0.0, 0.0, 0.0)


_AER_ENTRIES = tuple(
    (name, ("aero_srf_area", "aero_diam", "temp"), _extract_usr_aer_placeholder)
    for name in ("USR_HO2_AER", "USR_N2O5_AER", "USR_NO2_AER", "USR_NO3_AER",
                 "USR_HONITR_AER", "USR_ISOPNIT_AER", "USR_NC4CH2OH_AER",
                 "USR_NC4CHO_AER", "USR_NTERPOOH_AER", "USR_ONITR_AER",
                 "USR_TERPNIT_AER")
) + (("USR_GLYOXAL_AER", ("aero_srf_area", "temp"), _extract_usr_aer_placeholder),)


# ---------------------------------------------------------------------------
# racm_soa_vbs / racm_soa_vbs_het mechanism-local laws
# ---------------------------------------------------------------------------

def _extract_k268(args, raw_args=None, coef=1.0):
    """k268(T,C_M): NO2+Cl[+M] (racm_soa_vbs_het.def {266:239}, #INLINE) —
    fixed-Fc Troe with the cbmz (T/300)^n sign convention:
    k00 = 1.8e-31*(T/300)^-2*M, k11 = 1.0e-10*(T/300)^-1, Fc = 0.6, N = 1."""
    return _troe_fc(1.8e-31, -2.0, 0.0, 1.0e-10, -1.0, 0.0, 0.6)


def _extract_k57(args, raw_args=None, coef=1.0):
    """k57/k63(T,C_M): CO+OH[+M] — racm_soa_vbs.def k57 ({057:034}) and
    racm_soa_vbs_het.def k63 ({061:034}), byte-identical bodies.

    Fixed-Fc=0.6/N=1 Troe falloff PLUS a chemical-activation limb:
      Troe:    k0 = 5.9e-33*(300/T)^1.4*M, kinf = 1.1e-12*(300/T)^-1.3
      ChemAct: kact/(1+Pr_a)*F(Pr_a), kact = 1.5e-13*(300/T)^-0.6,
               Pr_a = kact*M/(2.9e9*(300/T)^-6.1)
    NOTE the activation numerator carries NO *M — the Fortran divides kinf_act
    by C_M (k57cact = k0_T'/(1+k_ratio)*F with kinf_T' = 2.9e9*(300/T)^-6.1/C_M):
    first-order (-> kact) at zero pressure, vanishing at high pressure. The new
    'wrf-chem-act' custom-rate class evaluates exactly this form (WRF_Chem_ChemAct).
    """
    return {"cantera_type": "custom-rate", "class": "wrf-chem-act",
            "k0": 5.9e-33, "n0": 1.4,
            "kinf": 1.1e-12, "ninf": -1.3,
            "Fc": 0.6, "N": 1.0,
            "kact": 1.5e-13, "nact": -0.6,
            "kinf_act": 2.9e9, "ninf_act": -6.1}


def _scaled(extract, keys):
    """Fold a callsite's numeric prefactor (coef) into the returned parameters.

    WRF rate expressions frequently carry a leading scalar: fixed-trace-gas
    mole fractions folded into the rate (``5.8D-7*ARR3(...,TEMP)`` = fixed H2
    at 580 ppb), O2 fractions (``.20946e0*ARR2(...)``), or the branching
    fractions of multi-channel sums (``0.21*ARR3MS(...)``). WRF's KPP evaluates
    the whole expression against the fixed M pool (cair), so the prefactor
    multiplies the rate law linearly: scaling the Arrhenius A, both falloff
    limits together (Pr invariant), or each EP/Keff additive term is exact.
    Extractors that consume coef themselves (j, wrfphotcap, vbs_yield) are
    registered unwrapped.
    """
    def _wrapped(args, raw_args=None, coef=1.0):
        params = extract(args, raw_args=raw_args, coef=1.0)
        if coef is not None and coef != 1.0:
            for k in keys:
                if k in params:
                    params[k] = params[k] * coef
        return params
    return _wrapped


_LIMITS = ("low-A", "high-A")     # both falloff limits scale: Pr invariant
_TERMS3 = ("a0", "a2", "a3")      # wrf-ep2 additive terms
_TERMS2 = ("a1", "a2")            # wrf-ep3 additive terms

_ENTRIES = (
    # shared WRF_conform laws
    ("ARR", ("a", "b", "c", "temp"), _scaled(_extract_arr, ("A",))),
    ("ARR2", ("a", "b", "temp"), _scaled(_extract_arr2, ("A",))),
    ("THERMAL_T2", ("c", "d", "temp"), _scaled(_extract_thermal_t2, ("A",))),
    ("TROE", ("k0_300", "n", "kinf_300", "m", "temp", "cair"), _scaled(_extract_troe, _LIMITS)),
    ("TROEE", ("a", "b", "k0_300", "n", "kinf_300", "m", "temp", "cair"), _scaled(_extract_troee, _LIMITS)),
    ("TROEMS", ("k0_300", "n", "kinf_300", "m", "temp", "c_m"), _scaled(_extract_troems, _LIMITS)),
    ("TROEEMS", ("a", "b", "k0_300", "n", "kinf_300", "m", "temp", "c_m"), _scaled(_extract_troeems, _LIMITS)),
    ("FALL", ("a0", "b0", "c0", "a1", "b1", "c1", "cf", "temp", "cair"), _scaled(_extract_fall, _LIMITS)),
    ("F2", ("a0", "b0", "c0", "a1", "b1", "c1", "cf", "cn", "temp", "cair"), _scaled(_extract_f2, _LIMITS)),
    ("EP2", ("a0", "c0", "a2", "c2", "a3", "c3", "temp", "cair"), _scaled(_extract_ep2, _TERMS3)),
    ("EP3", ("a1", "c1", "a2", "c2", "temp", "cair"), _scaled(_extract_ep3, _TERMS2)),
    # nmhc9.def locals
    ("RJPL", ("k0300", "q", "ku300", "r", "m", "t"), _scaled(_extract_rjpl, _LIMITS)),
    ("RJPLEQ", ("k0300", "q", "ku300", "r", "m", "t", "f", "g"), _scaled(_extract_rjpleq, _LIMITS)),
    ("RALKE", ("k0300", "q", "ku", "fc", "m", "t"), _scaled(_extract_ralke, _LIMITS)),
    ("TROE2", ("m", "t", "beta", "k0", "k0e", "kinf", "tc"), _scaled(_extract_troe2, ("k0", "kinf"))),
    ("RHNO3", ("m", "t"), _scaled(_extract_rhno3, _TERMS3)),
    ("RHO2HO2", ("m", "h2o", "t"), _scaled(_extract_rho2ho2, ("rx1", "rx2", "rx3"))),
    ("RCH3OOHOH", ("t",), _scaled(_extract_rch3oooh, ("A",))),
    ("j", ("channel",), _extract_j),                      # consumes coef as scale
    ("wrfphotcap", ("cap", "scale", "channel"), _extract_wrfphotcap),
    ("wrfh2o", ("x", "y"), _scaled(_extract_wrfh2o, _TERMS2)),
    # cbmz locals
    ("ARR3", ("a", "b", "temp"), _scaled(_extract_arr2, ("A",))),
    ("ARR3MS", ("a", "b", "temp", "c_m"), _scaled(_extract_arr3ms, ("A",))),
    ("peroxy", ("k", "x1", "x2", "x3", "x4", "x5", "x6", "x7", "x8", "x9", "x10",
                "temp", "c_m"), _extract_peroxy),
    ("RK_HO_HNO3", ("temp", "c_m"), _scaled(_extract_rk_ho_hno3, _TERMS3)),
    ("RK_2HO2", ("temp", "c_m"), _scaled(_extract_rk_2ho2, _TERMS2)),
    ("RK_2HO2_H2O", ("temp", "c_m"), _scaled(_extract_rk_2ho2_h2o, _TERMS2)),
    ("RK_CO_HO", ("temp", "c_m"), _scaled(_extract_rk_co_ho, _TERMS2)),
    ("k46", ("temp", "c_m"), _scaled(_extract_k46, ("k0", "k2", "k3"))),
    # mozart locals
    ("JPL_TROE", ("k0_300", "n", "kinf_300", "m", "base", "temp", "cair"), _scaled(_extract_jpl_troe, _LIMITS)),
    ("Keff", ("a0", "b0", "c0", "temp", "x1", "x2", "y1", "y2"), _scaled(_extract_keff, ("A0",))),
    ("Keff2", ("c0", "x1", "x2", "y1", "y2"), _scaled(_extract_keff2, ("C0",))),
    ("usr5", ("temp", "c_m"), _scaled(_extract_usr5, _TERMS3)),
    ("usr8", ("temp", "c_m"), _scaled(_extract_usr8, _TERMS2)),
    ("usr9", ("temp", "c_m", "c_h2o"), _scaled(_extract_usr9, ("ko", "kinf", "fc"))),
    ("usr16", ("rh", "temp"), _extract_zero),
    ("usr17", ("rh", "temp"), _extract_zero),
    ("usr17a", ("rh", "temp"), _extract_zero),
    ("usr23", ("temp", "c_m"), _scaled(_extract_usr23, _LIMITS)),
    ("usr24", ("temp", "c_m"), _scaled(_extract_usr24, _LIMITS)),
    ("usr26", ("rh", "temp"), _extract_zero),
    ("vbs_yield", ("nume", "den", "voc_idx", "bin_idx"), _extract_vbs_yield),  # consumes coef
    # crimech / cri_mosaic_* locals
    ("K47", ("temp", "c_m"), _scaled(_extract_usr23, _LIMITS)),  # k47 == usr23 body
    ("KMT_IUPAC", ("k0_300", "n", "kinf_300", "m", "fc", "temp", "cair"),
     _scaled(_extract_kmt_iupac, _LIMITS)),
    ("KMT_OH_NO", ("temp", "c_m"), _extract_kmt_oh_no),
    ("iupac_ch3sch3", ("a2", "b2", "a3", "b3", "cin_o2", "temp"),
     _extract_iupac_ch3sch3),
    # t1_mozcart (CESM MOZART-T1) locals — exact-form aliases of shared bodies
    ("USR_CO_OH_A", ("temp", "c_m"), _scaled(_extract_usr8, _TERMS2)),   # == usr8
    ("USR_DMS_OH", ("temp", "c_m"), _scaled(_extract_usr24, _LIMITS)),   # == usr24
    ("USR_SO2_OH", ("temp", "c_m"), _scaled(_extract_usr23, _LIMITS)),   # == usr23
    ("USR_HNO3_OH", ("temp", "c_m"), _scaled(_extract_usr5, _TERMS3)),   # == usr5
    ("USR_HO2_HO2", ("temp", "c_m", "c_h2o"),
     _scaled(_extract_usr9, ("ko", "kinf", "fc"))),                      # == usr9
    ("USR_O_O2", ("temp",), _extract_usr_o_o2),
    ("USR_O_O_M", ("temp",), _extract_usr_o_o_m),
    ("USR_CH3COCH3_OH", ("temp",), _extract_usr_ch3coch3_oh),
    # t1_mozcart CESM "*_M" label family: the rate body carries /C_M and the row
    # lists the explicit M reactant that cancels it — net law has no [M]; the
    # preprocess strips the equation-side M tokens for these rows.
    ("USR_MCO3_NO2", ("temp", "c_m"), _extract_usr_mco3_no2),
    ("USR_MPAN_M", ("temp", "c_m"), _extract_usr_mpan_m),
    ("USR_HO2NO2_M", ("temp", "c_m"), _extract_usr_ho2no2_m),
    ("USR_PAN_M", ("temp", "c_m"), _extract_usr_pan_m),
    ("USR_PBZNIT_M", ("temp", "c_m"), _extract_usr_pbznit_m),
    ("USR_N2O5_M", ("temp", "c_m"), _extract_usr_n2o5_m),
    # racm_soa_vbs_het local
    ("k268", ("temp", "c_m"), _scaled(_extract_k268, _LIMITS)),
    # racm_soa_vbs / racm_soa_vbs_het locals: k45 ({045:022} HO+HNO3) and
    # k50 ({049:022}, het twin) are byte-identical to the mozart usr5 body
    ("k45", ("temp", "c_m"), _scaled(_extract_usr5, _TERMS3)),
    ("k50", ("temp", "c_m"), _scaled(_extract_usr5, _TERMS3)),
    # k57 ({057:034} CO+HO=HO2+CO2) == k63 ({061:034}, het twin): Troe +
    # chemical activation -> 'wrf-chem-act'. A callsite prefactor folds into
    # all four A-params: Pr and Pr_act stay invariant and both limb numerators
    # scale linearly, so the fold is exact.
    ("k57", ("temp", "c_m"), _scaled(_extract_k57, ("k0", "kinf", "kact", "kinf_act"))),
    ("k63", ("temp", "c_m"), _scaled(_extract_k57, ("k0", "kinf", "kact", "kinf_act"))),
    # t1_mozcart aerosol-uptake placeholders (host aerosol state; k = 0)
    *_AER_ENTRIES,
    # cb05_sorg_vbs_aq local: a bare host-injected VARIABLE (no call parentheses) —
    # reached via the bare-name branch in rate_solver.resolve_geoschem_rate
    ("RTDAT_AE_SO2", (), _extract_rtdat_ae_so2),
    # radm2/radm2sorg local: same pattern — bare host-injected VARIABLE (N2O5
    # heterogeneous hydrolysis, RH-dependent Fortran in kpp_mechd_ibu_*.inc)
    ("RC_N2O5", (), _extract_rc_n2o5),
)

for _name, _arg_names, _extract in _ENTRIES:
    REGISTRY[_name] = GCRateFunction(
        name=_name, arg_names=list(_arg_names), cantera_type="custom-rate",
        extract_params=_extract, wants_raw=True,
    )
