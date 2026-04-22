"""Cantera extensible-rate implementations for GEOS-Chem custom rate functions.

Fortran Mapping Table
=====================
==================  ============================  ==========================  =====================  ====================
Detector Name        Rate Class                    Data Class                  Fortran Function      Description
==================  ============================  ==========================  =====================  ====================
gc-nit-alk           GCNitAlkRate                  GCNitAlkData               GC_NIT, GC_ALK        Nitrate/alkyl nitrate branching (34 rxn)
gc-epo               GCEpoRate                     GCEpoData                   GC_EPO_a              Epoxy radical + OH (12 rxn)
gc-ro2-no-additional-  GCRO2NoAdditionalCarbonRate  GCRO2NoAdditionalCarbonData GC_RO2NO_A2_aca,      RO2+NO additional carbon (4 rxn)
  carbon                                                                    GC_RO2NO_B2_aca
gc-ro2ho2            GCRO2HO2Rate                  GCRO2HO2Data               GC_RO2HO2_aca         RO2+HO2 acetaldehyde (5 rxn)
gc-ho2ho2            GCHO2HO2Rate                  GCHO2HO2Data               GC_HO2HO2_acac        HO2+HO2 with H2O enhancement (1 rxn)
gc-temperature-      GCTemperatureBranchRate      GCTemperatureBranchData     GC_TBRANCH_1_acac     Temperature-branching (2 rxn)
  branch
gc-tunneling-plus    GCTunnelingPlusRate          GCTunnelingPlusData        TUNPLUS_abcde         Tunneling + Wigner (2 rxn)
gc-iso               GCISORate                     GCISOData                  GC_ISO1, GC_ISO2      Isoprene OH adduct branching (4 rxn)
gc-jplac             GCJPLAcRate                   GCJPLAcData                GCJPLAC_ababac        JPL acetic acid channel (3 rxn)
gc-jpleq             GCJPLEqRate                   GCJPLEqData                GCJPLEQ_acabab        JPL equilibrium constant (9 rxn)
gc-dmsoh             GCDMSOhRate                   GCDMSOhData                GC_DMSOH_acac         DMS+OH channel (1 rxn)
gc-glyxno3           GCGlyxNO3Rate                 GCGlyxNO3Data              GC_GLYXNO3_ac         Glyoxal+NO3 (1 rxn)
gc-glycoh            GCGlycohRate                  GCGlycohData               GC_GLYCOH_A_a,        Glycolaldehyde+OH branching (2 rxn)
                                                                          GC_GLYCOH_B_a
gc-hacoh             GCHacohRate                   GCHacohData                GC_HACOH_A_ac,        Hydroxyacetone+OH branching (2 rxn)
                                                                          GC_HACOH_B_ac
==================  ============================  ==========================  =====================  ====================
"""
import cantera as ct
from math import exp, log10

# ==============================================================================
# Unit Conversion Helpers (self-contained -- copied from generic.py)
# ==============================================================================

MOL_CM3_PER_KMOL_M3 = 6.02214076e20

def si_to_cgs_conc(kmol_m3):
    """SI (kmol/m3) -> CGS (molecules/cm3)"""
    return kmol_m3 * MOL_CM3_PER_KMOL_M3

def cgs_to_si_rate_factor(order):
    """Multiplier to convert rate constant k from CGS back to SI."""
    if order <= 1:
        return 1.0
    return MOL_CM3_PER_KMOL_M3 ** (order - 1)


# ==============================================================================
# Class 1: GCNitAlkRate  (GC_NIT + GC_ALK, ~34 reactions)
# ==============================================================================

# ── GC_NIT / GC_ALK: Nitrate/alkyl nitrate branching (34 reactions) ──
# Fortran: GC_NIT(a0, b0, c0, n, x0, y0)          [T, NUMDEN from gckpp_Global]
#          GC_ALK(a0, b0, c0, n, x0, y0)          [T, NUMDEN from gckpp_Global]
# F90: k = MAX(a0*(x0-T*y0)*exp(b0/T) * k2/(k2+c0), 0)
#      k = MAX(a0*(x0-T*y0)*exp(b0/T) * c0/(k2+c0), 0)

class GCNitAlkData(ct.ExtensibleRateData):
    __slots__ = ("T", "C_SI")
    def __init__(self):
        self.T = self.C_SI = None
    def update(self, gas):
        if self.T != gas.T or self.C_SI != gas.density_mole:
            self.T, self.C_SI = gas.T, gas.density_mole
            return True
        return False


@ct.extension(name="gc-nit-alk", data=GCNitAlkData)
class GCNitAlkRate(ct.ExtensibleRate):
    """
    GC_NIT: k = MAX(a0*(x0-T*y0)*exp(b0/T) * k2/(k2+c0), 0)
    GC_ALK: k = MAX(a0*(x0-T*y0)*exp(b0/T) * c0/(k2+c0), 0)
      where k0 = 2e-22*exp(n)*M, k1 = 0.43*(T/298)^(-8),
            k2 = (k0/(1+k1)) * 0.41^(1/(1+log10(k1)^2))
    """
    __slots__ = ("a0", "b0", "c0", "n", "x0", "y0", "branch", "conversion_factor")

    def set_parameters(self, params, units):
        self.a0 = float(params["a0"])
        self.b0 = float(params["b0"])
        self.c0 = float(params["c0"])
        self.n = float(params["n"])
        self.x0 = float(params["x0"])
        self.y0 = float(params["y0"])
        self.branch = params.get("branch", "nit")
        self.conversion_factor = cgs_to_si_rate_factor(int(params.get("order", 2)))

    def eval(self, data):
        T = data.T
        M = si_to_cgs_conc(data.C_SI)
        k0 = 2.0e-22 * exp(self.n) * M
        k1 = 0.43 * (T / 298.0) ** (-8)
        xyrat = k0 / k1
        blog = log10(max(xyrat, 1e-30))
        fexp = 1.0 / (1.0 + blog * blog)
        k2 = (k0 / (1.0 + xyrat)) * (0.41 ** fexp)
        k4 = self.a0 * (self.x0 - T * self.y0)
        k_arr = k4 * exp(self.b0 / T)
        if self.branch == "nit":
            k = k_arr * k2 / (k2 + self.c0)
        else:
            k = k_arr * self.c0 / (k2 + self.c0)
        return max(k, 0.0) * self.conversion_factor


# ==============================================================================
# Class 2: GCEpoRate  (GC_EPO_a, ~12 reactions)
# ==============================================================================

# ── GC_EPO_a: Epoxy radical + OH reaction (12 reactions) ──
# Fortran: GC_EPO_a(a1, e1, m1)                    [T, NUMDEN from gckpp_Global]
# F90: k = a1*exp(e1/T) / (1 + m1*NUMDEN)

class GCEpoData(ct.ExtensibleRateData):
    __slots__ = ("T", "C_SI")
    def __init__(self):
        self.T = self.C_SI = None
    def update(self, gas):
        if self.T != gas.T or self.C_SI != gas.density_mole:
            self.T, self.C_SI = gas.T, gas.density_mole
            return True
        return False


@ct.extension(name="gc-epo", data=GCEpoData)
class GCEpoRate(ct.ExtensibleRate):
    """F90: k = a1*exp(e1/T) / (1 + m1*NUMDEN)"""
    __slots__ = ("a1", "e1", "m1", "conversion_factor")

    def set_parameters(self, params, units):
        self.a1 = float(params["a1"])
        self.e1 = float(params["e1"])
        self.m1 = float(params["m1"])
        self.conversion_factor = cgs_to_si_rate_factor(int(params.get("order", 2)))

    def eval(self, data):
        T = data.T
        M = si_to_cgs_conc(data.C_SI)
        k = self.a1 * exp(self.e1 / T) / (1.0 + self.m1 * M)
        return k * self.conversion_factor


# ==============================================================================
# Class 3: GCRO2NoAdditionalCarbonRate  (GC_RO2NO_A2_aca + GC_RO2NO_B2_aca, ~4 reactions)
# ==============================================================================

# ── GC_RO2NO_A2_aca / GC_RO2NO_B2_aca: RO2+NO additional carbon branching (4 reactions) ──
# Fortran: GC_RO2NO_A2_aca(a0, c0, a1)             [T, NUMDEN from gckpp_Global]
#          GC_RO2NO_B2_aca(a0, c0, a1)             [T, NUMDEN from gckpp_Global]
# F90: A2: k = k0*fyrno3
#      B2: k = k0*(1-fyrno3)
#      where k0 = a0*exp(c0/T), fyrno3 from falloff computation.

class GCRO2NoAdditionalCarbonData(ct.ExtensibleRateData):
    __slots__ = ("T", "C_SI")
    def __init__(self):
        self.T = self.C_SI = None
    def update(self, gas):
        if self.T != gas.T or self.C_SI != gas.density_mole:
            self.T, self.C_SI = gas.T, gas.density_mole
            return True
        return False


@ct.extension(name="gc-ro2-no-additional-carbon", data=GCRO2NoAdditionalCarbonData)
class GCRO2NoAdditionalCarbonRate(ct.ExtensibleRate):
    """
    A2: k = k0*fyrno3
    B2: k = k0*(1-fyrno3)
    where k0 = a0*exp(c0/T), fyrno3 from falloff computation.
    """
    __slots__ = ("a0", "c0", "a1", "branch", "conversion_factor")

    def set_parameters(self, params, units):
        self.a0 = float(params["a0"])
        self.c0 = float(params["c0"])
        self.a1 = float(params["a1"])
        self.branch = params.get("branch", "A")
        self.conversion_factor = cgs_to_si_rate_factor(int(params.get("order", 2)))

    def eval(self, data):
        T = data.T
        M = si_to_cgs_conc(data.C_SI)
        k0 = self.a0 * exp(self.c0 / T)
        xxyn = 1.94e-22 * exp(0.97 * self.a1) * M
        yyyn = 0.826 * (300.0 / T) ** 8.1
        xyrat = xxyn / yyyn
        aaa = log10(max(xyrat, 1e-30))
        zzyn = 1.0 / (1.0 + aaa * aaa)
        rarb = (xxyn / (1.0 + xyrat)) * (0.411 ** zzyn)
        fyrno3 = rarb / (1.0 + rarb)
        if self.branch == "A":
            k = k0 * fyrno3
        else:
            k = k0 * (1.0 - fyrno3)
        return k * self.conversion_factor


# ==============================================================================
# Class 4: GCRO2HO2Rate  (GC_RO2HO2_aca, ~5 reactions)
# ==============================================================================

# ── GC_RO2HO2_aca: RO2+HO2 acetaldehyde pathway (5 reactions) ──
# Fortran: GC_RO2HO2_aca(a0, c0, a1)                [T from gckpp_Global]
# F90: k = a0*exp(c0/T) * (1 - exp(-0.245*a1))

class GCRO2HO2Data(ct.ExtensibleRateData):
    __slots__ = ("T",)
    def __init__(self):
        self.T = None
    def update(self, gas):
        if self.T != gas.T:
            self.T = gas.T
            return True
        return False


@ct.extension(name="gc-ro2ho2", data=GCRO2HO2Data)
class GCRO2HO2Rate(ct.ExtensibleRate):
    """F90: k = a0*exp(c0/T) * (1 - exp(-0.245*a1))"""
    __slots__ = ("a0", "c0", "a1", "conversion_factor")

    def set_parameters(self, params, units):
        self.a0 = float(params["a0"])
        self.c0 = float(params["c0"])
        self.a1 = float(params["a1"])
        self.conversion_factor = cgs_to_si_rate_factor(int(params.get("order", 2)))

    def eval(self, data):
        T = data.T
        k = self.a0 * exp(self.c0 / T) * (1.0 - exp(-0.245 * self.a1))
        return k * self.conversion_factor


# ==============================================================================
# Class 5: GCHO2HO2Rate  (GC_HO2HO2_acac, 1 reaction)
# ==============================================================================

# ── GC_HO2HO2_acac: HO2+HO2 with H2O enhancement (1 reaction) ──
# Fortran: GC_HO2HO2_acac(a0, c0, a1, c1)         [T, NUMDEN, H2O from gckpp_Global]
# F90: k = (a0*exp(c0/T) + a1*exp(c1/T)*NUMDEN) * (1 + 1.4e-21*H2O*exp(2200/T))

class GCHO2HO2Data(ct.ExtensibleRateData):
    __slots__ = ("T", "C_SI", "H2O_X")
    def __init__(self):
        self.T = self.C_SI = self.H2O_X = None
    def update(self, gas):
        T_new, C_new = gas.T, gas.density_mole
        H2O_new = 0.0
        try:
            H2O_new = gas.X[gas.species_index("H2O")]
        except (ValueError, AttributeError):
            pass
        if self.T != T_new or self.C_SI != C_new or self.H2O_X != H2O_new:
            self.T, self.C_SI, self.H2O_X = T_new, C_new, H2O_new
            return True
        return False


@ct.extension(name="gc-ho2ho2", data=GCHO2HO2Data)
class GCHO2HO2Rate(ct.ExtensibleRate):
    """F90: k = (a0*exp(c0/T) + a1*exp(c1/T)*NUMDEN) * (1 + 1.4e-21*H2O*exp(2200/T))"""
    __slots__ = ("a0", "c0", "a1", "c1", "conversion_factor")

    def set_parameters(self, params, units):
        self.a0 = float(params["a0"])
        self.c0 = float(params["c0"])
        self.a1 = float(params["a1"])
        self.c1 = float(params["c1"])
        self.conversion_factor = cgs_to_si_rate_factor(int(params.get("order", 2)))

    def eval(self, data):
        T = data.T
        M = si_to_cgs_conc(data.C_SI)
        H2O = data.H2O_X * data.C_SI * MOL_CM3_PER_KMOL_M3
        k0 = self.a0 * exp(self.c0 / T)
        k1 = self.a1 * exp(self.c1 / T)
        k = (k0 + k1 * M) * (1.0 + 1.4e-21 * H2O * exp(2200.0 / T))
        return k * self.conversion_factor


# ==============================================================================
# Class 6: GCTemperatureBranchRate  (GC_TBRANCH_1_acac, 2 reactions)
# ==============================================================================

# ── GC_TBRANCH_1_acac: Temperature-branching rate (2 reactions) ──
# Fortran: GC_TBRANCH_1_acac(a0, c0, a1, c1)         [T from gckpp_Global]
# F90: k = a0*exp(c0/T) / (1 + a1*exp(c1/T))

class GCTemperatureBranchData(ct.ExtensibleRateData):
    __slots__ = ("T",)
    def __init__(self):
        self.T = None
    def update(self, gas):
        if self.T != gas.T:
            self.T = gas.T
            return True
        return False


@ct.extension(name="gc-temperature-branch", data=GCTemperatureBranchData)
class GCTemperatureBranchRate(ct.ExtensibleRate):
    """F90: k = a0*exp(c0/T) / (1 + a1*exp(c1/T))"""
    __slots__ = ("a0", "c0", "a1", "c1", "conversion_factor")

    def set_parameters(self, params, units):
        self.a0 = float(params["a0"])
        self.c0 = float(params["c0"])
        self.a1 = float(params["a1"])
        self.c1 = float(params["c1"])
        self.conversion_factor = cgs_to_si_rate_factor(int(params.get("order", 2)))

    def eval(self, data):
        T = data.T
        k = self.a0 * exp(self.c0 / T) / (1.0 + self.a1 * exp(self.c1 / T))
        return k * self.conversion_factor


# ==============================================================================
# Class 7: GCTunnelingPlusRate  (TUNPLUS_abcde, 2 reactions)
# ==============================================================================

# ── TUNPLUS_abcde: Tunneling + Wigner correction rate (2 reactions) ──
# Fortran: TUNPLUS_abcde(a0, b0, c0, d0, e0)          [T from gckpp_Global]
# F90: k = MAX(a0*(d0+T*e0)*exp(b0/T)*exp(c0/T^3), 0)

class GCTunnelingPlusData(ct.ExtensibleRateData):
    __slots__ = ("T",)
    def __init__(self):
        self.T = None
    def update(self, gas):
        if self.T != gas.T:
            self.T = gas.T
            return True
        return False


@ct.extension(name="gc-tunneling-plus", data=GCTunnelingPlusData)
class GCTunnelingPlusRate(ct.ExtensibleRate):
    """F90: k = MAX(a0*(d0+T*e0)*exp(b0/T)*exp(c0/T^3), 0)"""
    __slots__ = ("a0", "b0", "c0", "d0", "e0", "conversion_factor")

    def set_parameters(self, params, units):
        self.a0 = float(params["a0"])
        self.b0 = float(params["b0"])
        self.c0 = float(params["c0"])
        self.d0 = float(params["d0"])
        self.e0 = float(params["e0"])
        self.conversion_factor = cgs_to_si_rate_factor(int(params.get("order", 2)))

    def eval(self, data):
        T = data.T
        k = self.a0 * (self.d0 + T * self.e0) * exp(self.b0 / T) * exp(self.c0 / (T ** 3))
        return max(k, 0.0) * self.conversion_factor


# ==============================================================================
# Class 8: GCISORate  (GC_ISO1 + GC_ISO2, 4 reactions)
# ==============================================================================

# ── GC_ISO1 / GC_ISO2: Isoprene OH adduct branching (4 reactions) ──
# Fortran: GC_ISO1(a0, b0, c0, d0, e0, f0, g0)      [T from gckpp_Global]
#          GC_ISO2(a0, b0, c0, d0, e0, f0, g0)      [T from gckpp_Global]
# F90: ISO1: k = a0*exp(b0/T)*(1-k2)
#      ISO2: k = a0*exp(b0/T)*k2
#      where k0 = d0*exp(e0/T)*exp(1e8/T^3), k1 = f0*exp(g0/T),
#            k2 = c0*k0/(k0+k1)

class GCISOData(ct.ExtensibleRateData):
    __slots__ = ("T",)
    def __init__(self):
        self.T = None
    def update(self, gas):
        if self.T != gas.T:
            self.T = gas.T
            return True
        return False


@ct.extension(name="gc-iso", data=GCISOData)
class GCISORate(ct.ExtensibleRate):
    """
    ISO1: k = a0*exp(b0/T)*(1-k2)
    ISO2: k = a0*exp(b0/T)*k2
    where k0 = d0*exp(e0/T)*exp(1e8/T^3), k1 = f0*exp(g0/T),
          k2 = c0*k0/(k0+k1)
    """
    __slots__ = ("a0", "b0", "c0", "d0", "e0", "f0", "g0", "branch", "conversion_factor")

    def set_parameters(self, params, units):
        self.a0 = float(params["a0"])
        self.b0 = float(params["b0"])
        self.c0 = float(params["c0"])
        self.d0 = float(params["d0"])
        self.e0 = float(params["e0"])
        self.f0 = float(params["f0"])
        self.g0 = float(params["g0"])
        self.branch = params.get("branch", "1")
        self.conversion_factor = cgs_to_si_rate_factor(int(params.get("order", 2)))

    def eval(self, data):
        T = data.T
        k0 = self.d0 * exp(self.e0 / T) * exp(1.0e8 / (T ** 3))
        k1 = self.f0 * exp(self.g0 / T)
        k2 = self.c0 * k0 / (k0 + k1)
        k_arr = self.a0 * exp(self.b0 / T)
        if self.branch == "1":
            k = k_arr * (1.0 - k2)
        else:
            k = k_arr * k2
        return k * self.conversion_factor


# ==============================================================================
# Class 9: GCJPLAcRate  (GCJPLAC_ababac, 3 reactions)
# ==============================================================================

# ── GCJPLAC_ababac: JPL acetic acid formation channel (3 reactions) ──
# Fortran: GCJPLAC_ababac(a1, b1, a2, b2, a3, c3, fv)  [T, NUMDEN from gckpp_Global]
# F90: rlow = a1*(300/T)^b1*NUMDEN, rhigh = a2*(300/T)^b2
#      xyrat = rlow/rhigh, blog = log10(xyrat)
#      fexp = 1/(1+blog^2)
#      k1 = rlow * fv^fexp / (1+xyrat)
#      k2 = a3*exp(c3/T)
#      k = k2 * (1 - k1/rhigh)

class GCJPLAcData(ct.ExtensibleRateData):
    __slots__ = ("T", "C_SI")
    def __init__(self):
        self.T = self.C_SI = None
    def update(self, gas):
        if self.T != gas.T or self.C_SI != gas.density_mole:
            self.T, self.C_SI = gas.T, gas.density_mole
            return True
        return False


@ct.extension(name="gc-jplac", data=GCJPLAcData)
class GCJPLAcRate(ct.ExtensibleRate):
    """
    F90:
      rlow = a1*(300/T)^b1*NUMDEN, rhigh = a2*(300/T)^b2
      xyrat = rlow/rhigh, blog = log10(xyrat)
      fexp = 1/(1+blog^2)
      k1 = rlow * fv^fexp / (1+xyrat)
      k2 = a3*exp(c3/T)
      k = k2 * (1 - k1/rhigh)
    """
    __slots__ = ("a1", "b1", "a2", "b2", "a3", "c3", "fv", "conversion_factor")

    def set_parameters(self, params, units):
        self.a1 = float(params["a1"])
        self.b1 = float(params["b1"])
        self.a2 = float(params["a2"])
        self.b2 = float(params["b2"])
        self.a3 = float(params["a3"])
        self.c3 = float(params["c3"])
        self.fv = float(params["fv"])
        self.conversion_factor = cgs_to_si_rate_factor(int(params.get("order", 2)))

    def eval(self, data):
        T = data.T
        M = si_to_cgs_conc(data.C_SI)
        k300 = 300.0 / T
        rlow = self.a1 * (k300 ** self.b1) * M
        rhigh = self.a2 * (k300 ** self.b2)
        xyrat = rlow / rhigh
        blog = log10(max(xyrat, 1e-30))
        fexp = 1.0 / (1.0 + blog * blog)
        k1 = rlow * (self.fv ** fexp) / (1.0 + xyrat)
        k2 = self.a3 * exp(self.c3 / T)
        k = k2 * (1.0 - k1 / rhigh)
        return k * self.conversion_factor


# ==============================================================================
# Class 10: GCJPLEqRate  (GCJPLEQ_acabab, 9 reactions)
# ==============================================================================

# ── GCJPLEQ_acabab: JPL equilibrium constant (9 reactions) ──
# Fortran: GCJPLEQ_acabab(a0, c0, a1, b1, a2, b2, fv)  [T, NUMDEN from gckpp_Global]
# F90: k0 = a0*exp(c0/T)          # backwards
#      k1 = GCJPLPR_abab(a1,b1,a2,b2,fv)  # forwards (falloff)
#      k = k1/k0

class GCJPLEqData(ct.ExtensibleRateData):
    __slots__ = ("T", "C_SI")
    def __init__(self):
        self.T = self.C_SI = None
    def update(self, gas):
        if self.T != gas.T or self.C_SI != gas.density_mole:
            self.T, self.C_SI = gas.T, gas.density_mole
            return True
        return False


@ct.extension(name="gc-jpleq", data=GCJPLEqData)
class GCJPLEqRate(ct.ExtensibleRate):
    """
    F90:
      k0 = a0*exp(c0/T)          # backwards
      k1 = GCJPLPR_abab(a1,b1,a2,b2,fv)  # forwards (falloff)
      k = k1/k0
    """
    __slots__ = ("a0", "c0", "a1", "b1", "a2", "b2", "fv", "conversion_factor")

    def set_parameters(self, params, units):
        self.a0 = float(params["a0"])
        self.c0 = float(params["c0"])
        self.a1 = float(params["a1"])
        self.b1 = float(params["b1"])
        self.a2 = float(params["a2"])
        self.b2 = float(params["b2"])
        self.fv = float(params["fv"])
        self.conversion_factor = cgs_to_si_rate_factor(int(params.get("order", 2)))

    def eval(self, data):
        T = data.T
        M = si_to_cgs_conc(data.C_SI)
        k300 = 300.0 / T
        rlow = self.a1 * (k300 ** self.b1) * M
        rhigh = self.a2 * (k300 ** self.b2)
        xyrat = rlow / rhigh
        blog = log10(max(xyrat, 1e-30))
        fexp = 1.0 / (1.0 + blog * blog)
        k_falloff = rlow * (self.fv ** fexp) / (1.0 + xyrat)
        k_back = self.a0 * exp(self.c0 / T)
        k = k_falloff / k_back
        return k * self.conversion_factor


# ==============================================================================
# Class 11: GCDMSOhRate  (GC_DMSOH_acac, 1 reaction)
# ==============================================================================

# ── GC_DMSOH_acac: DMS+OH abstraction channel (1 reaction) ──
# Fortran: GC_DMSOH_acac(a0, c0, a1, c1)             [T, NUMDEN from gckpp_Global]
# F90: k = (a0*exp(c0/T)*NUMDEN*0.2095) / (1 + a1*exp(c1/T)*0.2095)

class GCDMSOhData(ct.ExtensibleRateData):
    __slots__ = ("T", "C_SI")
    def __init__(self):
        self.T = self.C_SI = None
    def update(self, gas):
        if self.T != gas.T or self.C_SI != gas.density_mole:
            self.T, self.C_SI = gas.T, gas.density_mole
            return True
        return False


@ct.extension(name="gc-dmsoh", data=GCDMSOhData)
class GCDMSOhRate(ct.ExtensibleRate):
    """F90: k = (a0*exp(c0/T)*NUMDEN*0.2095) / (1 + a1*exp(c1/T)*0.2095)"""
    __slots__ = ("a0", "c0", "a1", "c1", "conversion_factor")

    def set_parameters(self, params, units):
        self.a0 = float(params["a0"])
        self.c0 = float(params["c0"])
        self.a1 = float(params["a1"])
        self.c1 = float(params["c1"])
        self.conversion_factor = cgs_to_si_rate_factor(int(params.get("order", 2)))

    def eval(self, data):
        T = data.T
        M = si_to_cgs_conc(data.C_SI)
        k = (self.a0 * exp(self.c0 / T) * M * 0.2095) / (
            1.0 + self.a1 * exp(self.c1 / T) * 0.2095
        )
        return k * self.conversion_factor


# ==============================================================================
# Class 12: GCGlyxNO3Rate  (GC_GLYXNO3_ac, 1 reaction)
# ==============================================================================

# ── GC_GLYXNO3_ac: Glyoxal+NO3 reaction (1 reaction) ──
# Fortran: GC_GLYXNO3_ac(a0, c0)                    [T, NUMDEN from gckpp_Global]
# F90: k = a0*exp(c0/T) * (O2+3.5e18)/(2*O2+3.5e18), O2=NUMDEN*0.2095

class GCGlyxNO3Data(ct.ExtensibleRateData):
    __slots__ = ("T", "C_SI")
    def __init__(self):
        self.T = self.C_SI = None
    def update(self, gas):
        if self.T != gas.T or self.C_SI != gas.density_mole:
            self.T, self.C_SI = gas.T, gas.density_mole
            return True
        return False


@ct.extension(name="gc-glyxno3", data=GCGlyxNO3Data)
class GCGlyxNO3Rate(ct.ExtensibleRate):
    """F90: k = a0*exp(c0/T) * (O2+3.5e18)/(2*O2+3.5e18), O2=NUMDEN*0.2095"""
    __slots__ = ("a0", "c0", "conversion_factor")

    def set_parameters(self, params, units):
        self.a0 = float(params["a0"])
        self.c0 = float(params["c0"])
        self.conversion_factor = cgs_to_si_rate_factor(int(params.get("order", 2)))

    def eval(self, data):
        T = data.T
        M = si_to_cgs_conc(data.C_SI)
        O2 = M * 0.2095
        k = self.a0 * exp(self.c0 / T) * (O2 + 3.5e18) / (2.0 * O2 + 3.5e18)
        return k * self.conversion_factor


# ==============================================================================
# Class 13: GCGlycohRate  (GC_GLYCOH_A_a + GC_GLYCOH_B_a, 2 reactions)
# ==============================================================================

# ── GC_GLYCOH_A_a / GC_GLYCOH_B_a: Glycolaldehyde+OH branching (2 reactions) ──
# Fortran: GC_GLYCOH_A_a(a0)                        [T from gckpp_Global]
#          GC_GLYCOH_B_a(a0)                        [T from gckpp_Global]
# F90: frac = MAX(1-11.0729*exp(-T/73), 0). A: k=a0*frac, B: k=a0*(1-frac)

class GCGlycohData(ct.ExtensibleRateData):
    __slots__ = ("T",)
    def __init__(self):
        self.T = None
    def update(self, gas):
        if self.T != gas.T:
            self.T = gas.T
            return True
        return False


@ct.extension(name="gc-glycoh", data=GCGlycohData)
class GCGlycohRate(ct.ExtensibleRate):
    """F90: frac = MAX(1-11.0729*exp(-T/73), 0). A: k=a0*frac, B: k=a0*(1-frac)"""
    __slots__ = ("a0", "branch", "conversion_factor")

    def set_parameters(self, params, units):
        self.a0 = float(params["a0"])
        self.branch = params.get("branch", "A")
        self.conversion_factor = cgs_to_si_rate_factor(int(params.get("order", 2)))

    def eval(self, data):
        T = data.T
        frac = max(1.0 - 11.0729 * exp(-T / 73.0), 0.0)
        if self.branch == "A":
            k = self.a0 * frac
        else:
            k = self.a0 * (1.0 - frac)
        return k * self.conversion_factor


# ==============================================================================
# Class 14: GCHacohRate  (GC_HACOH_A_ac + GC_HACOH_B_ac, 2 reactions)
# ==============================================================================

# ── GC_HACOH_A_ac / GC_HACOH_B_ac: Hydroxyacetone+OH branching (2 reactions) ──
# Fortran: GC_HACOH_A_ac(a0, c0)                    [T from gckpp_Global]
#          GC_HACOH_B_ac(a0, c0)                    [T from gckpp_Global]
# F90: k0=a0*exp(c0/T), frac=MAX(1-23.7*exp(-T/60), 0). A: k=k0*frac, B: k=k0*(1-frac)

class GCHacohData(ct.ExtensibleRateData):
    __slots__ = ("T",)
    def __init__(self):
        self.T = None
    def update(self, gas):
        if self.T != gas.T:
            self.T = gas.T
            return True
        return False


@ct.extension(name="gc-hacoh", data=GCHacohData)
class GCHacohRate(ct.ExtensibleRate):
    """F90: k0=a0*exp(c0/T), frac=MAX(1-23.7*exp(-T/60), 0). A: k=k0*frac, B: k=k0*(1-frac)"""
    __slots__ = ("a0", "c0", "branch", "conversion_factor")

    def set_parameters(self, params, units):
        self.a0 = float(params["a0"])
        self.c0 = float(params["c0"])
        self.branch = params.get("branch", "A")
        self.conversion_factor = cgs_to_si_rate_factor(int(params.get("order", 2)))

    def eval(self, data):
        T = data.T
        k0 = self.a0 * exp(self.c0 / T)
        frac = max(1.0 - 23.7 * exp(-T / 60.0), 0.0)
        if self.branch == "A":
            k = k0 * frac
        else:
            k = k0 * (1.0 - frac)
        return k * self.conversion_factor
