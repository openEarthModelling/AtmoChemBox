"""Cantera extensible-rate implementations for GEOS-Chem custom rate functions."""
import cantera as ct
from math import exp, log10

# ==============================================================================
# Unit Conversion Helpers (self-contained — copied from generic.py)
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
# Shared Data Classes
# ==============================================================================

class TempConcData(ct.ExtensibleRateData):
    """Caches T and mole-density (for reactions needing M)."""
    __slots__ = ("T", "C_SI")

    def __init__(self):
        self.T = self.C_SI = None

    def update(self, gas):
        if self.T != gas.T or self.C_SI != gas.density_mole:
            self.T, self.C_SI = gas.T, gas.density_mole
            return True
        return False


class TempConcH2OData(ct.ExtensibleRateData):
    """Caches T, mole-density, and H2O mole fraction."""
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


class TempData(ct.ExtensibleRateData):
    """Caches T only."""
    __slots__ = ("T",)

    def __init__(self):
        self.T = None

    def update(self, gas):
        if self.T != gas.T:
            self.T = gas.T
            return True
        return False


# ==============================================================================
# Class 1: NitAlkRate  (GC_NIT + GC_ALK, ~34 reactions)
# ==============================================================================

@ct.extension(name="gc-nit-alk", data=TempConcData)
class NitAlkRate(ct.ExtensibleRate):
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
# Class 2: EpoRate  (GC_EPO_a, ~12 reactions)
# ==============================================================================

@ct.extension(name="gc-epo", data=TempConcData)
class EpoRate(ct.ExtensibleRate):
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
# Class 3: Ro2noAcaRate  (GC_RO2NO_A2_aca + GC_RO2NO_B2_aca, ~4 reactions)
# ==============================================================================

@ct.extension(name="gc-ro2no-aca", data=TempConcData)
class Ro2noAcaRate(ct.ExtensibleRate):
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
# Class 4: Ro2ho2Rate  (GC_RO2HO2_aca, ~5 reactions)
# ==============================================================================

@ct.extension(name="gc-ro2ho2", data=TempData)
class Ro2ho2Rate(ct.ExtensibleRate):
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
# Class 5: Ho2ho2Rate  (GC_HO2HO2_acac, 1 reaction)
# ==============================================================================

@ct.extension(name="gc-ho2ho2", data=TempConcH2OData)
class Ho2ho2Rate(ct.ExtensibleRate):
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
# Class 6: TbranchRate  (GC_TBRANCH_1_acac, 2 reactions)
# ==============================================================================

@ct.extension(name="gc-tbranch", data=TempData)
class TbranchRate(ct.ExtensibleRate):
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
# Class 7: TunplusRate  (TUNPLUS_abcde, 2 reactions)
# ==============================================================================

@ct.extension(name="tunplus", data=TempData)
class TunplusRate(ct.ExtensibleRate):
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
# Class 8: IsoRate  (GC_ISO1 + GC_ISO2, 4 reactions)
# ==============================================================================

@ct.extension(name="gc-iso", data=TempData)
class IsoRate(ct.ExtensibleRate):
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
# Class 9: JplacRate  (GCJPLAC_ababac, 3 reactions)
# ==============================================================================

@ct.extension(name="gc-jplac", data=TempConcData)
class JplacRate(ct.ExtensibleRate):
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
# Class 10: JpleqRate  (GCJPLEQ_acabab, 9 reactions)
# ==============================================================================

@ct.extension(name="gc-jpleq", data=TempConcData)
class JpleqRate(ct.ExtensibleRate):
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
# Class 11: DmsohRate  (GC_DMSOH_acac, 1 reaction)
# ==============================================================================

@ct.extension(name="gc-dmsoh", data=TempConcData)
class DmsohRate(ct.ExtensibleRate):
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
# Class 12: Glyxno3Rate  (GC_GLYXNO3_ac, 1 reaction)
# ==============================================================================

@ct.extension(name="gc-glyxno3", data=TempConcData)
class Glyxno3Rate(ct.ExtensibleRate):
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
# Class 13: GlycohRate  (GC_GLYCOH_A_a + GC_GLYCOH_B_a, 2 reactions)
# ==============================================================================

@ct.extension(name="gc-glycoh", data=TempData)
class GlycohRate(ct.ExtensibleRate):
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
# Class 14: HacohRate  (GC_HACOH_A_ac + GC_HACOH_B_ac, 2 reactions)
# ==============================================================================

@ct.extension(name="gc-hacoh", data=TempData)
class HacohRate(ct.ExtensibleRate):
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
