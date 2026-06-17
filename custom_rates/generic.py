import cantera as ct
from math import exp, cos, log10
import warnings

# ==============================================================================
# Global Environment State
# ==============================================================================
# Simulation scripts should update these values (zenith in radians, sun as dimensionless)
# before advancing the reactor network to drive photolysis reactions.
ENV_STATE = {
    'zenith': 0.0,
    'sun': 0.0
}

# ==============================================================================
# Unit Conversion Helpers
# ==============================================================================
# Conversion Principles:
# 1. Inputs: We convert Cantera's SI concentrations (kmol/m3) to KPP's CGS (molecules/cm3)
#    to satisfy the empirical formulas derived in KPP/MCM papers.
# 2. Outputs: The resulting rate constant (k) is converted from CGS back to SI (m, kmol, s)
#    based on the reaction order, so Cantera's C++ kernel receives the expected units.

# Factor: 1 kmol/m3 = 6.02214076e20 molecules/cm3
MOL_CM3_PER_KMOL_M3 = 6.02214076e20

def si_to_cgs_conc(kmol_m3):
    """SI (kmol/m3) -> CGS (molecules/cm3)"""
    return kmol_m3 * MOL_CM3_PER_KMOL_M3

def cgs_to_si_rate_factor(order):
    """
    Multiplier to convert rate constant k from CGS back to SI.
    - Order 1: s^-1 (no conversion, Factor = 1.0)
    - Order 2: cm3/molec/s -> m3/kmol/s (multiply by MOL_CM3_PER_KMOL_M3)
    - Order 3: cm6/molec2/s -> m6/kmol2/s (multiply by MOL_CM3_PER_KMOL_M3^2)
    """
    if order <= 1:
        return 1.0
    return MOL_CM3_PER_KMOL_M3 ** (order - 1)

# ==============================================================================
# Photolysis Rates
# ==============================================================================

class SunPowerPhotolysisData(ct.ExtensibleRateData):
    """Captures solar intensity (SUN) from the environment."""
    __slots__ = ("sun",)
    def __init__(self): self.sun = -1.0
    def update(self, gas):
        s = getattr(gas, 'sun', ENV_STATE.get('sun', 0.0))
        if self.sun != s:
            self.sun = s
            return True
        return False

@ct.extension(name="sun-power-photolysis", data=SunPowerPhotolysisData)
class SunPowerPhotolysisRate(ct.ExtensibleRate):
    """
    Formula: k = C * (SUN^n)
    Used in simplified mechanisms where photolysis is a direct scaling 
    of the solar intensity variable 'SUN'.
    """
    __slots__ = ("C", "n", "conversion_factor")
    def set_parameters(self, params, units):
        self.C = float(params["C"])
        self.n = float(params.get("n", 1.0))
        order = int(params.get("order", 1))
        self.conversion_factor = cgs_to_si_rate_factor(order)
        
    def eval(self, data):
        if data.sun <= 0: return 0.0
        k_kpp = self.C * (data.sun ** self.n)
        return k_kpp * self.conversion_factor

class ZenithAnglePhotolysisData(ct.ExtensibleRateData):
    """Captures solar zenith angle and pre-calculates cos(zenith)."""
    __slots__ = ("cos_zenith",)
    def __init__(self): self.cos_zenith = -1.0
    def update(self, gas):
        z = getattr(gas, 'zenith', ENV_STATE.get('zenith', 0.0))
        cz = max(0.0, cos(z))
        if self.cos_zenith != cz:
            self.cos_zenith = cz
            return True
        return False

@ct.extension(name="zenith-angle-photolysis", data=ZenithAnglePhotolysisData)
class ZenithAnglePhotolysisRate(ct.ExtensibleRate):
    """
    Formula: J = l * (cos(chi))^m * exp(-n / cos(chi))
    Standard MCM photolysis form where 'chi' is the solar zenith angle.
    """
    __slots__ = ("l", "m", "n", "conversion_factor")
    def set_parameters(self, params, units):
        self.l, self.m, self.n = float(params["l"]), float(params["m"]), float(params["n"])
        order = int(params.get("order", 1))
        self.conversion_factor = cgs_to_si_rate_factor(order)

    def eval(self, data):
        cz = data.cos_zenith
        if cz <= 1e-10: return 0.0
        k_kpp = self.l * (cz ** self.m) * exp(-self.n / cz)
        return k_kpp * self.conversion_factor

class ExternalInputPhotolysisData(ct.ExtensibleRateData):
    """
    No cached state — the rate class reads directly from ENV_STATE on each eval.
    Always returns True so Cantera re-evaluates every timestep.
    """
    def update(self, gas):
        return True

@ct.extension(name="external-input-photolysis", data=ExternalInputPhotolysisData)
class ExternalInputPhotolysisRate(ct.ExtensibleRate):
    """
    Chamber photolysis rate driven entirely by externally-provided J-values.
    Reads its J-value from ENV_STATE[j_name] at each evaluation.
    No zenith-angle or solar geometry is involved.

    Formula: k = J_obs * conversion_factor
    """
    __slots__ = ("j_name", "conversion_factor")
    def set_parameters(self, params, units):
        self.j_name = params["j-name"]
        order = int(params.get("order", 1))
        self.conversion_factor = cgs_to_si_rate_factor(order)

    def eval(self, data):
        j_value = ENV_STATE.get(self.j_name, 0.0)
        return j_value * self.conversion_factor

# ==============================================================================
# Thermal & Branching Rates
# ==============================================================================

class TunnelingArrheniusData(ct.ExtensibleRateData):
    __slots__ = ("T",)
    def __init__(self): self.T = None
    def update(self, gas):
        if self.T != gas.T:
            self.T = gas.T
            return True
        return False

@ct.extension(name="tunneling-arrhenius", data=TunnelingArrheniusData)
class TunnelingArrheniusRate(ct.ExtensibleRate):
    """
    Formula: k = A * T^b * exp(-Ea/T + C/T^3)
    Extended Arrhenius form for low-temperature tunneling effects.
    """
    __slots__ = ("A", "b", "Ea", "C", "conversion_factor")
    def set_parameters(self, params, units):
        self.A, self.b = float(params["A"]), float(params.get("b", 0.0))
        self.Ea, self.C = float(params["Ea"]), float(params["C"])
        self.conversion_factor = cgs_to_si_rate_factor(int(params.get("order", 2)))
    def eval(self, data):
        T = data.T
        k_kpp = self.A * (T**self.b) * exp(-self.Ea/T + self.C/(T**3))
        return k_kpp * self.conversion_factor

class SigmoidBranchingData(ct.ExtensibleRateData):
    __slots__ = ("T",)
    def __init__(self): self.T = None
    def update(self, gas):
        if self.T != gas.T:
            self.T = gas.T
            return True
        return False

@ct.extension(name="sigmoid-branching", data=SigmoidBranchingData)
class SigmoidBranchingRate(ct.ExtensibleRate):
    """
    Formula: k = k_base * [1/F or (1-1/F)] where F = 1.0 + C * exp(D / T)
    """
    __slots__ = ("A", "B", "C", "D", "is_complement", "conversion_factor")
    def set_parameters(self, params, units):
        self.A, self.B = float(params["A"]), float(params["B"])
        self.C, self.D = float(params["C"]), float(params["D"])
        self.is_complement = params.get("is_complement", False)
        self.conversion_factor = cgs_to_si_rate_factor(int(params.get("order", 2)))
    def eval(self, data):
        T = data.T
        k_arr = self.A * exp(self.B / T)
        F = 1.0 + self.C * exp(self.D / T)
        k_val = k_arr * (1.0 - 1.0 / F) if self.is_complement else k_arr / F
        return k_val * self.conversion_factor

# ==============================================================================
# Pressure Dependent Rates
# ==============================================================================

class SimplifiedTroeData(ct.ExtensibleRateData):
    __slots__ = ("T", "C_SI")
    def __init__(self): self.T = self.C_SI = None
    def update(self, gas):
        if self.T != gas.T or self.C_SI != gas.density_mole:
            self.T, self.C_SI = gas.T, gas.density_mole
            return True
        return False

@ct.extension(name="simplified-troe", data=SimplifiedTroeData)
class SimplifiedTroeRate(ct.ExtensibleRate):
    """
    Standard Troe falloff broadening logic as implemented in KPP.
    """
    __slots__ = ("low_A", "low_b", "low_Ea", "high_A", "high_b", "high_Ea",
                 "troe_A", "troe_T3", "troe_T1", "troe_T2", "conversion_factor")
    def set_parameters(self, params, units):
        l, h, t = params["low-P-rate-constant"], params["high-P-rate-constant"], params["Troe"]
        self.low_A, self.low_b, self.low_Ea = float(l["A"]), float(l["b"]), float(l["Ea"])
        self.high_A, self.high_b, self.high_Ea = float(h["A"]), float(h["b"]), float(h["Ea"])
        self.troe_A, self.troe_T3, self.troe_T1 = float(t["A"]), float(t["T3"]), float(t["T1"])
        self.troe_T2 = float(t.get("T2", 0.0))
        self.conversion_factor = cgs_to_si_rate_factor(int(params.get("order", 2)))

    def eval(self, data):
        T, M_kpp = data.T, si_to_cgs_conc(data.C_SI)
        k0 = self.low_A * (T**self.low_b) * exp(-self.low_Ea / T)
        kinf = self.high_A * (T**self.high_b) * exp(-self.high_Ea / T)
        Pr = (k0 * M_kpp / kinf) if kinf != 0 else 1e30
        
        f1, f3, f2 = exp(-T/self.troe_T1), exp(-T/self.troe_T3), exp(-self.troe_T2/T) if T!=0 else 0.0
        Fc = max(1e-30, (1 - self.troe_A) * f3 + self.troe_A * f1 + f2)
        
        log_Fc, log_Pr = log10(Fc), log10(max(Pr, 1e-30))
        F = 10.0**(log_Fc / (1.0 + (log_Pr / (0.75 - 1.27 * log_Fc))**2))
        
        return kinf * (Pr / (1.0 + Pr)) * F * self.conversion_factor