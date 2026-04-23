"""Cantera ExtensibleRate classes for GEOS-Chem heterogeneous/aqueous reactions."""
from __future__ import annotations

import cantera as ct

from .het_utils import ars_l1k, gamma_schwartz

MOL_CM3_PER_KMOL_M3 = 6.02214076e20


def cgs_to_si_rate_factor(order):
    if order <= 1:
        return 1.0
    return MOL_CM3_PER_KMOL_M3 ** (order - 1)


# ---------------------------------------------------------------------------
# 1. gc-het-uptake: Foundation aerosol uptake (Ars_L1k)
# ---------------------------------------------------------------------------

class GCHetUptakeData(ct.ExtensibleRateData):
    __slots__ = ("T",)

    def __init__(self):
        self.T = None

    def update(self, gas):
        if self.T != gas.T:
            self.T = gas.T
            return True
        return False


@ct.extension(name="gc-het-uptake", data=GCHetUptakeData)
class GCHetUptakeRate(ct.ExtensibleRate):
    __slots__ = ("function_name", "gamma", "srMw", "conversion_factor")

    def set_parameters(self, params, units):
        self.function_name = str(params.get("function_name", "?"))
        self.gamma = float(params.get("gamma", 0.1))
        self.srMw = float(params.get("srMw", 34.0))
        self.conversion_factor = cgs_to_si_rate_factor(int(params.get("order", 1)))

    def eval(self, data):
        return 0.0 * self.conversion_factor  # stub


# ---------------------------------------------------------------------------
# 2. gc-het-halide-uptake: Schwartz resistance model
# ---------------------------------------------------------------------------

class GCHetHalideUptakeData(ct.ExtensibleRateData):
    __slots__ = ("T",)

    def __init__(self):
        self.T = None

    def update(self, gas):
        if self.T != gas.T:
            self.T = gas.T
            return True
        return False


@ct.extension(name="gc-het-halide-uptake", data=GCHetHalideUptakeData)
class GCHetHalideUptakeRate(ct.ExtensibleRate):
    __slots__ = ("function_name", "alpha", "conversion_factor")

    def set_parameters(self, params, units):
        self.function_name = str(params.get("function_name", "?"))
        self.alpha = float(params.get("alpha", 0.1))
        self.conversion_factor = cgs_to_si_rate_factor(int(params.get("order", 1)))

    def eval(self, data):
        return 0.0 * self.conversion_factor


# ---------------------------------------------------------------------------
# 3. gc-het-n2o5: Organic coating (McDuffie 2018)
# ---------------------------------------------------------------------------

class GCHetN2O5Data(ct.ExtensibleRateData):
    __slots__ = ("T",)

    def __init__(self):
        self.T = None

    def update(self, gas):
        if self.T != gas.T:
            self.T = gas.T
            return True
        return False


@ct.extension(name="gc-het-n2o5", data=GCHetN2O5Data)
class GCHetN2O5Rate(ct.ExtensibleRate):
    __slots__ = ("function_name", "conversion_factor")

    def set_parameters(self, params, units):
        self.function_name = str(params.get("function_name", "?"))
        self.conversion_factor = cgs_to_si_rate_factor(int(params.get("order", 1)))

    def eval(self, data):
        return 0.0 * self.conversion_factor


# ---------------------------------------------------------------------------
# 4. gc-het-iepox: 3-resistance model (Gaston 2014)
# ---------------------------------------------------------------------------

class GCHetIEPOXData(ct.ExtensibleRateData):
    __slots__ = ("T",)

    def __init__(self):
        self.T = None

    def update(self, gas):
        if self.T != gas.T:
            self.T = gas.T
            return True
        return False


@ct.extension(name="gc-het-iepox", data=GCHetIEPOXData)
class GCHetIEPOXRate(ct.ExtensibleRate):
    __slots__ = ("function_name", "conversion_factor")

    def set_parameters(self, params, units):
        self.function_name = str(params.get("function_name", "?"))
        self.conversion_factor = cgs_to_si_rate_factor(int(params.get("order", 1)))

    def eval(self, data):
        return 0.0 * self.conversion_factor


# ---------------------------------------------------------------------------
# 5. gc-het-sulfate-seasalt: K_MT(1-6)
# ---------------------------------------------------------------------------

class GCHetSulfateSeasaltData(ct.ExtensibleRateData):
    __slots__ = ("T",)

    def __init__(self):
        self.T = None

    def update(self, gas):
        if self.T != gas.T:
            self.T = gas.T
            return True
        return False


@ct.extension(name="gc-het-sulfate-seasalt", data=GCHetSulfateSeasaltData)
class GCHetSulfateSeasaltRate(ct.ExtensibleRate):
    __slots__ = ("index", "conversion_factor")

    def set_parameters(self, params, units):
        self.index = int(params.get("index", 1))
        self.conversion_factor = cgs_to_si_rate_factor(int(params.get("order", 1)))

    def eval(self, data):
        return 0.0 * self.conversion_factor


# ---------------------------------------------------------------------------
# 6. gc-het-aqueous: K_CLD(1-6)
# ---------------------------------------------------------------------------

class GCHetAqueousData(ct.ExtensibleRateData):
    __slots__ = ("T",)

    def __init__(self):
        self.T = None

    def update(self, gas):
        if self.T != gas.T:
            self.T = gas.T
            return True
        return False


@ct.extension(name="gc-het-aqueous", data=GCHetAqueousData)
class GCHetAqueousRate(ct.ExtensibleRate):
    __slots__ = ("index", "conversion_factor")

    def set_parameters(self, params, units):
        self.index = int(params.get("index", 1))
        self.conversion_factor = cgs_to_si_rate_factor(int(params.get("order", 1)))

    def eval(self, data):
        return 0.0 * self.conversion_factor
