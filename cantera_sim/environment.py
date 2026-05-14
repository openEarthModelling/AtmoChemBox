#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import sys
import math
import importlib
import cantera as ct
from abc import ABC, abstractmethod
from pathlib import Path
from scipy.interpolate import interp1d

class EnvironmentModel(ABC):
    @abstractmethod
    def update(self, t: float, gas: ct.Solution):
        pass

class MCMDiurnalEnvironment(EnvironmentModel):
    def __init__(self, max_sza_deg=89.5, custom_rates_module=None):
        self.max_sza_rad = math.radians(max_sza_deg)
        self.custom_rates = None
        if custom_rates_module:
            if isinstance(custom_rates_module, str):
                try:
                    # Try to get from sys.modules first if already loaded
                    if custom_rates_module in sys.modules:
                        self.custom_rates = sys.modules[custom_rates_module]
                    else:
                        self.custom_rates = importlib.import_module(custom_rates_module)
                except ImportError:
                    print(f"Warning: MCMDiurnalEnvironment could not import '{custom_rates_module}'")
            else:
                self.custom_rates = custom_rates_module

    def update(self, t: float, gas: ct.Solution):
        # 1. Calculate zenith for potential ZenithAnglePhotolysisRate usage
        time_of_day = t % 86400.0
        zenith = min(self.max_sza_rad, abs(2.0 * math.pi * time_of_day / 86400.0 - math.pi))
        
        # 2. Calculate SUN factor using sine wave logic (6:00 to 18:00)
        hour_of_day = (t / 3600.0) % 24.0
        sunrise = 6.0
        sunset = 18.0
        
        if sunrise <= hour_of_day <= sunset:
            day_length = sunset - sunrise
            angle = (hour_of_day - sunrise) * (math.pi / day_length)
            sun = max(0.0, math.sin(angle))
        else:
            sun = 0.0
        
        # 3. Synchronize environment state
        # Prioritize self.custom_rates if set, otherwise fallback to known names
        targets = []
        if self.custom_rates:
            targets.append(self.custom_rates)
        
        # Also check common module names in sys.modules for robustness
        for name in ['custom_rates']:
            if name in sys.modules and sys.modules[name] not in targets:
                targets.append(sys.modules[name])

        for mod in targets:
            if hasattr(mod, 'ENV_STATE') and isinstance(mod.ENV_STATE, dict):
                mod.ENV_STATE['zenith'] = zenith
                mod.ENV_STATE['sun'] = sun
        
        try:
            gas.zenith = zenith
        except Exception:
            pass
        try:
            gas.sun = sun
        except Exception:
            pass


class ChamberEnvironment(EnvironmentModel):
    """
    Chamber experiment environment driver.

    Loads FIXCIT observational data (T, RH, J_H2O2), builds interpolation
    functions, and updates the Cantera gas state at each time step.

    Photolysis rates are scaled by a uniform multiplier derived from the
    observed J_H2O2 vs the MCM noon-maximum J_H2O2.
    """

    def __init__(
        self,
        data_dir: str | Path,
        t_start_doy: float = 21.9,
        t_end_doy: float = 22.3,
        custom_rates_module=None,
    ):
        self.t_start_doy = t_start_doy
        self.t_end_doy = t_end_doy
        self.data_dir = Path(data_dir)
        self.custom_rates = custom_rates_module

        self._photo_indices: list[int] = []
        self._j_h2o2_noon: float = 0.0
        self._j_h2o2_obs: float = 0.0
        self._multiplier: float = 1.0

        self._load_data()

    def _load_data(self):
        """Load observational data and build interpolators."""
        try:
            from scripts.fixcit_plot.icarus_loader import load_icarus_file, utc_seconds_to_doy
            from scripts.fixcit_plot.j_values import compute_j_h2o2
        except ImportError:
            from icarus_loader import load_icarus_file, utc_seconds_to_doy
            from j_values import compute_j_h2o2

        # --- Temperature ---
        rht_file = self.data_dir / "DataSet_1216_RHTO3NOx.txt"
        rht = load_icarus_file(rht_file)
        df_rht = rht["data"].copy()
        df_rht["doy"] = utc_seconds_to_doy(df_rht["Mid_UTC"])
        df_rht = df_rht.dropna(subset=["doy", "NearT_C"])
        self._interp_T = interp1d(
            df_rht["doy"], df_rht["NearT_C"],
            kind="linear", bounds_error=False, fill_value="extrapolate",
        )

        # --- Relative Humidity ---
        df_rh = rht["data"].copy()
        df_rh["doy"] = utc_seconds_to_doy(df_rh["Mid_UTC"])
        df_rh = df_rh.dropna(subset=["doy", "NearRH_Percent"])
        self._interp_RH = interp1d(
            df_rh["doy"], df_rh["NearRH_Percent"],
            kind="linear", bounds_error=False, fill_value="extrapolate",
        )
        self._mean_RH = df_rh["NearRH_Percent"].mean()

        # --- J_H2O2 ---
        self._j_h2o2_obs = compute_j_h2o2()

    def set_gas(self, gas: ct.Solution):
        """Bind gas object and identify photolysis reactions."""
        self.gas = gas
        self._photo_indices = []
        self._h2o2_photo_idx = None

        for i, r in enumerate(gas.reactions()):
            rate_type = type(r.rate).__name__
            if "zenith" in rate_type.lower() or "photolysis" in rate_type.lower():
                self._photo_indices.append(i)
                # Match H2O2 as a standalone reactant, not as a substring (e.g., CH2CHCH2O2)
                if r.equation.startswith("H2O2 =>"):
                    self._h2o2_photo_idx = i

        # Compute J_H2O2 at solar noon using YAML parameters
        self._j_h2o2_noon = self._compute_noon_j_h2o2(gas)
        if self._j_h2o2_noon > 0:
            self._multiplier = self._j_h2o2_obs / self._j_h2o2_noon
        else:
            self._multiplier = 0.0

        # Disable all non-H2O2 photolysis reactions (chamber UV only targets H2O2)
        self._other_photo_indices = [idx for idx in self._photo_indices
                                      if idx != self._h2o2_photo_idx]
        for idx in self._other_photo_indices:
            gas.set_multiplier(0.0, idx)

        print(f"[ChamberEnvironment] Photolysis reactions: {len(self._photo_indices)}")
        print(f"[ChamberEnvironment] H2O2 photo index: {self._h2o2_photo_idx}")
        print(f"[ChamberEnvironment] Non-H2O2 photo disabled: {len(self._other_photo_indices)}")
        print(f"[ChamberEnvironment] J_H2O2 observed: {self._j_h2o2_obs:.4e} s^-1")
        print(f"[ChamberEnvironment] J_H2O2 noon (MCM): {self._j_h2o2_noon:.4e} s^-1")
        print(f"[ChamberEnvironment] Multiplier: {self._multiplier:.4f}")

    def _compute_noon_j_h2o2(self, gas: ct.Solution) -> float:
        """Compute H2O2 photolysis rate at solar noon (zenith=0)."""
        # Find the H2O2 photolysis reaction
        h2o2_idx = None
        for idx in self._photo_indices:
            if gas.reaction(idx).equation.startswith("H2O2 =>"):
                h2o2_idx = idx
                break

        if h2o2_idx is None:
            print("[ChamberEnvironment] Warning: No H2O2 photolysis reaction found")
            return 0.0

        # Get reaction parameters from YAML (input_data unavailable for custom rates)
        try:
            import yaml
            with open(gas.source, 'r') as f:
                mech = yaml.safe_load(f)
            for r in mech.get('reactions', []):
                if r.get('equation') == 'H2O2 => 2 OH':
                    l = float(r.get('l', 0.0))
                    m = float(r.get('m', 0.0))
                    n = float(r.get('n', 0.0))
                    j_noon = l * math.exp(-n)
                    return j_noon
            print("[ChamberEnvironment] Warning: H2O2 => 2 OH not found in YAML")
            return 0.0
        except Exception as e:
            print(f"[ChamberEnvironment] Warning: Could not compute noon J_H2O2: {e}")
            return 0.0

    def update(self, t: float, gas: ct.Solution):
        """Update gas state for the current simulation time."""
        # t is seconds from experiment start
        current_doy = self.t_start_doy + t / 86400.0

        # --- Temperature ---
        T_celsius = float(self._interp_T(current_doy))
        T_kelvin = T_celsius + 273.15
        gas.TP = T_kelvin, gas.P

        # --- Relative Humidity -> H2O mole fraction ---
        if hasattr(self, '_interp_RH'):
            rh_percent = float(self._interp_RH(current_doy))
            rh_percent = max(0.0, rh_percent)  # clip negative RH
            # Magnus formula for saturation vapor pressure (T in °C, es in hPa)
            es = 6.112 * math.exp(17.67 * T_celsius / (T_celsius + 243.5))
            e = es * rh_percent / 100.0  # actual vapor pressure (hPa)
            P_hPa = gas.P / 100.0  # Pa -> hPa
            X_h2o = e / P_hPa if P_hPa > 0 else 0.0
            # Update H2O mole fraction without changing other species
            if 'H2O' in gas.species_names:
                X = gas.X
                idx_h2o = gas.species_index('H2O')
                # Normalize remaining species to preserve sum = 1
                sum_other = X.sum() - X[idx_h2o]
                if sum_other > 0:
                    scale = (1.0 - X_h2o) / sum_other
                    X = X * scale
                X[idx_h2o] = X_h2o
                gas.X = X

        # --- Photolysis scaling: only H2O2 photolysis ---
        if self._h2o2_photo_idx is not None:
            gas.set_multiplier(self._multiplier, self._h2o2_photo_idx)
