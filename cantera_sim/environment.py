#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import sys
import math
import importlib
import cantera as ct
from abc import ABC, abstractmethod
from pathlib import Path
from scipy.interpolate import interp1d
import pandas as pd
import re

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
            gas.zenith = zenith  # type: ignore[attr-defined]
        except Exception:
            pass
        try:
            gas.sun = sun  # type: ignore[attr-defined]
        except Exception:
            pass


class ChamberEnvironment(EnvironmentModel):
    """
    Chamber experiment environment driver.

    Replicates F0AM step-by-step integration for FIXCIT chamber experiments:
    - Constrained species reset to interpolated observations at each step
    - Time-series J-values from observations
    - Dilution (kdil) as first-order loss
    - IEPOX wall loss (fast/slow depending on H2O)
    """

    # Mapping: YAML j_name -> (obs_data key, base_I, base_n)
    # Base parameters are from MCMv331_J.m; J_base = I * exp(-n) at zenith=0
    J_NAME_TO_MAT_FIELD = {
        "O3_O1D": ("j_o3_o1d", 6.073e-05, 0.474),
        "O3_O3P": ("j_o3_o3p", 4.775e-04, 0.08),
        "H2O2": ("j_h2o2", 1.041e-05, 0.279),
        "NO2": ("j_no2", 0.01165, 0.267),
        "NO3_NO": ("j_no3_no", 0.02485, 0.168),
        "NO3_NO2": ("j_no3_no2", 0.1747, 0.155),
        "HONO": ("j_hono", 0.002644, 0.288),
        "HNO3": ("j_hno3", 9.312e-07, 0.307),
        "HCHO_H": ("j_hcho_h", 4.642e-05, 0.353),
        "HCHO_H2": ("j_hcho_h2", 6.853e-05, 0.323),
        "CH3CHO": ("j_ch3cho", 7.344e-06, 0.417),
        "CH3COCH3": ("j_ch3coch3", 7.992e-07, 0.271),
        "C3H7CHO_HCO": ("j_c3h7cho_hco", 2.792e-05, 0.338),
        "IPRCHO": ("j_iprcho", 7.914e-05, 0.364),
        "MACR_H": ("j_macr_h", 1.482e-06, 0.298),
        "MACR_HCO": ("j_macr_hco", 1.482e-06, 0.298),
        "C5HPALD1": ("j_c5hpald1", 7.6e-04, 0.298),
        "MEK": ("j_mek", 5.804e-06, 0.377),
        "MVK_C2H3": ("j_mvk_c2h3", 2.425e-06, 0.296),
        "MVK_CO": ("j_mvk_co", 2.425e-06, 0.296),
        "GLYOX_H2": ("j_glyox_h2", 6.845e-05, 0.201),
        "GLYOX_HCHO": ("j_glyox_hcho", 1.032e-05, 0.201),
        "GLYOX_HCO": ("j_glyox_hco", 3.802e-05, 0.312),
        "MGLYOX": ("j_mglyox", 1.537e-04, 0.208),
        "BIACET": ("j_bi acet", 3.326e-04, 0.215),
        "CH3OOH": ("j_ch3ooh", 7.649e-06, 0.279),
        "CH3NO3": ("j_ch3no3", 1.588e-06, 0.318),
        "IC3H7NO3": ("j_ic3h7no3", 4.095e-06, 0.316),
        "NC3H7NO3": ("j_nc3h7no3", 2.485e-06, 0.328),
        "TC4H9NO3": ("j_tc4h9no3", 1.135e-05, 0.309),
        "NOA": ("j_noa", 4.365e-05, 0.323),
        "CH3ONO": ("j_ch3ono", None, None),
    }

    # Species to constrain to observations at each timestep.
    # Format: obs_data_key -> (MCM_species_name, unit, floor)
    # floor_ppbv: minimum value (replaces negatives). 0 = no floor.
    CONSTRAINED_SPECIES = {
        "no": ("NO", "ppbv", 0.0),
        "no2": ("NO2", "ppbv", 0.0),
        "o3": ("O3", "ppbv", 0.0),
        "co": ("CO", "ppbv", 0.0),
        "h2o2": ("H2O2", "pptv", 0.0),
        "hno3": ("HNO3", "ppbv", 0.0),
        "pna": ("HO2NO2", "ppbv", 0.0),
        "oh": ("OH", "pptv", 1e-5),
        "ho2": ("HO2", "pptv", 1e-5),
        "isoprene": ("C5H8", "ppbv", 0.0),
        "hcho": ("HCHO", "ppbv", 0.0),
        "mvk": ("MVK", "ppbv", 0.0),
        "macr": ("MACR", "ppbv", 0.0),
        "ch3ooh": ("CH3OOH", "ppbv", 0.0),
        "acetic": ("CH3CO2H", "ppbv", 0.0),
        "hcooh": ("HCOOH", "ppbv", 0.0),
        "mglyox": ("MGLYOX", "ppbv", 0.0),
        "hac": ("ACETOL", "ppbv", 0.0),
    }

    def __init__(
        self,
        obs_data: dict[str, pd.DataFrame],
        t_start_doy: float = 21.9,
        t_end_doy: float = 22.3,
        kdil: float = 0.0,
        dt_step: float = 60.0,
        wall_loss_iepox: bool = True,
        custom_rates_module=None,
    ):
        self.t_start_doy = t_start_doy
        self.t_end_doy = t_end_doy
        self.obs_data = obs_data
        self.custom_rates = custom_rates_module
        self._kdil = kdil
        self._dt_step = dt_step
        self._wall_loss_iepox = wall_loss_iepox

        # Populated in set_gas()
        self._photo_groups: dict[str, list[int]] = {}
        self._j_base: dict[str, float] = {}
        self._j_interpolators: dict[str, interp1d] = {}
        self._unmapped_photo_indices: list[int] = []
        self._species_interpolators: dict[str, tuple] = {}
        self._constrained_indices: dict[str, int] = {}

        self._state_modified = False

        self._load_data()

    def _load_data(self):
        """Load observational data and build interpolators from obs_data dict."""
        required_keys = ["temperature", "h2o"]
        missing = [k for k in required_keys if k not in self.obs_data]
        if missing:
            raise KeyError(
                f"ChamberEnvironment requires keys {missing} in obs_data"
            )

        # --- Temperature ---
        df_t = self.obs_data["temperature"].dropna()
        self._interp_T = interp1d(
            df_t["doy"], df_t["value"],
            kind="linear", bounds_error=False, fill_value="extrapolate",  # type: ignore[arg-type]
        )

        # --- H2O from wv (water vapor mixing ratio) ---
        df_h2o = self.obs_data["h2o"].dropna()
        self._interp_H2O = interp1d(
            df_h2o["doy"], df_h2o["value"],
            kind="linear", bounds_error=False, fill_value="extrapolate",  # type: ignore[arg-type]
        )

        # --- Constrained species interpolators ---
        for obs_key, (mcm_name, unit, floor) in self.CONSTRAINED_SPECIES.items():
            if obs_key in self.obs_data:
                df_s = self.obs_data[obs_key].dropna()
                if len(df_s) > 1:
                    self._species_interpolators[obs_key] = (
                        interp1d(
                            df_s["doy"], df_s["value"],
                            kind="linear", bounds_error=False, fill_value=0.0,
                        ),
                        unit,
                        floor,
                    )
                else:
                    print(f"[ChamberEnvironment] Warning: insufficient data for constrained species {obs_key}")
            else:
                print(f"[ChamberEnvironment] Warning: constrained species {obs_key} not in obs_data")

    def _parse_photolysis_jnames(self, gas: ct.Solution) -> dict[int, str]:
        """Parse YAML source to map reaction index -> j_name from comments."""
        yaml_path = Path(gas.source)
        if not yaml_path.exists():
            print(f"[ChamberEnvironment] Warning: YAML source not found: {yaml_path}")
            return {}

        with open(yaml_path, 'r') as f:
            lines = f.read().split('\n')

        index_to_jname: dict[int, str] = {}
        current_comments: list[str] = []
        last_equation: str | None = None

        for line in lines:
            stripped = line.strip()
            if stripped.startswith('#'):
                current_comments.append(stripped)
            elif stripped.startswith('- equation:'):
                last_equation = stripped.split('- equation:')[1].strip().strip("'")
            elif 'type: zenith-angle-photolysis' in stripped:
                j_name = None
                for c in current_comments:
                    m = re.search(r'J\(J_([A-Za-z0-9_]+)\)', c)
                    if m:
                        j_name = m.group(1)
                        break
                    m = re.search(r'J\(([A-Za-z0-9_]+)\)', c)
                    if m and j_name is None:
                        j_name = m.group(1)

                # Map by equation if we have a matching reaction in Cantera
                if last_equation and j_name:
                    for idx, r in enumerate(gas.reactions()):
                        if r.equation == last_equation:
                            index_to_jname[idx] = j_name
                            break

                current_comments = []
                last_equation = None
            elif stripped and not stripped.startswith('#') and not stripped.startswith('-'):
                if stripped.startswith('reactions:') or stripped.startswith('phases:'):
                    current_comments = []
                    last_equation = None

        return index_to_jname

    def set_gas(self, gas: ct.Solution):
        """Bind gas object, identify photolysis reactions, and build J-value interpolators."""
        self.gas = gas

        # Parse j_names from YAML comments
        index_to_jname = self._parse_photolysis_jnames(gas)

        # Group reactions by j_name
        self._photo_groups = {}
        self._unmapped_photo_indices = []

        for idx, j_name in index_to_jname.items():
            if j_name in self.J_NAME_TO_MAT_FIELD:
                if j_name not in self._photo_groups:
                    self._photo_groups[j_name] = []
                self._photo_groups[j_name].append(idx)
            else:
                self._unmapped_photo_indices.append(idx)

        # Also catch any photolysis reactions that weren't parsed from comments
        all_photo_indices = set()
        for i, r in enumerate(gas.reactions()):
            rate_type = type(r.rate).__name__
            if "zenith" in rate_type.lower() or "photolysis" in rate_type.lower():
                all_photo_indices.add(i)

        for idx in all_photo_indices:
            if idx not in index_to_jname:
                self._unmapped_photo_indices.append(idx)

        # Build J-value interpolators and base rates for each mapped group
        self._j_base = {}
        self._j_interpolators = {}

        for j_name, indices in self._photo_groups.items():
            obs_key, base_I, base_n = self.J_NAME_TO_MAT_FIELD[j_name]

            # Compute base MCM rate at zenith=0
            if base_I is not None and base_n is not None:
                j_base = base_I * math.exp(-base_n)
                self._j_base[j_name] = j_base
            else:
                # CH3ONO or other special cases: use first reaction's YAML params
                r = gas.reaction(indices[0])
                j_base = getattr(r.rate, 'l', 0.0) * math.exp(-getattr(r.rate, 'n', 0.0))
                self._j_base[j_name] = j_base

            # Build interpolator from obs_data
            if obs_key in self.obs_data:
                df_j = self.obs_data[obs_key].dropna()
                if len(df_j) > 1:
                    self._j_interpolators[j_name] = interp1d(
                        df_j["doy"], df_j["value"],
                        kind="linear", bounds_error=False, fill_value=0.0,
                    )
                else:
                    print(f"[ChamberEnvironment] Warning: insufficient data for {obs_key}")
            else:
                print(f"[ChamberEnvironment] Warning: {obs_key} not in obs_data")

        # Disable unmapped photolysis reactions (no observed J-value)
        for idx in self._unmapped_photo_indices:
            gas.set_multiplier(0.0, idx)

        # --- Constrained species index mapping ---
        self._constrained_indices = {}
        for obs_key, (mcm_name, unit, floor) in self.CONSTRAINED_SPECIES.items():
            if mcm_name in gas.species_names and obs_key in self._species_interpolators:
                self._constrained_indices[obs_key] = gas.species_index(mcm_name)

        print(f"[ChamberEnvironment] Constrained species: {len(self._constrained_indices)}/{len(self.CONSTRAINED_SPECIES)}")
        for obs_key, idx in sorted(self._constrained_indices.items()):
            mcm_name = self.CONSTRAINED_SPECIES[obs_key][0]
            print(f"[ChamberEnvironment]   {obs_key} -> {mcm_name} (index {idx})")

        # Summary
        total_mapped = sum(len(v) for v in self._photo_groups.values())
        print(f"[ChamberEnvironment] Photolysis reactions: {len(all_photo_indices)}")
        print(f"[ChamberEnvironment] Mapped to J-values: {total_mapped}")
        print(f"[ChamberEnvironment] Unmapped (disabled): {len(self._unmapped_photo_indices)}")
        for j_name, indices in sorted(self._photo_groups.items()):
            obs_key = self.J_NAME_TO_MAT_FIELD[j_name][0]
            j_base = self._j_base.get(j_name, 0.0)
            has_data = "yes" if j_name in self._j_interpolators else "no"
            print(f"[ChamberEnvironment]   {j_name}: {len(indices)} rxns, base={j_base:.4e}, data={has_data}")

    def update(self, t: float, gas: ct.Solution):
        """Update gas state for the current simulation time.

        Applies: T, H2O, J-values, dilution, IEPOX wall loss.
        Sets self._state_modified = True if gas.X or gas.TP changed
        (caller must sync reactor and reinitialize solver).
        """
        current_doy = self.t_start_doy + t / 86400.0
        self._state_modified = False

        # --- Temperature ---
        T_celsius = float(self._interp_T(current_doy))
        T_kelvin = T_celsius + 273.15
        gas.TP = T_kelvin, gas.P
        self._state_modified = True

        # --- H2O from wv (water vapor mixing ratio) ---
        if hasattr(self, '_interp_H2O') and 'H2O' in gas.species_names:
            X_h2o = max(0.0, float(self._interp_H2O(current_doy)))
            idx_h2o = gas.species_index('H2O')
            X = gas.X
            sum_other = X.sum() - X[idx_h2o]
            if sum_other > 0:
                scale = (1.0 - X_h2o) / sum_other
                X = X * scale
            X[idx_h2o] = X_h2o
            gas.X = X

        # --- Photolysis: time-series J-values for each mapped group ---
        # Reference multiplier from H2O2 for species with zero observations
        ref_j_name = 'H2O2'
        ref_multiplier = 0.0
        if ref_j_name in self._j_interpolators:
            j_obs_ref = max(0.0, float(self._j_interpolators[ref_j_name](current_doy)))
            j_base_ref = self._j_base.get(ref_j_name, 0.0)
            ref_multiplier = j_obs_ref / j_base_ref if j_base_ref > 0 else 0.0

        for j_name, indices in self._photo_groups.items():
            if j_name in self._j_interpolators:
                j_obs = max(0.0, float(self._j_interpolators[j_name](current_doy)))
                j_base = self._j_base.get(j_name, 0.0)
                if j_obs > 0:
                    multiplier = j_obs / j_base if j_base > 0 else 0.0
                elif ref_multiplier > 0:
                    multiplier = ref_multiplier
                else:
                    multiplier = 0.0
            elif ref_multiplier > 0:
                multiplier = ref_multiplier
            else:
                multiplier = 0.0

            for idx in indices:
                gas.set_multiplier(multiplier, idx)

        for idx in self._unmapped_photo_indices:
            gas.set_multiplier(ref_multiplier if ref_multiplier > 0 else 0.0, idx)

        # --- Dilution (first-order loss for trace species) ---
        if self._kdil > 0:
            decay = math.exp(-self._kdil * self._dt_step)
            X = gas.X.copy()
            bg = set()
            for name in ('N2', 'O2', 'AR'):
                if name in gas.species_names:
                    bg.add(gas.species_index(name))
            for i in range(len(X)):
                if i not in bg:
                    X[i] *= decay
            gas.X = X
            self._state_modified = True

        # --- IEPOX Wall Loss ---
        if self._wall_loss_iepox:
            H2O_mf = max(0.0, float(self._interp_H2O(current_doy)))
            k_wall = 1.0 / (2.0 * 3600.0) if H2O_mf >= 0.004 else 1.0 / (48.0 * 3600.0)
            decay_iepox = math.exp(-k_wall * self._dt_step)
            iepox_names = ['IEPOXA', 'IEPOXB', 'IEPOXC', 'HIEPOXB']
            X = gas.X
            modified = False
            for name in iepox_names:
                if name in gas.species_names:
                    idx = gas.species_index(name)
                    if X[idx] > 0:
                        X[idx] *= decay_iepox
                        modified = True
            if modified:
                gas.X = X
                self._state_modified = True
