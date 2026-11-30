#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Environment models: the physical background of a box simulation.

The mechanism file describes only species and reactions. Everything else --
temperature, pressure, water vapour, photolysis frequencies, observation
constraints, dilution, wall loss -- is supplied by an :class:`EnvironmentModel`
and pushed into the integration at every step, so one converted mechanism can
run under very different conditions:

- :class:`ConstantSunEnvironment` -- constant illumination (analytical checks)
- :class:`MCMDiurnalEnvironment` -- idealized day/night cycle
- :class:`ChamberEnvironment` -- a chamber experiment driven by observations

Photolysis state reaches the custom rate classes through the module-level
``ENV_STATE`` dict of ``custom_rates.generic`` (keys ``sun`` and ``zenith`` for
the two parametric types, one key per J-name for ``external-input-photolysis``).
"""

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
    """Interface between a simulation and its physical background.

    An environment object owns everything the mechanism file does not know:
    temperature, pressure, water vapour, photolysis frequencies, observation
    constraints, dilution and wall loss. ``CanteraSimulator`` calls
    :meth:`update` before every integration step; the model signals that it
    changed the gas state (T, P or mole fractions) by setting
    ``self._state_modified = True``, and the simulator then re-synchronizes the
    reactor and re-initializes the ODE solver.
    """

    @abstractmethod
    def update(self, t: float, gas: ct.Solution):
        pass

    def describe(self) -> dict:
        """Settings of this environment, recorded in the run manifest."""
        return {}

class MCMDiurnalEnvironment(EnvironmentModel):
    """Idealized day/night cycle.

    ``SUN`` follows a half sine between ``SUNRISE_HOUR`` and ``SUNSET_HOUR``
    local time and is 0 at night; the solar zenith angle is a simple function
    of the time of day (clipped at ``max_sza_deg``). Both are written into the
    shared ``ENV_STATE`` dict at every step, where the ``sun-power-photolysis``
    and ``zenith-angle-photolysis`` rate classes read them.
    """

    SUNRISE_HOUR = 6.0
    SUNSET_HOUR = 18.0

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

    def describe(self) -> dict:
        return {"type": "diurnal",
                "sunrise_hour": self.SUNRISE_HOUR,
                "sunset_hour": self.SUNSET_HOUR,
                "max_sza_deg": math.degrees(self.max_sza_rad)}

    def update(self, t: float, gas: ct.Solution):
        # 1. Calculate zenith for potential ZenithAnglePhotolysisRate usage
        time_of_day = t % 86400.0
        zenith = min(self.max_sza_rad, abs(2.0 * math.pi * time_of_day / 86400.0 - math.pi))

        # 2. Calculate SUN factor using sine wave logic (6:00 to 18:00)
        hour_of_day = (t / 3600.0) % 24.0
        sunrise, sunset = self.SUNRISE_HOUR, self.SUNSET_HOUR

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


class ConstantSunEnvironment(EnvironmentModel):
    """
    Photolysis environment with a fixed SUN value (no diurnal cycle).

    Used for analytical verification under constant illumination
    (Chapman steady-state O3 and Leighton ratio).
    """
    def __init__(self, sun_value=1.0, custom_rates_module=None):
        self.sun_value = float(sun_value)
        self.custom_rates = None
        if custom_rates_module:
            if isinstance(custom_rates_module, str):
                try:
                    if custom_rates_module in sys.modules:
                        self.custom_rates = sys.modules[custom_rates_module]
                    else:
                        self.custom_rates = importlib.import_module(custom_rates_module)
                except ImportError:
                    print(f"Warning: ConstantSunEnvironment could not import '{custom_rates_module}'")
            else:
                self.custom_rates = custom_rates_module

    def describe(self) -> dict:
        return {"type": "constant", "sun": self.sun_value}

    def update(self, t: float, gas: ct.Solution):
        sun = self.sun_value
        zenith = 0.0  # unused by sun-power-photolysis; set for completeness

        targets = []
        if self.custom_rates:
            targets.append(self.custom_rates)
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


def build_environment(env_cfg, custom_rates_module=None):
    """
    Factory: build an EnvironmentModel from a config dict.

    env_cfg shape: {'type': 'diurnal' | 'constant', 'sun_value': <float>}
    Returns MCMDiurnalEnvironment by default (back-compatible).
    """
    env_cfg = env_cfg or {}
    env_type = env_cfg.get('type', 'diurnal')
    if env_type == 'constant':
        sun_value = env_cfg.get('sun_value', 1.0)
        return ConstantSunEnvironment(sun_value=sun_value, custom_rates_module=custom_rates_module)
    elif env_type == 'diurnal':
        return MCMDiurnalEnvironment(custom_rates_module=custom_rates_module)
    else:
        raise ValueError(f"Unknown environment type: {env_type!r} (expected 'diurnal' or 'constant')")


class ChamberEnvironment(EnvironmentModel):
    """
    Chamber experiment environment driver (FIXCIT; Brune et al. 2024).

    Applied by operator splitting at every call of :meth:`update`, i.e. every
    ``dt_step`` seconds of the simulation:

    - temperature and water vapour interpolated from the observations;
    - photolysis: the observed J-value of each ``external-input-photolysis``
      group is written into the shared ``ENV_STATE`` dict read by the rate
      class at evaluation time (groups without a data mapping get J = 0);
    - constrained species (``constrained_species``) reset to the interpolated
      observations;
    - OH/HO2 (``event_reset_species``) reset once per detected event boundary;
    - dilution: first-order loss ``exp(-kdil*dt_step)`` of every species except
      N2/O2/AR;
    - IEPOX wall loss: first-order decay of IEPOXA/B/C and HIEPOXB.

    The IEPOX wall-loss rate follows the archived F0AM scripts of Brune et al.
    (2024), which switch between a slow and a fast value when water is added:
    ``iepox_wall_loss_dry`` (default 1/(48 h)) while the H2O mole fraction is
    below ``iepox_h2o_threshold`` (0.4 %) and ``iepox_wall_loss_wet``
    (1/(2 h)) afterwards. Pass ``iepox_wall_loss_constant`` to use one rate for
    the whole experiment instead (e.g. the 2.2e-4 s^-1 quoted in the text of
    Brune et al. 2024).
    """

    # Mapping: YAML j_name -> obs_data key for J-value time series.
    # j_name format matches the post-processed YAML j-name field (e.g., "J_NO2").
    J_NAME_TO_OBS_KEY = {
        "J_O3_O1D": "j_o3_o1d",
        "J_O3_O3P": "j_o3_o3p",
        "J_H2O2": "j_h2o2",
        "J_NO2": "j_no2",
        "J_NO3_NO": "j_no3_no",
        "J_NO3_NO2": "j_no3_no2",
        "J_HONO": "j_hono",
        "J_HNO3": "j_hno3",
        "J_HCHO_H": "j_hcho_h",
        "J_HCHO_H2": "j_hcho_h2",
        "J_CH3CHO": "j_ch3cho",
        "J_CH3COCH3": "j_ch3coch3",
        "J_C3H7CHO_HCO": "j_c3h7cho_hco",
        "J_IPRCHO": "j_iprcho",
        "J_MACR_H": "j_macr_h",
        "J_MACR_HCO": "j_macr_hco",
        "J_C5HPALD1": "j_c5hpald1",
        "J_MEK": "j_mek",
        "J_MVK_C2H3": "j_mvk_c2h3",
        "J_MVK_CO": "j_mvk_co",
        "J_GLYOX_H2": "j_glyox_h2",
        "J_GLYOX_HCHO": "j_glyox_hcho",
        "J_GLYOX_HCO": "j_glyox_hco",
        "J_MGLYOX": "j_mglyox",
        "J_BIACET": "j_bi acet",
        "J_CH3OOH": "j_ch3ooh",
        "J_CH3NO3": "j_ch3no3",
        "J_IC3H7NO3": "j_ic3h7no3",
        "J_NC3H7NO3": "j_nc3h7no3",
        "J_TC4H9NO3": "j_tc4h9no3",
        "J_NOA": "j_noa",
        "J_CH3ONO": "j_ch3ono",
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
        init_species: dict[str, tuple[str, str, float]] | None = None,
        constrained_species: dict[str, tuple[str, str, float]] | None = None,
        fixed_no_ppbv: float | None = None,
        event_reset_species: dict[str, tuple[str, str, float]] | None = None,
        iepox_wall_loss_constant: float | None = None,
        iepox_wall_loss_wet: float = 1.0 / (2.0 * 3600.0),
        iepox_wall_loss_dry: float = 1.0 / (48.0 * 3600.0),
        iepox_h2o_threshold: float = 0.004,
        light_threshold_frac: float = 0.3,
        ch3ono_jump_threshold: float = 100.0,
    ):
        """
        Args:
            obs_data: Observational data dict.
            t_start_doy: Experiment start DOY.
            t_end_doy: Experiment end DOY.
            kdil: Dilution rate (s^-1).
            dt_step: Timestep for dilution / wall loss (s).
            wall_loss_iepox: Enable IEPOX wall loss.
            custom_rates_module: Custom rates module.
            init_species: Species to initialize from observations at experiment start only.
                Format: obs_data_key -> (MCM_species_name, unit, floor).
            constrained_species: Species to constrain per-step throughout the simulation.
                Format: obs_data_key -> (MCM_species_name, unit, floor).
            fixed_no_ppbv: If set, override NO constraint with this fixed value (ppbv).
            event_reset_species: Species to reset to observed interpolation at each
                detected event boundary (lights on/off, injections). Format:
                obs_data_key -> (MCM_species_name, unit, floor). Used for OH/HO2
                re-initialization to align with F0AM event-segmented integration.
        """
        self.t_start_doy = t_start_doy
        self.t_end_doy = t_end_doy
        self.obs_data = obs_data
        self.custom_rates = custom_rates_module
        self._kdil = kdil
        self._dt_step = dt_step
        self._wall_loss_iepox = wall_loss_iepox
        # IEPOX wall loss (s^-1); see the class docstring.
        self._iepox_wall_loss_constant = iepox_wall_loss_constant
        self._iepox_wall_loss_wet = float(iepox_wall_loss_wet)
        self._iepox_wall_loss_dry = float(iepox_wall_loss_dry)
        self._iepox_h2o_threshold = float(iepox_h2o_threshold)
        self._iepox_names = ('IEPOXA', 'IEPOXB', 'IEPOXC', 'HIEPOXB')
        # Event-boundary detection thresholds (see _detect_events).
        self._light_threshold_frac = float(light_threshold_frac)
        self._ch3ono_jump_threshold = float(ch3ono_jump_threshold)
        self._init_species = init_species or {}
        self._constrained_species = constrained_species or {}
        self._fixed_no_ppbv = fixed_no_ppbv

        # Populated in set_gas()
        self._photo_groups: dict[str, list[int]] = {}
        self._j_interpolators: dict[str, interp1d] = {}
        self._unmapped_photo_indices: list[int] = []
        self._species_interpolators: dict[str, tuple] = {}
        self._constrained_indices: dict[str, int] = {}

        self._state_modified = False

        self._load_data()

        # --- Event-boundary detection (OH/HO2 re-init, Task 2) ---
        self._event_reset_species = event_reset_species or {}
        self._event_doys: list[float] = self._detect_events()
        self._applied_events: set[int] = set()
        self._event_reset_indices: dict[str, int] = {}
        self._event_interpolators: dict[str, tuple] = {}

    def _iepox_wall_loss(self, h2o_mole_fraction: float) -> float:
        """First-order IEPOX wall-loss rate (s^-1) at the current H2O."""
        if self._iepox_wall_loss_constant is not None:
            return self._iepox_wall_loss_constant
        if h2o_mole_fraction >= self._iepox_h2o_threshold:
            return self._iepox_wall_loss_wet
        return self._iepox_wall_loss_dry

    def describe(self) -> dict:
        """Settings recorded in the run manifest."""
        if not self._wall_loss_iepox:
            iepox = "off"
        elif self._iepox_wall_loss_constant is not None:
            iepox = {"constant_s-1": self._iepox_wall_loss_constant}
        else:
            iepox = {"dry_s-1": self._iepox_wall_loss_dry,
                     "wet_s-1": self._iepox_wall_loss_wet,
                     "h2o_threshold": self._iepox_h2o_threshold}
        return {
            "type": "chamber",
            "experiment_window_doy": [self.t_start_doy, self.t_end_doy],
            "dt_step_s": self._dt_step,
            "kdil_s-1": self._kdil,
            "iepox_wall_loss": iepox,
            "per_step_constrained": {k: v[0] for k, v in self._constrained_species.items()},
            "init_only": {k: v[0] for k, v in self._init_species.items()},
            "event_reset": {k: v[0] for k, v in self._event_reset_species.items()},
            "event_boundaries_doy": list(self._event_doys),
            "photolysis_groups": len(self._photo_groups),
            "photolysis_groups_with_data": len(self._j_interpolators),
        }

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

        # --- Species interpolators (for init + per-step constraints) ---
        all_species = {**self._init_species, **self._constrained_species}
        for obs_key, (mcm_name, unit, floor) in all_species.items():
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
                    print(f"[ChamberEnvironment] Warning: insufficient data for species {obs_key}")
            else:
                print(f"[ChamberEnvironment] Warning: species {obs_key} not in obs_data")

    def _detect_events(self) -> list[float]:
        """Detect event-boundary DOYs from obs_data, scoped to the experiment window.

        Events are condition-change moments where F0AM re-initializes all measured
        species. We detect two signal types, each scoped to [t_start_doy, t_end_doy]
        so thresholds are relative to the EXPERIMENT's own conditions (a small-J_NO2
        experiment must still have its light transitions detected even if the global
        series has much larger J_NO2):
          - J_NO2 rising/falling edges (lights on/off): threshold-crossing at 30% of
            the window's in-range max.
          - CH3ONO injection jumps: concentration rise rate > 100 ppbv/day.

        Returns a sorted list of unique DOYs within the window (may be empty).
        """
        events: set[float] = set()
        t0, t1 = self.t_start_doy, self.t_end_doy

        # --- J_NO2 light transitions (window-relative threshold) ---
        if "j_no2" in self.obs_data:
            df = self.obs_data["j_no2"].dropna()
            mask = (df["doy"] >= t0) & (df["doy"] <= t1)
            # df.loc[mask, col] selects a Series (column of windowed rows); to_numpy
            # is unambiguous and avoids pandas-stub type-inference friction.
            doys = df.loc[mask, "doy"].to_numpy(dtype=float)
            values = df.loc[mask, "value"].to_numpy(dtype=float)
            if len(doys) > 1:
                vmax = float(values.max())
                if vmax > 0:
                    threshold = self._light_threshold_frac * vmax
                    for i in range(1, len(values)):
                        prev, curr = float(values[i - 1]), float(values[i])
                        # Rising or falling edge crossing the threshold.
                        if (prev < threshold <= curr) or (prev >= threshold > curr):
                            events.add(float(doys[i]))

        # --- CH3ONO injection jumps (window-scoped) ---
        if "ch3ono" in self.obs_data:
            df = self.obs_data["ch3ono"].dropna()
            mask = (df["doy"] >= t0) & (df["doy"] <= t1)
            doys = df.loc[mask, "doy"].to_numpy(dtype=float)
            values = df.loc[mask, "value"].to_numpy(dtype=float)
            if len(doys) > 1:
                for i in range(1, len(values)):
                    dt = float(doys[i]) - float(doys[i - 1])
                    if dt > 0:
                        rate = (float(values[i]) - float(values[i - 1])) / dt  # ppbv/day
                        if rate > self._ch3ono_jump_threshold:  # deliberate injection
                            events.add(float(doys[i]))

        return sorted(events)

    def _get_custom_rates_modules(self):
        """Return list of custom_rates modules to update ENV_STATE in."""
        targets = []
        if self.custom_rates:
            targets.append(self.custom_rates)
        for name in ['custom_rates.generic', 'custom_rates']:
            if name in sys.modules and sys.modules[name] not in targets:
                targets.append(sys.modules[name])
        return targets

    def set_gas(self, gas: ct.Solution):
        """Bind gas object, identify photolysis reactions, and build J-value interpolators.

        For external-input-photolysis reactions (post-processed chamber YAML),
        reads the j-name parameter directly from reaction input_data.
        Legacy zenith-angle-photolysis reactions are warned about.
        """
        self.gas = gas

        # Group reactions by j_name from YAML j-name params
        self._photo_groups: dict[str, list[int]] = {}
        self._unmapped_photo_indices: list[int] = []
        legacy_zenith_count = 0

        for i, r in enumerate(gas.reactions()):
            rate_type = type(r.rate).__name__
            if rate_type == "ExternalInputPhotolysisRate":
                j_name = getattr(r.rate, "j_name", None)
                if j_name:
                    self._photo_groups.setdefault(j_name, []).append(i)
            elif rate_type == "ZenithAnglePhotolysisRate":
                legacy_zenith_count += 1
                self._unmapped_photo_indices.append(i)

        if legacy_zenith_count > 0:
            print(
                f"[ChamberEnvironment] Warning: {legacy_zenith_count} "
                f"zenith-angle-photolysis reactions found. "
                f"Run chamber_postprocess.py first for chamber simulations."
            )

        # Build J-value interpolators from obs_data
        self._j_interpolators = {}
        for j_name, indices in self._photo_groups.items():
            obs_key = self.J_NAME_TO_OBS_KEY.get(j_name)
            if obs_key is None:
                print(
                    f"[ChamberEnvironment] Warning: no obs_data mapping for {j_name}. "
                    f"Add it to J_NAME_TO_OBS_KEY if needed."
                )
                continue

            if obs_key in self.obs_data:
                df_j = self.obs_data[obs_key].dropna()
                if len(df_j) > 1:
                    self._j_interpolators[j_name] = interp1d(
                        df_j["doy"], df_j["value"],
                        kind="linear", bounds_error=False, fill_value=0.0,
                    )
                else:
                    print(
                        f"[ChamberEnvironment] Warning: insufficient data for {obs_key}"
                    )
            else:
                print(
                    f"[ChamberEnvironment] Warning: {obs_key} not in obs_data"
                )

        # --- Constrained species index mapping ---
        self._constrained_indices = {}
        for obs_key, (mcm_name, unit, floor) in self._constrained_species.items():
            if mcm_name in gas.species_names and obs_key in self._species_interpolators:
                self._constrained_indices[obs_key] = gas.species_index(mcm_name)

        print(
            f"[ChamberEnvironment] Per-step constrained species: "
            f"{len(self._constrained_indices)}/{len(self._constrained_species)}"
        )
        for obs_key, idx in sorted(self._constrained_indices.items()):
            mcm_name = self._constrained_species[obs_key][0]
            print(f"[ChamberEnvironment]   {obs_key} -> {mcm_name} (index {idx})")

        # Summary
        total_mapped = sum(len(v) for v in self._photo_groups.values())
        total_photo = total_mapped + len(self._unmapped_photo_indices)
        print(f"[ChamberEnvironment] Photolysis reactions: {total_photo}")
        print(f"[ChamberEnvironment] Mapped to J-values: {total_mapped}")
        if self._unmapped_photo_indices:
            print(
                f"[ChamberEnvironment] Unmapped (disabled): "
                f"{len(self._unmapped_photo_indices)}"
            )
        for j_name, indices in sorted(self._photo_groups.items()):
            obs_key = self.J_NAME_TO_OBS_KEY.get(j_name, "???")
            has_data = "yes" if j_name in self._j_interpolators else "no"
            print(f"[ChamberEnvironment]   {j_name}: {len(indices)} rxns, data={has_data}")

        # --- Event-reset species index + interpolator mapping (Task 2) ---
        self._event_reset_indices = {}
        self._event_interpolators = {}
        self._applied_events = set()  # reset in case set_gas rebinds mid-simulation
        for obs_key, (mcm_name, unit, floor) in self._event_reset_species.items():
            if mcm_name not in gas.species_names:
                print(
                    f"[ChamberEnvironment] Warning: event-reset species {mcm_name} "
                    f"({obs_key}) not in gas; skipping."
                )
                continue
            if obs_key not in self._species_interpolators:
                # Build a dedicated interpolator if the species is not already
                # in the init/constrained union (it usually is via OBSERVED_SPECIES,
                # but be defensive).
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
            if obs_key in self._species_interpolators:
                self._event_reset_indices[obs_key] = gas.species_index(mcm_name)
                self._event_interpolators[obs_key] = self._species_interpolators[obs_key]

        if self._event_reset_indices:
            print(
                f"[ChamberEnvironment] Event-reset species "
                f"({len(self._event_doys)} events detected): "
                f"{', '.join(sorted(self._event_reset_indices.keys()))}"
            )
            for ev in self._event_doys:
                print(f"[ChamberEnvironment]   event @ doy {ev:.6f} "
                      f"(t = {(ev - self.t_start_doy) * 24.0:.2f} h after start)")

    def _apply_constraints(self, current_doy: float, gas: ct.Solution):
        """Apply per-step constraints for species in self._constrained_species."""
        if not self._constrained_species:
            return

        X = gas.X
        modified = False
        for obs_key in self._constrained_species:
            if obs_key not in self._constrained_indices:
                continue
            idx = self._constrained_indices[obs_key]

            # Override NO with fixed value if configured
            if obs_key == "no" and self._fixed_no_ppbv is not None:
                X[idx] = self._fixed_no_ppbv * 1e-9
                modified = True
                continue

            if obs_key not in self._species_interpolators:
                continue
            interp, unit, floor = self._species_interpolators[obs_key]
            value = float(interp(current_doy))
            if value < floor:
                value = floor
            if unit == "pptv":
                mf = value * 1e-12
            else:
                mf = value * 1e-9
            X[idx] = mf
            modified = True
        if modified:
            gas.X = X
            self._state_modified = True

    def _reset_event_species(self, current_doy: float, gas: ct.Solution):
        """Reset event_reset_species (OH/HO2) to observed interpolation values.

        Called once per detected event boundary to re-initialize radicals,
        mirroring F0AM's event-segmented integration. Uses the same unit/floor
        convention as _apply_constraints.
        """
        if not self._event_reset_indices:
            return
        X = gas.X
        modified = False
        for obs_key, idx in self._event_reset_indices.items():
            interp, unit, floor = self._event_interpolators[obs_key]
            value = float(interp(current_doy))
            if value < floor:
                value = floor
            mf = value * (1e-12 if unit == "pptv" else 1e-9)
            X[idx] = mf
            modified = True
        if modified:
            gas.X = X
            self._state_modified = True

    def update(self, t: float, gas: ct.Solution):
        """Update gas state for the current simulation time.

        Applies: T, H2O, J-values, optional per-step constraints, dilution, IEPOX wall loss.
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

        # --- Photolysis: update ENV_STATE with observed J-values ---
        # ExternalInputPhotolysisRate.eval() reads directly from ENV_STATE,
        # so no set_multiplier() calls are needed.
        for j_name, indices in self._photo_groups.items():
            if j_name in self._j_interpolators:
                j_obs = max(0.0, float(self._j_interpolators[j_name](current_doy)))
            else:
                j_obs = 0.0
            for mod in self._get_custom_rates_modules():
                if hasattr(mod, 'ENV_STATE') and isinstance(mod.ENV_STATE, dict):
                    mod.ENV_STATE[j_name] = j_obs

        # Legacy zenith-angle photolysis: disable via multiplier
        for idx in self._unmapped_photo_indices:
            gas.set_multiplier(0.0, idx)

        # --- Per-step constrained species ---
        self._apply_constraints(current_doy, gas)

        # --- Event-boundary OH/HO2 re-initialization (Task 2) ---
        # Fire the reset exactly once per event whose DOY we have reached.
        # Skip entirely when no event_reset_species are configured (the reset
        # would be a no-op anyway, and we don't want to mark events applied).
        if self._event_reset_indices:
            for i, event_doy in enumerate(self._event_doys):
                if i in self._applied_events:
                    continue
                if current_doy >= event_doy:
                    self._applied_events.add(i)
                    self._reset_event_species(event_doy, gas)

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
            k_wall = self._iepox_wall_loss(H2O_mf)
            decay_iepox = math.exp(-k_wall * self._dt_step)
            iepox_names = self._iepox_names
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
