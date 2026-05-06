#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import sys
import math
import importlib
import cantera as ct
from abc import ABC, abstractmethod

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
        for name in ['kpp_cantera_converter.custom_rates', 'custom_rates']:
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
