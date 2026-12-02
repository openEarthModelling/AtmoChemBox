#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import sys
import importlib
import numpy as np
import cantera as ct
import pandas as pd
import re
from pathlib import Path

from .config import ENVIRONMENT_FILE, RUN_MANIFEST

def _sha256(path, chunk_size=1 << 20):
    """Hex digest of a file (mechanism provenance for the run manifest)."""
    import hashlib
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for chunk in iter(lambda: f.read(chunk_size), b''):
            h.update(chunk)
    return h.hexdigest()


def disable_reactions_by_kpp_id(gas, note_indices, disabled_ids):
    """
    Zero out reactions whose KPP id is in `disabled_ids`, using
    `gas.set_multiplier(0.0, idx)`. `note_indices[i]` is the KPP id of
    Cantera reaction index i (parsed from YAML '# R<n>' notes).
    """
    if not disabled_ids:
        return
    wanted = set(disabled_ids)
    found = set()
    for i, kpp_id in enumerate(note_indices):
        if kpp_id in wanted:
            gas.set_multiplier(0.0, i)
            found.add(kpp_id)
            print(f"  Disabled KPP R{kpp_id} -> Cantera reaction index {i}")
    missing = wanted - found
    for kpp_id in missing:
        print(f"  Warning: KPP R{kpp_id} not found in mechanism (no reaction disabled)")


class CanteraSimulator:
    """
    Handles physics, time integration, and data capture.
    """
    def __init__(self, sim_config, output_dir, env_model=None):
        self.cfg = sim_config
        self.output_dir = Path(output_dir)
        self.env = env_model
        self.custom_rates = None
        
        # Load Custom Rates
        if self.cfg.custom_rates_module:
            try:
                if self.cfg.custom_rates_module in sys.modules:
                    self.custom_rates = sys.modules[self.cfg.custom_rates_module]
                else:
                    self.custom_rates = importlib.import_module(self.cfg.custom_rates_module)
                print(f"Loaded custom rates module: {self.cfg.custom_rates_module}")
            except ImportError as e:
                print(f"ERROR: Failed to load custom rates module '{self.cfg.custom_rates_module}': {e}")

        # Ensure environment has the custom_rates module
        if self.env and hasattr(self.env, 'custom_rates') and self.env.custom_rates is None:
            self.env.custom_rates = self.custom_rates
        
        # Init Cantera
        if not Path(self.cfg.yaml_file).exists():
            raise FileNotFoundError(f"Mechanism file '{self.cfg.yaml_file}' not found.")
        
        print(f"Loading mechanism: {self.cfg.yaml_file}")
        self.gas = ct.Solution(self.cfg.yaml_file)
        
        # Set Initial Mole Fractions
        X_init_dict = self.cfg.X_init._data if hasattr(self.cfg.X_init, "_data") else self.cfg.X_init
        available_species = set(self.gas.species_names)
        filtered_X_init = {k: float(v) for k, v in X_init_dict.items() if k in available_species}
        self.gas.X = filtered_X_init
        self._x_init = filtered_X_init            # recorded in the run manifest

        if self.cfg.pressure_mode == "air_density_cgs_derived":
            # Convert molec/cm3 -> kmol/m3 (molar density)
            n_kmol_m3 = self.cfg.air_density_cgs / (ct.avogadro / 1e6)
            # gas.TD expects MASS density (kg/m3); convert molar -> mass via mean MW (kg/kmol)
            rho_kgm3 = n_kmol_m3 * self.gas.mean_molecular_weight
            self.gas.TD = self.cfg.T, rho_kgm3
        elif self.cfg.pressure_mode == "given_pressure":
            self.gas.TP = self.cfg.T, self.cfg.given_pressure_value
        else:
            raise ValueError(
                f"Unknown pressure_mode {self.cfg.pressure_mode!r}: "
                f"expected 'air_density_cgs_derived' or 'given_pressure'")
        if self.cfg.output_units not in ("SI", "cgs"):
            raise ValueError(
                f"Unknown output_units {self.cfg.output_units!r}: expected 'SI' or 'cgs'")

        print(
            f"Initial State: T={self.gas.T} K, P={self.gas.P:.2f} Pa, "
            f"M={self.gas.density_mole * (ct.avogadro / 1e6):.3e} molec/cm3"
        )

        # Bind gas to environment (for chamber experiments)
        if self.env and hasattr(self.env, 'set_gas'):
            self.env.set_gas(self.gas)

        # Setup Reactor
        self.reactor = ct.IdealGasConstPressureReactor(self.gas, energy='off', clone=False)
        self.sim = ct.ReactorNet([self.reactor])
        self.sim.linear_solver_type = self.cfg.linear_solver
        self.sim.rtol = self.cfg.rtol
        self.sim.atol = self.cfg.atol
        self.sim.max_time_step = min(100.0, self.cfg.dt_step)
        
        # Caching
        self._cache_monitor_indices()
        self._parse_note_indices()

        # Disable reactions by KPP id (e.g. pure-Chapman subset for analytical checks)
        disabled = self.cfg.get('disabled_reactions', []) if hasattr(self.cfg, 'get') else []
        if disabled:
            print(f"Disabling reactions (KPP ids): {disabled}")
            disable_reactions_by_kpp_id(self.gas, self._note_indices, disabled)
        
        # Buffers
        self._hist_t = []
        self._hist_density = []    # molar density [kmol/m3] at each saved step
        self._hist_X = []
        self._hist_rates = []
        self._hist_photolysis = []
        self._hist_monitor_rates = []
        self._hist_env = []

    def _cache_monitor_indices(self):
        # 1. Species
        self._idx_species = []
        self._names_species = []
        if self.cfg.save_selected_species:
            available = set(self.gas.species_names)
            for name in self.cfg.monitor_species_names:
                if name not in available:
                    print(f"  Warning: monitor species '{name}' is not in the mechanism; skipped")
                    continue
                self._idx_species.append(self.gas.species_index(name))
                self._names_species.append(name)
        
        # 2. Photolysis
        self._idx_photolysis = []
        self._names_photolysis = []
        if self.cfg.save_photolysis_rates:
            print("Auto-detecting photolysis reactions...")
            for i, r in enumerate(self.gas.reactions()):
                is_photo = False
                try:
                    data = r.input_data
                    if "photolysis-index" in data:
                        is_photo = True
                except NotImplementedError:
                    pass
                # Also detect by rate type for custom extensible rates
                rate_type = str(type(r.rate)).lower()
                if "photolysis" in rate_type:
                    is_photo = True
                if is_photo:
                    self._idx_photolysis.append(i)
                    clean_eq = r.equation.replace(" ", "").replace("=>", "=").replace("<=>", "=")
                    self._names_photolysis.append(f"J_{i}_{clean_eq}")
            print(f"  Found {len(self._idx_photolysis)} photolysis reactions.")

        # 3. Monitored Reactions
        self._idx_reactions = []
        self._names_reactions = [] 
        if self.cfg.save_selected_rates and self.cfg.monitor_reaction_eqs:
            print("Mapping user-monitored reactions...")
            def normalize_eq(eq): return eq.replace(" ", "").replace("<=>", "=>").lower()
            eq_map = {normalize_eq(r.equation): i for i, r in enumerate(self.gas.reactions())}
            
            for target_eq in self.cfg.monitor_reaction_eqs:
                norm_target = normalize_eq(target_eq)
                if norm_target in eq_map:
                    idx = eq_map[norm_target]
                    self._idx_reactions.append(idx)
                    cleaned_name = self.gas.reaction(idx).equation.replace(" ", "").replace("=>", "=").replace("<=>", "=")
                    self._names_reactions.append(cleaned_name)
                    print(f"  Mapped reaction: {target_eq} -> Index {idx} ({cleaned_name})")
                else:
                    print(f"  Warning: Reaction '{target_eq}' not found.")

    def _parse_note_indices(self):
        self._note_indices = []
        path = Path(self.cfg.yaml_file)
        if not path.exists():
            print(f"Warning: Could not parse notes, {path} not found.")
            return

        note_pattern = re.compile(r"^\s*#\s*R?(\d+)\b")
        last_id = -1
        count = 0
        print(f"Parsing YAML notes from {path}...")
        
        with open(path, 'r') as f:
            for line in f:
                m_note = note_pattern.match(line)
                if m_note:
                    last_id = int(m_note.group(1))
                if "equation:" in line and not line.strip().startswith("#"):
                    self._note_indices.append(last_id)
                    count += 1
                    last_id = -1
        
        print(f"Parsed {len(self._note_indices)} notes. Gas has {self.gas.n_reactions} reactions.")

    def run(self):
        t = self.cfg.t_start
        t_end = self.cfg.t_end
        dt_out = self.cfg.dt_output
        dt_step = self.cfg.dt_step
        
        if dt_step > dt_out:
            dt_step = dt_out

        print(f"\nSimulation started: {t}s -> {t_end}s")
        self.output_dir.mkdir(parents=True, exist_ok=True)
        
        self._update_env(t)
        if self.env and getattr(self.env, '_state_modified', False):
            self.reactor.syncState()
            self.sim.reinitialize()
        self._capture_state(t)
        
        next_output_time = t + dt_out
        while t < t_end:
            while t < next_output_time - 1e-9:
                time_remaining = next_output_time - t
                current_step = min(dt_step, time_remaining)
                self._update_env(t)
                # Sync reactor state if environment modified gas (T, H2O, dilution, wall loss)
                if self.env and getattr(self.env, '_state_modified', False):
                    self.reactor.syncState()
                    self.sim.reinitialize()
                t_next_internal = t + current_step
                self.sim.advance(t_next_internal - self.cfg.t_start)
                t = t_next_internal
            
            t = next_output_time
            self._update_env(t)
            if self.env and getattr(self.env, '_state_modified', False):
                self.reactor.syncState()
                self.sim.reinitialize()
            self._capture_state(t)
            if t % 3600 == 0:
                print(f"  t = {t/3600:.1f} h")
            next_output_time += dt_out

    def _update_env(self, t):
        if self.env: self.env.update(t, self.gas)

    def _capture_state(self, t):
        self._hist_t.append(t)
        self._hist_density.append(self.gas.density_mole)
        if self.cfg.save_all_species or self.cfg.save_selected_species:
            self._hist_X.append(np.array(self.gas.X, copy=True))
        
        if self.cfg.save_all_rates:
            rop = self.gas.net_rates_of_progress
            k = self.gas.forward_rate_constants
            self._hist_rates.append(np.concatenate([rop, k]))
            
        if self._idx_photolysis:
            rop = self.gas.net_rates_of_progress
            k = self.gas.forward_rate_constants
            self._hist_photolysis.append(np.concatenate([rop[self._idx_photolysis], k[self._idx_photolysis]]))

        if self._idx_reactions:
            net_rates = self.gas.net_rates_of_progress
            k_fwd = self.gas.forward_rate_constants
            self._hist_monitor_rates.append(np.concatenate([net_rates[self._idx_reactions], k_fwd[self._idx_reactions]]))

        # Capture environment from the actual module state
        env_state = {}
        if self.custom_rates and hasattr(self.custom_rates, 'ENV_STATE'):
            env_state = self.custom_rates.ENV_STATE
        elif 'custom_rates' in sys.modules:
            mod = sys.modules['custom_rates']
            if hasattr(mod, 'ENV_STATE'):
                env_state = mod.ENV_STATE
        
        self._hist_env.append([env_state.get('zenith', 0.0), env_state.get('sun', 0.0)])

    def save(self):
        print("\nSaving results...")
        arr_t = np.array(self._hist_t)
        out_files = self.cfg.output_files
        
        use_cgs_units = (self.cfg.output_units == 'cgs')
        N_A = ct.avogadro 
        C_vol = 1e-6      
        f_conc = N_A * C_vol
        # Mole fractions are converted with the molar density of the instant
        # they were saved at (kmol/m3), so that runs in which the environment
        # changes T or P (chamber simulations) get the right concentration.
        # In a constant-T, constant-P run the molar density only scatters in
        # the last bits; one common factor is used there, which keeps these
        # outputs bit-for-bit identical to earlier runs of the same case.
        density = np.array(self._hist_density)
        if np.allclose(density, density[-1], rtol=1e-12, atol=0.0):
            density = np.full_like(density, density[-1])
        conc_factor = density * f_conc
        
        print(f"  Output Units: {'CGS (molec/cm^3)' if use_cgs_units else 'SI (kmol/m^3)'}")

        def _save(data, cols, filename):
            df = pd.DataFrame(data, columns=cols)
            df.insert(0, 'time', arr_t)
            p = self.output_dir / filename
            df.to_csv(p, index=False)
            print(f"  -> {filename}")

        if self.cfg.save_all_species and self._hist_X:
            data = np.array(self._hist_X) 
            if use_cgs_units:
                data = data * conc_factor[:, None]
            _save(data, self.gas.species_names, out_files['all_species'])
            
        def convert_rates(rop_data, k_data, reactions):
            rop_out = rop_data * f_conc 
            k_out = k_data.copy()
            for j, r in enumerate(reactions):
                order = sum(r.reactants.values())
                if order == 1:
                    pass
                elif order == 2:
                    k_out[:, j] *= (1.0 / f_conc)
                elif order == 3:
                    k_out[:, j] *= (1.0 / (f_conc**2))
            return rop_out, k_out

        if self.cfg.save_all_rates and self._hist_rates:
            raw_rates = np.array(self._hist_rates)
            n_rxn = self.gas.n_reactions
            rop_all = raw_rates[:, :n_rxn]
            k_all = raw_rates[:, n_rxn:]
            
            if use_cgs_units:
                rop_all, k_all = convert_rates(rop_all, k_all, self.gas.reactions())
                
            groups = {} 
            for i, r in enumerate(self.gas.reactions()):
                kpp_id = self._note_indices[i] if i < len(self._note_indices) else -1
                if kpp_id == -1:
                    clean_eq = r.equation.replace(" ", "").replace("<=>", "=").replace("=>", "=")
                    group_key = f"Auto_{clean_eq}"
                else:
                    group_key = kpp_id
                
                if group_key not in groups: groups[group_key] = []
                groups[group_key].append(i)
            
            combined_data = []
            cols = []
            index_mode = self.cfg.output_index_mode
            
            if index_mode == 'cantera':
                for i, r in enumerate(self.gas.reactions()):
                    clean_eq = r.equation.replace(" ", "").replace("<=>", "=").replace("=>", "=")
                    combined_data.append(rop_all[:, i])
                    combined_data.append(k_all[:, i])
                    cols.append(f"ROP_Rxn_{i}_{clean_eq}")
                    cols.append(f"k_Rxn_{i}_{clean_eq}")
            else:
                seen_keys = set()
                ordered_keys = []
                for i in range(self.gas.n_reactions):
                    kpp_id = self._note_indices[i] if i < len(self._note_indices) else -1
                    if kpp_id == -1:
                        r = self.gas.reaction(i)
                        clean_eq = r.equation.replace(" ", "").replace("<=>", "=").replace("=>", "=")
                        key = f"Auto_{clean_eq}"
                    else:
                        key = kpp_id
                    
                    if key not in seen_keys:
                        seen_keys.add(key)
                        ordered_keys.append(key)
                
                for seq_idx, group_key in enumerate(ordered_keys):
                    indices = groups[group_key]
                    first_r = self.gas.reaction(indices[0])
                    eq = first_r.equation.replace(" ", "").replace("<=>", "=").replace("=>", "=")
                    
                    if index_mode == 'kpp_id':
                         label_idx = group_key if isinstance(group_key, int) else indices[0]
                    else: 
                         label_idx = seq_idx 

                    if len(indices) == 1:
                        i = indices[0]
                        combined_data.append(rop_all[:, i])
                        combined_data.append(k_all[:, i])
                        cols.append(f"ROP_Rxn_{label_idx}_{eq}")
                        cols.append(f"k_Rxn_{label_idx}_{eq}")
                    else:
                        rop_sum = np.sum(rop_all[:, indices], axis=1)
                        k_sum = np.sum(k_all[:, indices], axis=1)
                        combined_data.append(rop_sum)
                        combined_data.append(k_sum)
                        cols.append(f"ROP_Rxn_{label_idx}_{eq}")
                        cols.append(f"k_Rxn_{label_idx}_{eq}")
                        for ch_num, i in enumerate(indices, 1):
                            ch_eq = self.gas.reaction(i).equation.replace(" ", "").replace("<=>", "=").replace("=>", "=")
                            combined_data.append(rop_all[:, i])
                            combined_data.append(k_all[:, i])
                            cols.append(f"ROP_Rxn_{label_idx}_{ch_eq}_Ch{ch_num}")
                            cols.append(f"k_Rxn_{label_idx}_{ch_eq}_Ch{ch_num}")
            
            final_arr = np.column_stack(combined_data)
            _save(final_arr, cols, out_files['all_rates'])
            
        if self.cfg.save_selected_species and self._idx_species and self._hist_X:
            data = np.array(self._hist_X)[:, self._idx_species]
            if use_cgs_units:
                data = data * conc_factor[:, None]
            _save(data, self._names_species, out_files['selected_species'])
            
        if self._hist_photolysis:
            raw_p = np.array(self._hist_photolysis)
            n_p = len(self._idx_photolysis)
            rop_p = raw_p[:, :n_p]
            k_p = raw_p[:, n_p:]
            if use_cgs_units:
                rop_p = rop_p * f_conc
            cols = [f"ROP_{n}" for n in self._names_photolysis] + [f"k_{n}" for n in self._names_photolysis]
            _save(np.column_stack([rop_p, k_p]), cols, out_files['photolysis_rates'])

        if self._hist_monitor_rates:
            raw_m = np.array(self._hist_monitor_rates)
            n_m = len(self._idx_reactions)
            rop_m = raw_m[:, :n_m]
            k_m = raw_m[:, n_m:]
            if use_cgs_units:
                monitor_rxns = [self.gas.reaction(idx) for idx in self._idx_reactions]
                rop_m, k_m = convert_rates(rop_m, k_m, monitor_rxns)
            cols = [f"ROP_{n}" for n in self._names_reactions] + [f"k_{n}" for n in self._names_reactions]
            _save(np.column_stack([rop_m, k_m]), cols, out_files['selected_rates'])

        if self._hist_env:
            _save(np.array(self._hist_env), ['zenith', 'sun'], ENVIRONMENT_FILE)

        self._write_manifest()

    def _write_manifest(self):
        """Write run_manifest.json: mechanism, settings and environment of this run."""
        import json
        import platform
        from datetime import datetime, timezone

        mech = Path(self.cfg.yaml_file)
        settings = {
            key: self.cfg.get(key)
            for key in ('t_start', 't_end', 'dt_output', 'dt_step', 'T',
                        'pressure_mode', 'air_density_cgs', 'given_pressure_value',
                        'linear_solver', 'rtol', 'atol', 'output_units',
                        'output_index_mode', 'disabled_reactions')
            if self.cfg.get(key) is not None
        }
        manifest = {
            'created_utc': datetime.now(timezone.utc).isoformat(timespec='seconds'),
            'mechanism': {
                'file': str(mech),
                'sha256': _sha256(mech) if mech.exists() else None,
                'n_species': self.gas.n_species,
                'n_reactions': self.gas.n_reactions,
            },
            'settings': settings,
            'environment': self.env.describe() if self.env is not None else None,
            'X_init': dict(self._x_init),
            'software': {'python': platform.python_version(),
                         'cantera': ct.__version__,
                         'numpy': np.__version__},
        }
        path = self.output_dir / RUN_MANIFEST
        with open(path, 'w') as f:
            json.dump(manifest, f, indent=2, default=str)
        print(f"  -> {RUN_MANIFEST}")


def simulate(sim_config, env_model=None):
    """Run one simulation and write its output.

    The environment is built from the configuration unless one is given. Returns
    the simulator, which holds the gas phase and the output directory.
    """
    if env_model is None:
        from .environment import build_environment
        env_model = build_environment(sim_config.get('environment'),
                                      custom_rates_module=sim_config.get('custom_rates_module'))
    simulator = CanteraSimulator(sim_config, sim_config.output_dir, env_model=env_model)
    simulator.run()
    simulator.save()
    return simulator
