#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import math
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from pathlib import Path

class SimulationPlotter:
    """
    Handles data visualization from CSV files.
    """
    def __init__(self, plot_config, input_dir, output_dir):
        self.cfg = plot_config
        self.input_dir = Path(input_dir)
        self.output_dir = Path(output_dir)

    def plot_outputs(self):
        """Iterate through defined mappings and plot if files exist."""
        print(f"\nGenerating plots (Source: {self.input_dir})...")
        mappings = self.cfg.mappings
        data_map = mappings._data if hasattr(mappings, '_data') else mappings
        
        for csv_name, settings in data_map.items():
            csv_path = self.input_dir / csv_name
            if csv_path.exists():
                out_pdf = self.output_dir / settings['out']
                out_pdf.parent.mkdir(parents=True, exist_ok=True)
                self.plot_file(
                    csv_path, 
                    out_pdf, 
                    title=settings['title'], 
                    ylabel=settings['ylabel'],
                    file_type=settings.get('type', 'auto'),
                    settings=settings
                )

    def plot_file(self, input_csv, output_pdf, title, ylabel=None, file_type='auto', settings=None):
        if not input_csv.exists():
            print(f"Error: {input_csv} not found.")
            return

        try:
            df = pd.read_csv(input_csv)
        except Exception as e:
            print(f"Error reading {input_csv}: {e}")
            return
            
        is_rate = False
        if file_type == 'auto':
            if any(c.startswith(('ROP_', 'k_')) for c in df.columns):
                is_rate = True
        elif file_type == 'rates':
            is_rate = True
            
        if is_rate:
            self._save_rates_pdf(df, output_pdf, title)
        else:
            if ylabel is None: ylabel = "Value"
            self._save_generic_pdf(df, output_pdf, title, ylabel, settings=(settings if settings else {}))

        print(f"Created {output_pdf} (Type: {'Rates' if is_rate else 'Generic/Species'})")

    def _save_rates_pdf(self, df, filename, title):
        if df.empty: return
        if 'time' in df.columns:
            df = df.set_index('time')
            df.index = df.index / 3600.0 

        col_map = {} 
        for c in df.columns:
            if c.startswith('k_'):
                suffix = c[2:] 
                if suffix not in col_map: col_map[suffix] = {}
                col_map[suffix]['k'] = c
            elif c.startswith('ROP_'):
                suffix = c[4:] 
                if suffix not in col_map: col_map[suffix] = {}
                col_map[suffix]['rop'] = c
        
        def sort_key(suffix):
            # Reaction-index labels sort numerically; anything else (e.g. the
            # "Auto_<equation>" labels of reactions without a KPP id) sorts
            # after them, alphabetically. A plain int-or-str key would raise
            # TypeError as soon as both kinds occur in one file.
            parts = suffix.split('_')
            if len(parts) > 1 and parts[0] == 'Rxn' and parts[1].isdigit():
                return (0, int(parts[1]), suffix)
            return (1, 0, suffix)
            
        sorted_suffixes = sorted(col_map.keys(), key=sort_key)
        
        ROWS_PER_PAGE = 4
        n_items = len(sorted_suffixes)
        n_pages = math.ceil(n_items / ROWS_PER_PAGE)
        
        with PdfPages(filename) as pdf:
            for page in range(n_pages):
                start = page * ROWS_PER_PAGE
                end = min((page + 1) * ROWS_PER_PAGE, n_items)
                current_suffixes = sorted_suffixes[start:end]
                
                fig, axes = plt.subplots(ROWS_PER_PAGE, 2, figsize=(12, 11.69), 
                                         sharex=False, squeeze=False)
                fig.suptitle(f"{title} (Page {page+1}/{n_pages})", fontsize=16)
                
                for i, suffix in enumerate(current_suffixes):
                    pair = col_map[suffix]
                    ax_rop = axes[i, 0]
                    if 'rop' in pair:
                        col_rop = pair['rop']
                        df[col_rop].plot(ax=ax_rop, color='tab:orange')
                        ax_rop.set_ylabel("Rate (ROP)", fontsize=8, color='tab:orange')
                        clean_title = suffix.replace('Rxn_', 'R').replace('_', ' ')
                        if len(clean_title) > 35: clean_title = clean_title[:32] + "..."
                        ax_rop.set_title(f"ROP: {clean_title}", fontsize=9)
                        ax_rop.set_xlabel("Time (h)", fontsize=10)
                    else:
                        ax_rop.text(0.5, 0.5, "No Data (ROP)", ha='center', va='center')

                    ax_k = axes[i, 1]
                    if 'k' in pair:
                        col_k = pair['k']
                        df[col_k].plot(ax=ax_k, color='tab:blue')
                        ax_k.set_ylabel("Rate Constant (k)", fontsize=8, color='tab:blue')
                        clean_title = suffix.replace('Rxn_', 'R').replace('_', ' ')
                        if len(clean_title) > 35: clean_title = clean_title[:32] + "..."
                        ax_k.set_title(f"k: {clean_title}", fontsize=9)
                        ax_k.set_xlabel("Time (h)", fontsize=10)
                    else:
                        ax_k.text(0.5, 0.5, "No Data (k)", ha='center', va='center')
                        
                    ax_k.grid(True, linestyle='--', alpha=0.6)
                    ax_rop.grid(True, linestyle='--', alpha=0.6)
                    ax_k.tick_params(labelsize=8)
                    ax_rop.tick_params(labelsize=8)

                for j in range(len(current_suffixes), ROWS_PER_PAGE):
                    axes[j, 0].axis('off')
                    axes[j, 1].axis('off')
                
                fig.subplots_adjust(top=0.92, bottom=0.08, left=0.08, right=0.95, hspace=0.4, wspace=0.25)
                pdf.savefig(fig)
                plt.close(fig)

    def _save_generic_pdf(self, df, filename, title, ylabel, settings=None):
        if df.empty: return
        if 'time' in df.columns:
            df = df.set_index('time')
            df.index = df.index / 3600.0
        
        col_names = df.columns
        n_vars = len(col_names)
        
        ROWS = 4
        COLS = 2
        PLOTS_PER_PAGE = ROWS * COLS
        n_pages = math.ceil(n_vars / PLOTS_PER_PAGE)
        
        with PdfPages(filename) as pdf:
            for page in range(n_pages):
                start = page * PLOTS_PER_PAGE
                end = min((page + 1) * PLOTS_PER_PAGE, n_vars)
                current_cols = col_names[start:end]
                
                fig, axes = plt.subplots(ROWS, COLS, figsize=(8.27 * 1.5, 11.69 * 1.2), 
                                         sharex=False, squeeze=False)
                axes_flat = axes.flatten()
                fig.suptitle(f"{title} (Page {page+1}/{n_pages})", fontsize=16)
                
                for i, cname in enumerate(current_cols):
                    ax = axes_flat[i]
                    logy = settings.get('logy', False)
                    df[cname].plot(ax=ax, logy=logy)
                    title_text = cname
                    if len(title_text) > 40: title_text = title_text[:18] + "..." + title_text[-18:]
                    ax.set_title(title_text, fontsize=8)
                    ax.set_ylabel(ylabel, fontsize=8)
                    ax.set_xlabel("Time (h)", fontsize=8)
                    ax.tick_params(axis='both', which='major', labelsize=7)
                    ax.grid(True, linestyle='--', alpha=0.6)
                
                for j in range(len(current_cols), len(axes_flat)):
                    axes_flat[j].axis('off')
                
                fig.subplots_adjust(top=0.90, bottom=0.10, left=0.10, right=0.95, hspace=0.3, wspace=0.25)
                pdf.savefig(fig)
                plt.close(fig)
