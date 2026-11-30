"""
Command-Line Interface for the KPP to Cantera Converter.
"""
import sys
import argparse
import json
import traceback
import logging
import os
from pathlib import Path

# --- Rich UI Imports ---
from rich.console import Console
from rich.table import Table
from rich.panel import Panel
from rich.progress import Progress, SpinnerColumn, TextColumn, BarColumn, TaskProgressColumn
from rich.logging import RichHandler
from rich.text import Text

# Add the project root to the Python path
sys.path.append('.')

try:
    from kpp_cantera_converter.config import get_final_config, DEFAULT_CONFIG
    from kpp_cantera_converter.convert import convert
except ImportError as e:
    print("Error: Could not import the converter package.")
    print("Please ensure you are running this script from the project root directory.")
    print(f"Details: {e}")
    sys.exit(1)

# Initialize global console
console = Console()

class CustomHelpFormatter(argparse.RawDescriptionHelpFormatter):
    """Custom formatter to preserve description layout and avoid duplicate default messages."""
    pass

def setup_logging(debug_mode: bool):
    """Configures logging based on verbosity."""
    root_logger = logging.getLogger()
    for handler in root_logger.handlers[:]:
        root_logger.removeHandler(handler)
        if isinstance(handler, logging.StreamHandler):
            handler.close()

    if debug_mode:
        # File logging for debug
        file_handler = logging.FileHandler('rate_parsing.log', mode='w')
        file_handler.setLevel(logging.DEBUG)
        formatter = logging.Formatter('%(asctime)s - %(name)s - %(levelname)s - %(message)s', datefmt='%H:%M:%S')
        file_handler.setFormatter(formatter)
        root_logger.addHandler(file_handler)
        root_logger.setLevel(logging.DEBUG)
        console.print("[yellow]Debug mode enabled. Detailed logs will be written to rate_parsing.log[/yellow]")
    else:
        # Minimal logging for warnings/errors only
        root_logger.setLevel(logging.WARNING)
        # We can use RichHandler for warnings if desired, or keep it silent on stdout
        rich_handler = RichHandler(console=console, show_time=False, show_path=False)
        root_logger.addHandler(rich_handler)

def print_banner():
    banner_text = Text("KPP to Cantera Converter", style="bold magenta", justify="center")
    console.print(Panel(banner_text, border_style="blue", expand=False))

def print_config(config):
    table = Table(show_header=True, header_style="bold cyan", border_style="dim", expand=True)
    table.add_column("Category", style="magenta", width=15)
    table.add_column("Setting", style="dim", width=20)
    table.add_column("Value", style="bold")
    
    # Input/Output
    table.add_row("I/O", "Input File", str(config.get('kpp_input')))
    table.add_row("", "Output File", str(config.get('output')))
    table.add_row("", "Fortran File", str(config.get('fortran_file') or "[dim]None[/dim]"))
    table.add_row("", "Encoding", config.get('encoding'))
    table.add_section()

    # Options
    convert_units = config.get('convert_units')
    units_style = "green" if convert_units else "dim"
    table.add_row("Options", "Convert Units", f"[{units_style}]{convert_units}[/{units_style}]")
    parse_compositions = config.get('parse_compositions')
    comp_style = "green" if parse_compositions else "dim"
    table.add_row("", "Parse Compositions", f"[{comp_style}]{parse_compositions}[/{comp_style}]")
    engine = config.get('engine', 'cantera')
    engine_style = "green" if engine == 'cantera' else "yellow"
    table.add_row("", "Engine", f"[{engine_style}]{engine}[/{engine_style}]")
    table.add_section()

    # Debug / Intermediate Files
    def fmt_bool(val):
        # Handle 1/0 integers from config or True/False booleans
        is_true = bool(val)
        return "[green]Yes[/green]" if is_true else "[dim]No[/dim]"

    debug_mode = config.get('debug')
    table.add_row("Debug", "Debug Mode (Log)", f"[{'red' if debug_mode else 'dim'}]{debug_mode}[/]")
    table.add_row("", "Save Aggregated", fmt_bool(config.get('save_agg')))
    table.add_row("", "Save Parse Tree", fmt_bool(config.get('save_tree')))
    table.add_row("", "Save IR (JSON)", fmt_bool(config.get('save_ir')))
    
    console.print(table)
    console.print()

def main():
    """
    Parses command-line arguments and runs the conversion process with Rich UI.
    """
    description = (
        "Converts KPP chemical mechanism files to the Cantera YAML format.\n\n"
        "Configuration Priority:\n"
        "1. Command-line arguments (Highest)\n"
        "2. YAML configuration file (if provided via -c)\n"
        "3. Internal defaults (Lowest)"
    )
    
    parser = argparse.ArgumentParser(
        description=description,
        formatter_class=CustomHelpFormatter
    )
    
    # Global Config (Always at the top)
    parser.add_argument("-c", "--config", help="Path to a YAML configuration file.")
    
    # Group: Main Config
    io_group = parser.add_argument_group("Input/Output")
    io_group.add_argument("kpp_input", nargs="?", help="Path to the root KPP input file.")
    io_group.add_argument("-o", "--output", help="Path for the output Cantera YAML file.")
    io_group.add_argument("-f", "--fortran-file", help="Path to a Fortran file containing constants.")
    io_group.add_argument("--encoding", help=f"The encoding to use (default: {DEFAULT_CONFIG['encoding']}).")

    # Group: Conversion Options
    conv_group = parser.add_argument_group("Conversion Options")
    conv_group.add_argument("--convert-units", action="store_true", default=None,
                           help=f"Enable unit conversion (default: {DEFAULT_CONFIG['convert_units']}).")
    conv_group.add_argument("--no-convert-units", action="store_false", dest="convert_units",
                           help="Disable unit conversion.")
    conv_group.add_argument("--parse-compositions", action="store_true", default=None,
                           help=f"Parse species compositions from KPP #DEFVAR/#DEFFIX (default: {DEFAULT_CONFIG['parse_compositions']}).")
    conv_group.add_argument("--no-parse-compositions", action="store_false", dest="parse_compositions",
                           help="Skip species composition parsing (keeps empty compositions).")
    conv_group.add_argument("--no-species-thermo", action="store_false", dest="emit_species_thermo",
                           help="Omit per-species constant-cp thermo blocks from the output YAML (default: emit).")
    conv_group.add_argument("--engine", choices=["cantera", "chemmechsim"], default=None,
                           help=("Target-engine dialect for species-on-both-sides rows. "
                                 "cantera (default): convert TRUE catalysts (equal coefficients "
                                 "both sides) to three-body M rows; recycle rows keep the full "
                                 "equation in every mode. chemmechsim: no conversion at all — "
                                 "ChemMechSim parses species on both sides natively."))
    conv_group.add_argument("--dialect", choices=("auto", "wrf", "geoschem", "mcm"),
                            help="Input mechanism dialect (default: auto).")
    conv_group.add_argument("--keep-comments", action="store_true", default=False,
                           dest="keep_comments",
                           help=("Preserve KPP comment layers beyond the classic trailing "
                                 "metadata: leading // provenance lines and group banners "
                                 "({OXIDATION BY Br}, %%%% TROP CHEM %%%%) land in multi-line "
                                 "reaction note fields, and the file-header block is prepended "
                                 "to the YAML description. Default off — byte-identical to the "
                                 "flag-less pipeline."))

    # Group: Debugging & Intermediate Outputs
    debug_group = parser.add_argument_group("Debugging & Outputs")
    debug_group.add_argument("--debug", action="store_true", default=None, 
                            help=f"Enable verbose file logging (default: {DEFAULT_CONFIG['debug']}).")
    debug_group.add_argument("--no-debug", action="store_false", dest="debug", 
                            help="Disable verbose file logging.")
    
    # Helper to add bool pair
    def add_bool_arg(name, dest, help_text):
        default_val = DEFAULT_CONFIG[dest]
        debug_group.add_argument(f"--{name}", action="store_true", default=None, dest=dest, 
                                help=f"Enable {help_text} (default: {default_val}).")
        debug_group.add_argument(f"--no-{name}", action="store_false", dest=dest, 
                                help=f"Disable {help_text}.")

    add_bool_arg("save-agg", "save_agg", "saving aggregated KPP content")
    add_bool_arg("save-tree", "save_tree", "saving Lark parse tree")
    add_bool_arg("save-ir", "save_ir", "saving Intermediate Representation (JSON)")

    args = parser.parse_args()
    config = get_final_config(args)

    print_banner()

    # Check for required arguments
    if not config.get('kpp_input'):
        console.print("[bold red]Error:[/bold red] No input KPP file specified.")
        parser.print_help()
        sys.exit(1)

    # Determine output path
    output_path = config.get('output')
    if not output_path:
        input_stem = Path(config['kpp_input']).stem
        output_path = f"{input_stem}.yaml"
        config['output'] = output_path # Update config for display

    setup_logging(config.get('debug', False))
    print_config(config)

    input_path = config['kpp_input']
    encoding = config['encoding']
    fortran_path = config.get('fortran_file')

    try:
        def save_intermediate(stage, value):
            if not config.get(f"save_{stage}"):
                return
            if stage == "tree":
                value = value.pretty()
            elif stage == "ir":
                value = json.dumps(value, indent=2)
            suffix = {"agg": ".agg.kpp", "tree": ".tree.txt", "ir": ".ir.txt"}[stage]
            path = Path(output_path).with_suffix(suffix)
            path.write_text(value, encoding=encoding)
            console.print(f"  [dim]Saved {stage} to {path}[/dim]")

        with Progress(
            SpinnerColumn(),
            TextColumn("[progress.description]{task.description}"),
            BarColumn(),
            TaskProgressColumn(),
            console=console,
        ) as progress:
            task_id = progress.add_task("Processing equations...", total=100)

            def update_progress(current, total, description):
                progress.update(task_id, total=total, completed=current, description=description)

            yaml_string, cantera_dict, unrecognized = convert(
                input_path, fortran_path=fortran_path, encoding=encoding,
                engine=config["engine"], dialect=config["dialect"],
                parse_compositions=config.get("parse_compositions", False),
                emit_species_thermo=config.get("emit_species_thermo", True),
                keep_comments=config.get("keep_comments", False),
                progress_callback=update_progress, save_intermediate=save_intermediate,
            )

        Path(output_path).write_text(yaml_string, encoding=encoding)
        console.print(f"[green]✔[/green] Output written to [bold blue]{output_path}[/bold blue]")

        # --- Summary ---
        num_species = len(cantera_dict['species'])
        num_reactions = len(cantera_dict['reactions'])
        num_unrecognized = len(unrecognized)
        num_het = sum(
            1 for r in cantera_dict['reactions']
            if isinstance(r.get('rate-constant'), dict)
            and 'function_name' in r['rate-constant']
        )
        num_gas = num_reactions - num_het - num_unrecognized

        console.print()
        summary_lines = (
            f"[bold]Conversion Complete![/bold]\n\n"
            f"Species: {num_species}\n"
            f"Gas-phase reactions: {num_gas}\n"
            f"Heterogeneous/aqueous: {num_het}\n"
            f"Unrecognized/Complex: {num_unrecognized}\n"
            f"[dim]Total reactions: {num_reactions}[/dim]"
        )
        console.print(Panel(summary_lines, title="Summary", border_style="green"))
        
        if num_unrecognized > 0:
            console.print("[yellow]Warning: Some reactions were not fully recognized. See logs or output comments.[/yellow]")
            if config.get('debug'):
                for r in unrecognized:
                    console.print(f"  - {r['label']}: {r['equation']}")

    except Exception:
        console.print("\n[bold red]--- An error occurred during conversion ---[/bold red]")
        traceback.print_exc()
        sys.exit(1)

if __name__ == "__main__":
    main()
