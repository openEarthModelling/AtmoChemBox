"""
Command-Line Interface for the KPP to Cantera Converter.
"""
import sys
import argparse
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
    # Import core components individually for fine-grained control in CLI
    from kpp_cantera_converter.config import get_final_config, DEFAULT_CONFIG
    from kpp_cantera_converter.kpp_aggregator import aggregate_kpp_files
    from kpp_cantera_converter.transformer import KPPtoCanteraDictTransformer
    from kpp_cantera_converter.writer import CanteraYamlWriter
    from lark import Lark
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
        # --- Step 1: Aggregation ---
        with console.status("[bold green]Aggregating KPP files...", spinner="dots"):
            kpp_content, species_comments, reaction_comments = aggregate_kpp_files(input_path, encoding=encoding)
        console.print(f"[green]✔[/green] Aggregated KPP files")

        # --keep-comments: additive layers (header block, leading //
        # provenance, group banners) merged in only when the flag is set —
        # flag-off hands the transformer exactly the classic dicts.
        source_comment = None
        if config.get('keep_comments'):
            from kpp_cantera_converter.parsers.comment_extractor import (
                extract_header_comment, extract_leading_comments, merge_reaction_comments,
            )
            # The aggregator strips the { filename ... } header block during
            # aggregation, so the header is read from the raw root file.
            source_comment = extract_header_comment(
                Path(input_path).read_text(encoding=encoding))
            leading_species, leading_reactions = extract_leading_comments(kpp_content)
            species_comments = {**species_comments, **leading_species}
            reaction_comments = merge_reaction_comments(reaction_comments, leading_reactions)

        # --- Step 1b: WRF-Chem dialect preprocessing (no-op for GEOS-Chem/MCM) ---
        from kpp_cantera_converter import wrf_preprocess as wp
        kpp_content = wp.wrf_preprocess(kpp_content)

        # Dialect context: built once here, handed to the transformer and
        # writer explicitly (no mid-pipeline global discovery). The flag must
        # be read through the module AFTER the call — `from ... import
        # _wrf_active` would bind the pre-call False (the preprocess pass is
        # what sets it).
        from kpp_cantera_converter.context import ConversionContext
        context = ConversionContext(
            engine=config.get('engine', 'cantera'),
            wrf_input=wp._wrf_active,
        )

        if config.get('save_agg'):
            agg_path = Path(output_path).with_suffix('.agg.kpp')
            with open(agg_path, 'w', encoding=encoding) as f:
                f.write(kpp_content)
            console.print(f"  [dim]Saved aggregation to {agg_path}[/dim]")

        # --- Step 2: Parsing ---
        with console.status("[bold green]Parsing syntax tree (this may take a moment)...", spinner="dots"):
            grammar_path = Path(__file__).parent / 'kpp_cantera_converter' / 'KPP.lark'
            with open(grammar_path, 'r', encoding='utf-8') as f:
                kpp_parser = Lark(f.read(), parser='lalr', start='program')
            parse_tree = kpp_parser.parse(kpp_content)
        console.print(f"[green]✔[/green] Parsed syntax tree")

        if config.get('save_tree'):
            tree_path = Path(output_path).with_suffix('.tree.txt')
            with open(tree_path, 'w', encoding=encoding) as f:
                f.write(parse_tree.pretty())
            console.print(f"  [dim]Saved parse tree to {tree_path}[/dim]")

        # --- Step 3: Transformation (with Progress Bar) ---
        console.print("[bold]Analyzing reactions...[/bold]")
        transformer = KPPtoCanteraDictTransformer(
            root_dir='.', fortran_path=fortran_path,
            parse_compositions=config.get('parse_compositions', False),
            context=context,
        )
        
        # We need to hook into the transformer's process method
        # The transformer logic is complex, so we passed a callback mechanism.
        
        with Progress(
            SpinnerColumn(),
            TextColumn("[progress.description]{task.description}"),
            BarColumn(),
            TaskProgressColumn(),
            console=console
        ) as progress:
            task_id = progress.add_task("Processing equations...", total=100) # Total unknown initially until callback updates it
            
            def update_progress(current, total, description):
                progress.update(task_id, total=total, completed=current, description=description)
            
            cantera_dict = transformer.process(parse_tree, progress_callback=update_progress, species_comments=species_comments, reaction_comments=reaction_comments)
            
        console.print(f"[green]✔[/green] Transformed to internal representation")
        
        if config.get('save_ir'):
            ir_path = Path(output_path).with_suffix('.ir.txt')
            with open(ir_path, 'w', encoding=encoding) as f:
                import json
                f.write(json.dumps(cantera_dict, indent=2))
            console.print(f"  [dim]Saved IR to {ir_path}[/dim]")

        # --- Step 4: Writing YAML ---
        with console.status("[bold green]Generating Cantera YAML...", spinner="dots"):
            yaml_writer = CanteraYamlWriter(
                emit_species_thermo=config.get('emit_species_thermo', True),
                convert_catalysts=context.convert_catalysts,
                source_comment=source_comment,
                comments_to_note=config.get('keep_comments', False),
            )
            units_config = {'length': 'cm', 'time': 's', 'quantity': 'molec', 'activation-energy': 'K'}
            yaml_string = yaml_writer.to_yaml(cantera_dict, units=units_config)
            
            with open(output_path, 'w', encoding=encoding) as f:
                f.write(yaml_string)
        
        console.print(f"[green]✔[/green] Output written to [bold blue]{output_path}[/bold blue]")

        # --- Summary ---
        num_species = len(cantera_dict['species'])
        num_reactions = len(cantera_dict['reactions'])
        num_unrecognized = len(transformer.unrecognized_reactions)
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
                for r in transformer.unrecognized_reactions:
                    console.print(f"  - {r['label']}: {r['equation']}")

    except Exception:
        console.print("\n[bold red]--- An error occurred during conversion ---[/bold red]")
        traceback.print_exc()
        sys.exit(1)

if __name__ == "__main__":
    main()
