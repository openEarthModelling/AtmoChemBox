"""
KPP to Cantera Converter Package
"""
from pathlib import Path
from lark import Lark

# Import the new simplified transformer and writer
from .transformer import KPPtoCanteraDictTransformer
from .kpp_aggregator import aggregate_kpp_files
from .writer import CanteraYamlWriter

__all__ = ['convert_kpp_to_cantera']

def convert_kpp_to_cantera(
    kpp_input_path: str,
    yaml_output_path: str,
    encoding: str = 'utf-8',
    save_agg: bool = False,
    save_tree: bool = False,
    save_ir: bool = False,
    convert_units: bool = False,
    fortran_file: str = None,
    keep_comments: bool = False
) -> None:
    """
    Converts a KPP chemical mechanism file to the Cantera YAML format.

    :param kpp_input_path: Path to the main KPP input file (e.g., .kpp).
    :param yaml_output_path: Path where the output YAML file will be saved.
    :param encoding: File encoding (default: 'utf-8').
    :param save_agg: If True, saves the aggregated KPP content to a file.
    :param save_tree: If True, saves the parsed syntax tree to a file.
    :param save_ir: If True, saves the intermediate representation (dictionary) to a JSON file.
    :param convert_units: Deprecated. Units are now handled via configuration.
    :param fortran_file: Optional path to a Fortran file containing constant definitions.
    :param keep_comments: If True, preserve leading // provenance lines and
        group banners in multi-line reaction `note` fields and prepend the
        file-header block to the YAML description. Flag-off keeps the classic
        trailing-comment-only behavior byte-for-byte.
    """
    # --- Step 1: Aggregate KPP files ---
    print("Step 1: Aggregating KPP files...")
    try:
        kpp_content, species_comments, reaction_comments = aggregate_kpp_files(kpp_input_path, encoding=encoding)
    except FileNotFoundError:
        print(f"Error: Input file not found at {kpp_input_path}")
        raise

    source_comment = None
    if keep_comments:
        from pathlib import Path as _Path
        from .parsers.comment_extractor import (
            extract_header_comment, extract_leading_comments, merge_reaction_comments,
        )
        # The aggregator strips the { filename ... } header block during
        # aggregation, so the header is read from the raw root file.
        source_comment = extract_header_comment(
            _Path(kpp_input_path).read_text(encoding=encoding))
        leading_species, leading_reactions = extract_leading_comments(kpp_content)
        # Leading species values already fold banner + trailing text; they win.
        species_comments = {**species_comments, **leading_species}
        reaction_comments = merge_reaction_comments(reaction_comments, leading_reactions)

    output_base = Path(yaml_output_path).with_suffix('')
    if save_agg:
        agg_path = output_base.with_suffix('.agg.kpp')
        print(f"   -> Saving aggregated content to {agg_path}...")
        with open(agg_path, 'w', encoding=encoding) as f:
            f.write(kpp_content)

    # --- Step 2: Parse aggregated content ---
    print("Step 2: Parsing aggregated content...")
    grammar_path = Path(__file__).parent / 'KPP.lark'
    with open(grammar_path, 'r', encoding='utf-8') as f:
        kpp_parser = Lark(f.read(), parser='lalr', start='program')
    parse_tree = kpp_parser.parse(kpp_content)

    if save_tree:
        tree_path = output_base.with_suffix('.tree.txt')
        print(f"   -> Saving parse tree to {tree_path}...")
        with open(tree_path, 'w', encoding=encoding) as f:
            f.write(parse_tree.pretty())

    # --- Step 3: Transform parse tree to simple dictionary ---
    print("Step 3: Transforming parse tree to dictionary...")
    
    # Initialize the transformer.
    # root_dir='.' assumes the script is run from the project root, which is relevant
    # for locating default configuration files if fortran_file is not provided.
    transformer = KPPtoCanteraDictTransformer(root_dir='.', fortran_path=fortran_file)
    cantera_dict = transformer.process(parse_tree, species_comments=species_comments, reaction_comments=reaction_comments)

    if save_ir:
        ir_path = output_base.with_suffix('.ir.txt')
        print(f"   -> Saving intermediate dictionary to {ir_path}...")
        with open(ir_path, 'w', encoding=encoding) as f:
            import json
            f.write(json.dumps(cantera_dict, indent=2))

    # --- Step 4: Write dictionary to Cantera YAML format ---
    print("Step 4: Generating Cantera YAML string...")
    yaml_writer = CanteraYamlWriter(
        source_comment=source_comment, comments_to_note=keep_comments
    )
    # We pass explicit units configuration (currently hardcoded as per user request for now)
    # The user said "uniformly do not convert"
    # The convert_units flag is ignored here.
    
    # We will pass the standard KPP units.
    # Ideally this comes from config, but for now we default to what was requested.
    units_config = {
        'length': 'cm', 
        'time': 's', 
        'quantity': 'molec', 
        'activation-energy': 'K'
    }
    
    yaml_string = yaml_writer.to_yaml(cantera_dict, units=units_config)

    # --- Step 5: Save to output file ---
    print(f"Step 5: Saving output to {yaml_output_path}...")
    with open(yaml_output_path, 'w', encoding=encoding) as f:
        f.write(yaml_string)

    print("\nConversion successful.")
    
    if transformer.unrecognized_reactions:
        print(f"\n--- Unrecognized / Complex Reactions ({len(transformer.unrecognized_reactions)}) ---")
        print("These reactions have been set to Arrhenius(A=0) with a note containing the original expression.")
        for r in transformer.unrecognized_reactions:
             print(f"Reaction {r['label']}: {r['equation']}")
             print(f"  Note: {r.get('note', '')}")
