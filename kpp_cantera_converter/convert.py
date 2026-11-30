"""Convert a KPP mechanism to YAML for either the CLI or a freeze driver."""
from pathlib import Path

from lark import Lark

from .context import ConversionContext
from .kpp_aggregator import aggregate_kpp_files
from .parsers.comment_extractor import (
    extract_header_comment, extract_leading_comments, merge_reaction_comments,
)
from .transformer import KPPtoCanteraDictTransformer
from .writer import CanteraYamlWriter
from .wrf_preprocess import is_wrf_input, wrf_preprocess


def convert(source, *, fortran_path=None, root_dir=".", encoding="utf-8",
            engine="cantera", dialect="auto", parse_compositions=False,
            emit_species_thermo=True, keep_comments=False,
            progress_callback=None, save_intermediate=None):
    """Return the YAML, internal representation and unrecognized reaction rows."""
    if dialect not in ("auto", "wrf", "geoschem", "mcm"):
        raise ValueError(f"Unknown input dialect: {dialect}")
    content, species_comments, reaction_comments = aggregate_kpp_files(
        source, encoding=encoding,
    )
    source_comment = None
    if keep_comments:
        source_comment = extract_header_comment(Path(source).read_text(encoding=encoding))
        leading_species, leading_reactions = extract_leading_comments(content)
        species_comments.update(leading_species)
        reaction_comments = merge_reaction_comments(reaction_comments, leading_reactions)

    marked_wrf = is_wrf_input(content)
    if marked_wrf and dialect in ("geoschem", "mcm"):
        raise ValueError(f"WRF markers conflict with explicit dialect {dialect}")
    wrf_input = dialect == "wrf" or (dialect == "auto" and marked_wrf)
    if wrf_input:
        content = wrf_preprocess(content, force=True)
    context = ConversionContext(engine=engine, wrf_input=wrf_input, dialect=dialect)

    if save_intermediate is not None:
        save_intermediate("agg", content)
    grammar = Path(__file__).with_name("KPP.lark").read_text(encoding="utf-8")
    tree = Lark(grammar, parser="lalr", start="program").parse(content)
    if save_intermediate is not None:
        save_intermediate("tree", tree)
    transformer = KPPtoCanteraDictTransformer(
        root_dir=root_dir, fortran_path=fortran_path,
        parse_compositions=parse_compositions, context=context,
    )
    data = transformer.process(
        tree, progress_callback=progress_callback, species_comments=species_comments,
        reaction_comments=reaction_comments,
    )
    if save_intermediate is not None:
        save_intermediate("ir", data)
    writer = CanteraYamlWriter(
        emit_species_thermo=emit_species_thermo, convert_catalysts=context.convert_catalysts,
        source_comment=source_comment, comments_to_note=keep_comments,
    )
    units = {"length": "cm", "time": "s", "quantity": "molec", "activation-energy": "K"}
    return writer.to_yaml(data, units=units), data, transformer.unrecognized_reactions
