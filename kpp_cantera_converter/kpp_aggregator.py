# kpp_aggregator.py
import os
import re
import warnings
from typing import Dict, Set, Tuple

from .wrf_preprocess import wrf_fix_includes


def _strip_file_header(content: str) -> str:
    """
    Strip a file-level header block that starts with '{' at the beginning
    of the file.

    GEOS-Chem .eqn files start with a header like::

        { fullchem.eqn

        DESCRIPTION
        ...
        (free-text documentation)

        #DEFVAR

    The opening ``{ filename`` line and any subsequent free-text before
    the first KPP directive (a line starting with ``#``) are stripped.

    Files that do *not* start with ``{`` are returned unchanged.
    """
    if not content.lstrip().startswith('{'):
        return content

    # Find the first line that starts with '#' (a KPP directive)
    for line in content.splitlines(True):
        if line.lstrip().startswith('#'):
            # Return everything from this line onward
            return content[content.index(line):]

    # No directive found — return empty
    return ''

def aggregate_kpp_files(root_path: str, encoding: str = 'utf-8') -> Tuple[str, Dict[str, str], Dict[str, str]]:
    """
    Recursively reads KPP project files, processing #MODEL and #INCLUDE directives,
    and aggregates them into a single string.  Also extracts inline comments for
    species and reactions from the aggregated text.

    :param root_path: Path to the root project file (usually a .kpp file).
    :param encoding: Encoding used for reading files.
    :return: A tuple of ``(aggregated_text, species_comments, reaction_comments)``
        where *species_comments* maps species names to their description strings
        and *reaction_comments* maps normalised equation strings to metadata.
    """
    processed_files: Set[str] = set()

    def _process_file(file_path: str) -> str:
        """Helper function for recursively processing a single file."""
        abs_path = os.path.abspath(file_path)

        # Avoid processing the same file multiple times (cyclic dependency prevention)
        if abs_path in processed_files:
            return ""

        if not os.path.exists(abs_path):
            warnings.warn(f"File referenced by directive not found: {abs_path}", UserWarning)
            return ""

        processed_files.add(abs_path)
        content_parts = []
        base_dir = os.path.dirname(abs_path)

        print(f"  -> Reading: {file_path}")
        with open(abs_path, 'r', encoding=encoding) as f:
            raw_content = f.read()

        # Strip file-level header block (e.g., GEOS-Chem .eqn files starting with '{ filename')
        raw_content = _strip_file_header(raw_content)

        # WRF dialect accommodation (no-op otherwise): cbm4 spells its element
        # include `#include atoms` while shipping only `atoms_red`. The alias
        # must run before #INCLUDE expansion (existence-gated, wrf_preprocess).
        raw_content = wrf_fix_includes(raw_content, base_dir)

        for line in raw_content.splitlines(True):
            # Regex to match #INCLUDE and #MODEL directives (case-insensitive).
            # WRF mechanisms spell includes with a leading './' — strip it here
            # (the [\w.\-]+ capture cannot hold '/').
            include_match = re.match(r'^\s*#INCLUDE\s+(?:\./)?([\w.\-]+)', line, re.IGNORECASE)
            model_match = re.match(r'^\s*#MODEL\s+(?:\./)?([\w.\-]+)', line, re.IGNORECASE)
            # Skip #AUTOREDUCE lines (GEOS-Chem specific)
            autoreduce_match = re.match(r'^\s*#AUTOREDUCE', line, re.IGNORECASE)

            if include_match:
                included_filename = include_match.group(1)
                # Try to find the included file in the current directory
                included_filepath = os.path.join(base_dir, included_filename)
                if not os.path.exists(included_filepath):
                    # Try adding .kpp extension
                    if os.path.exists(included_filepath + '.kpp'):
                        included_filepath += '.kpp'
                    # Try searching in the 'input/' directory (assuming it's at the project root)
                    elif os.path.exists(os.path.join('input', included_filename)):
                        included_filepath = os.path.join('input', included_filename)
                    elif os.path.exists(os.path.join('input', included_filename + '.kpp')):
                        included_filepath = os.path.join('input', included_filename + '.kpp')

                # Gracefully handle missing included files (e.g., atoms.kpp in GEOS-Chem)
                if not os.path.exists(included_filepath) or os.path.isdir(included_filepath):
                    warnings.warn(
                        f"Included file not found, skipping: {included_filename} "
                        f"(searched: {included_filepath})",
                        UserWarning
                    )
                else:
                    content_parts.append(_process_file(included_filepath))
            elif autoreduce_match:
                # Skip #AUTOREDUCE lines (GEOS-Chem specific, not needed for conversion)
                pass
            elif model_match:
                model_name = model_match.group(1)
                print(f"    -> Detected #MODEL '{model_name}', including its .def file.")
                # A #MODEL directive usually implies the inclusion of a corresponding .def file
                model_def_path = os.path.join(base_dir, f'{model_name}.def')
                content_parts.append(_process_file(model_def_path))
            else:
                content_parts.append(line)

        return "".join(content_parts)

    from .parsers.comment_extractor import extract_comments_from_kpp

    kpp_content = _process_file(root_path)
    species_comments, reaction_comments = extract_comments_from_kpp(kpp_content)
    return kpp_content, species_comments, reaction_comments
