# kpp_aggregator.py
import os
import re
import warnings
from typing import Set

def aggregate_kpp_files(root_path: str, encoding: str = 'utf-8') -> str:
    """
    Recursively reads KPP project files, processing #MODEL and #INCLUDE directives,
    and aggregates them into a single string.

    :param root_path: Path to the root project file (usually a .kpp file).
    :param encoding: Encoding used for reading files.
    :return: A single string containing the content of all files.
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
            for line in f:
                # Regex to match #INCLUDE and #MODEL directives (case-insensitive)
                include_match = re.match(r'^\s*#INCLUDE\s+([\w.\-]+)', line, re.IGNORECASE)
                model_match = re.match(r'^\s*#MODEL\s+([\w.\-]+)', line, re.IGNORECASE)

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
                        
                    content_parts.append(_process_file(included_filepath))
                elif model_match:
                    model_name = model_match.group(1)
                    print(f"    -> Detected #MODEL '{model_name}', including its .def file.")
                    # A #MODEL directive usually implies the inclusion of a corresponding .def file
                    model_def_path = os.path.join(base_dir, f'{model_name}.def')
                    content_parts.append(_process_file(model_def_path))
                else:
                    content_parts.append(line)
                    
        return "".join(content_parts)

    return _process_file(root_path)
