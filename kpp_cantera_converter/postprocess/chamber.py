#!/usr/bin/env python3
"""
YAML post-processor: convert zenith-angle-photolysis reactions to
external-input-photolysis for chamber simulations.

Usage:
    python -m kpp_cantera_converter.chamber_postprocess \
        input.yaml output.yaml

For chamber experiments with artificial UV lamps, zenith-angle photolysis
(MCM outdoor formula) is physically meaningless. This script replaces those
reactions with a clean external-input type that reads J-values directly from
ENV_STATE.

Primary species photolysis (e.g., NO2, H2O2, O3) are converted to
external-input-photolysis with j-name extracted from YAML comments.
Non-primary intermediate photolysis is disabled (A=0 Arrhenius placeholder).

Implementation note: This script uses text-level line replacement rather than
structured YAML editing (ruamel.yaml) to preserve all original comments.
ruamel.yaml's round-trip mode drops end-of-block comments when keys are
deleted, which causes hundreds of numbered reaction comments to be lost.
"""

import re
import argparse
from pathlib import Path


# Regex to extract J-name from YAML comment lines like:
#   # Original Rate Expression: J(J_O3_O1D)
#   # Original Rate Expression: J(J_NO2)
_J_NAME_RE = re.compile(r'J\(J_([A-Za-z0-9_]+)\)')


def _extract_j_name_from_comments(comments: list[str]) -> str | None:
    """Extract J-name (e.g., 'J_O3_O1D') from a list of comment lines."""
    for line in comments:
        m = _J_NAME_RE.search(line)
        if m:
            return f"J_{m.group(1)}"
    return None


def _build_equation_to_jname_map(yaml_text: str) -> dict[str, str]:
    """
    Scan raw YAML text to build equation -> j_name mapping.

    Algorithm: walk line by line, accumulating comment lines.
    When we hit '- equation:', capture the equation.
    When we hit 'type: zenith-angle-photolysis', extract j_name from
    accumulated comments and record the mapping.
    """
    equation_to_jname: dict[str, str] = {}
    current_comments: list[str] = []
    last_equation: str | None = None

    for line in yaml_text.split('\n'):
        stripped = line.strip()
        if stripped.startswith('#'):
            current_comments.append(stripped)
        elif stripped.startswith('- equation:'):
            # e.g. "  - equation: O3 => O1D"
            last_equation = stripped.split('- equation:')[1].strip().strip("'\"")
        elif 'type: zenith-angle-photolysis' in stripped:
            if last_equation:
                j_name = _extract_j_name_from_comments(current_comments)
                if j_name:
                    equation_to_jname[last_equation] = j_name
            current_comments = []
            last_equation = None
        elif stripped and not stripped.startswith('#') and not stripped.startswith('-'):
            # Reset on new top-level keys (reactions:, phases:, etc.)
            if any(stripped.startswith(k) for k in ('reactions:', 'phases:', 'species:')):
                current_comments = []
                last_equation = None

    return equation_to_jname


def postprocess_for_chamber(
    input_yaml: str | Path,
    output_yaml: str | Path,
) -> dict[str, list[int]]:
    """
    Convert a standard MCM YAML to chamber-compatible YAML.

    All zenith-angle-photolysis reactions are converted to
    external-input-photolysis. The j-name is extracted from YAML comments.
    Reactions whose j-name has no obs_data mapping will receive J=0
    at simulation time (via ENV_STATE default).

    Uses text-level line replacement to preserve all comments.

    Args:
        input_yaml: Path to input YAML with zenith-angle-photolysis.
        output_yaml: Path to write converted YAML.

    Returns:
        Dict mapping j_name -> list of reaction indices in the output.
    """
    input_path = Path(input_yaml)
    output_path = Path(output_yaml)

    if not input_path.exists():
        raise FileNotFoundError(f"Input YAML not found: {input_path}")

    # Read raw text for comment parsing and line-level editing
    raw_text = input_path.read_text(encoding='utf-8')
    equation_to_jname = _build_equation_to_jname_map(raw_text)

    lines = raw_text.split('\n')
    result: list[str] = []

    jname_to_indices: dict[str, list[int]] = {}
    converted_count = 0
    skipped_count = 0
    reaction_index = 0  # Tracks position in the reactions list

    i = 0
    while i < len(lines):
        line = lines[i]
        stripped = line.lstrip()

        # Detect start of a reaction block: line starts with "- equation:"
        if stripped.startswith('- equation:'):
            # Calculate indentation of the "- equation:" line
            indent = len(line) - len(line.lstrip())
            equation = stripped.split('- equation:')[1].strip().strip("'\"")

            # Collect all lines belonging to this reaction block.
            # A reaction block ends when we encounter a non-empty line
            # whose indentation is <= the "- equation:" indentation.
            rxn_lines = [line]
            i += 1
            while i < len(lines):
                next_line = lines[i]
                next_stripped = next_line.lstrip()
                next_indent = len(next_line) - len(next_line.lstrip())

                # Non-empty line with indentation <= reaction start means block ended
                if next_stripped and next_indent <= indent:
                    break

                rxn_lines.append(next_line)
                i += 1

            # Check if this is a zenith-angle-photolysis reaction
            is_zenith = any('type: zenith-angle-photolysis' in l for l in rxn_lines)

            if is_zenith:
                j_name = equation_to_jname.get(equation)
                if j_name is None:
                    # No J-name found in comments — cannot convert meaningfully
                    print(f"[chamber_postprocess] Warning: no J-name found for: {equation}")
                    skipped_count += 1
                    result.extend(rxn_lines)
                    reaction_index += 1
                    continue

                # Transform the reaction block:
                # 1. Remove l:, m:, n: lines
                # 2. Replace type: zenith-angle-photolysis with type: external-input-photolysis
                # 3. Append j-name line right after the type line
                new_lines: list[str] = []
                for rl in rxn_lines:
                    rl_stripped = rl.strip()
                    # Skip l, m, n parameter lines
                    if rl_stripped.startswith('l:') or rl_stripped.startswith('m:') or rl_stripped.startswith('n:'):
                        continue
                    # Replace type and append j-name on the same indentation level
                    if 'type: zenith-angle-photolysis' in rl:
                        rl = rl.replace('type: zenith-angle-photolysis', 'type: external-input-photolysis')
                        new_lines.append(rl)
                        base_indent = ' ' * (len(rl) - len(rl.lstrip()))
                        new_lines.append(f'{base_indent}j-name: {j_name}')
                    else:
                        new_lines.append(rl)

                result.extend(new_lines)
                jname_to_indices.setdefault(j_name, []).append(reaction_index)
                converted_count += 1
                reaction_index += 1
                continue

            # Not a target reaction — output unchanged
            result.extend(rxn_lines)
            reaction_index += 1
        else:
            result.append(line)
            i += 1

    # Write output
    output_path.parent.mkdir(parents=True, exist_ok=True)
    output_path.write_text('\n'.join(result), encoding='utf-8')

    total = converted_count + skipped_count
    print(f"[chamber_postprocess] Processed {total} zenith-angle-photolysis reactions:")
    print(f"  Converted to external-input-photolysis: {converted_count}")
    if skipped_count:
        print(f"  Skipped (no J-name in comments): {skipped_count}")
    print(f"Output written to: {output_path}")

    return jname_to_indices


def main():
    parser = argparse.ArgumentParser(
        description="Convert zenith-angle-photolysis YAML to chamber-compatible YAML"
    )
    parser.add_argument("input", help="Input YAML file")
    parser.add_argument("output", help="Output YAML file")
    args = parser.parse_args()

    postprocess_for_chamber(args.input, args.output)


if __name__ == "__main__":
    main()
