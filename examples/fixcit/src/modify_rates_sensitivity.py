#!/usr/bin/env python3
"""
Modify rate constants for HO₂ budget sensitivity studies.

Two types of modifications:
  1. Scale k(RO₂+HO₂) A-factor for all isoprene RO₂ → ISOPOOH reactions
  2. Scale k(HO₂NO₂ decomposition) A-factor to free up more HO₂

Usage:
    python modify_rates_sensitivity.py <input.yaml> <output.yaml> --ho2-scale <factor> [--ho2no2-scale <factor>]

Examples:
    # Only scale RO2+HO2
    python modify_rates_sensitivity.py base.yaml out.yaml --ho2-scale 3.0

    # Only scale HO2NO2 decomposition
    python modify_rates_sensitivity.py base.yaml out.yaml --ho2no2-scale 3.0

    # Both
    python modify_rates_sensitivity.py base.yaml out.yaml --ho2-scale 3.0 --ho2no2-scale 3.0
"""

import argparse
import re
from pathlib import Path

# === Target reactions ===

# Group 1: RO₂ + HO₂ → ISOPOOH (7 reactions, all A = 2.0545e-13, Ea = -1300.0)
RO2_HO2_EQUATIONS = [
    "HO2 + ISOPAO2 => ISOPAOOH",
    "HO2 + ISOPBO2 => ISOPBOOH",
    "HO2 + ISOPCO2 => ISOPCOOH",
    "HO2 + ISOPDO2 => ISOPDOOH",
    "HO2 + NISOPO2 => NISOPOOH",
    "CISOPAO2 + HO2 => ISOPAOOH",
    "CISOPCO2 + HO2 => ISOPCOOH",
    "HO2 + ISOP34O2 => ISOP34OOH",
]

# Group 2: HO₂NO₂ decomposition (1 reaction)
# HO2NO2 (+M) => HO2 + NO2 (+M)
# Both low-P and high-P A-factors need scaling
HO2NO2_DECOMP_EQUATION = "HO2NO2 (+M) => HO2 + NO2 (+M)"


def normalize_eq(eq_str):
    """Normalize equation string for comparison."""
    return ' '.join(eq_str.split())


def modify_yaml(input_path: str, output_path: str, ho2_scale: float = 1.0,
                ho2no2_scale: float = 1.0):
    """Read YAML, scale rate constants, write output."""
    text = Path(input_path).read_text(encoding='utf-8')
    lines = text.split('\n')

    result_lines = []
    modified_ho2 = 0
    modified_ho2no2 = 0
    i = 0

    while i < len(lines):
        line = lines[i]
        stripped = line.strip()

        # Detect reaction block start
        if stripped.startswith('- equation:'):
            eq_text = stripped.split('- equation:')[1].strip().strip("'\"")
            eq_normalized = normalize_eq(eq_text)

            # Check if this is a target reaction
            is_ro2_ho2 = any(normalize_eq(t) == eq_normalized for t in RO2_HO2_EQUATIONS)
            is_ho2no2_decomp = normalize_eq(HO2NO2_DECOMP_EQUATION) == eq_normalized

            if is_ro2_ho2 or is_ho2no2_decomp:
                # Collect the entire reaction block
                indent = len(line) - len(line.lstrip())
                block_lines = [line]
                i += 1
                while i < len(lines):
                    next_line = lines[i]
                    next_stripped = next_line.lstrip()
                    next_indent = len(next_line) - len(next_line.lstrip())
                    if next_stripped and next_indent <= indent:
                        break
                    block_lines.append(next_line)
                    i += 1

                # Modify A-factors in the block
                new_block = []
                for bl in block_lines:
                    bl_stripped = bl.strip()

                    if is_ro2_ho2 and ho2_scale != 1.0:
                        # Scale the single A-factor in arrhenius rate-constant
                        if re.match(r'^A:\s', bl_stripped):
                            match = re.match(r'^A:\s+([\d.eE+\-]+)', bl_stripped)
                            if match:
                                old_a = float(match.group(1))
                                new_a = old_a * ho2_scale
                                bl = re.sub(
                                    r'^(\s*A:\s+)[\d.eE+\-]+',
                                    f'\\g<1>{new_a:.4e}',
                                    bl
                                )
                                print(f"  {eq_normalized}: A = {old_a:.3e} -> {new_a:.3e} "
                                      f"(×{ho2_scale})")
                                modified_ho2 += 1

                    elif is_ho2no2_decomp and ho2no2_scale != 1.0:
                        # Scale BOTH low-P and high-P A-factors
                        # falloff format: low-P-rate-constant: {A: 4.1e-05, b: 0.0, Ea: 10650.0}
                        if 'A:' in bl_stripped and ('low-P-rate-constant' in bl_stripped
                                                     or 'high-P-rate-constant' in bl_stripped):
                            match = re.search(r'A:\s*([\d.eE+\-]+)', bl_stripped)
                            if match:
                                old_a = float(match.group(1))
                                new_a = old_a * ho2no2_scale
                                which = "low-P" if "low-P" in bl_stripped else "high-P"
                                bl = re.sub(
                                    r'(A:\s*)[\d.eE+\-]+',
                                    f'\\g<1>{new_a:.4e}',
                                    bl
                                )
                                print(f"  HO2NO2 decomp {which}: A = {old_a:.3e} -> "
                                      f"{new_a:.3e} (×{ho2no2_scale})")
                                modified_ho2no2 += 1

                    new_block.append(bl)

                result_lines.extend(new_block)
                continue
            else:
                result_lines.append(line)
                i += 1
        else:
            result_lines.append(line)
            i += 1

    # Write output
    Path(output_path).parent.mkdir(parents=True, exist_ok=True)
    Path(output_path).write_text('\n'.join(result_lines), encoding='utf-8')
    print(f"\nModified: {modified_ho2} RO₂+HO₂ reactions, "
          f"{modified_ho2no2} HO₂NO₂ decomp A-factors")
    print(f"Output: {output_path}")


def main():
    parser = argparse.ArgumentParser(
        description="Scale k(RO₂+HO₂) and/or k(HO₂NO₂ decomposition) in MCM YAML")
    parser.add_argument("input", help="Input YAML mechanism file")
    parser.add_argument("output", help="Output YAML mechanism file")
    parser.add_argument("--ho2-scale", type=float, default=1.0,
                        help="Scale factor for k(RO₂+HO₂) A-factor (default: 1.0)")
    parser.add_argument("--ho2no2-scale", type=float, default=1.0,
                        help="Scale factor for k(HO₂NO₂ decomp) A-factors (default: 1.0)")
    args = parser.parse_args()

    print(f"Input:  {args.input}")
    print(f"Output: {args.output}")
    print(f"k(RO₂+HO₂) scale:   ×{args.ho2_scale}")
    print(f"k(HO₂NO₂ decomp) scale: ×{args.ho2no2_scale}")
    print()

    if args.ho2_scale == 1.0 and args.ho2no2_scale == 1.0:
        print("WARNING: No scaling applied (both factors = 1.0)")

    modify_yaml(args.input, args.output, ho2_scale=args.ho2_scale,
                ho2no2_scale=args.ho2no2_scale)


if __name__ == "__main__":
    main()
