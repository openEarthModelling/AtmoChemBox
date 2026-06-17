#!/usr/bin/env python3
"""
Modify RO₂ unimolecular isomerization A-factors in MCM chamber YAML.

Creates sensitivity versions with A scaled by a given factor.
Targets all 14 unimolecular RO2 reactions in the isoprene mechanism:
  - 8 plain arrhenius (ISOPAO2=>TISOPA, etc.)
  - 4 tunneling-arrhenius (CISOPAO2=>C5HPALD1+HO2, etc.)
  - 2 fragmentation (ISOPBO2=>HCHO+MVK+OH, etc.)

Usage:
    python modify_unimol_rates.py <input.yaml> <output.yaml> <factor>
    python modify_unimol_rates.py mcm_export_0530_ch3ono_chamber.yaml sens50.yaml 0.5
"""

import sys
import re
from pathlib import Path

# All target equations (exact match after stripping spaces)
TARGET_EQUATIONS = [
    # Group A: Plain arrhenius — 1,5/1,6 H-shift isomerizations
    "ISOPBO2 => CISOPA",
    "ISOPBO2 => TISOPA",
    "ISOPAO2 => TISOPA",
    "CISOPAO2 => CISOPA",
    "ISOPDO2 => CISOPC",
    "ISOPDO2 => TISOPC",
    "ISOPCO2 => TISOPC",
    "CISOPCO2 => CISOPC",
    # Group C: Fragmentation to MVK/MACR
    "ISOPBO2 => HCHO + MVK + OH",
    "ISOPDO2 => HCHO + MACR + OH",
    # Group B: Tunneling-arrhenius — HPALD + C536/C537
    "CISOPAO2 => C5HPALD1 + HO2",
    "CISOPCO2 => C5HPALD2 + HO2",
    "CISOPAO2 => C536O2",
    "CISOPCO2 => C537O2",
]


def modify_yaml(input_path: str, output_path: str, factor: float):
    """Read YAML, scale A-factors for target reactions, write output."""
    text = Path(input_path).read_text(encoding='utf-8')
    lines = text.split('\n')

    # We'll walk through the file looking for reaction blocks
    # A reaction block starts with "  - equation:" and contains rate-constant/type info
    result_lines = []
    modified_count = 0

    i = 0
    while i < len(lines):
        line = lines[i]
        stripped = line.strip()

        # Detect reaction block start
        if stripped.startswith('- equation:'):
            # Extract equation text
            eq_text = stripped.split('- equation:')[1].strip().strip("'\"")
            # Normalize spaces for comparison
            eq_normalized = ' '.join(eq_text.split())

            # Check if this is a target reaction
            is_target = eq_normalized in TARGET_EQUATIONS

            if is_target:
                # Collect the entire reaction block
                indent = len(line) - len(line.lstrip())
                block_start = i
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

                # Modify A-factor in the block
                new_block = []
                for bl in block_lines:
                    bl_stripped = bl.strip()
                    # Match "A: <number>" — the pre-exponential factor
                    # Must be in a rate-constant section or at reaction level for tunneling
                    if re.match(r'^A:\s', bl_stripped):
                        # Extract current A value
                        match = re.match(r'^A:\s+([\d.eE+\-]+)', bl_stripped)
                        if match:
                            old_a = float(match.group(1))
                            new_a = old_a * factor
                            # For factor=0, use a tiny number instead
                            if new_a == 0.0:
                                new_a = 1e-30
                            # Preserve formatting style
                            new_bl = re.sub(
                                r'^(\s*A:\s+)[\d.eE+\-]+',
                                f'\\g<1>{new_a:.4e}',
                                bl
                            )
                            new_block.append(new_bl)
                            print(f"  {eq_normalized}: A = {old_a:.3e} -> {new_a:.3e} (factor={factor})")
                            modified_count += 1
                        else:
                            new_block.append(bl)
                    else:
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
    print(f"\nModified {modified_count} reactions in {len(TARGET_EQUATIONS)} targets")
    print(f"Output: {output_path}")


def main():
    if len(sys.argv) != 4:
        print(f"Usage: {sys.argv[0]} <input.yaml> <output.yaml> <factor>")
        print(f"  factor: 0.5 for 50%, 0.2 for 20%, 0.0 for disabled")
        sys.exit(1)

    input_path = sys.argv[1]
    output_path = sys.argv[2]
    factor = float(sys.argv[3])

    print(f"Input:  {input_path}")
    print(f"Output: {output_path}")
    print(f"Factor: {factor} ({factor*100:.0f}%)")
    print()

    modify_yaml(input_path, output_path, factor)


if __name__ == "__main__":
    main()
