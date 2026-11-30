"""Extract gas-phase reactions from GEOS-Chem fullchem.eqn.

Reads a fullchem.eqn KPP mechanism file and produces a filtered output
containing only the gas-phase reactions (excluding heterogeneous/cloud/
aerosol reactions identified by specific rate-law patterns).

Usage:
    python scripts/extract_gas_phase.py [--input fullchem.eqn] [--output fullchem_gas.eqn]

Defaults read from / write to the vendored upstream copy under
origin_mechanisms/geoschem_14.5.0/.
"""

import argparse
import re
from pathlib import Path

# Repo layout anchors (defaults below are overridable via --input/--output
# or wholesale via --family)
REPO_ROOT = Path(__file__).resolve().parents[2]
ORIGIN_DIR = REPO_ROOT / "origin_mechanisms" / "geoschem_14.5.0"

# Where each family's fullchem sources live inside its origin dir:
# geoschem_14.5.0 is a single-mechanism family (flat); geoschem_14.8.0
# carries three mechanisms in per-mechanism subdirs (fullchem/, carbon/,
# Hg/) mirroring upstream KPP/<mechanism>/.
FULLCHEM_SUBDIR = {
    "geoschem_14.5.0": "",
    "geoschem_14.8.0": "fullchem",
}

# Patterns that identify heterogeneous (non-gas-phase) reactions
HETEROGENEOUS_PATTERNS = [
    "K_MT(",       # Mass-transfer (aerosol uptake)
    "K_CLD(",      # Cloud chemistry
    "K_MDL",       # Cloud methanediol (14.8.0; BARE name, no parens)
    "State_Het",   # Heterogeneous state tracking
    "CloudHet",    # Cloud heterogeneous
    "uptk",        # Uptake
    "Ars_L1K",     # Arsenic wet deposition
    "CLOUDPH",     # Cloud pH
    "CLOUDET",     # Cloud etching
    "kIIR",        # Iodine heterogeneous recycling
]


def _strip_trailing_comment(line: str) -> str:
    """Remove trailing KPP comment blocks {...} from a line.

    Handles multiple comma-separated comment blocks, e.g.:
      PHOTOL(98);     {2023/05/14; Brewer2023; JFB}
      GCARR_ac(2.70d-12, 350.0d0);   {ref1},{ref2}

    Returns the line with trailing comments stripped.
    """
    result = line.rstrip()
    # Match: optional whitespace, then {..}, then optional whitespace and ,{..} repeating
    m = re.search(r'\s*\{[^}]*\}(?:\s*,\s*\{[^}]*\})*\s*$', result)
    if m:
        result = result[:m.start()]
    return result.rstrip()


def _is_reaction_terminator(line: str) -> bool:
    """Check if a line terminates a KPP reaction (rate expression ends with ';').

    Strips trailing {...} comment blocks before checking, since comments
    can contain semicolons that would produce false positives.
    """
    rate_part = _strip_trailing_comment(line)
    return rate_part.endswith(";") or ";" in rate_part


def extract(input_path: Path, output_path: Path) -> dict:
    """Extract gas-phase reactions from a fullchem.eqn file.

    Parameters
    ----------
    input_path : Path
        Path to the input fullchem.eqn file.
    output_path : Path
        Path where the gas-phase-only output will be written.

    Returns
    -------
    dict
        Statistics: {'gas_count': int, 'het_count': int, 'total_count': int}
    """
    with open(input_path) as f:
        lines = f.readlines()

    # Parse the file into sections
    sections = {}
    current_section = None
    current_lines = []

    for line in lines:
        stripped = line.strip()
        section_found = False
        for sec in ["#DEFVAR", "#DEFFIX", "#EQUATIONS", "#SPECIES"]:
            if stripped.startswith(sec):
                if current_section is not None:
                    sections[current_section] = current_lines
                current_section = sec
                current_lines = [line]
                section_found = True
                break
        if not section_found and current_section is not None:
            current_lines.append(line)

    if current_section is not None:
        sections[current_section] = current_lines

    # Filter #EQUATIONS to gas-phase only
    # Must handle multi-line reactions: a reaction spans multiple lines and
    # terminates with a line ending in ';' (after stripping trailing comments).
    # We must keep or drop the entire reaction group based on whether any line
    # contains a heterogeneous pattern.
    het_count = 0
    gas_count = 0
    if "#EQUATIONS" in sections:
        filtered = []
        current_reaction = []  # accumulates lines of the current reaction

        def flush_reaction(reaction_lines):
            """Decide whether to keep or drop an accumulated reaction group."""
            nonlocal het_count, gas_count
            if not reaction_lines:
                return []
            # Check if any line in the group matches heterogeneous patterns
            combined = " ".join(l.strip() for l in reaction_lines)
            if any(p in combined for p in HETEROGENEOUS_PATTERNS):
                het_count += 1
                return []  # drop
            else:
                gas_count += 1
                return reaction_lines  # keep

        for line in sections["#EQUATIONS"]:
            stripped = line.strip()
            # Comments, blank lines, section headers: pass through
            if stripped.startswith("//") or not stripped or stripped.startswith("#"):
                # Flush any pending reaction first
                filtered.extend(flush_reaction(current_reaction))
                current_reaction = []
                filtered.append(line)
            else:
                current_reaction.append(line)
                # Reaction ends when the line contains ';' in the rate expression
                if _is_reaction_terminator(stripped):
                    filtered.extend(flush_reaction(current_reaction))
                    current_reaction = []

        # Flush any remaining reaction
        filtered.extend(flush_reaction(current_reaction))
        sections["#EQUATIONS"] = filtered

    # Write output .eqn file
    output_path.parent.mkdir(parents=True, exist_ok=True)
    with open(output_path, "w") as f:
        f.write("{ fullchem_gas.eqn\n\n")
        for sec in ["#DEFVAR", "#DEFFIX", "#EQUATIONS"]:
            if sec in sections:
                f.writelines(sections[sec])
                f.write("\n")

    # Write companion .kpp file that #INCLUDEs the .eqn file
    kpp_path = output_path.parent / (output_path.stem + ".kpp")
    with open(kpp_path, "w") as f:
        f.write("#INCLUDE atoms.kpp\n")
        f.write(f"#INCLUDE {output_path.name}\n")

    stats = {
        "gas_count": gas_count,
        "het_count": het_count,
        "total_count": gas_count + het_count,
    }
    print(f"Gas-phase reactions: {gas_count}")
    print(f"Heterogeneous reactions removed: {het_count}")
    print(f"Total reactions processed: {stats['total_count']}")
    print(f"Output: {output_path}")
    print(f"KPP wrapper: {kpp_path}")

    return stats


def main():
    parser = argparse.ArgumentParser(
        description="Extract gas-phase reactions from GEOS-Chem fullchem.eqn"
    )
    parser.add_argument(
        "--family",
        default="geoschem_14.5.0",
        help=(
            "Vendored origin family dir under origin_mechanisms/ — the "
            "--input/--output defaults derive from it "
            "(default: geoschem_14.5.0; e.g. geoschem_14.8.0)"
        ),
    )
    parser.add_argument(
        "--input",
        default=None,
        help=(
            "Input fullchem.eqn file path "
            "(default: origin_mechanisms/<family>/<fullchem "
            "subdir>/fullchem.eqn)"
        ),
    )
    parser.add_argument(
        "--output",
        default=None,
        help=(
            "Output gas-phase-only file path "
            "(default: origin_mechanisms/<family>/<fullchem "
            "subdir>/fullchem_gas.eqn)"
        ),
    )
    args = parser.parse_args()
    if args.family not in FULLCHEM_SUBDIR:
        raise SystemExit(
            f"unknown family {args.family!r} (have {sorted(FULLCHEM_SUBDIR)})")
    origin = (REPO_ROOT / "origin_mechanisms" / args.family
              / FULLCHEM_SUBDIR[args.family])
    inp = Path(args.input) if args.input else origin / "fullchem.eqn"
    outp = Path(args.output) if args.output else origin / "fullchem_gas.eqn"
    extract(inp, outp)


if __name__ == "__main__":
    main()
