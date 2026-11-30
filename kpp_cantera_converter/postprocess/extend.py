"""Add methyl nitrite and its photolysis to the converted MCM mechanism."""
import argparse
from pathlib import Path


def add_ch3ono(source: str) -> str:
    """Keep the converter's formatting and add the FIXCIT radical source."""
    anchors = {
        ", CH3NO3, CH3O,": ", CH3NO3, CH3ONO, CH3O,",
        "  - name: CH3O\n": (
            "  - name: CH3ONO\n"
            "    composition: {}\n"
            "    thermo: {model: constant-cp, T0: 298.15, h0: 0, s0: 0, cp0: 0}\n"
            "  - name: CH3O\n"
        ),
    }
    if "  - name: CH3ONO\n" in source:
        raise ValueError("CH3ONO is already defined")
    for anchor, replacement in anchors.items():
        if source.count(anchor) != 1:
            raise ValueError(f"Expected exactly one occurrence of {anchor!r}")
        source = source.replace(anchor, replacement)
    return source.rstrip("\n") + """
# CH3ONO photolysis (chamber OH source)
# J(J_CH3ONO) -- rate from observed chamber J-values
  - equation: CH3ONO => HCHO + HO2 + NO
    type: zenith-angle-photolysis
    l: 1.0000e+00
    m: 1.0000e+00
    n: 0.0000e+00
"""


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    args.output.write_text(add_ch3ono(args.input.read_text(encoding="utf-8")), encoding="utf-8")


if __name__ == "__main__":
    main()
