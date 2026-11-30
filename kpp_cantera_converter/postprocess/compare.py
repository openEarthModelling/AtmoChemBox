"""Compare mechanism bytes or YAML structure with a relative float tolerance.

Strings are compared as text, with one allowance: the floating-point numbers
inside a string may differ within the tolerance. Notes carry computed values
in full precision (for example the fitted ``scale`` of a TUV-x channel), and
their last digit varies with the numerical libraries.
"""
import argparse
import math
import re
from pathlib import Path

from ruamel.yaml import YAML

_NUMBER = re.compile(r"[-+]?(?:\d+\.\d*|\.\d+|\d+)(?:[eE][-+]?\d+)?")


def same_text(left, right, tolerance):
    """The same words, and the floating-point numbers in them within the tolerance."""
    if _NUMBER.split(left) != _NUMBER.split(right):
        return False                                  # the words differ
    for mine, theirs in zip(_NUMBER.findall(left), _NUMBER.findall(right)):
        if mine == theirs:
            continue
        if "." not in mine and "e" not in mine and "E" not in mine:
            return False                              # an integer: exact or different
        if not math.isclose(float(mine), float(theirs), rel_tol=tolerance, abs_tol=0.0):
            return False
    return True


def same_yaml(left, right, tolerance):
    if type(left) is not type(right):
        return False
    if isinstance(left, dict):
        return left.keys() == right.keys() and all(
            same_yaml(value, right[key], tolerance) for key, value in left.items()
        )
    if isinstance(left, list):
        return len(left) == len(right) and all(
            same_yaml(a, b, tolerance) for a, b in zip(left, right)
        )
    if isinstance(left, float):
        return math.isclose(left, right, rel_tol=tolerance, abs_tol=0)
    if isinstance(left, str):
        return same_text(left, right, tolerance)
    return left == right


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("actual", type=Path)
    parser.add_argument("expected", type=Path)
    parser.add_argument("--rtol", type=float)
    args = parser.parse_args()
    if args.actual.read_bytes() == args.expected.read_bytes():
        print(f"byte-identical: {args.expected}")
        return
    if args.rtol is not None:
        yaml = YAML(typ="safe")
        if same_yaml(yaml.load(args.actual), yaml.load(args.expected), args.rtol):
            print(f"YAML-equivalent within rtol={args.rtol:g}: {args.expected}")
            return
    parser.exit(1, f"DIFF: {args.actual} vs {args.expected}\n")


if __name__ == "__main__":
    main()
