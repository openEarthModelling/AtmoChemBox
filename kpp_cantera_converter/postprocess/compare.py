"""Compare mechanism bytes or YAML structure with a relative float tolerance."""
import argparse
import math
from pathlib import Path

from ruamel.yaml import YAML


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
