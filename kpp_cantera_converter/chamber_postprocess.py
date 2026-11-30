"""Compatibility entry point for chamber mechanism preparation."""
import sys

from .postprocess import chamber

if __name__ == "__main__":
    chamber.main()
else:
    sys.modules[__name__] = chamber
