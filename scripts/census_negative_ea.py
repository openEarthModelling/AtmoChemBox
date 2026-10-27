#!/usr/bin/env python3
"""Census of negative-activation-energy rows across the 30 WRF mechanisms.

Closes summary.md §7 flag ②: are the negative-Ea rows (deepest −2300 cb05 /
−3180 radm2 / −6830.6 crimech) typos, a dialect misread (the cbm4 stock-ARR2
trap), or genuine literature values?

Two independent counts that must agree per mechanism:
  SOURCE side — .eqn scan for the two forms a negative Ea can be written in:
    (a) inline exponent   EXP(<+num>/TEMP)      (dialect-proof by syntax)
    (b) ARR2 argument     ARR2(A, -num, TEMP)   (WRF dialect: k = A·exp(−B/T))
  YAML side — arrhenius `Ea:` / wrf-* custom `c*:` params < 0 in
  julia/mechanisms/<mech>.yaml.

Family grouping (source LHS): HO2 self-reaction, radical recombination
(peroxy+peroxy / peroxy+HO2), sulfur, misc. Anchor rows for the families are
pinned by tests/test_wrf_negative_ea_anchors.py against the published values
(IUPAC HO2+HO2 water channels, CB05 R81/R91, RADM2 Stockwell-1990, Jayne
1997 for SO3 hydration).

Usage: python3 scripts/census_negative_ea.py [wrf-chem-kpp-root]
"""

import os
import re
import sys
from collections import Counter

HERE = os.path.dirname(os.path.abspath(__file__))
MECH_DIR = os.path.join(HERE, "..", "julia", "mechanisms")
KPP_ROOT = sys.argv[1] if len(sys.argv) > 1 else \
    "/home/zhangfan/Project/PAPER/wrf-chem-kpp/chem/KPP/mechanisms"

# ARR/ARR2/ARR3(A, -B, ...) — second arg negative. Decimal dots, D/d exponents and
# Fortran kind suffixes (`2.1e-11_dp`) all OK. TROE/FALL-family and registry
# k-function negatives are NOT text-counted — their numeric params are pinned
# by tests/test_wrf_rate_registry.py instead.
ARR2_NEG = re.compile(r"ARR2?3?\(\s*[0-9.]*(?:[eEdD][+-]?[0-9]+)?_?(?:dp)?\s*,\s*-(?:[0-9]+\.[0-9]+|[0-9]+)")
# Inline exponent with positive numerator: EXP(2800./TEMP), EXP(2800._dp/TEMP)
EXP_POS = re.compile(r"EXP\(\s*\+?([0-9]+\.?[0-9]*)[\w.]*\s*/\s*TEMP", re.I)
LHS = re.compile(r"[:{<][^:=]*?([A-Za-z0-9_ +.]+?)\s*[=]")


def family(lhs):
    s = lhs.upper().replace(" ", "")
    if "HO2+HO2" in s or s.startswith("HO2+"):
        return "HO2 self (+H2O/M channels)"
    rad = [tok for tok in re.split(r"[+]", s) if tok]
    if len(rad) >= 2 and all(t.endswith("O2") or t in ("NO3",) for t in rad):
        return "radical recombination (RO2+HO2/RO2)"
    if any(t in s for t in ("SO2", "SO3", "HSO3", "DMS", "MSA", "SULF")):
        return "sulfur"
    return "misc"


def census_source(mech):
    """(Counter of family, Counter of form) over negative-T-dependence rows."""
    path = os.path.join(KPP_ROOT, mech, mech + ".eqn")
    fam, form = Counter(), Counter()
    for line in open(path, encoding="utf8", errors="replace"):
        if ":" not in line or line.lstrip().startswith(("//", "{", "#")) and "ARR2" not in line and "EXP(" not in line:
            continue
        hits = 0
        if ARR2_NEG.search(line):
            form["ARR2(A, -B)"] += 1
            hits += 1
        for _ in EXP_POS.finditer(line):
            form["inline EXP(+B/T)"] += 1
            hits += 1
        if hits:
            m = LHS.search(line)
            lhs = m.group(1) if m else line.split(":")[0]
            fam[family(lhs)] += hits
    return fam, form


def census_yaml(mech):
    """Count arrhenius Ea / wrf-* custom c* params < 0 in the converted YAML."""
    n = 0
    for _m in re.finditer(r"^ {6}(Ea|[c][0-9]?):\s*(-[0-9][0-9.eE+-]*)\s*$",
                         open(os.path.join(MECH_DIR, mech + ".yaml")).read(),
                         re.M):
        n += 1
    return n


def main():
    mechs = sorted(f[:-5] for f in os.listdir(MECH_DIR) if f.endswith(".yaml"))
    print(f"{'mechanism':<28}{'yaml(-Ea)':>10}{'src-rows':>9}"
          f"{'ARR2(-B)':>10}{'EXP(+B/T)':>10}   families")
    bad = []
    for mech in mechs:
        fam, form = census_source(mech)
        y = census_yaml(mech)
        s = sum(form.values())
        top = ", ".join(f"{k}: {v}" for k, v in fam.most_common())
        print(f"{mech:<28}{y:>10}{s:>9}{form['ARR2(A, -B)']:>10}"
              f"{form['inline EXP(+B/T)']:>10}   {top}")
        if y != s:
            # YAML channels can split a multi-term source row (e.g. HO2+HO2
            # sums → 2 arrhenius channels); source rows ≈ yaml params but the
            # exact equality holds only for single-term forms.
            bad.append((mech, y, s))
    if bad:
        print("\ncount mismatches (yaml vs source rows — check multi-channel splits):")
        for m, y, s in bad:
            print(f"  {m}: yaml {y} vs source {s}")


if __name__ == "__main__":
    main()
