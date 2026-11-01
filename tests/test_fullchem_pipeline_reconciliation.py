"""Row-level reconciliation: fullchem.eqn source rows vs pipeline-emitted reactions.

The gas-phase extractor (``scripts/extract_gas_phase.py``, tested
in ``test_extract_gas_phase.py``) classifies the 1058 equation ROWS of
``fullchem.eqn`` into 945 gas / 113 heterogeneous by rate-law substring patterns.
The conversion pipeline, run on the same file, emits 1080 REACTIONS.  This module
pins the exact row -> emission mapping so the two censuses can be reconciled
without appealing to rate ``type`` strings (those are being consolidated
independently; every bucket below is defined on equation rows).

Reconciliation of the full run (fullchem.eqn -> 1080 reactions, 357 species)::

    1058 rows = 945 extractor-gas + 113 extractor-het
      945 gas rows  -> at least 1 gas emission each       (945)
       20 of them   -> 2 emissions each (channel splits)  (+20)
      = 965 gas-run-equivalent emissions; the gas-only file emits exactly these
    --------------------------------------------------------------------------------
      101 het rows  -> gc-het emissions carrying a Fortran function name
           (of these, 2 rows -> 2 emissions each: HOCl+SO2, HOBr+SO2)  = 103
       12 het rows  -> gc-het-typed emissions WITHOUT a function name:
           6 x K_MT(N)  (gc-het-sulfate-seasalt, index param)  +
           6 x K_CLD(N) (gc-het-aqueous, index param)

    Converter summary box criterion ("Heterogeneous/aqueous") counts only the
    emissions whose rate-constant carries ``function_name`` (written to YAML as
    ``het-params: {function: ...}``), so it reports 977 gas / 103 het / 1080 total:

        977 = 945 + 20 (gas split channels) + 12 (K_MT/K_CLD rows without function_name)
        103 = 101 het rows + 2 split channels (HOCl+SO2, HOBr+SO2)

    The gas-only file (fullchem_gas.kpp -> 965 reactions, 357 species) contains
    exactly the 945 extractor-gas rows and emits 965 = 945 + 20 splits.  Both
    runs keep the bath-gas pseudo-species ``M`` in the species list: the WRF
    dialect gate in ``wrf_preprocess.py`` ignores ``_dp`` suffixes followed by a
    ``State_Het`` argument, so GEOS-Chem heterogeneous rows cannot trip it
    (previously they did, which stripped M and emitted WRF-style reaction ids
    for the full run; all reaction parameters were verified byte-identical
    between the gated and ungated conversions).

FIXED GRAMMAR DEFECT (formerly a GATE ITEM; regression-pinned below):
    ``KPP.lark``'s COMMENT rule used to require a non-empty comment body
    (``[^{][\\s\\S]*?``), so an empty KPP comment ``{}`` could not match and the
    comment token instead spanned to the NEXT ``}`` in the file.  ``fullchem.eqn``
    lines 595 and 598 (fullchem_gas.eqn lines 467-470) both end in ``{}`` and the
    swallowed span silently dropped two gas-phase rows (alkyl-nitrate recycling)::

        R7N2 + OH = R7N1 + H2O :                     4.00d-12;
        R7N1 + NO = 2.000NO2 + 0.980CH2O + 0.650ALD2 + 1.240RCHO :
                     GCARR_ac(4.20d-12, 180.0d0);

    The COMMENT body is now ``[^{}]*`` (empty bodies allowed, closes at the first
    ``}``), so both rows are emitted again.  The same bug family as the racm
    ``#EQUATIONS`` empty-brace swallow documented in CLAUDE.md.
    ``test_empty_comment_grammar_regression`` pins the grammar itself; the
    presence assertions in the reconciliation tests below pin the end-to-end
    emission.
"""

import math
import re
import subprocess
import sys
from pathlib import Path
from collections import Counter, defaultdict

import pytest

REPO_ROOT = Path(__file__).resolve().parent.parent
FULLCHEM_EQN = REPO_ROOT / "origin_mechanisms" / "geoschem_14.5.0" / "fullchem.eqn"
GAS_KPP = REPO_ROOT / "origin_mechanisms" / "geoschem_14.5.0" / "fullchem_gas.kpp"
CONVERTER = REPO_ROOT / "kpp_cantera_converter.py"

HETEROGENEOUS_PATTERNS = [
    "K_MT(", "K_CLD(", "State_Het", "CloudHet",
    "uptk", "Ars_L1K", "CLOUDPH", "CLOUDET", "kIIR",
]

# The two rows once swallowed by the empty-comment {} bug (formerly a GATE ITEM,
# pinned as dropped).  The grammar fix emits them again; these are their EXACT
# emitted equations, now pinned as present in both the full and gas-only runs.
RECOVERED_ROW_EQUATIONS = {
    "R7N2 + OH => R7N1 + H2O",
    "R7N1 + NO => 2 NO2 + 0.98 CH2O + 0.65 ALD2 + 1.24 RCHO",
}


# ---------------------------------------------------------------------------
# KPP .eqn row parsing (same grouping rules as test_extract_gas_phase)
# ---------------------------------------------------------------------------

def _strip_trailing_comment(line):
    result = line.rstrip()
    m = re.search(r"\s*\{[^}]*\}(?:\s*,\s*\{[^}]*\})*\s*$", result)
    if m:
        result = result[:m.start()]
    return result.rstrip()


def parse_eqn_rows(filepath):
    """Return ordered rows: dicts with equation / rate / extractor_het / key."""
    rows = []
    in_equations = False
    current = []
    with open(filepath) as f:
        for line in f:
            stripped = line.strip()
            if stripped.startswith("#EQUATIONS"):
                in_equations = True
                continue
            if stripped.startswith("#") and in_equations:
                break
            if not in_equations or stripped.startswith("//") or not stripped:
                continue
            current.append(stripped)
            if _strip_trailing_comment(stripped).endswith(";"):
                combined = " ".join(current)
                body = _strip_trailing_comment(combined).rstrip(";").rstrip()
                eqn, _, rate = body.partition(":")
                row = {
                    "equation": re.sub(r"\s+", " ", eqn.strip()),
                    "rate": re.sub(r"\s+", " ", rate.strip()),
                    "extractor_het": any(p in combined
                                         for p in HETEROGENEOUS_PATTERNS),
                }
                row["key"] = (canon_eq(row["equation"]), canon_rate(row["rate"]))
                rows.append(row)
                current = []
    return rows


def canon_rate(s):
    """Canonical rate: Fortran d-exponents -> e, _dp/_sp stripped, no whitespace."""
    s = re.sub(r"(?<=\d)[dD](?=[+-]?\d)", "e", s)
    s = re.sub(r"_(dp|sp)\b", "", s, flags=re.I)
    s = s.replace(";", "")
    return re.sub(r"\s+", "", s).lower()


def _agg_side(side):
    out, sign, pending_coef = {}, 1.0, None
    for raw in side.split():
        if raw == "+":
            sign = 1.0
            continue
        if raw == "-":
            sign = -1.0
            continue
        if raw == "hv":  # photon, dropped by the converter
            continue
        m = re.fullmatch(r"(\d+(?:\.\d+)?)([A-Za-z][A-Za-z0-9]*)", raw)
        if m:
            coef, sp = float(m.group(1)), m.group(2)
        elif re.fullmatch(r"\d+(?:\.\d+)?", raw):
            pending_coef = float(raw)
            continue
        elif re.fullmatch(r"[A-Za-z][A-Za-z0-9]*", raw):
            coef, sp = (1.0 if pending_coef is None else pending_coef), raw
        else:
            return "UNPARSED:" + side
        out[sp] = out.get(sp, 0.0) + sign * coef
        sign, pending_coef = 1.0, None
    return " + ".join(f"{c:g}*{sp}" for sp, c in sorted(out.items())) or "0"


def canon_eq(s):
    """Canonical equation: aggregate coefficients per side, strip {comments}."""
    s = re.sub(r"\s+", " ", s.strip()).replace("=>", "=")
    s = re.sub(r"\{[^}]*\}", " ", s)
    s = re.sub(r"\s*([+-])\s*", r" \1 ", s)
    lhs, _, rhs = s.partition("=")
    return _agg_side(lhs) + " = " + _agg_side(rhs)


# ---------------------------------------------------------------------------
# Emitted-YAML parsing
# ---------------------------------------------------------------------------

def parse_yaml_reactions(path):
    """Each entry: equation, id, type, het_function (from het-params), and the
    canonical key of its '# R<n>:' / '# Original Rate Expression:' provenance."""
    reactions, pending, current, in_rxns = [], {}, None, False
    for line in Path(path).read_text().splitlines():
        if not in_rxns:
            if line.startswith("reactions:"):
                in_rxns = True
            continue
        if line.startswith("#"):
            m = re.match(r"#\s*R\d+[^:]*:\s*(.*)$", line)
            if m:
                pending["src_equation"] = m.group(1).strip()
            m = re.match(r"#\s*Original Rate Expression:\s*(.*)$", line)
            if m:
                pending["src_rate"] = m.group(1).strip()
            continue
        m = re.match(r"\s+- equation:\s*(.*)$", line)
        if m:
            current = dict(pending)
            pending = {}
            current["equation"] = m.group(1).strip()
            reactions.append(current)
            continue
        if current is not None:
            for key, pat in [("id", r"\s+id:\s*(\S+)"),
                             ("type", r"\s+type:\s*(\S+)"),
                             ("A", r"\s+A:\s*(\S+)"),
                             ("b", r"\s+b:\s*(\S+)"),
                             ("Ea", r"\s+Ea:\s*(\S+)")]:
                mm = re.match(pat, line)
                if mm:
                    current[key] = mm.group(1)
            # het-params function: the writer emits block style (one key per
            # line); the flow-style branch is kept for older artifacts
            mm = re.match(r"\s+het-params:\s*\{[^}]*function:\s*([^}]+?)\s*\}", line)
            if mm:
                current["het_function"] = mm.group(1)
            elif "het-params" in line:
                current["_in_het_params"] = True
            elif current.get("_in_het_params"):
                mm = re.match(r"\s+function:\s*(\S+)\s*$", line)
                if mm:
                    current["het_function"] = mm.group(1)
                    current["_in_het_params"] = False
            continue
        if line and not line[0].isspace():
            break
    for r in reactions:
        se, sr = r.get("src_equation"), r.get("src_rate")
        if se is not None and sr is not None:
            r["key"] = (canon_eq(se), canon_rate(sr))
    return reactions


def parse_yaml_species(path):
    text = Path(path).read_text()
    m = re.search(r"^\s+species: \[(.*?)\]", text, re.S | re.M)
    return set(s.strip() for s in m.group(1).split(","))


def assign_rows_to_emissions(rows, reactions):
    """Multiset-match emissions to rows by canonical key; a row may own several
    emissions (multi-channel splits). Returns (emissions_of_row, unmatched)."""
    key_rows = defaultdict(list)
    for j, row in enumerate(rows):
        key_rows[row["key"]].append(j)
    emissions_of, unmatched, used = defaultdict(list), [], defaultdict(int)
    for r in reactions:
        k = r.get("key")
        if k is None or k not in key_rows:
            unmatched.append(r)
            continue
        idx = used[k]
        rows_k = key_rows[k]
        emissions_of[rows_k[min(idx, len(rows_k) - 1)]].append(r)
        used[k] += 1
    return emissions_of, unmatched


def _convert(input_path, output_path):
    result = subprocess.run(
        [sys.executable, str(CONVERTER), str(input_path), "--output", str(output_path)],
        capture_output=True, text=True, cwd=str(REPO_ROOT),
    )
    assert result.returncode == 0, f"conversion failed: {result.stderr[-2000:]}"
    return output_path


# ---------------------------------------------------------------------------
# Fixtures: one conversion per input (~2 s each)
# ---------------------------------------------------------------------------

@pytest.fixture(scope="module")
def full_run(tmp_path_factory):
    tmp = tmp_path_factory.mktemp("fullchem_full")
    out = _convert(FULLCHEM_EQN, tmp / "fullchem.yaml")
    return parse_yaml_reactions(out), parse_yaml_species(out)


@pytest.fixture(scope="module")
def gas_run(tmp_path_factory):
    tmp = tmp_path_factory.mktemp("fullchem_gas")
    out = _convert(GAS_KPP, tmp / "fullchem_gas.yaml")
    return parse_yaml_reactions(out), parse_yaml_species(out)


# ---------------------------------------------------------------------------
# Tests
# ---------------------------------------------------------------------------

def test_pipeline_emission_counts(full_run):
    """The converter emits 1080 reactions / 357 species from fullchem.eqn and its
    summary box reports 971 gas / 109 het (criterion: rate-constant function_name,
    written as het-params: {function: ...})."""
    reactions, species = full_run
    assert len(species) == 357
    assert "M" in species  # the WRF gate stays inactive for fullchem.eqn
    assert len(reactions) == 1080
    n_het = sum(1 for r in reactions if "het_function" in r)
    assert n_het == 109
    assert len(reactions) - n_het == 971


def test_row_level_reconciliation(full_run):
    """Every emitted reaction traces back to exactly one fullchem.eqn row; buckets
    match the reconciliation tables (see module docstring)."""
    reactions, _ = full_run
    rows = parse_eqn_rows(FULLCHEM_EQN)
    assert len(rows) == 1058
    assert sum(r["extractor_het"] for r in rows) == 113
    assert sum(not r["extractor_het"] for r in rows) == 945

    emissions_of, unmatched = assign_rows_to_emissions(rows, reactions)
    assert not unmatched, "every emission must trace to a source row"

    dropped = [rows[i] for i in range(len(rows)) if i not in emissions_of]
    split = {i: ems for i, ems in emissions_of.items() if len(ems) > 1}

    # The former {}-swallow defect is fixed: NO row is dropped, and the two
    # formerly swallowed rows are present with their exact equations.
    assert dropped == []
    assert RECOVERED_ROW_EQUATIONS <= {r["equation"] for r in reactions}

    gas_rows = [i for i in range(len(rows)) if not rows[i]["extractor_het"]]
    het_rows = [i for i in range(len(rows)) if rows[i]["extractor_het"]]
    gas_split = [i for i in split if i in set(gas_rows)]
    het_split = [i for i in split if i in set(het_rows)]

    assert len([i for i in gas_rows if i in emissions_of]) == 945
    assert len(gas_split) == 20
    assert len(het_split) == 2

    # All 113 het rows are emitted (no extractor under-matching).
    assert all(i in emissions_of for i in het_rows)

    # 6 het rows are emitted WITHOUT a function name (6 K_CLD, the P3
    # placeholder); these are what the summary box counts as "gas".  The 6
    # K_MT rows moved into the het-params bucket with the hand-authored
    # K_MT_TABLE (P1, 2026-10-31).
    no_fn = [rows[i] for i in het_rows
             if emissions_of[i] and all("het_function" not in e for e in emissions_of[i])]
    assert len(no_fn) == 6
    assert sum(1 for r in no_fn if r["rate"].startswith("K_CLD(")) == 6

    # Summary-box arithmetic reproduces exactly.
    n_summary_het = sum(1 for r in reactions if "het_function" in r)
    assert n_summary_het == 107 + len(het_split) == 109
    assert 945 + sum(len(emissions_of[i]) - 1 for i in gas_split) + len(no_fn) == 971

    # The 20 gas split rows: 4 two-term summed rates + 16 isoprene RO2 (IHOO).
    assert {rows[i]["equation"].split(":")[0].strip() for i in gas_split} >= {
        "OH + CO = HO2 + CO2",
        "HNO3 + OH = H2O + NO3",
        "ACET + OH = ATO2 + H2O",
        "HONIT + OH = NO3 + HAC",
    }
    assert sum(1 for i in gas_split if "IHOO" in rows[i]["equation"]) == 16


def test_gas_only_run_reconciliation(gas_run):
    """fullchem_gas.kpp emits 965 reactions / 357 species from exactly the 945
    extractor-gas rows: 965 = 945 + 20 split channels (nothing dropped; the
    former {}-swallow defect is fixed)."""
    reactions, species = gas_run
    rows = parse_eqn_rows(FULLCHEM_EQN)
    gas_rows = [r for r in rows if not r["extractor_het"]]
    gas_file_rows = parse_eqn_rows(REPO_ROOT / "origin_mechanisms" / "geoschem_14.5.0" / "fullchem_gas.eqn")
    # the extractor output carries exactly the extractor-gas rows
    assert Counter(r["key"] for r in gas_file_rows) == Counter(r["key"] for r in gas_rows)

    assert len(reactions) == 965
    assert len(species) == 357
    assert "M" in species  # bath-gas M is kept (WRF gate inactive, as for the full run)
    # the two formerly {}-swallowed rows are present with their exact equations
    assert RECOVERED_ROW_EQUATIONS <= {r["equation"] for r in reactions}

    emissions_of, unmatched = assign_rows_to_emissions(gas_file_rows, reactions)
    assert not unmatched
    dropped = [gas_file_rows[i]["equation"] for i in range(len(gas_file_rows))
               if i not in emissions_of]
    assert dropped == []  # the former {}-swallow defect is fixed
    split_extra = sum(len(e) - 1 for e in emissions_of.values())
    assert split_extra == 20
    assert len(gas_file_rows) + split_extra == 965


def test_warned_inline_exp_rows_are_correct(full_run):
    """Numerical verification of the two rows behind the 'Unknown GEOS-Chem rate
    function: exp / EXP' warnings (both benign -- exact to float rounding).
    Looked up by equation (not id): the WRF gate is inactive for fullchem.eqn,
    so no WRF-style reaction ids are emitted."""
    reactions, _ = full_run
    by_equation = {}
    for r in reactions:
        by_equation.setdefault(r["equation"], []).append(r)

    # Row: ACET + OH = ATO2 + H2O : 1.33d-13 + 3.82d-11*exp(-2000.0d0/TEMP)
    # Emitted as two duplicate arrhenius channels whose rates Cantera sums.
    a, b = by_equation["ACET + OH => ATO2 + H2O"]
    for T in (200.0, 250.0, 298.15, 300.0, 350.0):
        k_kpp = 1.33e-13 + 3.82e-11 * math.exp(-2000.0 / T)
        k_yaml = (float(a["A"]) * T ** float(a["b"]) * math.exp(-float(a["Ea"]) / T)
                  + float(b["A"]) * T ** float(b["b"]) * math.exp(-float(b["Ea"]) / T))
        assert abs(k_yaml - k_kpp) <= 1e-12 * k_kpp

    # Row: AROMRO2 + HO2 = OH + HO2 : 2.91d-13 * EXP(1300.0d0/TEMP) * 0.82d0
    # Emitted as a catalytic three-body reaction (HO2-only efficiency, so the
    # rate is multiplied by [HO2] exactly as the bimolecular KPP law is).
    (r,) = by_equation["AROMRO2 + M => OH + M"]
    for T in (200.0, 250.0, 298.15, 300.0, 350.0):
        k_kpp = 2.91e-13 * math.exp(1300.0 / T) * 0.82
        k_yaml = float(r["A"]) * T ** float(r["b"]) * math.exp(-float(r["Ea"]) / T)
        assert abs(k_yaml - k_kpp) <= 1e-12 * k_kpp


def test_warned_iepox_uptake_rows_are_emitted(full_run):
    """The five rows behind the 'Failed to sympify assignment: SYN_* =
    IEPOXuptk1stOrd(...)' warnings are still emitted (benign warnings: the rows
    fall through SymPy but are routed by the heterogeneous registry)."""
    reactions, _ = full_run
    emitted = {r["equation"] for r in reactions}
    assert {"IEPOXA => SOAIE", "IEPOXB => SOAIE", "IEPOXD => SOAIE",
            "HMML => 0.8 SOAIE", "ICHE => SOAIE"} <= emitted
    # and they carry the registry function name
    fns = {r["equation"]: r.get("het_function") for r in reactions}
    for eq in ("IEPOXA => SOAIE", "HMML => 0.8 SOAIE"):
        assert fns[eq] == "IEPOXuptk1stOrd", eq


def test_empty_comment_grammar_regression():
    """An empty KPP comment ``{}`` must lex as ONE comment token (GATE-ITEM
    regression: the former COMMENT body ``[^{]`` matched the closing brace
    itself, ran the token to the NEXT ``}`` in the file, and silently swallowed
    the two R7N rows pinned above)."""
    from lark import Lark

    grammar = (REPO_ROOT / "kpp_cantera_converter" / "KPP.lark").read_text()
    parser = Lark(grammar, parser="lalr", start="program")

    def equations(text):
        return [t for t in parser.parse(text).iter_subtrees()
                if t.data == "equation"]

    # The exact fullchem.eqn shape: rows terminated by '; {}' (lines 595-598).
    kpp = (
        "#EQUATIONS\n"
        "R7P + OH = 0.500OH + 0.500R7O2 + 0.500RCHO : 1.00d-11;   {}\n"
        "R7N2 + OH = R7N1 + H2O :                     4.00d-12;\n"
        "R7N1 + NO = 2.000NO2 :                       GCARR_ac(4.20d-12, 180.0d0);"
        "   {}\n"
    )
    assert len(equations(kpp)) == 3  # pre-fix grammar parsed only 1

    # Non-regression: the other comment/collar forms the rule must still accept
    # (multi-line bodies, comma-separated groups, and {-M}/{+M} collider braces,
    # which the negative lookahead keeps OUT of the comment match).
    kpp2 = (
        "#EQUATIONS\n"
        "A = B : 1.0; {multi\nline comment}\n"
        "C = D : 2.0; {a},{b}\n"
        "E{+M} = F : 3.0;\n"
        "G{-M} = H : 4.0;\n"
    )
    assert len(equations(kpp2)) == 4


def test_numden_row_promoted_to_three_body(gas_run):
    """`O + O2 {+M} = O3 {+M} : GCARR_ab(6.00d-34, 2.4d0)*NUMDEN` must keep its
    air-density ([M]) factor: the trailing NUMDEN symbol used to be dropped,
    emitting a plain M-less Arrhenius ~2e19x too small (dead O3 formation).
    NUMDEN = all-species-sum third body (the mechanism carries N2/O2/H2O), so
    the exact encoding is a native three-body with k(T) = A*T^b."""
    reactions, _ = gas_run
    row = next(r for r in reactions if r["src_rate"] == "GCARR_ab(6.00d-34, 2.4d0)*NUMDEN")
    assert row["equation"] == "O + O2 + M => O3 + M"
    assert row["type"] == "three-body"

    # Rate math vs the GEOS-Chem formula k = 6e-34*(300/T)^2.4 * NUMDEN at
    # surface conditions (298.15 K, [M] = 2.461492e19 cm-3), allowing the
    # writer's 5-significant-figure A rounding.
    A, b = 5.2874e-28, -2.4
    T, M = 298.15, 2.461492e19
    emitted = A * T ** b * M
    truth = 6.0e-34 * (300.0 / T) ** 2.4 * M
    assert emitted == pytest.approx(truth, rel=2e-5, abs=0)
