"""Parse the generated 14.8.0 gckpp files into driver-consumable tables.

Reads kpp_reference_box/gckpp_1480/ (KPP 3.5.0 first generation, md5-gated
by build_phase1.sh `gen`) and writes into the gitignored gen/ dir:

  species_table.csv   kpp_index,kpp_name,mw_g  (1..NSPEC, KPP order)
  census.json         {"nspec","nreact","het_rconst","yaml_only","kpp_only"}

With --join-ic SCENARIO_DIR (Phase-1 Task 3; requires the two artifacts
above to already exist) it instead joins the het_box.jl --export-scenario
tables onto the KPP species table, writing ic_het_kpp.csv, ic_gas_kpp.csv
(SO2 row zeroed — the gas reference run carries no SO2 seed) and
educt_pin_kpp.csv, each ``kpp_index,kpp_name,value`` in KPP order.

Real input formats (pinned against the actual generation, Task 2):

- gckpp_Parameters.F90: ``INTEGER, PARAMETER :: NSPEC = 362`` /
  ``NREACT = 1067`` census lines and one
  ``INTEGER, PARAMETER :: ind_<NAME> = <N>`` line per species covering
  1..NSPEC (variable 1..NVAR, then fixed).  KPP 3.5.0 keeps SPC_NAMES
  itself in gckpp_Monitor.F90 as chunked SPC_NAMES_0..4 arrays; the ind_
  list carries the same 1..NSPEC order and is the stable parse surface.
- gckpp_Rates.F90: ``RCONST(<n>) = (<rhs>)`` assignments.  The generated
  file emits the PHOTOL block (indices 891+) TWICE — two inlined F90_RCONST
  sections — so assignments dedupe by index (last wins, Fortran overwrite
  semantics); constant-rate rows appear only as commented
  ``! RCONST(<n>) = constant rate coefficient`` lines and never match.
  Het contract (plan, verbatim): an RCONST line whose RHS matches
  ``K_MT|K_CLD|K_MDL|State_Het`` is het (real run: 121 unique rows).
- species_database.yml (origin_mechanisms, READ-ONLY): top-level
  ``<Name>:`` blocks (sometimes quoted, e.g. ``'NO':`` — the YAML 1.1 bool
  trap) with indented ``MW_g:`` lines; shared property blocks
  ``<X>_PROP: &anchor`` carry MW_g and species inherit them through
  ``<< : *anchor`` merges (this is how CO/CO2 resolve).  Join is by species
  name, case-insensitive; mw_g keeps the database literal verbatim
  (e.g. ``75.10``, not 75.1).  A species with NO MW entry is a census gap
  and exits 1 — EXCEPT ledger/diagnostic trackers (the L*|P* prod/loss
  pattern; they never take part in the KMT/uptake SR_MW reads), which are
  registered (mw_g 0.0 + stdout note — 0.0, never an empty cell: the
  Fortran consumer's list-directed read would treat one as a missing
  value and swallow the next record) but do not fail.
- the YAML mechanism (default: the 14.8.0 tuvx freeze; the het freeze has
  the identical species set) supplies the other side of the species diff:
  kpp_only = in KPP only (the solidified real run: the 7 L*/P* prod/loss
  ledger species, == NFAM), yaml_only = in YAML only (bath gas M, the PROD
  het placeholder, O3A/O3C, seasalt-SO2 reservoirs — the species SECTION
  only; the YAML's own `- name: gas` phase entry is not a species).

Census values are recorded facts of the first generation, never asserted
against the converter-side 363/1089 census (the difference is by design).
"""

import argparse
import json
import re
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent.parent.parent

# Default 14.8.0 paths (overridable via CLI for tests).
DEFAULT_YAML_MECH = (REPO_ROOT / "mechanisms" / "geoschem_14.8.0" /
                     "geoschem_fullchem_tuvx_1480.yaml")
DEFAULT_SPECIES_DB = (REPO_ROOT / "origin_mechanisms" / "geoschem_14.8.0" /
                      "species_database.yml")

# Het contract from the plan (verbatim): an RCONST RHS matching any of
# K_MT | K_CLD | K_MDL | State_Het marks the row heterogeneous.  Note K_MDL
# is a BARE name in fullchem.eqn (no parens), hence no "(" in the pattern.
HET_RHS_RE = re.compile(r"K_MT|K_CLD|K_MDL|State_Het")

# Ledger/diagnostic tracker species (prod/loss families): first char L or P.
# They are exempt from the missing-MW exit — the gap is only registered.
LEDGER_NAME_RE = re.compile(r"^[LP][A-Za-z0-9_]+$")

PARAMETER_RE = re.compile(r"INTEGER, PARAMETER :: (\w+) = (\d+)")
IND_RE = re.compile(r"INTEGER, PARAMETER :: ind_(\w+) = (\d+)")
RCONST_RE = re.compile(r"^\s*RCONST\((\d+)\)\s*=\s*\((.*)\)\s*$")

# species_database.yml line shapes (top-level only; anchors are also
# top-level but carry "&name" on the same line).
ANCHOR_DEF_RE = re.compile(r"^(\S.*?):\s*&(\w+)\s*$")
TOPLEVEL_NAME_RE = re.compile(r"^\s*'?\"?([A-Za-z][A-Za-z0-9_]*?)'?\"?:\s*$")
MW_LINE_RE = re.compile(r"^\s*MW_g:\s*([0-9.]+(?:[eE][+-]?\d+)?)")
MERGE_LINE_RE = re.compile(r"^\s*<<\s*:\s*\*(\w+)\s*$")

# Cantera YAML species-section entry (2-space indent, flow-agnostic).
YAML_SPECIES_RE = re.compile(r"^  - name: (\S+)")


def parse_parameters(params_path):
    """Return (parameters dict, species list [(index, name)]) from
    gckpp_Parameters.F90."""
    params = {}
    species = []
    for line in params_path.read_text().splitlines():
        # ind_/indf_ first: the generic PARAMETER_RE would otherwise swallow
        # the species-index lines into the scalar table (indf_ = the separate
        # 1..NFIX re-indexing of fixed species — NOT a species entry).
        m = IND_RE.search(line)
        if m:
            species.append((int(m.group(2)), m.group(1)))
            continue
        m = PARAMETER_RE.search(line)
        if m:
            params[m.group(1)] = int(m.group(2))
    for key in ("NSPEC", "NREACT"):
        if key not in params:
            sys.exit(f"parse_gckpp: {key} not found in {params_path}")
    species.sort()
    indexes = [i for i, _ in species]
    if indexes != list(range(1, params["NSPEC"] + 1)):
        sys.exit("parse_gckpp: ind_ indexes are not exactly 1..NSPEC "
                 f"(got {len(species)} entries, max {max(indexes, default=0)}, "
                 f"NSPEC={params['NSPEC']})")
    return params, species


def parse_het_rconst(rates_path, nreact):
    """Return (sorted unique het RCONST indexes, {index: rhs} assignments).

    Assignments dedupe by index (the PHOTOL block is emitted twice); an
    index outside 1..NREACT means we are not reading generated code.
    """
    rhs_by_index = {}
    for line in rates_path.read_text().splitlines():
        m = RCONST_RE.match(line)
        if not m:
            continue  # commented constant-rate rows, subroutine scaffolding
        idx = int(m.group(1))
        if not 1 <= idx <= nreact:
            sys.exit(f"parse_gckpp: RCONST({idx}) outside 1..NREACT="
                     f"{nreact} in {rates_path}")
        rhs_by_index[idx] = m.group(2)  # last assignment wins (Fortran)
    het = sorted(i for i, rhs in rhs_by_index.items()
                 if HET_RHS_RE.search(rhs))
    return het, rhs_by_index


def parse_species_mw(db_path):
    """Return {NAME.upper(): mw literal string} from species_database.yml.

    Line-oriented parse (stdlib only): top-level species blocks, direct
    ``MW_g:`` values, ``<X>_PROP: &anchor`` property blocks, and
    ``<< : *anchor`` merges (local MW_g wins over the merged anchor, per
    YAML merge-key semantics).  Trailing ``# comments`` are stripped.
    """
    anchor_mw = {}
    direct_mw = {}
    merges = {}  # species name -> anchor name
    cur = None           # (kind, key): ("anchor", name) | ("species", name)
    for raw in db_path.read_text().splitlines():
        line = raw.rstrip("\n")
        if not line.strip():
            continue  # blank lines never end the current block
        m = ANCHOR_DEF_RE.match(line)
        if m:
            cur = ("anchor", m.group(2))
            continue
        if not line.startswith((" ", "\t")):
            m = TOPLEVEL_NAME_RE.match(line)
            cur = ("species", m.group(1)) if m else None
            continue
        body = line.split("#", 1)[0]
        m = MERGE_LINE_RE.match(body)
        if m and cur and cur[0] == "species":
            merges[cur[1]] = m.group(1)
            continue
        m = MW_LINE_RE.match(body)
        if m and cur:
            (anchor_mw if cur[0] == "anchor" else direct_mw)[cur[1]] = \
                m.group(1)
    mw = {name.upper(): val for name, val in direct_mw.items()}
    for name, anchor in merges.items():
        if name.upper() not in mw and anchor in anchor_mw:
            mw[name.upper()] = anchor_mw[anchor]
    return mw


def load_yaml_species(yaml_path):
    """Return the species name list from a Cantera YAML mechanism."""
    names = []
    in_species = False
    for line in yaml_path.read_text().splitlines():
        if in_species:
            m = YAML_SPECIES_RE.match(line)
            if m:
                names.append(m.group(1))
                continue
            if line and not line[0].isspace():
                in_species = False  # next top-level key ended the section
        elif line == "species:":
            in_species = True
    if not names:
        sys.exit(f"parse_gckpp: no species parsed from {yaml_path}")
    return names


def build_census(species, yaml_species, nspec, nreact, het_rconst):
    """Two-direction name diff (case-insensitive), sorted lists."""
    kpp_upper = {name.upper() for _, name in species}
    yaml_upper = {name.upper() for name in yaml_species}
    if len(kpp_upper) != nspec:
        sys.exit(f"parse_gckpp: duplicate species names in gckpp "
                 f"({len(kpp_upper)} unique of {nspec})")
    kpp_only = sorted(kpp_upper - yaml_upper)
    yaml_only = sorted(yaml_upper - kpp_upper)
    return {
        "nspec": nspec,
        "nreact": nreact,
        "het_rconst": het_rconst,
        "yaml_only": yaml_only,
        "kpp_only": kpp_only,
    }


def main(gckpp_dir, out_dir, yaml_mech, species_db):
    """Parse gckpp_1480/ + join MW -> gen/species_table.csv + gen/census.json."""
    gckpp_dir = Path(gckpp_dir)
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    params, species = parse_parameters(gckpp_dir / "gckpp_Parameters.F90")
    het_rconst, _ = parse_het_rconst(gckpp_dir / "gckpp_Rates.F90",
                                     params["NREACT"])

    # MW join (case-insensitive).  Missing MW is a census gap: fatal unless
    # the species is an L*|P* ledger tracker (registered, mw_g 0.0).
    mw = parse_species_mw(Path(species_db))
    gaps_fatal = []
    gaps_ledger = []
    table_rows = []
    for index, name in species:
        key = name.upper()
        if key in mw:
            table_rows.append((index, name, mw[key]))
        elif LEDGER_NAME_RE.match(name):
            gaps_ledger.append(name)
            # "0.0", never "" — a trailing empty cell is a missing value
            # to the driver's list-directed READ(LU_SPEC,*) idx, nm,
            # mw_val, which then consumes the NEXT record's index as the
            # MW and silently swallows a row.  0.0 is safe: ledger
            # trackers are diagnostic species with no reactions, so
            # MW/SR_MW are never read for them.
            table_rows.append((index, name, "0.0"))
        else:
            gaps_fatal.append(name)

    census = build_census(species, load_yaml_species(Path(yaml_mech)),
                          params["NSPEC"], params["NREACT"], het_rconst)

    table_path = out_dir / "species_table.csv"
    with table_path.open("w", newline="") as fh:
        fh.write("kpp_index,kpp_name,mw_g\n")
        for index, name, mw_lit in table_rows:
            fh.write(f"{index},{name},{mw_lit}\n")

    with (out_dir / "census.json").open("w") as fh:
        json.dump(census, fh, indent=2)
        fh.write("\n")

    print(f"species_table: {len(table_rows)} rows -> {table_path}")
    print(f"census: NSPEC={census['nspec']} NREACT={census['nreact']} "
          f"het_rconst={len(census['het_rconst'])} "
          f"kpp_only={len(census['kpp_only'])} "
          f"yaml_only={len(census['yaml_only'])}")
    if gaps_ledger:
        print(f"MW gaps (ledger L*/P*, registered only): "
              f"{', '.join(gaps_ledger)}")
    if gaps_fatal:
        # Exit code 1 (not a message exit) — build_phase1.sh gates on it.
        sys.stderr.write(f"parse_gckpp: MW gap for non-ledger species "
                         f"(not in {species_db}): "
                         f"{', '.join(gaps_fatal)}\n")
        sys.exit(1)
    return census


# ---------------------------------------------------------------------------
# IC join (Phase-1 Task 3): the Julia --export-scenario tables -> KPP index
# ---------------------------------------------------------------------------

IC_VALUE_HEADER = "species,value_molec_cm3"
KPP_VALUE_HEADER = "kpp_index,kpp_name,value"


def read_value_csv(path):
    """{name: raw value string} from a species,value CSV (Julia export)."""
    out = {}
    lines = Path(path).read_text().splitlines()
    if not lines or lines[0] != IC_VALUE_HEADER:
        sys.exit(f"parse_gckpp: {path} header must be '{IC_VALUE_HEADER}', "
                 f"got '{lines[0] if lines else '<empty>'}'")
    for line in lines[1:]:
        name, _, value = line.partition(",")
        if not value:
            sys.exit(f"parse_gckpp: malformed row in {path}: {line!r}")
        out[name] = value
    return out


def join_ic(scenario_dir, species_table, out):
    """Join the Julia-exported IC/educt tables onto the KPP species table.

    Inputs (kpp_reference_box/gen/scenario/, produced by het_box.jl
    --export-scenario): ic_het.csv + educt_pin.csv (species,value_molec_cm3,
    YAML species names).  ``species_table`` (Task 2's gen/species_table.csv,
    with census.json beside it) supplies the KPP side; the join is
    case-insensitive on names.

    Outputs (into ``out``): ic_het_kpp.csv, ic_gas_kpp.csv (the same IC with
    the SO2 seed row zeroed — the gas reference run's X_INIT carries no SO2),
    educt_pin_kpp.csv — each ``kpp_index,kpp_name,value`` in KPP order, the
    raw value strings passed through verbatim.

    Join integrity (exit 1 on drift — a silent zero would corrupt the
    reference-box IC): IC names matching no KPP species must be EXACTLY
    census.json's yaml_only list, KPP species carrying no IC exactly its
    kpp_only list (ledger species, which start at 0), and every educt name
    must match a KPP species outright.
    """
    scenario_dir = Path(scenario_dir)
    species_table = Path(species_table)
    out = Path(out)
    census = json.loads((species_table.parent / "census.json").read_text())

    kpp_rows = []  # (index, name) in table order
    for line in species_table.read_text().splitlines()[1:]:
        index, name, _mw = line.split(",")
        kpp_rows.append((int(index), name))
    kpp_by_upper = {name.upper(): (index, name) for index, name in kpp_rows}

    ic = read_value_csv(scenario_dir / "ic_het.csv")
    educt = read_value_csv(scenario_dir / "educt_pin.csv")

    ic_unmatched = sorted(n for n in ic if n.upper() not in kpp_by_upper)
    want_yaml_only = {n.upper() for n in census["yaml_only"]}
    if {n.upper() for n in ic_unmatched} != want_yaml_only:
        sys.stderr.write(
            f"parse_gckpp: join_ic IC names matching no KPP species "
            f"{ic_unmatched} != census yaml_only "
            f"{sorted(census['yaml_only'])} — the export and the species "
            f"table disagree (exit 1, never a silent zero)\n")
        sys.exit(1)

    matched_upper = {n.upper() for n in ic}
    kpp_unmatched = sorted(name for _, name in kpp_rows
                           if name.upper() not in matched_upper)
    want_kpp_only = {n.upper() for n in census["kpp_only"]}
    if {n.upper() for n in kpp_unmatched} != want_kpp_only:
        sys.stderr.write(
            f"parse_gckpp: join_ic KPP species carrying no IC "
            f"{kpp_unmatched} != census kpp_only "
            f"{sorted(census['kpp_only'])} — a name drift would silently "
            f"zero a real tracer (exit 1)\n")
        sys.exit(1)

    educt_unmatched = sorted(n for n in educt if n.upper() not in kpp_by_upper)
    if educt_unmatched:
        sys.stderr.write(f"parse_gckpp: join_ic educt names matching no KPP "
                         f"species: {', '.join(educt_unmatched)} (exit 1 — "
                         f"educt pinning is unconditional)\n")
        sys.exit(1)

    def write_kpp_value_csv(path, values, so2_zero=False):
        with path.open("w", newline="") as fh:
            fh.write(KPP_VALUE_HEADER + "\n")
            for index, name in kpp_rows:
                key = name.upper()
                if so2_zero and key == "SO2":
                    value = "0.0"
                else:
                    value = values.get(key, "0.0")
                fh.write(f"{index},{name},{value}\n")

    write_kpp_value_csv(out / "ic_het_kpp.csv",
                        {n.upper(): v for n, v in ic.items()})
    write_kpp_value_csv(out / "ic_gas_kpp.csv",
                        {n.upper(): v for n, v in ic.items()}, so2_zero=True)
    # educt rows: KPP index order over the matched educt species
    educt_upper = {n.upper(): v for n, v in educt.items()}
    educt_rows = sorted((kpp_by_upper[n.upper()] for n in educt))
    with (out / "educt_pin_kpp.csv").open("w", newline="") as fh:
        fh.write(KPP_VALUE_HEADER + "\n")
        for index, name in educt_rows:
            fh.write(f"{index},{name},{educt_upper[name.upper()]}\n")

    print(f"join_ic: {len(kpp_rows)} KPP species x IC "
          f"({len(ic)} exported, {len(ic_unmatched)} yaml_only, "
          f"{len(kpp_unmatched)} kpp_only zero-filled) -> "
          f"{out}/ic_{{gas,het}}_kpp.csv; educt_pin {len(educt)} species "
          f"-> {out}/educt_pin_kpp.csv")
    return 0


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--gckpp-dir",
                    help="dir holding the generated gckpp_*.F90")
    ap.add_argument("--out-dir", required=True,
                    help="output dir (gen/) for species_table.csv + census.json")
    ap.add_argument("--yaml-mech", default=str(DEFAULT_YAML_MECH),
                    help="Cantera YAML mechanism for the species diff")
    ap.add_argument("--species-db", default=str(DEFAULT_SPECIES_DB),
                    help="GEOS-Chem species_database.yml (MW_g source)")
    ap.add_argument("--join-ic", metavar="SCENARIO_DIR", default=None,
                    help="join gen/scenario IC/educt tables (ic_het.csv + "
                         "educt_pin.csv) onto --out-dir/species_table.csv -> "
                         "ic_{gas,het}_kpp.csv + educt_pin_kpp.csv; skips "
                         "gckpp parsing (the Task 2 artifacts must exist)")
    args = ap.parse_args()
    if args.join_ic is not None:
        join_ic(args.join_ic, Path(args.out_dir) / "species_table.csv",
                args.out_dir)
    else:
        if not args.gckpp_dir:
            ap.error("--gckpp-dir is required unless --join-ic is given")
        main(args.gckpp_dir, args.out_dir, args.yaml_mech, args.species_db)
