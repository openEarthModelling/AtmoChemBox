#!/usr/bin/env python
"""MCM v3.3.1 isoprene photolysis hosted on the WRF TUV-x J table (mapping
generator).

Reads mechanisms/mcm_isoprene_converted_v2.yaml (read-only; NEVER modified;
written there by the MCM repro chain)
and rewrites its 308 `zenith-angle-photolysis` rows — each carrying the MCM
solar-zenith parameterization J = l*cos(Z)^m*exp(-n/cos(Z)) — as
`wrf-photolysis` rows that draw their J from the WRF box driver's TUV-x table
(julia_runner/data/photolysis_j_diurnal.csv, 42 channels). The 615 species, the phases,
and all 1673 non-photolysis reactions pass through byte-for-byte (ruamel
round-trip with writer.py's dumper settings).

The 308 rows collapse to 48 distinct (l, m, n) classes resolved in tiers:

  Tier 1 "anchor" (20 classes, 170 rows) — the row's (reactant, product
  signature) is a known small-molecule photolysis with an exact TUV-x
  channel (ANCHORS below), scale 1.0. The rule is evaluated per row and
  outranks the class default, so CH3CO3H => CH3O2 + OH takes Pj_ch3coo2h
  while the other 110 members of its generic-ROOH class inherit the default
  Pj_ch3o2h (CH3OOH, the class's first anchor row in file order).
  NOTE: ('CH3NO3', 'CH3O + NO2') -> Pj_ch3ono2 is added to the brief's
  anchor table. Without it the class (1.588e-6, 1.154, 0.318) resolves in
  no tier and the pinned split 20/10/18 is unreachable (19/10/18 + 1 hard
  error); the nitrate LSQ bound test's reference l/1.588e-6 is exactly this
  row's l, confirming the intent.

  Tier 2 "ratio" (10 classes, 24 rows) — the class shares (m, n) with an
  anchor class (|diff| < 1e-6 on both), so the zenith shapes are identical
  and only the prefactor differs: channel = the anchor class's channel,
  scale = l / l_anchor (exact algebra, e.g. the HPALD class on Pj_macr at
  scale 256.41).

  Tier 3 "fit" (18 classes, 114 rows) — curated proxy channel
  (TIER3_PROXIES) with a least-squares scale on the diurnal table's hourly
  nodes (daytime only: sidecar zenith < 90 deg and J_channel > 0):
  s = sum(J_lmn * J_ch) / sum(J_ch^2).

Outputs (byte-reproducible: fixed class ordering, repr-precision floats,
no timestamps):
  mechanisms/mcm_v3.3.1/mcm_isoprene_tuvx.yaml     additional hosted mechanism
  julia_runner/output/data/mcm_isoprene_tuvx/photolysis_mapping_audit.csv
      class_l,class_m,class_n,count,tier,channel,scale,method,
      noon_ratio,max_rel_resid — one row per class, sorted by count desc
      then l. noon_ratio = J_lmn/J_ch at the minimum-zenith node (raw,
      unscaled); max_rel_resid = max over the daytime fit nodes of
      |s*J_ch - J_lmn| / J_lmn.
"""

from __future__ import annotations

import csv
import math
import os
import sys
from dataclasses import dataclass

from ruamel.yaml import YAML
from ruamel.yaml.comments import CommentedMap, CommentedSeq

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, os.pardir, os.pardir))

SOURCE_YAML = os.path.join(
    REPO, "mechanisms", "mcm_v3.3.1", "mcm_isoprene_converted_v2.yaml"
)
J_TABLE_CSV = os.path.join(REPO, "julia_runner", "data", "photolysis_j_diurnal.csv")
SOLAR_SIDECAR_CSV = os.path.join(REPO, "julia_runner", "data", "photolysis_solar_diurnal.csv")
OUT_YAML = os.path.join(
    REPO, "mechanisms", "mcm_v3.3.1", "mcm_isoprene_tuvx.yaml"
)
AUDIT_CSV = os.path.join(
    REPO, "julia_runner", "output", "data", "mcm_isoprene_tuvx",
    "photolysis_mapping_audit.csv"
)

PHOTO_TYPE = "zenith-angle-photolysis"
EMITTED_TYPE = "wrf-photolysis"
MN_TOL = 1e-6
NIGHT_ZENITH_DEG = 90.0

# (reactant, exact product-side string from the yaml equation) -> TUV-x
# channel. Product signatures are the converter's own emission, so an exact
# string match is unambiguous. See the module docstring for the CH3NO3 note.
ANCHORS: dict[tuple[str, str], str] = {
    ("O3", "O1D"): "Pj_o31d",
    ("O3", "O"): "Pj_o33p",
    ("NO2", "NO + O"): "Pj_no2",
    # TUV-x labels (tuv_photolysis.py): Pj_no3o = NO3+hv->NO2+O(3P),
    # Pj_no3o2 = NO3+hv->NO+O2 — each MCM branch draws its own channel's J.
    ("NO3", "NO"): "Pj_no3o2",
    ("NO3", "NO2 + O"): "Pj_no3o",
    ("HONO", "NO + OH"): "Pj_hno2",
    ("HNO3", "NO2 + OH"): "Pj_hno3",
    ("H2O2", "2 OH"): "Pj_h2o2",
    ("HCHO", "CO + 2 HO2"): "Pj_ch2or",
    ("HCHO", "CO + H2"): "Pj_ch2om",
    ("CH3CHO", "CH3O2 + CO + HO2"): "Pj_ch3cho",
    ("CH3COCH3", "CH3CO3 + CH3O2"): "Pj_ch3coch3",
    ("CH3OOH", "CH3O + OH"): "Pj_ch3o2h",
    ("CH3CO3H", "CH3O2 + OH"): "Pj_ch3coo2h",
    ("GLYOX", "2 CO + 2 HO2"): "Pj_gly",
    ("MGLYOX", "CH3CO3 + CO + HO2"): "Pj_ch3cocho",
    ("HOCH2CHO", "CO + HCHO + 2 HO2"): "Pj_glyald",
    ("MVK", "C3H6 + CO"): "Pj_mvk",
    ("MVK", "CH3CO3 + CO + HCHO + HO2"): "Pj_mvk",
    ("MACR", "HO2 + MACO3"): "Pj_macr",
    ("MACR", "CH3C2H2O2 + CO + HO2"): "Pj_macr",
    ("CH3NO3", "CH3O + NO2"): "Pj_ch3ono2",
}

# (l, m, n) class -> curated proxy channel. Keys are the exact float values
# as they appear in the source yaml. Five families:
#   * nitrate R-O-NO2 (m, n) in {(1.089,0.323), (1.196,0.328), (1.111,0.316),
#     (0.974,0.309)} -> the methyl-nitrate channel
#   * higher-ROOH / nitrate mixed classes -> Pj_pooh (the higher-peroxide
#     proxy; this granularity is MCM's own)
#   * hydroxy-carbonyl family -> Pj_hyac (hydroxyacetone)
#   * keto-dicarbonyl class -> Pj_ch3cocho (methylglyoxal)
#   * the two GLYOX molecular channels -> Pj_gly (fitted, unlike the tier-1
#     glyoxal radical channel)
TIER3_PROXIES: dict[tuple[float, float, float], str] = {
    (4.365e-4, 1.089, 0.323): "Pj_ch3ono2",
    (1.746e-4, 1.089, 0.323): "Pj_ch3ono2",
    (6.984e-5, 1.089, 0.323): "Pj_ch3ono2",
    (3.492e-4, 1.089, 0.323): "Pj_ch3ono2",
    (3.9721e-5, 1.089, 0.323): "Pj_ch3ono2",
    (1.877e-4, 1.089, 0.323): "Pj_ch3ono2",
    (4.365e-5, 1.089, 0.323): "Pj_ch3ono2",
    (2.485e-6, 1.196, 0.328): "Pj_ch3ono2",
    (4.095e-6, 1.111, 0.316): "Pj_ch3ono2",
    (4.97e-6, 1.196, 0.328): "Pj_ch3ono2",
    (1.135e-5, 0.974, 0.309): "Pj_ch3ono2",
    (5.804e-6, 1.092, 0.377): "Pj_pooh",
    (1.1608e-5, 1.092, 0.377): "Pj_pooh",
    (7.914e-5, 0.764, 0.364): "Pj_hyac",
    (1.5828e-4, 0.764, 0.364): "Pj_hyac",
    (3.326e-4, 0.148, 0.215): "Pj_ch3cocho",
    (6.845e-5, 0.13, 0.201): "Pj_gly",
    (1.032e-5, 0.13, 0.201): "Pj_gly",
}


@dataclass(frozen=True)
class Mapping:
    """One photolysis row's resolution: source row index + tier assignment."""

    row_index: int
    equation: str
    tier: str  # "anchor" | "ratio" | "fit"
    channel: str
    scale: float
    method: str  # "anchor" | "l-ratio" | "lsq"


def _load_rt(path: str):
    """Round-trip load with the exact dumper settings of writer.py, so the
    untouched parts of the tree re-emit byte-identically to the source."""
    yaml = YAML()
    yaml.preserve_quotes = True
    yaml.indent(mapping=2, sequence=4, offset=2)
    yaml.width = 4096
    with open(path) as f:
        return yaml.load(f)


def _dump_rt(doc, path: str) -> None:
    yaml = YAML()
    yaml.preserve_quotes = True
    yaml.indent(mapping=2, sequence=4, offset=2)
    yaml.width = 4096
    with open(path, "w") as f:
        yaml.dump(doc, f)


def _split_equation(equation: str) -> tuple[str, str]:
    lhs, rhs = equation.split("=>")
    return lhs.strip(), rhs.strip()


def _read_forcing() -> tuple[list[float], dict[str, list[float]], int]:
    """(apparent zenith deg per node, J per channel per node, noon index).

    The J table and its solar sidecar are row-aligned by t_s; the noon node
    is the first minimum-zenith node.
    """
    with open(SOLAR_SIDECAR_CSV) as f:
        solar = list(csv.DictReader(f))
    with open(J_TABLE_CSV) as f:
        reader = csv.DictReader(f)
        fieldnames = reader.fieldnames
        assert fieldnames is not None
        channels = [c for c in fieldnames if c != "t_s"]
        table = list(reader)
    if len(solar) != len(table):
        sys.exit("mcm_tuvx_photolysis: J table and solar sidecar row counts differ")
    for s, j in zip(solar, table):
        if s["t_s"] != j["t_s"]:
            sys.exit("mcm_tuvx_photolysis: J table and solar sidecar t_s mismatch")
    zeniths = [float(s["apparent_zenith_deg"]) for s in solar]
    columns = {ch: [float(row[ch]) for row in table] for ch in channels}
    noon_idx = min(range(len(zeniths)), key=lambda i: zeniths[i])
    return zeniths, columns, noon_idx


def _mcm_zenith_j(l: float, m: float, n: float, zenith_deg: float) -> float:
    """J = l * cos(Z)^m * exp(-n/cos(Z)); 0 at night (cz <= 0)."""
    cz = math.cos(math.radians(zenith_deg))
    if cz <= 0.0:
        return 0.0
    return l * cz ** m * math.exp(-n / cz)


def _classify(source_doc, forcing) -> tuple[list[dict], dict[int, str]]:
    """Resolve every (l, m, n) class and every row.

    Returns (class_infos, anchor_row_channel) where class_infos is ordered by
    first appearance in the file and anchor_row_channel maps the row index of
    each anchor-table row to its anchor channel (the row-level tier-1 override).
    """
    zeniths, columns, _ = forcing
    photo = [
        (i, r)
        for i, r in enumerate(source_doc["reactions"])
        if r.get("type") == PHOTO_TYPE
    ]

    # classes in file order of first appearance
    order: list[tuple[float, float, float]] = []
    members: dict[tuple[float, float, float], list[int]] = {}
    for i, r in photo:
        key = (float(r["l"]), float(r["m"]), float(r["n"]))
        if key not in members:
            members[key] = []
            order.append(key)
        members[key].append(i)

    # tier 1: row-level anchor rows, then per-class defaults
    anchor_row_channel: dict[int, str] = {}
    for i, r in photo:
        lhs, rhs = _split_equation(str(r["equation"]))
        pair = (lhs, rhs)
        if pair in ANCHORS:
            anchor_row_channel[i] = ANCHORS[pair]
    anchor_classes: list[tuple[float, float, float]] = []
    class_default: dict[tuple[float, float, float], str] = {}
    for key in order:
        first_anchor = next(
            (anchor_row_channel[i] for i in members[key] if i in anchor_row_channel),
            None,
        )
        if first_anchor is not None:
            anchor_classes.append(key)
            class_default[key] = first_anchor

    # tier 2: exact (m, n) match against an anchor class, first in file order
    # tier 3: curated proxy + LSQ scale on the daytime hourly nodes
    class_infos: list[dict] = []
    unresolved: list[tuple[float, float, float]] = []
    for key in order:
        l, m, n = key
        if key in class_default:
            class_infos.append(
                dict(key=key, tier="anchor", method="anchor",
                     channel=class_default[key], scale=1.0)
            )
            continue
        anchor = next(
            (
                a
                for a in anchor_classes
                if abs(m - a[1]) < MN_TOL and abs(n - a[2]) < MN_TOL
            ),
            None,
        )
        if anchor is not None:
            class_infos.append(
                dict(key=key, tier="ratio", method="l-ratio",
                     channel=class_default[anchor], scale=l / anchor[0])
            )
            continue
        if key in TIER3_PROXIES:
            channel = TIER3_PROXIES[key]
            nodes = [
                (zen, columns[channel][t])
                for t, zen in enumerate(zeniths)
                if zen < NIGHT_ZENITH_DEG and columns[channel][t] > 0.0
            ]
            if not nodes:
                sys.exit(
                    f"mcm_tuvx_photolysis: no daytime nodes for proxy {channel}"
                )
            num = sum(_mcm_zenith_j(l, m, n, zen) * jch for zen, jch in nodes)
            den = sum(jch * jch for _, jch in nodes)
            class_infos.append(
                dict(key=key, tier="fit", method="lsq", channel=channel, scale=num / den)
            )
            continue
        unresolved.append(key)

    if unresolved:
        listing = "\n  ".join(repr(k) for k in unresolved)
        sys.exit(f"mcm_tuvx_photolysis: classes resolved by no tier:\n  {listing}")

    # every channel must exist in the table (anchors/ratios included)
    missing = sorted(
        {info["channel"] for info in class_infos} - set(columns)
    )
    if missing:
        sys.exit(f"mcm_tuvx_photolysis: channels not in the J table: {missing}")

    for info in class_infos:
        info["count"] = len(members[info["key"]])
        info["members"] = members[info["key"]]
    return class_infos, anchor_row_channel


def _mapping_from(source_doc, forcing) -> list[Mapping]:
    """Tier assignment for all photolysis rows of a loaded source tree, in
    file order. Row-level anchor rows take their ANCHORS channel (tier 1
    overrides the class default); every other row takes its class's
    assignment."""
    class_infos, anchor_row_channel = _classify(source_doc, forcing)
    info_of_row: dict[int, dict] = {}
    for info in class_infos:
        for i in info["members"]:
            info_of_row[i] = info
    mappings = []
    for i, r in enumerate(source_doc["reactions"]):
        if r.get("type") != PHOTO_TYPE:
            continue
        info = info_of_row[i]
        if i in anchor_row_channel:
            tier, channel, scale, method = (
                "anchor", anchor_row_channel[i], 1.0, "anchor"
            )
        else:
            channel, method, tier, scale = (
                info["channel"], info["method"], info["tier"], info["scale"]
            )
        mappings.append(
            Mapping(
                row_index=i,
                equation=str(r["equation"]),
                tier=tier,
                channel=channel,
                scale=scale,
                method=method,
            )
        )
    return mappings


def build_mapping() -> list[Mapping]:
    """Public tier assignment for all 308 photolysis rows (repo paths)."""
    return _mapping_from(_load_rt(SOURCE_YAML), _read_forcing())


def _rewrite_row(row, channel: str, scale: float, tier: str,
                 l: float, m: float, n: float):
    """Rewrite one zenith-angle-photolysis row in place as wrf-photolysis:
    same equation/order/duplicate flags, the tier assignment in a note, no
    cap (MCM rows are uncapped).

    In ruamel's round-trip tree the comment block that follows a photo row
    is attached to its last key (`n:`) as a post-value comment, so deleting
    `n` would silently drop that block (307 blocks / 921 lines in this
    file). The entry is popped before the key deletion and returned as a
    token list for the caller to re-attach at the sequence level, before
    the next row — keeping every comment byte-identical.
    """
    salvage = None
    for key in ("l", "m", "n"):
        entry = row.ca.items.pop(key, None)
        if entry is not None and any(v for v in entry):
            salvage = entry  # keep the last commented key's entry
        del row[key]
    row["type"] = EMITTED_TYPE
    note = f"mcm-zenith l={l!r},m={m!r},n={n!r};tier={tier};scale={scale!r}"
    row.insert(1 + ("duplicate" in row), "note", note)
    channels = CommentedSeq()
    entry_map = CommentedMap()
    entry_map["name"] = channel
    entry_map["scale"] = scale
    channels.append(entry_map)
    row["channels"] = channels
    if salvage is None:
        return []
    tokens = []
    for slot in salvage:
        if slot is None:
            continue
        tokens.extend(slot if isinstance(slot, list) else [slot])
    # the post-value slot's leading newline would render as a spurious blank
    # line at the sequence level
    for token in tokens:
        token.value = token.value.lstrip("\n")
    return tokens


def _audit_rows(class_infos, forcing):
    """One audit dict per class: count/tier/channel/scale/method plus the
    noon ratio and the worst-case relative residual on the daytime nodes."""
    zeniths, columns, noon_idx = forcing
    rows = []
    for info in class_infos:
        l, m, n = info["key"]
        channel = info["channel"]
        scale = info["scale"]
        j_ch = columns[channel]
        j_lmn = [_mcm_zenith_j(l, m, n, zen) for zen in zeniths]
        j_lmn_noon = j_lmn[noon_idx]
        if j_ch[noon_idx] <= 0.0:
            sys.exit(f"mcm_tuvx_photolysis: channel {channel} is zero at noon")
        noon_ratio = j_lmn_noon / j_ch[noon_idx]
        daytime = [
            t for t, zen in enumerate(zeniths)
            if zen < NIGHT_ZENITH_DEG and j_ch[t] > 0.0
        ]
        max_rel_resid = max(
            abs(scale * j_ch[t] - j_lmn[t]) / j_lmn[t] for t in daytime
        )
        rows.append(
            {
                "class_l": repr(l),
                "class_m": repr(m),
                "class_n": repr(n),
                "count": str(info["count"]),
                "tier": info["tier"],
                "channel": channel,
                "scale": repr(scale),
                "method": info["method"],
                "noon_ratio": repr(noon_ratio),
                "max_rel_resid": repr(max_rel_resid),
            }
        )
    rows.sort(key=lambda r: (-int(r["count"]), float(r["class_l"]),
                             float(r["class_m"]), float(r["class_n"])))
    return rows


def generate(out_yaml_path: str = OUT_YAML, audit_path: str = AUDIT_CSV, *,
             source_yaml: str | None = None) -> None:
    """Build the mapping, write the hosted mechanism and the audit CSV."""
    source_doc = _load_rt(source_yaml or SOURCE_YAML)
    forcing = _read_forcing()
    mapping = _mapping_from(source_doc, forcing)
    class_infos, _ = _classify(source_doc, forcing)
    assign = {m.row_index: m for m in mapping}

    reactions = source_doc["reactions"]
    for i, row in enumerate(reactions):
        if row.get("type") != PHOTO_TYPE:
            continue
        m = assign[i]
        row_lmn = (float(row["l"]), float(row["m"]), float(row["n"]))
        salvaged = _rewrite_row(row, m.channel, m.scale, m.tier, *row_lmn)
        if salvaged:
            if i + 1 in reactions.ca.items:
                sys.exit(
                    f"mcm_tuvx_photolysis: comment collision at reaction "
                    f"{i + 1}; refusing to overwrite"
                )
            reactions.ca.items[i + 1] = [None, salvaged]

    os.makedirs(os.path.dirname(out_yaml_path) or ".", exist_ok=True)
    _dump_rt(source_doc, out_yaml_path)
    os.makedirs(os.path.dirname(audit_path) or ".", exist_ok=True)
    with open(audit_path, "w", newline="") as f:
        writer = csv.DictWriter(
            f,
            fieldnames=[
                "class_l", "class_m", "class_n", "count", "tier", "channel",
                "scale", "method", "noon_ratio", "max_rel_resid",
            ],
        )
        writer.writeheader()
        writer.writerows(_audit_rows(class_infos, forcing))

    tier_counts: dict[str, int] = {}
    for m in mapping:
        tier_counts[m.tier] = tier_counts.get(m.tier, 0) + 1
    class_tiers = {info["tier"] for info in class_infos}
    print(f"wrote {out_yaml_path} ({len(mapping)} photolysis rows hosted; "
          f"rows {tier_counts})")
    print(f"wrote {audit_path} ({len(class_infos)} classes, "
          f"tiers {sorted(class_tiers)})")


def main() -> None:
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", default=SOURCE_YAML)
    parser.add_argument("--output", default=OUT_YAML)
    parser.add_argument("--audit", default=AUDIT_CSV)
    args = parser.parse_args()
    generate(args.output, args.audit, source_yaml=args.input)


if __name__ == "__main__":
    main()
