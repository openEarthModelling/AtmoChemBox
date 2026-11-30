"""Rewrite MCM and GEOS-Chem photolysis to the shared TUV-x channel schema.

MCM already uses round-trip YAML, which preserves its attached comments.
GEOS-Chem replaces individual text blocks to keep other rate parameters
byte-for-byte as emitted by the converter.
"""
from dataclasses import dataclass

from ruamel.yaml.comments import CommentedMap, CommentedSeq


EMITTED_TYPE = "wrf-photolysis"


@dataclass(frozen=True)
class HostedChannel:
    name: str
    scale: float

    def as_yaml_mapping(self):
        return CommentedMap({"name": self.name, "scale": self.scale})

    def as_yaml_lines(self):
        return f"      - name: {self.name}\n        scale: {self.scale!r}\n"


def rewrite_mcm_row(row, channel: str, scale: float, tier: str,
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
    row["channels"] = CommentedSeq([HostedChannel(channel, scale).as_yaml_mapping()])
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


def rewrite_geoschem_row(equation: str, index: int, duplicate: str | None,
                         mapping: dict, prior_note: str = "") -> str:
    """One photo block rewritten as a hosted wrf-photolysis row (same
    equation/order/duplicate; the channel assignment in a note).  Under
    keep-comments the row already carries a KPP note (banner + trailing
    reference): the hosted provenance line APPENDS to it as a block scalar
    (banner stays the first line, like every other noted row; the hosted
    line stays greppable)."""
    info = mapping
    channel = HostedChannel(info["channel_name"], info["scale"])
    note = (
        f"geoschem PHOTOL({index});tier={info['tier']};"
        f"method={info['scale_method']};channel={info['channel_name']};"
        f"scale={info['scale']!r}"
    )
    if prior_note:
        body = prior_note.splitlines() + [note]
        note_block = ("    note: |-\n"
                      + "".join(f"      {ln}\n" for ln in body))
    else:
        note_block = f"    note: {note}\n"
    block = (
        f"  - equation: {equation}\n"
        f"{note_block}"
        f"    order: 1\n"
        f"    type: {EMITTED_TYPE}\n"
        f"    channels:\n"
        + channel.as_yaml_lines()
    )
    if duplicate:
        block += "    duplicate: true\n"
    return block
