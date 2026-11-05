#!/usr/bin/env python3
"""Extract the X_INIT initial-condition defaults from julia_runner/drivers/wrf_box.jl.

The box driver hardcodes per-mechanism mole-fraction tables in its X_INIT
block; the MechBox webapp needs the same defaults as data, so this script
re-derives them by recursive descent over the Julia dict literals
(merge(...) / Dict{String,Float64}(...), later-dict-wins merge semantics,
`#` comments skipped, numeric expressions evaluated against exactly the
PPB/PPM/H2O_MOLFRAC scenario constants).  Output is written with
webapp.jsonflat.dumps — one line, every float with a decimal dot — so the
same file is parseable by json.loads (webapp) and YAML.load (Julia worker):

  python3 scripts/extract_xinit_defaults.py \
      --src julia_runner/drivers/wrf_box.jl --out julia_runner/data/xinit_defaults.json

Re-run whenever wrf_box.jl's X_INIT block changes.
"""

import argparse
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.join(HERE, "..")
sys.path.insert(0, REPO)  # webapp package when run as a script

from webapp.jsonflat import dumps

# The only symbols allowed in X_INIT numeric expressions (40 * PPB,
# 1.8 * PPM, H2O_MOLFRAC, plain floats) — wrf_box.jl's scenario constants.
NAMESPACE = {"PPB": 1e-9, "PPM": 1e-6, "H2O_MOLFRAC": 1.2e-2}

# GC-hosted stems WITHOUT their own X_INIT block resolve at runtime to the
# 14.5.0 geoschem entry (wrf_box.jl's `xinit_key` fallback); the committed
# artifact carries each alias EXPLICITLY right after its target so the
# 14.8.0 tuvx twin reads its own key (pinned by test_webapp_coverage.py).
# extract() re-derives the same mirrors, keeping the round-trip contract
# (committed artifact == extract(wrf_box.jl)) — see test_extract_xinit.py.
_GEOSCHEM_ALIASES = {"geoschem_fullchem_tuvx_1480": "geoschem_fullchem_tuvx"}

_CONST_DEF = r"const\s+{name}\s*="


class _Parser:
    """Recursive-descent reader over the Julia dict-literal subset used by
    wrf_box.jl: ``merge(...)`` / ``Dict{...}(...)`` / ``Dict(...)``,
    ``"key" => value`` pairs, numeric expression values, ``#`` comments,
    and const-name references resolved against the full source text."""

    def __init__(self, src, pos=0):
        self.src = src
        self.pos = pos

    # —— low-level scanning ————————————————————————————————————————————
    def _skip_ws(self):
        while self.pos < len(self.src):
            ch = self.src[self.pos]
            if ch in " \t\r\n":
                self.pos += 1
            elif ch == "#":  # comment to end of line
                nl = self.src.find("\n", self.pos)
                self.pos = len(self.src) if nl < 0 else nl + 1
            else:
                return

    def _peek(self):
        self._skip_ws()
        return self.src[self.pos] if self.pos < len(self.src) else ""

    def _expect(self, ch):
        if self._peek() != ch:
            raise ValueError(f"expected {ch!r} at offset {self.pos} in "
                             f"{self.src[self.pos:self.pos + 40]!r}")
        self.pos += 1

    def _identifier(self):
        self._skip_ws()
        m = re.match(r"[A-Za-z_][A-Za-z0-9_]*", self.src[self.pos:])
        if not m:
            raise ValueError(f"expected identifier at offset {self.pos} in "
                             f"{self.src[self.pos:self.pos + 40]!r}")
        self.pos += m.end()
        return m.group()

    def _string(self):
        self._expect('"')
        out = []
        while self.pos < len(self.src):
            ch = self.src[self.pos]
            self.pos += 1
            if ch == '"':
                return "".join(out)
            if ch == "\\":  # pass escapes through verbatim (unused here)
                out.append(ch)
                out.append(self.src[self.pos])
                self.pos += 1
            else:
                out.append(ch)
        raise ValueError("unterminated string")

    def _skip_type_params(self):
        """Skip balanced ``{...}`` type parameters, e.g. {String,Float64}."""
        self._expect("{")
        depth = 1
        while self.pos < len(self.src):
            ch = self.src[self.pos]
            self.pos += 1
            if ch == "{":
                depth += 1
            elif ch == "}":
                depth -= 1
                if depth == 0:
                    return
        raise ValueError("unbalanced type parameters")

    # —— grammar ————————————————————————————————————————————————————————
    def parse_dict(self):
        """Parse one dict-valued expression: merge(...), Dict(...), or a
        const name defined elsewhere in the source as `const NAME = <dict>`."""
        name = self._identifier()
        if name == "merge":
            self._expect("(")
            merged = {}
            while self._peek() != ")":
                merged.update(self.parse_dict())  # later dicts win (Julia merge)
                if self._peek() == ",":
                    self.pos += 1
            self._expect(")")
            return merged
        if name == "Dict":
            if self._peek() == "{":
                self._skip_type_params()
            self._expect("(")
            pairs = {}
            while self._peek() != ")":
                key = self._string()
                self._skip_ws()
                if self.src[self.pos:self.pos + 2] != "=>":
                    raise ValueError(f"expected => after key {key!r}")
                self.pos += 2
                pairs[key] = self.parse_value()
                if self._peek() == ",":
                    self.pos += 1
            self._expect(")")
            return pairs
        return self._const_dict(name)

    def parse_value(self):
        """Parse a value: a nested dict expression or a numeric expression."""
        self._skip_ws()
        if re.match(r"merge\b|Dict\b", self.src[self.pos:]):
            return self.parse_dict()
        return self._number_expr()

    def _number_expr(self):
        """Scan a numeric expression up to the enclosing `,` / `)` and eval
        it against NAMESPACE."""
        start = self.pos
        depth = 0
        while self.pos < len(self.src):
            ch = self.src[self.pos]
            if ch == "(":
                depth += 1
            elif ch == ")":
                if depth == 0:
                    break
                depth -= 1
            elif ch == "," and depth == 0:
                break
            self.pos += 1
        text = self.src[start:self.pos].strip()
        try:
            return float(eval(text, {"__builtins__": {}}, NAMESPACE))
        except Exception as exc:
            raise ValueError(f"bad numeric expression {text!r}: {exc}") from None

    def _const_dict(self, name):
        m = re.search(_CONST_DEF.format(name=re.escape(name)), self.src)
        if not m:
            raise ValueError(f"unresolved constant {name!r} (no `const {name} =` "
                             "in source)")
        return _Parser(self.src, m.end()).parse_dict()


def extract(src_text: str) -> dict[str, dict[str, float]]:
    """Parse wrf_box.jl source into {mech: {species: mole fraction}}."""
    start = src_text.index("const X_INIT = Dict")
    end = src_text.index("# —— driver")
    block = src_text[start:end]
    eq = block.index("=")
    out = _Parser(src_text, start + eq + 1).parse_dict()
    # alias mirrors inserted right after their target (the artifact's own
    # ordering — span-copied there originally), so regeneration is
    # position-stable, not just content-equal
    mirrored = {}
    for mech, table in out.items():
        mirrored[mech] = table
        for alias, target in _GEOSCHEM_ALIASES.items():
            if target == mech and alias not in out:
                mirrored[alias] = dict(table)
    return mirrored


def main(argv=None):
    ap = argparse.ArgumentParser(
        description="Extract X_INIT defaults from wrf_box.jl into flat JSON "
                    "(single line, dot floats — parseable by json.loads and "
                    "YAML.load).")
    ap.add_argument("--src", default=os.path.join(REPO, "julia_runner", "drivers", "wrf_box.jl"),
                    help="wrf_box.jl source (default: %(default)s)")
    ap.add_argument("--out", default=os.path.join(REPO, "julia_runner", "data", "xinit_defaults.json"),
                    help="flat-JSON output (default: %(default)s)")
    args = ap.parse_args(argv)

    with open(args.src, encoding="utf-8") as f:
        src = f.read()
    result = extract(src)
    with open(args.out, "w", encoding="utf-8") as f:
        f.write(dumps(result))
    print(f"wrote {args.out}: {len(result)} mechanisms, "
          f"{sum(len(v) for v in result.values())} species entries")


if __name__ == "__main__":
    main()
