"""Equation value object: parse, query, and mutate Cantera equation strings.

The transformer's channel loop used to accumulate equations by string
surgery — ``split('=>')``, ``lhs += " + M"``, and space-sensitive
membership guesses like ``' M ' not in s and not s.endswith(' M')``.  This
module replaces that with a small value object: sides are ordered term
lists (duplicates preserved — appended modifiers must render as appended,
not fold into ``2 X``), the falloff marker ``(+M)`` is its own flag rather
than a species, and membership checks are structural.

Render format mirrors the transformer's ``format_species`` exactly
(integer-valued coefficients collapse, e.g. ``2 CH4``; everything else
keeps ``str(mag)``), so ``parse``/``render`` round-trips every equation
the pipeline builds.
"""

from __future__ import annotations

import re

# Trailing falloff collider marker: `(+M)` or the spaced `(+ M)` variant
# (the transformer only ever emits the compact form; the spaced one is
# accepted on parse and re-rendered canonically).
_FALLOFF_M_RE = re.compile(r'\(\+\s*M\)\s*$')

# One term: optional sign, optional numeric coefficient, species name.
_TERM_RE = re.compile(r'^(-?)\s*(\d+\.?\d*(?:[eE][+-]?\d+)?)?\s*(.+)$')


class Equation:
    """One reaction equation: ordered reactant/product term lists.

    A side is a list of ``(coeff, name)`` in written order.  Modifiers and
    bath ``M`` are appended as new terms (string-append semantics), never
    folded into an existing term's coefficient.
    """

    def __init__(self, reactants=None, products=None):
        self.reactants = list(reactants) if reactants else []
        self.products = list(products) if products else []
        self.reactants_falloff_m = False
        self.products_falloff_m = False

    # -- parsing -----------------------------------------------------------

    @classmethod
    def parse(cls, text: str) -> "Equation":
        lhs, rhs = text.split('=>')
        eq = cls()
        eq.reactants, eq.reactants_falloff_m = cls._parse_side(lhs)
        eq.products, eq.products_falloff_m = cls._parse_side(rhs)
        return eq

    @staticmethod
    def _parse_side(side_str: str):
        s = side_str.strip()
        falloff_m = False
        m = _FALLOFF_M_RE.search(s)
        if m:
            falloff_m = True
            s = s[:m.start()].rstrip()
        # `A - 0.11 PAR` is a negative term, not a subtraction of columns
        s = re.sub(r'\s-\s', ' + -', s)
        terms = []
        for p in s.split('+'):
            p = p.strip()
            if not p:
                continue
            m = _TERM_RE.match(p)
            if not m or not m.group(3):
                continue
            sign = -1.0 if m.group(1) == '-' else 1.0
            coeff = float(m.group(2)) if m.group(2) else 1.0
            terms.append((sign * coeff, m.group(3).strip()))
        return terms, falloff_m

    # -- queries -----------------------------------------------------------

    def has_species(self, name: str) -> bool:
        """True when *name* is a term on either side (any coefficient)."""
        return any(nm == name for _, nm in self.reactants) or \
            any(nm == name for _, nm in self.products)

    def has_falloff_m(self) -> bool:
        return self.reactants_falloff_m or self.products_falloff_m

    def coefficient(self, name: str) -> float:
        """Signed coefficient of *name* as written on its side (0.0 if absent).

        The KPP net-consumption dialect ``A => B - 0.11 PAR`` stores PAR as
        a product term with coefficient -0.11; this reports that signed
        value.  A species on both sides (recycle rows) reports the reactant
        side.
        """
        total = sum(c for c, nm in self.reactants if nm == name)
        if total:
            return total
        return sum(c for c, nm in self.products if nm == name)

    # -- mutations ---------------------------------------------------------

    def add_species_both_sides(self, name: str, coeff: float = 1.0) -> None:
        """Append a term to both sides (bath M, detector modifiers)."""
        self.reactants.append((float(coeff), name))
        self.products.append((float(coeff), name))

    def add_falloff_m(self) -> None:
        """Append the ``(+M)`` falloff marker to both sides."""
        self.reactants_falloff_m = True
        self.products_falloff_m = True

    # -- rendering ---------------------------------------------------------

    @staticmethod
    def _render_side(terms, falloff_m: bool) -> str:
        out = ''
        for coeff, name in terms:
            mag = abs(coeff)
            if mag == 1.0:
                part = name
            elif float(mag).is_integer():
                part = f"{int(mag)} {name}"
            else:
                part = f"{mag} {name}"
            if not out:
                out = f"- {part}" if coeff < 0 else part
            else:
                out += f" - {part}" if coeff < 0 else f" + {part}"
        if falloff_m:
            out = f"{out} (+M)" if out else "(+M)"
        return out

    def render(self) -> str:
        lhs = self._render_side(self.reactants, self.reactants_falloff_m)
        rhs = self._render_side(self.products, self.products_falloff_m)
        return f"{lhs} => {rhs}"

    def __repr__(self):
        return f"Equation({self.render()!r})"
