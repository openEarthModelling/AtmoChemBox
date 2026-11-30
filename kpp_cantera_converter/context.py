"""Conversion-run context: engine and input dialects as explicit inputs.

Built once by the driver (CLI or an embedding caller) and handed to the
transformer and writer, so dialect decisions are visible in constructors
instead of being discovered mid-pipeline.  Before this object existed the
two dialects travelled separately and invisibly:

- target engine: the CLI computed a ``convert_catalysts`` bool for the
  writer from ``--engine``;
- input dialect: the transformer discovered WRF-ness by importing
  wrf_preprocess's module-global ``_wrf_active`` flag inside process()
  and _find_reactions() -- a reverse dependency from the generic
  converter into a dialect module.

The transformer still honors that global when constructed without a
context (legacy callers, tests that drive wrf_preprocess directly); the
CLI passes a context and never touches the global.
"""

from __future__ import annotations

from dataclasses import dataclass

#: default dialect: true catalysts rewritten to three-body rows for loadability
CANTERA = "cantera"
#: equations kept verbatim; rate law runs over reactant-side coefficients
CHEMMECHSIM = "chemmechsim"


@dataclass(frozen=True)
class ConversionContext:
    """Dialect flags for one conversion run.

    Attributes
    ----------
    engine :
        Target-engine dialect (``cantera`` or ``chemmechsim``); decides the
        species-on-both-sides row treatment.
    wrf_input :
        The input text was gated as WRF-Chem KPP dialect by
        ``wrf_preprocess`` -- enables the WRF post-passes (bath-M promotion
        to native three-body, source-tagged reaction ids).
    """

    engine: str = CANTERA
    wrf_input: bool = False
    dialect: str = "auto"

    @property
    def rate_family(self) -> str:
        return ("wrf" if self.wrf_input else "geoschem") if self.dialect == "auto" else self.dialect

    @property
    def convert_catalysts(self) -> bool:
        """The cantera dialect rewrites true catalysts to three-body rows."""
        return self.engine != CHEMMECHSIM
