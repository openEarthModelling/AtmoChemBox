"""HetState: environmental state for heterogeneous/aqueous reactions.

HetState contains ONLY what Cantera cannot derive on its own.
Cantera already provides: T, P, all species concentrations, PI, AVO.
"""
from __future__ import annotations
from dataclasses import dataclass, field


@dataclass
class HetState:
    """Environmental state for heterogeneous/aqueous reactions."""

    # --- External inputs (caller provides) ---
    NUMDEN: float = 2.5e19
    SUNCOS: float = 1.0
    Area_SSA: float = 0.0
    AerRad: float = 1.0e-5
    xH2O: float = 0.0
    pHSSA: float = 5.0
    f_Alk_Dust: float = 0.0
    f_Alk_SALA: float = 0.0
    HCl_theta: float = 1.0
    HBr_theta: float = 1.0
    HNO3_theta: float = 1.0
    KHETI_SLA: float = 1.0
    f_Acid_SALA: float = 0.0
    f_Acid_SS: float = 0.0
    SSA_is_Nitrate: bool = False
    SSA_is_Chloride: bool = False
    frac_Br_Cld: float = 0.0

    # --- Internal/derived fields (set_het_state populates) ---
    Br_conc_SLA: float = field(default=0.0, repr=False)
    Cl_conc_SLA: float = field(default=0.0, repr=False)
    frac_Br_SLA: float = field(default=0.0, repr=False)
    frac_Cl_SLA: float = field(default=0.0, repr=False)


def set_het_state(het: HetState, gas) -> None:
    """Populate derived HetState fields from Cantera gas-phase concentrations.

    Placeholder: the simulator repo will implement mechanism-specific logic.
    """
    if gas is None:
        return
