"""ConversionContext: engine/input dialect flags travel explicitly.

Before this dataclass, dialect decisions were scattered: the writer got a
``convert_catalysts`` bool computed by the CLI, while the transformer
discovered WRF-ness by importing wrf_preprocess's module-global
``_wrf_active`` flag mid-pipeline (twice, inside process() and
_find_reactions()).  ConversionContext is the single object a driver
builds once and hands down, so dialect gates are visible in constructors.
"""

import dataclasses

import pytest

from kpp_cantera_converter.context import (
    CANTERA,
    CHEMMECHSIM,
    ConversionContext,
)


class TestDefaults:
    def test_default_engine_is_cantera(self):
        assert ConversionContext().engine == CANTERA

    def test_default_input_is_not_wrf(self):
        assert ConversionContext().wrf_input is False


class TestCatalystConversion:
    """The engine dialect's one writer-side switch (species-on-both-sides)."""

    def test_cantera_converts_catalysts(self):
        assert ConversionContext(engine=CANTERA).convert_catalysts is True

    def test_chemmechsim_keeps_rows_verbatim(self):
        assert ConversionContext(engine=CHEMMECHSIM).convert_catalysts is False


class TestImmutability:
    def test_frozen(self):
        ctx = ConversionContext()
        with pytest.raises(dataclasses.FrozenInstanceError):
            ctx.wrf_input = True
