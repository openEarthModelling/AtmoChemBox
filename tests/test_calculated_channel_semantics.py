"""'calculated' channels are DROPPED, not emitted as unrecognized rows.

MCMCalculatedDetector (the per-term catch-all) has emitted type 'calculated'
since the initial commit, and the pre-Phase-B dispatch chain had no branch
for that key — so calculated channels never produced output rows. Every
frozen mechanism was built with that semantics: mozart's R161/R162 MPAN
equilibrium pair (rate strings like ``1.1e-11*300/(TEMP*M)``) is absent from
mechanisms/mozart.yaml by design, and the pinned MCM chain carries zero
``type: calculated`` rows.

Phase B's RATE_CONFIG_BUILDERS fallback (unknown type -> A=0 'unrecognized'
row) silently reversed this: the 4 mozart-family YAMLs stopped being
byte-reproducible. This file pins the restored drop semantics — a channel
whose builder returns None is skipped, and a reaction whose channels are all
dropped emits no row at all.
"""

import logging

from kpp_cantera_converter.transformer import (
    KPPtoCanteraDictTransformer,
    RATE_CONFIG_BUILDERS,
)

CALCULATED_INFO = {
    "type": "calculated",  # exact shape MCMCalculatedDetector.detect() returns
    "params": {"equation": "1.1e-11*300/(T*M)"},
}

ARRHENIUS_INFO = {
    "type": "arrhenius",
    "params": {"A": 1.1e-11, "b": 0.0, "Ea_R": 0.0},
}


class TestCalculatedChannelDrop:
    def test_calculated_key_registered_and_drops(self):
        builder = RATE_CONFIG_BUILDERS.get("calculated")
        assert builder is not None, (
            "'calculated' must be a registered key: an unregistered type "
            "falls to the unrecognized fallback and is emitted as an A=0 "
            "row, which breaks the frozen-byte gates (mozart R161/R162)"
        )
        assert builder(CALCULATED_INFO, order=1) is None

    def test_stale_mcm_calculated_alias_removed(self):
        # the pre-rename key is dead (the detector emits 'calculated') and
        # must not linger as a second drop path
        assert "mcm-calculated" not in RATE_CONFIG_BUILDERS

    def test_all_dropped_channels_yield_no_configs(self, caplog):
        transformer = KPPtoCanteraDictTransformer()
        with caplog.at_level(logging.WARNING):
            configs = transformer._transform_rate_configs(
                [CALCULATED_INFO], order=2
            )
        assert configs == []
        assert "Dropping 'calculated'" in caplog.text

    def test_mixed_channel_reaction_keeps_surviving_channels(self, caplog):
        # a multi-channel reaction loses only the calculated channel; the
        # surviving channel keeps its position (no phantom row in between)
        transformer = KPPtoCanteraDictTransformer()
        with caplog.at_level(logging.WARNING):
            configs = transformer._transform_rate_configs(
                [ARRHENIUS_INFO, CALCULATED_INFO], order=1
            )
        assert len(configs) == 1
        assert configs[0]["type"] == "arrhenius"
        assert configs[0]["A"] == 1.1e-11
