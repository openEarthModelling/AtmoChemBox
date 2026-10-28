"""Tests for scripts/plot_mcm_vs_wrf.py — figure 2 helpers.

masked_ratio pins the two masks of the ratio view (night via day_mask, the
MCM noise floor at 1e-3 x its 4-day max) and day_mean pins the bias-CSV fact
that the day-mean runs over exactly the unmasked daylight save-points of the
UN-clipped ratio (the 30 x 15 = 450-row figure_mcm_vs_wrf_bias.csv contract).
"""

import importlib
import os
import sys

import numpy as np
import pytest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "scripts"))
mcm_vs_wrf = importlib.import_module("plot_mcm_vs_wrf")


def _t():
    """The 600 s saveat grid of the box runs, in hours (577 points over 96 h)."""
    return np.arange(0.0, 96.0 * 6.0 + 1.0) / 6.0


class TestMaskedRatio:
    def test_unmasked_region_finite_and_exact(self):
        t = _t()
        day = np.ones_like(t, dtype=bool)
        mcm = np.full_like(t, 1e-8)
        mech = mcm * (1.0 + 0.5 * np.sin(t * 2.0 * np.pi / 24.0))
        mech[3] = 0.0                       # a zero ratio is finite, not masked
        r = mcm_vs_wrf.masked_ratio(t, mech, mcm, day)
        assert np.isfinite(r).all()
        assert np.allclose(r, mech / mcm)
        assert r[3] == 0.0

    def test_masks_mcm_below_noise_floor(self):
        t = _t()
        day = np.ones_like(t, dtype=bool)
        mcm = np.full_like(t, 1e-7)
        mcm[10] = 1e-6                       # the 4-day max -> floor = 1e-9
        mcm[5] = 1e-12                       # two decades below the floor
        mcm[7] = 1e-9                        # exactly at the floor: kept
        mech = np.full_like(t, 2e-7)
        r = mcm_vs_wrf.masked_ratio(t, mech, mcm, day)
        assert np.isnan(r[5])
        assert r[7] == pytest.approx(2e-7 / 1e-9)
        keep = np.ones(len(t), dtype=bool)
        keep[5] = False
        assert np.isfinite(r[keep]).all()

    def test_day_mask_excludes_night(self):
        t = _t()
        day = np.ones_like(t, dtype=bool)
        night = np.arange(0, 12)             # the first two night hours
        day[night] = False
        mcm = np.full_like(t, 1e-8)
        r = mcm_vs_wrf.masked_ratio(t, 2.0 * mcm, mcm, day)
        assert np.isnan(r[night]).all()
        assert np.isfinite(r[day]).all()
        assert np.allclose(r[day], 2.0)

    def test_all_masked_returns_all_nan(self):
        t = _t()
        night = np.zeros(len(t), dtype=bool)
        r = mcm_vs_wrf.masked_ratio(t, np.ones_like(t), np.ones_like(t), night)
        assert np.isnan(r).all()


def test_daylight_mask_complements_night_bands():
    t = np.arange(0.0, 49.0)
    m = mcm_vs_wrf.daylight_mask(t, [(10.0, 20.0)])
    inside = (t > 10.0) & (t < 20.0)
    assert not m[inside].any()
    assert m[~inside].all()
    # band edges are the dawn/dusk transitions themselves: half-open night
    # intervals keep them as the first/last daylight save-points
    assert m[t == 10.0].all() and m[t == 20.0].all()


def test_day_mean_over_unmasked_daylight_only():
    r = np.array([2.0, np.nan, 0.5, np.nan, 4.0])
    assert mcm_vs_wrf.day_mean(r) == pytest.approx((2.0 + 0.5 + 4.0) / 3.0)


def test_day_mean_all_masked_is_none():
    assert mcm_vs_wrf.day_mean(np.array([np.nan, np.nan])) is None


def test_bias_mean_uses_unclipped_masked_ratio():
    # mech = 2 x MCM everywhere above the floor -> mean exactly 2 and
    # bias_pct exactly 100, at points a log rendering would have clipped
    t = _t()
    mcm = np.full_like(t, 1e-8)
    mcm[::50] = 1e-13                       # sub-floor points are masked out
    day = np.ones_like(t, dtype=bool)
    day[::7] = False                        # night points are masked out
    r = mcm_vs_wrf.masked_ratio(t, 2.0 * mcm, mcm, day)
    mean = mcm_vs_wrf.day_mean(r)
    assert mean == pytest.approx(2.0)
    assert (mean - 1.0) * 100.0 == pytest.approx(100.0)
