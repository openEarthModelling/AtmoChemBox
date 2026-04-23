import pytest
from kpp_cantera_converter.custom_rates.geoschem_heterogeneous.rate_classes import (
    GCHetUptakeData, GCHetUptakeRate,
    GCHetHalideUptakeData, GCHetHalideUptakeRate,
    GCHetN2O5Data, GCHetN2O5Rate,
    GCHetIEPOXData, GCHetIEPOXRate,
    GCHetSulfateSeasaltData, GCHetSulfateSeasaltRate,
    GCHetAqueousData, GCHetAqueousRate,
)


class TestGCHetUptake:
    def test_data_update_returns_true_on_change(self):
        data = GCHetUptakeData()
        mock = type("G", (), {"T": 300.0})()
        assert data.update(mock) is True
        assert data.update(mock) is False

    def test_data_stores_temperature(self):
        data = GCHetUptakeData()
        mock = type("G", (), {"T": 310.0})()
        data.update(mock)
        assert data.T == 310.0


class TestGCHetHalideUptake:
    def test_data_update(self):
        data = GCHetHalideUptakeData()
        mock = type("G", (), {"T": 300.0})()
        assert data.update(mock) is True
        assert data.update(mock) is False


class TestGCHetN2O5:
    def test_data_update(self):
        data = GCHetN2O5Data()
        mock = type("G", (), {"T": 300.0})()
        assert data.update(mock) is True
        assert data.update(mock) is False


class TestGCHetIEPOX:
    def test_data_update(self):
        data = GCHetIEPOXData()
        mock = type("G", (), {"T": 300.0})()
        assert data.update(mock) is True
        assert data.update(mock) is False


class TestGCHetSulfateSeasalt:
    def test_data_update(self):
        data = GCHetSulfateSeasaltData()
        mock = type("G", (), {"T": 300.0})()
        assert data.update(mock) is True
        assert data.update(mock) is False


class TestGCHetAqueous:
    def test_data_update(self):
        data = GCHetAqueousData()
        mock = type("G", (), {"T": 300.0})()
        assert data.update(mock) is True
        assert data.update(mock) is False


def test_all_six_data_classes_exist():
    """All 6 data classes are importable."""
    from kpp_cantera_converter.custom_rates.geoschem_heterogeneous import (
        GCHetUptakeData, GCHetHalideUptakeData, GCHetN2O5Data,
        GCHetIEPOXData, GCHetSulfateSeasaltData, GCHetAqueousData,
    )
    assert all(cls is not None for cls in [
        GCHetUptakeData, GCHetHalideUptakeData, GCHetN2O5Data,
        GCHetIEPOXData, GCHetSulfateSeasaltData, GCHetAqueousData,
    ])
