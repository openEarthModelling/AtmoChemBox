from cantera_sim.simulator import disable_reactions_by_kpp_id


class _MockGas:
    def __init__(self):
        self.multipliers = {}
    def set_multiplier(self, m, idx):
        self.multipliers[idx] = m


def test_disable_by_kpp_id_sets_zero_for_matching_indices():
    gas = _MockGas()
    note_indices = [1, 2, 3, 4, 5, 6, 7, 8, 9, 10]  # index i -> KPP id i+1
    disable_reactions_by_kpp_id(gas, note_indices, [5, 6, 7, 8, 9, 10])
    for idx in [4, 5, 6, 7, 8, 9]:  # KPP id 5..10 -> indices 4..9
        assert gas.multipliers[idx] == 0.0
    for idx in [0, 1, 2, 3]:  # KPP id 1..4 untouched
        assert idx not in gas.multipliers


def test_disable_noop_when_empty():
    gas = _MockGas()
    disable_reactions_by_kpp_id(gas, [1, 2, 3], [])
    assert gas.multipliers == {}


def test_disable_warns_on_missing_kpp_id(capsys):
    gas = _MockGas()
    disable_reactions_by_kpp_id(gas, [1, 2, 3], [99])
    captured = capsys.readouterr()
    assert gas.multipliers == {}
    assert "99" in captured.out
