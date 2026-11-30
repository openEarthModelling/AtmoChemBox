import types
from cantera_sim.environment import ConstantSunEnvironment, build_environment


def _fake_custom_rates():
    return types.SimpleNamespace(ENV_STATE={'sun': -1.0, 'zenith': 0.0})


def test_constant_sun_holds_fixed_value_across_time():
    mod = _fake_custom_rates()
    env = ConstantSunEnvironment(sun_value=0.7, custom_rates_module=mod)
    for t in [0.0, 43200.0, 64800.0, 86400.0, 129600.0]:
        env.update(t, gas=None)
        assert mod.ENV_STATE['sun'] == 0.7


def test_build_environment_constant():
    mod = _fake_custom_rates()
    env = build_environment({'type': 'constant', 'sun_value': 1.0}, custom_rates_module=mod)
    assert isinstance(env, ConstantSunEnvironment)


def test_build_environment_diurnal_default():
    from cantera_sim.environment import MCMDiurnalEnvironment
    env = build_environment(None)
    assert isinstance(env, MCMDiurnalEnvironment)


def test_build_environment_unknown_type_raises():
    import pytest
    with pytest.raises(ValueError):
        build_environment({'type': 'lunar'})
