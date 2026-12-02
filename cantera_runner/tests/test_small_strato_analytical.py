from cantera_runner.examples.small_strato.analytical import chapman_o3_ss, leighton_ratio


def test_chapman_o3_ss_known_value():
    # Validated against Run-1: [O2]=1.6969e16 -> [O3]_ss = 2.5153e12 (within 0.18%)
    val = chapman_o3_ss(1.6969e16, sun=1.0)
    assert abs(val - 2.5153e12) / 2.5153e12 < 1e-3


def test_chapman_o3_ss_linear_in_sun():
    # [O3]_ss carries a single SUN factor outside the sqrt -> linear in SUN
    base = chapman_o3_ss(1.7e16, sun=1.0)
    half = chapman_o3_ss(1.7e16, sun=0.5)
    assert abs(half - 0.5 * base) / base < 1e-12


def test_leighton_ratio_formula_exact():
    # Structural check with round numbers; k8=6.062e-15, k9=1.069e-11, k10=1.289e-2
    O3, O, sun = 1.0e12, 1.0e8, 1.0
    expected = 6.062e-15 * O3 / (1.069e-11 * O + 1.289e-2 * sun)
    got = leighton_ratio(O3, O, sun)
    assert abs(got - expected) <= 1e-15 * abs(expected)
