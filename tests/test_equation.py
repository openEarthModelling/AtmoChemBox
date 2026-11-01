"""Equation value object: structural replaces substring string-surgery.

Pins the exact render format of transformer._find_reactions' equation
accumulation (format_species output + appended M/modifiers/(+M) markers),
so the channel loop can query `has_species('M')` structurally instead of
guessing with `' M ' not in s and not s.endswith(' M')`.
"""

from kpp_cantera_converter.equation import Equation


class TestParseRoundTrip:
    def test_plain_species(self):
        eq = Equation.parse("OH + CH4 => H2O + CH3O2")
        assert eq.render() == "OH + CH4 => H2O + CH3O2"

    def test_integer_and_float_coefficients(self):
        eq = Equation.parse("2 CH4 + 0.67 ICNOO => 1.5 ALD + 2 KET")
        assert eq.render() == "2 CH4 + 0.67 ICNOO => 1.5 ALD + 2 KET"

    def test_single_species_sides(self):
        eq = Equation.parse("O1D => O + O")
        assert eq.render() == "O1D => O + O"

    def test_kpp_net_consumption_product_side(self):
        # `A => B - 0.11 PAR`: PAR carries a negative product coefficient
        eq = Equation.parse("A => B - 0.11 PAR")
        assert eq.render() == "A => B - 0.11 PAR"
        assert eq.coefficient("PAR") == -0.11

    def test_leading_negative_term(self):
        eq = Equation.parse("- 0.11 PAR => X")
        assert eq.render() == "- 0.11 PAR => X"

    def test_falloff_marker_roundtrip(self):
        eq = Equation.parse("A + B (+M) => C + D (+M)")
        assert eq.render() == "A + B (+M) => C + D (+M)"

    def test_falloff_marker_spaced_form_normalized(self):
        # the transformer only ever emits "(+M)"; "(+ M)" is accepted on
        # parse and re-rendered in the canonical form
        eq = Equation.parse("A (+ M) => B (+ M)")
        assert eq.has_falloff_m()
        assert eq.render() == "A (+M) => B (+M)"


class TestStructuralQueries:
    def test_has_species_on_either_side(self):
        eq = Equation.parse("A + B => C + M")
        assert eq.has_species("M")
        assert eq.has_species("B")

    def test_substring_inside_name_is_not_the_species(self):
        # the old check `' M ' not in s` could not tell AM2 apart from M
        eq = Equation.parse("AM2 => X")
        assert not eq.has_species("M")
        assert eq.has_species("AM2")

    def test_coefficiented_m_counts_as_m(self):
        eq = Equation.parse("2 M => X")
        assert eq.has_species("M")

    def test_falloff_marker_is_not_species_m(self):
        eq = Equation.parse("A (+M) => B (+M)")
        assert eq.has_falloff_m()
        assert not eq.has_species("M")

    def test_no_falloff_marker(self):
        eq = Equation.parse("A + M => B + M")
        assert not eq.has_falloff_m()


class TestMutations:
    def test_add_species_both_sides(self):
        eq = Equation.parse("A + B => C")
        eq.add_species_both_sides("M")
        assert eq.render() == "A + B + M => C + M"

    def test_add_species_appends_after_existing_terms_in_order(self):
        eq = Equation.parse("A => B")
        eq.add_species_both_sides("M")
        eq.add_species_both_sides("OH")
        assert eq.render() == "A + M + OH => B + M + OH"

    def test_add_falloff_m(self):
        eq = Equation.parse("A + B => C")
        eq.add_falloff_m()
        assert eq.render() == "A + B (+M) => C (+M)"
        assert eq.has_falloff_m()

    def test_marker_and_m_together(self):
        eq = Equation.parse("A => B")
        eq.add_species_both_sides("M")
        eq.add_falloff_m()
        assert eq.render() == "A + M (+M) => B + M (+M)"
