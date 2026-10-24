"""Tests for the function call parser that extracts Fortran function calls
from KPP rate expression strings."""

import pytest
from kpp_cantera_converter.parsers.function_call_parser import (
    FunctionCall,
    _convert_d_notation,
    _parse_args,
    _find_function_calls,
    parse_rate_expression,
)


# ── _convert_d_notation ──────────────────────────────────────────────

class TestConvertDNotation:
    def test_lowercase_d(self):
        assert _convert_d_notation("3.00d-12") == "3.00e-12"

    def test_uppercase_d(self):
        # D is converted to lowercase e for consistency
        assert _convert_d_notation("3.00D-12") == "3.00e-12"

    def test_positive_exponent(self):
        assert _convert_d_notation("6.9d+33") == "6.9e+33"

    def test_zero_exponent(self):
        assert _convert_d_notation("2.1d0") == "2.1e0"

    def test_negative_exponent(self):
        assert _convert_d_notation("1.1d-12") == "1.1e-12"

    def test_already_e_notation_unchanged(self):
        assert _convert_d_notation("2.643E-10") == "2.643E-10"

    def test_plain_number_unchanged(self):
        assert _convert_d_notation("42.0") == "42.0"


# ── _parse_args ──────────────────────────────────────────────────────

class TestParseArgs:
    def test_two_args(self):
        result = _parse_args("3.00e-12, -1500.0e0")
        assert result == [3.00e-12, -1500.0]

    def test_single_arg(self):
        result = _parse_args("2.0")
        assert result == [2.0]

    def test_many_args(self):
        args = "6.9e-33,2.1e0,1.1e-12,-1.3e0,0.6e0"
        result = _parse_args(args)
        assert result == [6.9e-33, 2.1e0, 1.1e-12, -1.3e0, 0.6e0]

    def test_extra_spaces(self):
        result = _parse_args("  3.00e-12  ,  -1500.0e0  ")
        assert result == [3.00e-12, -1500.0]


# ── _find_function_calls ────────────────────────────────────────────

class TestFindFunctionCalls:
    def test_single_call(self):
        result = _find_function_calls("GCARR_ac(3.00e-12, -1500.0e0)")
        assert len(result) == 1
        assert result[0] == ("GCARR_ac", "3.00e-12, -1500.0e0", 1.0)

    def test_two_calls_sum(self):
        expr = "GCJPLPR_abab(6.9e-33,2.1e0) + GCJPLAC_ababac(6.9e-33,2.1e0)"
        result = _find_function_calls(expr)
        assert len(result) == 2
        assert result[0] == ("GCJPLPR_abab", "6.9e-33,2.1e0", 1.0)
        assert result[1] == ("GCJPLAC_ababac", "6.9e-33,2.1e0", 1.0)

    def test_scaled_call_coefficient(self):
        """WRF scaled photolysis: the multiplier is captured per call."""
        result = _find_function_calls("3.7*j(Pj_PAN)")
        assert result == [("j", "Pj_PAN", 3.7)]

    def test_photolysis(self):
        result = _find_function_calls("PHOTOL(2)")
        assert len(result) == 1
        assert result[0] == ("PHOTOL", "2", 1.0)

    def test_no_function_call(self):
        result = _find_function_calls("1.80e-12")
        assert len(result) == 0


# ── parse_rate_expression (integration) ─────────────────────────────

class TestParseRateExpression:
    def test_simple_constant(self):
        result = parse_rate_expression("1.80d-12")
        assert result == {"type": "constant", "value": 1.80e-12}

    def test_single_function_call(self):
        result = parse_rate_expression("GCARR_ac(3.00d-12, -1500.0d0)")
        assert result["type"] == "function_calls"
        assert len(result["calls"]) == 1
        call = result["calls"][0]
        assert call.name == "GCARR_ac"
        assert call.args == [3.00e-12, -1500.0]
        assert call.coef == 1.0
        assert call.raw_args == ("3.00e-12", "-1500.0e0")

    def test_multi_channel_sum(self):
        expr = (
            "GCJPLPR_abab(6.9d-33,2.1d0,1.1d-12,-1.3d0,0.6d0)"
            " + GCJPLAC_ababac(6.9d-33,2.1d0,1.1d-12,-1.3d0,1.85d-13,-6.5d1,0.6d0)"
        )
        result = parse_rate_expression(expr)
        assert result["type"] == "function_calls"
        assert len(result["calls"]) == 2
        assert result["operator"] == "+"

    def test_photolysis(self):
        result = parse_rate_expression("PHOTOL(2)")
        assert result["type"] == "photolysis"
        assert result["index"] == 2

    def test_negative_exponent(self):
        result = parse_rate_expression("GCARR_ac(1.20d-13, -2450.0d0)")
        assert result["calls"][0].args == [1.20e-13, -2450.0]

    def test_gcjplpr_abcabc(self):
        """7-argument function with mixed signs."""
        result = parse_rate_expression(
            "GCJPLPR_abcabc(9.05d-05, 3.4d0, -10900.0d0, 1.90d15, 0.3d0, -10900.0d0, 0.6d0)"
        )
        assert len(result["calls"][0].args) == 7
        assert result["calls"][0].args[0] == 9.05e-05
        assert result["calls"][0].args[3] == 1.90e15

    def test_trailing_semicolon_and_spaces(self):
        """Rate strings may have trailing ; and whitespace."""
        result = parse_rate_expression("  GCARR_ac(3.00d-12, -1500.0d0);  ")
        assert result["type"] == "function_calls"
        assert len(result["calls"]) == 1

    def test_no_function_call_is_constant(self):
        """A plain number without function call."""
        result = parse_rate_expression("2.643E-10")
        assert result["type"] == "constant"
        assert abs(result["value"] - 2.643e-10) < 1e-20

    def test_single_function_call_no_operator(self):
        """A single function call should have operator=None."""
        result = parse_rate_expression("GCARR_ac(3.00d-12, -1500.0d0)")
        assert result["operator"] is None
