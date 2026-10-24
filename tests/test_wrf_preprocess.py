"""Tests for the WRF-Chem KPP dialect preprocessor (kpp_cantera_converter/wrf_preprocess.py)."""

from kpp_cantera_converter.wrf_preprocess import wrf_preprocess


def test_noop_for_geoschem():
    """Without WRF markers the pass must not touch the text at all."""
    text = "#DEFVAR\nO3 = 3O ;\n#EQUATIONS\nNO2 + OH = HNO3 : GCARR_ac(3.0d-12, -1500.0d0) ;\n"
    assert wrf_preprocess(text) == text


def test_dp_suffix_and_leading_dot():
    src = "{1} OH + CO = HO2 : 1.57D-13 + 3.54D-33*C_M*j(Pj_x) ;\n"
    out = wrf_preprocess(src)
    assert "1.57e-13 + 3.54e-33*M*j(Pj_x)" in out
    assert "_dp" not in out


def test_dp_without_digit_mantissa():
    src = "{2} A + hv = B : min(1.D-11,.20946_dp*j(Pj_O2)) ;\n"
    out = wrf_preprocess(src)
    assert "wrfphotcap(1.e-11,0.20946,Pj_O2)" in out
    assert "_dp" not in out and ".D-" not in out


def test_leading_dot_decimal():
    src = "{3} CH3O2 = .66 HCHO + .32 HO2 : peroxy(1,CH3O2,TEMP,C_M) ;\n"
    out = wrf_preprocess(src)
    assert "0.66 HCHO" in out and "0.32 HO2" in out


def test_host_scalar_aliases_rate_side_only():
    src = "{4} HO2+HO2+H2O=H2O2 : usr9( temp, c_m, c_h2o ) ;\n{5} X = 1.0 ;\n"
    out = wrf_preprocess(src)
    assert "usr9( TEMP, M, H2O )" in out
    # species declarations (no ':') stay untouched
    assert "X = 1.0" in out


def test_rjpleq_rewrite():
    src = "{6} N2O5 = NO3 + NO2 : RJPL(2.D-30,4.4_dp,1.4D-12,.7_dp,C_M,TEMP)/(3.D-27*exp(10990._dp/TEMP)) ;\n"
    out = wrf_preprocess(src)
    assert "RJPLEQ(2.e-30,4.4,1.4e-12,0.7,M,TEMP,3.e-27,10990" in out


def test_wrfh2o_rewrite():
    src = "{7} N2O5 + H2O = 2 HNO3 : 2.5D-22+C_H2O*1.8D-39*j(Pj_x) ;\n"
    out = wrf_preprocess(src)
    assert "wrfh2o(2.5e-22,1.8e-39)" in out
    # the mantissa must NOT be truncated at the exponent
    assert "wrfh2o(22," not in out


def test_directive_handling():
    src = (
        "#WRFCONFORM\n"
        "#INTEGRATOR WRF_conform/rosenbrock\n"
        "#HESSIAN OFF\n"
        "#STOICMAT OFF\n"
        "{1} A + B = C : ARR2(1.2D-12,300._dp,TEMP) ;\n"
    )
    out = wrf_preprocess(src)
    assert "#WRFCONFORM" not in out and "#HESSIAN" not in out and "#STOICMAT" not in out
    assert "#INTEGRATOR rosenbrock" in out
    # `300._dp` -> `300` (the kind suffix is stripped with its dot)
    assert "ARR2(1.2e-12,300,TEMP)" in out


def test_ignore_composition_reduced():
    src = "#DEFVAR\nISON = IGNORE + N ;\nM = IGNORE ;\n{1} A = B : usr9(TEMP,C_M,C_H2O) ;\n"
    out = wrf_preprocess(src)
    assert "ISON = IGNORE ;" in out and "M = IGNORE ;" in out


def test_inline_block_protected():
    src = (
        "#INLINE F90_RATES\n"
        "    REAL(KIND=dp) FUNCTION usr8( temp, c_m )\n"
        "    usr8 = 1.5e-13_dp * (1._dp + 6.e-7_dp*boltz*c_m*temp)\n"
        "#ENDINLINE\n"
        "{1} A = B : usr8(TEMP,C_M) ;\n"
    )
    out = wrf_preprocess(src)
    # Fortran body verbatim (still has _dp, still has c_m)
    assert "1.5e-13_dp * (1._dp + 6.e-7_dp*boltz*c_m*temp)" in out
    # the eqn rate IS aliased
    assert "usr8(TEMP,M)" in out


def test_directive_line_does_not_swallow_next_statement():
    """Regression (mozart): '#EQUATIONS' has no ';'; the buffered merge made the
    first photolysis row start with '#' and skip all fixes."""
    src = "#EQUATIONS\n{J001} M{ = O2} + hv = O + O : .20946_dp*j(Pj_o2) ;\n"
    out = wrf_preprocess(src)
    assert "0.20946*j(Pj_o2)" in out


def test_stoich_asterisk_equation_side_only():
    src = "{8} A = 0.67 * GLYALD : 5.4e-11_dp * vbs_yield(nume, den, vbs_ole2, vbs_c1) ;\n"
    out = wrf_preprocess(src)
    assert "0.67 GLYALD" in out
    # the rate's coefficient*call form is untouched
    assert "5.4e-11 * vbs_yield(" in out
