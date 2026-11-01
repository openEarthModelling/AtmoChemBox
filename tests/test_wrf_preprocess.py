"""Tests for the WRF-Chem KPP dialect preprocessor (kpp_cantera_converter/wrf_preprocess.py)."""

import pytest

from kpp_cantera_converter.kpp_aggregator import aggregate_kpp_files
from kpp_cantera_converter.wrf_preprocess import wrf_fix_includes, wrf_preprocess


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
    # AIR deref absorbs the fold too: O2 mass action * j is the exact row
    assert "O2 + hv = O + O : j(Pj_o2)" in out


def test_stoich_asterisk_equation_side_only():
    src = "{8} A = 0.67 * GLYALD : 5.4e-11_dp * vbs_yield(nume, den, vbs_ole2, vbs_c1) ;\n"
    out = wrf_preprocess(src)
    assert "0.67 GLYALD" in out
    # the rate's coefficient*call form is untouched
    assert "5.4e-11 * vbs_yield(" in out


# ---------------------------------------------------------------------------
# O(+O2)+M quadratic air-density rows (the O3-formation dead-row class)
# ---------------------------------------------------------------------------

def test_cm_quadratic_doubles_m_reactant_and_drops_cm():
    """mozart T001: M{=O2} is the carrier, the explicit C_M the quadratic air
    factor — `O + O2 + M` with the fold stripped (exact vs the integrator)."""
    line = "{T001} O + M{ = O2}         = O3  : 0.20946*(C_M *6.00e-34_dp*(TEMP/300._dp)**(-2.3_dp)) ;\n"
    out = wrf_preprocess(line)
    assert "O + O2 + M= O3" in out
    assert "C_M" not in out
    assert "0.20946" not in out
    assert "(6.00e-34*(TEMP/300)**(-2.3))" in out


def test_cm_quadratic_saprc_arr_form():
    line = "{2} O3P + M {O2+air} = O3 : 0.20946e0*C_M*ARR(5.68D-34,0.0_dp,-2.80_dp,TEMP) ;\n"
    out = wrf_preprocess(line)
    assert "O3P + O2 + M= O3" in out
    assert "ARR(5.68e-34,0.0,-2.80,TEMP)" in out
    assert "0.20946" not in out


def test_cm_quadratic_cbmz_arr3ms_form():
    """cbmz {023}: ARR3MS(a,b,TEMP,C_M) == C_M*a*(T/300)^-b -> ARR(a, 0, -b, TEMP).
    Both M and C_M spellings of the last argument occur in the wild."""
    line = "{023:003} O3P+M{+O2} = O3                              : .21*ARR3MS(6.0D-34,2.3_dp,TEMP,C_M) ;\n"
    out = wrf_preprocess(line)
    assert "O3P+O2 + M= O3" in out
    assert "ARR3MS" not in out
    assert "ARR(6.0e-34, 0.0, -2.3, TEMP)" in out
    assert "0.21" not in out


def test_cm_quadratic_cbmz_arr3ms_bare_m_variant():
    line = "{021:002} O3P+M = O3 : 0.21*ARR3MS(6.0e-34,2.3,TEMP,M) ;\n"
    out = wrf_preprocess(line)
    # bare M becomes the O2 carrier (single fold); ARR3MS's M argument keeps
    # the quadratic air factor as the synthesized + M
    assert "O3P+O2 + M= O3" in out
    assert "ARR(6.0e-34, 0.0, -2.3, TEMP)" in out
    assert "0.21" not in out


def test_cm_quadratic_leaves_falloff_brace_rows_alone():
    """{+M} third-body annotations on pressure-dependent-law rows are comments,
    not reactants: the braces are stripped (both equation sides) but no M
    reactant is synthesized (the C_M aliasing to M on the rate side still
    applies as before)."""
    line = "{30} NO2 + OH {+M} = HNO3 : TROE2(C_M,TEMP,.933_dp,2.85D-30,-2.67_dp,3.13D-11,363._dp);\n"
    out = wrf_preprocess(line)
    assert "NO2 + OH = HNO3 : TROE2(M,TEMP" in out
    assert "2 M" not in out


# ---------------------------------------------------------------------------
# collider braces and annotated third bodies (cbm4 / cb05_sorg_aq)
# ---------------------------------------------------------------------------

def test_braces_stripped_both_sides_documentation_rows():
    """Documentation braces vanish from both equation sides; the photolysis row
    keeps its j() rate with NO fixed-O2 factor folded in, and plain rows keep
    their ARR2 rate."""
    src = (
        "{07:J07} HCHO+hv{+2 O2}= 2 HO2+CO             :  j(pj_ch2or) ;\n"
        "<  R3>  O3   + NO          = NO2      {+ O2}          : ARR2(3.0D-12, 1500.0_dp, TEMP);\n"
    )
    out = wrf_preprocess(src)
    # statement-leading {NN:NN} tags become <NN:NN> labels (Batch8 ids)
    assert "<07:J07>" in out
    assert "{+2 O2}" not in out and "{+ O2}" not in out
    assert "HCHO+hv= 2 HO2+CO" in out
    assert "j(Pj_ch2or)" in out
    assert "ARR2(3.0e-12, 1500.0, TEMP)" in out


def test_cbm4_label_and_brace_documentation_row():
    """cbm4 {12:01}: the leading {NN:NN} tag becomes a <NN:NN> label (must not
    break the statement parser) while the species-attached {+O2+M} is documentation —
    cbm4 folds [O2][M] into the numeric constant (A = 1.4e3 is a folded
    pseudo-first-order rate, far above any termolecular A), so braces strip and
    nothing is synthesized or folded."""
    line = "{12:01} O{+O2+M}=O3                           :  ARR2(1.4D+3, 1175.0_dp,TEMP) ;\n"
    out = wrf_preprocess(line)
    assert "<12:01> O=O3" in out
    assert "{+O2+M}" not in out
    assert "ARR2(1.4e+3, 1175.0,TEMP)" in out


def test_cb05_o_atom_quadratic_cm_row():
    """cb05 R2: 0.21*C_M*C_M*ARR(...) — one C_M consumed by the O2 carrier
    (fold stripped), the other synthesized as the + M bath reactant."""
    line = ("<  R2>  O   {+ O2    + M}  = O3       {+ M}           : "
            "0.21*C_M*C_M*ARR(6.0D-34, 0.0_dp, -2.4_dp, TEMP);\n")
    out = wrf_preprocess(line)
    assert "{" not in out
    assert "O + O2 + M= O3" in out
    assert "C_M" not in out
    assert "ARR(6.0e-34, 0.0, -2.4, TEMP)" in out


# ---------------------------------------------------------------------------
# photolysis channel casing (cbm4 all-lowercase / crimech + cri_mosaic mixed)
# The WRF host TUV-x table keys channels Pj_<name>; a lowercase or mixed-case
# spelling in the .eqn made the box driver fail with 'no TUV-x J value for
# channels'.
# ---------------------------------------------------------------------------

def test_photolysis_channel_casing_cbm4_all_lowercase():
    """cbm4 spells every photolysis channel lowercase (j(pj_no2), ...); the
    leading token is canonicalized to Pj_ with the remainder's case preserved."""
    src = ("{001:J01} NO2 + hv = NO + O : 0.9_dp*j(pj_no2) ;\n"
           "{002:J02} O3 + hv = O1D + O2 : j(pj_o31d) ;\n"
           "{022:J22} HOCH2CHO+hv=HCHO+CO+HO2+HO2 : 9.64_dp*j(pj_ch2or) ;\n")
    out = wrf_preprocess(src)
    assert "j(Pj_no2)" in out and "j(Pj_o31d)" in out and "j(Pj_ch2or)" in out
    assert "pj_" not in out
    assert "0.9*j(Pj_no2)" in out and "9.64*j(Pj_ch2or)" in out


def test_photolysis_channel_casing_mixed_file():
    """crimech/cri_mosaic mix Pj_ch2or and pj_ch2or in one file: every row must
    come out Pj_ch2or, and the already-canonical rows stay untouched."""
    src = ("{009:J09} HCHO+hv=CO+HO2+HO2 : j(Pj_ch2or) ;\n"
           "{022:J22} HOCH2CHO+hv=HCHO+CO+HO2+HO2 : 9.64_dp*j(pj_ch2or) ;\n")
    out = wrf_preprocess(src)
    assert out.count("j(Pj_ch2or)") == 2
    assert "pj_" not in out and "9.64*j(Pj_ch2or)" in out


def test_photolysis_channel_casing_idempotent_and_feeds_wrfphotcap():
    """The rewrite is idempotent, and the min()-to-wrfphotcap rewrite receives
    the canonical channel argument."""
    src = "{41} H2O2 + hv = 2 OH : min(1.0D-08,0.5_dp*j(pj_h2o2)) ;\n"
    out = wrf_preprocess(src)
    assert "wrfphotcap(1.0e-08,0.5,Pj_h2o2)" in out
    assert wrf_preprocess(out) == out


def test_photolysis_channel_casing_non_channel_j_args_untouched():
    """j() arguments that are not Pj_*/pj_* channels (MCM numeric indices, bare
    names, PJ_-style tokens outside the j( call) pass through untouched."""
    src = "{43} X + hv = Y : j(7) ;\n{44} A + hv = B : 0.5*j(CH) ;\n"
    out = wrf_preprocess(src)
    assert "j(7)" in out and "j(CH)" in out


def test_cb05_no_no_m_row_folds_trailing_coef():
    """cb05 R22: the weighted-M brace names the O2 carrier — trailing *0.21*C_M
    becomes real [O2] mass action (fold stripped, C_M dropped), no M left."""
    line = ("< R22>  NO   + NO {+0.21M} = 2 NO2                    : "
            "ARR2(3.3D-39, -530.0_dp, TEMP)*0.21*C_M; \n")
    out = wrf_preprocess(line)
    assert "{+0.21M}" not in out
    assert "NO   + NO + O2= 2 NO2" in out
    assert "ARR2(3.3e-39, -530.0, TEMP)" in out
    assert "0.21" not in out and "C_M" not in out


def test_annotated_braces_leave_sum_and_law_rows_alone():
    """Only plain-Arrhenius single-term rows mine braces: pressure-dependent laws
    (TROE families carrying their own C_M argument), rows with an explicit M
    reactant, and multi-channel sums keep the documented semantics (braces are
    still stripped as comments)."""
    src = (
        "{53:015} OH+OH{+M}=H2O2{+M} : TROE( 6.90e-31_dp , 1.0_dp , 2.60e-11_dp , 0.0_dp , TEMP, C_M) ;\n"
        "{041:003} O1D_CB4+M{=O2,N2}=O{+O2,N2} : .79_dp*ARR2(2.1e-11_dp, -115.0_dp, TEMP) +  .21_dp*ARR2(3.2e-11_dp, -70.0_dp, TEMP);\n"
        "{033:010} HO2+HO2=H2O2{+O2} : (2.3D-13*EXP(600./TEMP) + 1.7D-33* C_M *EXP(1000./TEMP)) ;\n"
    )
    out = wrf_preprocess(src)
    assert "OH+OH=H2O2 : TROE( 6.90e-31 , 1.0 , 2.60e-11 , 0.0 , TEMP, M)" in out
    assert "O1D_CB4+M=O : 0.79*ARR2(2.1e-11, -115.0, TEMP)" in out
    assert "HO2+HO2=H2O2 : (2.3e-13*EXP(600./TEMP) + 1.7e-33* M *EXP(1000./TEMP))" in out
    assert "+ M" not in out
    assert "+ 2 M" not in out


# ---------------------------------------------------------------------------
# numeric pins: the derived (folded) rates through the solver registry dispatch
# ---------------------------------------------------------------------------

def _resolve_rate(out: str) -> list:
    """Run a preprocessed statement's rate through the solver's registry path."""
    import re

    from kpp_cantera_converter.parsers.rate_solver import RateEquationSolver

    rate_str = re.search(r":\s*([^;]+);", out).group(1).strip()
    return RateEquationSolver().resolve_geoschem_rate(rate_str)


def test_cbm4_o_row_pseudo_first_order_pin():
    """A = 1.4e3 with Ea_R = -1175 K in the real cbm4 context (PAN decay row
    trips the whole-file stock flip): k(298) = 7.2e4 1/s, the folded
    6e-34*(300/T)^2.4*[O2][M] pseudo-first-order rate. No 0.21 fold, no
    synthesized M reactant."""
    src = ("{50:39} PAN=C2O3+NO2 : ARR2(9.4D+16, -14000.0_dp,TEMP) ;\n"
           "{12:01} O{+O2+M}=O3 : ARR2(1.4D+3, 1175.0_dp,TEMP) ;\n")
    out = wrf_preprocess(src)
    # _resolve_rate resolves one statement: isolate the (already flipped) O row
    o_stmt = next(l for l in out.splitlines() if l.startswith("<12:01>"))
    o_row = _resolve_rate(o_stmt)[0]
    assert o_row["type"] == "arrhenius"
    assert o_row["params"]["A"] == pytest.approx(1.4e3)
    assert o_row["params"]["b"] == 0.0
    assert o_row["params"]["Ea_R"] == pytest.approx(-1175.0)


def test_cb05_o_row_folded_a_pin():
    """ARR(a,b,c,T) = a*exp(-b/T)*(T/300)^c -> A' = 0.21*6.0e-34*300**2.4,
    b' = -2.4, Ea = 0; the 0.21 rides in via the registry coef fold."""
    out = wrf_preprocess(
        "<  R2>  O   {+ O2    + M}  = O3       {+ M}  : "
        "0.21*C_M*C_M*ARR(6.0D-34, 0.0_dp, -2.4_dp, TEMP);\n")
    cfg = _resolve_rate(out)
    assert cfg[0]["type"] == "arrhenius"
    assert cfg[0]["params"]["A"] == pytest.approx(0.21 * 6.0e-34 * 300.0 ** 2.4)
    assert cfg[0]["params"]["b"] == pytest.approx(-2.4)
    assert cfg[0]["params"]["Ea_R"] == 0.0


def test_cb05_no_no_row_folded_a_pin():
    """Folded A = 0.21*3.3e-39 = 6.93e-40 — the cb05 sibling of racm's pinned
    6.9122e-40 = 0.20946*3.3e-39 NO+NO row."""
    out = wrf_preprocess(
        "< R22>  NO   + NO {+0.21M} = 2 NO2 : ARR2(3.3D-39, -530.0_dp, TEMP)*0.21*C_M; \n")
    cfg = _resolve_rate(out)
    assert cfg[0]["type"] == "arrhenius"
    assert cfg[0]["params"]["A"] == pytest.approx(0.21 * 3.3e-39)
    assert cfg[0]["params"]["b"] == 0.0
    assert cfg[0]["params"]["Ea_R"] == pytest.approx(-530.0)


# ---------------------------------------------------------------------------
# bare '#include atoms' include alias (cbm4) — pre-aggregation helper
# ---------------------------------------------------------------------------

def test_bare_atoms_include_aliased_when_only_atoms_red_exists(tmp_path):
    """cbm4 spells `#include atoms` but ships only `atoms_red` (the spelling
    every other WRF mechanism uses): the bare include is aliased so the
    aggregator's #INCLUDE expansion finds the element list; the atoms_red
    spelling itself passes through unchanged."""
    (tmp_path / "atoms_red").write_text("#ATOMS\nH {1 Hydrogen};\n#ENDATOMS\n")
    src = "#include atoms\n#include ./cbm4.spc\n"
    out = wrf_fix_includes(src, str(tmp_path))
    assert "#include atoms_red\n#include ./cbm4.spc" in out
    assert "#include atoms\n" not in out
    assert wrf_fix_includes("#include atoms_red\n", str(tmp_path)) == "#include atoms_red\n"


def test_bare_atoms_include_passthrough_when_atoms_exists(tmp_path):
    """Whenever the file named on the line exists, both spellings are untouched."""
    (tmp_path / "atoms").write_text("#ATOMS\nH {1 Hydrogen};\n#ENDATOMS\n")
    (tmp_path / "atoms_red").write_text("#ATOMS\nX {99};\n#ENDATOMS\n")
    src = "#include atoms\n#include atoms_red\n"
    assert wrf_fix_includes(src, str(tmp_path)) == src


def test_bare_atoms_include_untouched_when_neither_file_exists(tmp_path):
    """GEOS-Chem keeps its graceful skip: without an atoms_red fallback the
    missing-file include line is left for the aggregator to warn about."""
    src = "#include atoms\n"
    assert wrf_fix_includes(src, str(tmp_path)) == src


def test_aggregator_resolves_cbm4_atoms_include(tmp_path, recwarn):
    """End-to-end through aggregate_kpp_files: the aliased include expands
    atoms_red's content and no missing-file warning fires."""
    (tmp_path / "atoms_red").write_text("#ATOMS\nH {1 Hydrogen};\n#ENDATOMS\n")
    (tmp_path / "mech.def").write_text("#include atoms\nX = IGNORE ;\n")
    kpp_content, _, _ = aggregate_kpp_files(str(tmp_path / "mech.def"))
    assert "#ATOMS" in kpp_content and "#ENDATOMS" in kpp_content
    assert "H {1 Hydrogen}" in kpp_content
    assert not [w for w in recwarn.list if "Included file not found" in str(w.message)]


def test_spaced_directive_collapsed():
    """CESM-exported mechanisms spell directives with a space (`# EQUATIONS `,
    t1_mozcart.eqn line 8): the join lets the grammar's #KEYWORD terminal match."""
    src = ("#DEFVAR\nX = IGNORE ;\n# EQUATIONS \n"
           "{1} OH + CO = HO2 : usr9( temp, c_m, c_h2o ) ;\n")
    out = wrf_preprocess(src)
    assert "#EQUATIONS" in out
    assert "# EQUATIONS" not in out


def test_equations_empty_brace_directive_stripped():
    """racm-family .eqn line 1 is `#EQUATIONS {}` — a trailing empty brace.
    The grammar's COMMENT rule (`\\{(?![+-]\\s*M\\s*\\})[^{][\\s\\S]*?\\}`)
    takes the closing `}` as its required first body character, so the comment
    runs on to the NEXT `}` in the file. Before Batch8 that was the first
    statement tag's own `{001:J01}` (tags were comments — the swallow ended
    zero statements in, by coincidence); with tags rewritten to `<001:J01>`
    labels the comment ran through row 56's `{fixed H2 ...}` tail, deleting
    the photolysis block (R001-R056) in all 11 racm-family mechanisms. The
    `{}` is an empty trailing comment: strip it."""
    src = ("#EQUATIONS {}\n"
           "{001:J01} NO2+hv=O3P+NO : j(Pj_no2) ;\n"
           "{056:033} HO+NO2=HNO3 : 5.31D-7_dp ;{fixed H2 Novelli '99}\n")
    out = wrf_preprocess(src)
    assert "#EQUATIONS {}\n" not in out
    # The photolysis row keeps its rewritten label and its own statement.
    assert "<001:J01> NO2+hv=O3P+NO" in out
    assert "<056:033> HO+NO2=HNO3" in out


def test_rate_side_brace_comment_stripped():
    """crimech/cri S18 annotates the rate with a brace-enclosed alternative-rate
    comment (`{ARR2(1.9d13,8661,TEMP)}`): KPP treats it as a comment, so it must
    not reach the grammar — left in, it parsed as a SECOND function call and the
    row was emitted as two duplicate channels, doubling the loss rate."""
    src = ("{631:S18} CH3SO2 = SO2 + CH3OO :\t\tARR2(5.0d13,9673._dp,temp) "
           "{ARR2(1.9d13,8661._dp,temp)} ;\n")
    out = wrf_preprocess(src)
    assert out.count("ARR2(") == 1
    assert "1.9e13" not in out
    assert "ARR2(5.0e13,9673,TEMP)" in out


def test_stray_paren_semicolon_dropped():
    """saprc99_mosaic_8bin_vbs2_aq row {237} carries a stray `;)` after the
    rate (`Keff(...) ;) ;`): the first ';' ends the statement and the bare ')'
    remnant matches no grammar terminal (UnexpectedCharacters at that column) —
    drop the remnant so the row parses as a plain Keff falloff statement."""
    src = ("{237} ISOPRENE + O3 = biog1_c + ISOPRENE + O3          : "
           "Keff(7.86D-15,1912.0_dp,0.0_dp,TEMP,nume,den,0.0019_dp,0.0038_dp) ;) ;\n")
    out = wrf_preprocess(src)
    assert out.count(";") == 1
    assert out.count(")") == 1
    assert "Keff(7.86e-15,1912.0,0.0,TEMP,nume,den,0.0019,0.0038)" in out


def test_cesium_m_rate_row_m_reactant_cancelled():
    """t1_mozcart's CESM '*_M' rows (`HO2NO2+M=HO2+NO2+M : usr_HO2NO2_M(temp,
    c_m)`) divide the rate by [M] precisely because the row lists M as an
    explicit reactant ("if M is included in reactants, must divide TROEE
    function by [M]"): the products cancel to the bare law, so the equation
    must lose its M tokens — otherwise the falloff's internal [M] AND the
    mass action would both apply the air-density power."""
    src = ("{0} X + hv = Y : j(Pj_x) ;\n"
           "{102:7742} HO2NO2+M=HO2+NO2+M : usr_HO2NO2_M( temp, c_m ) ;\n"
           "{197} MCO3+NO2+M=MPAN+M : usr_MCO3_NO2( temp, c_m ) ;\n")
    out = wrf_preprocess(src)
    assert "<102:7742> HO2NO2=HO2+NO2" in out
    assert "usr_HO2NO2_M( TEMP, M )" in out
    assert "<197> MCO3+NO2=MPAN" in out
    # the non-_M usr row keeps its (M-free) equation untouched
    assert "<0> X + hv = Y" in out


def test_saprc99_o_formation_order3_in_air_pin():
    """saprc99 rxn-2 O-formation (`O3P + M {O2+air} = O3 :
    0.20946e0*C_M*ARR(5.68D-34,0.0_dp,-2.80_dp,TEMP)`): the row is quadratic in
    air — the M token dereferences to the real O2 carrier and the explicit C_M
    stays as the promoted M bath (`O3P + O2 + M => O3 + M`, order 3) with A
    unfolded: the 0.20946 lives in the [O2]/[M] split, not in A.
    Pin: A = 5.68e-34*300^2.8 for the regenerated
    mechanisms/wrf_chem_v4.8.0/saprc99.yaml."""
    out = wrf_preprocess(
        "{2} O3P + M {O2+air} = O3 : "
        "0.20946e0*C_M*ARR(5.68D-34,0.0_dp,-2.80_dp,TEMP) ;\n")
    cfg = _resolve_rate(out)
    assert "O3P + O2 + M= O3" in out
    assert cfg[0]["type"] == "arrhenius"
    assert cfg[0]["params"]["A"] == pytest.approx(5.68e-34 * 300.0 ** 2.8)
    assert cfg[0]["params"]["b"] == pytest.approx(-2.8)
    assert cfg[0]["params"]["Ea_R"] == 0.0


def test_slash_comment_lines_do_not_trap_directives():
    """t1_mozcart's CESM tag header (`// Tag created ...` lines) precedes the
    `# EQUATIONS ` directive: comment-only lines must not fill the statement
    buffer, or the directive merges into the blob and the '#' guard misses it
    (the grammar ignores // comment lines at top level)."""
    src = ("// Tag created from branch : T1mozcart\n"
           "// Comments for this tag follow:\n"
           "# EQUATIONS \n"
           "{1} OH + CO = HO2 : usr9( temp, c_m, c_h2o ) ;\n")
    out = wrf_preprocess(src)
    assert "#EQUATIONS" in out and "# EQUATIONS" not in out
    assert "// Tag created from branch : T1mozcart" in out


# --- stock-dialect ARR2 (cbm4) ------------------------------------------------------

def test_stock_arr2_dialect_flip():
    """cbm4's PAN/O-formation rows: whole-file B-sign flip when the stock
    fingerprint (B <= -2000 with A >= 1e6) is present."""
    src = (
        "{50:39} PAN=C2O3+NO2 : ARR2(9.4D+16, -14000.0_dp,TEMP) ;\n"
        "{12:01} O{+O2+M}=O3 : ARR2(1.4D+3, 1175.0_dp,TEMP) ;\n"
        "{13:02} O3+NO=NO2 : ARR2(1.8D-12, -1370.0_dp,TEMP) ;\n"
    )
    out = wrf_preprocess(src)
    assert "ARR2(9.4e+16, 14000.0" in out      # -14000 -> +14000 (Ea/R = +14000)
    assert "ARR2(1.4e+3, -1175.0" in out       # +1175 -> -1175 (braces: documentation, no fold)
    assert "ARR2(1.8e-12, 1370.0" in out       # -1370 -> +1370


def test_conform_arr2_dialect_not_flipped():
    """radm2/cb05-style small-|B| negative-T-dependence rows stay conform."""
    src = "{4} HO2+NO=NO2+OH : ARR2(3.7D-12, -240.0_dp, TEMP) ;\n"
    out = wrf_preprocess(src)
    assert "ARR2(3.7e-12, -240.0" in out


def test_stock_detector_a_threshold_spares_crimech():
    """crimech's SO3 row (B=-6830.6 but A=3.9e-41) must NOT trip the flip."""
    src = "{134:039} SO3+H2O+H2O=H2SO4 : ARR2(3.9d-41,-6830.6_dp,TEMP) ;\n"
    out = wrf_preprocess(src)
    assert "ARR2(3.9e-41,-6830.6" in out
