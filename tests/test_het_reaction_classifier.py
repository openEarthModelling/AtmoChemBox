"""Tests for heterogeneous reaction pre-check in rate_solver."""

from kpp_cantera_converter.parsers.rate_solver import _is_heterogeneous


class TestGasPhaseClassification:
    """Reactions that should NOT be classified as heterogeneous."""

    def test_gas_phase_arrhenius(self):
        assert not _is_heterogeneous("1.8e-12 * exp(-180/T)")

    def test_gas_phase_function_call(self):
        assert not _is_heterogeneous("GCARR_ac(3.00e-12, -1500.0)")

    def test_gas_phase_photolysis(self):
        assert not _is_heterogeneous("PHOTOL(2)")


class TestHeterogeneousFunctionClassification:
    """Reactions that SHOULD be classified as heterogeneous."""

    def test_het_state_function(self):
        assert _is_heterogeneous("HO2uptk1stOrd( State_Het )")

    def test_het_state_function_with_args(self):
        assert _is_heterogeneous("IuptkBySulf1stOrd( SR_MW(ind_HI), 0.10, State_Het )")

    def test_het_state_function_multichannel(self):
        rate = "HOClUptkByHSO3m( State_Het ) + HOClUptkBySO3mm( State_Het ) + SRHOCl"
        assert _is_heterogeneous(rate)


class TestArrayPatternClassification:
    """K_MT and K_CLD array patterns."""

    def test_k_mt_pattern(self):
        assert _is_heterogeneous("K_MT(1)")

    def test_k_cld_pattern(self):
        assert _is_heterogeneous("K_CLD(3)")


class TestKMdlBareNameClassification:
    """K_MDL — 14.8.0 cloud methanediol, a BARE rate name with no call
    parens (fullchem.eqn :506 ``CH2O = MDL : K_MDL;``)."""

    def test_k_mdl_bare(self):
        assert _is_heterogeneous("K_MDL")

    def test_k_mdl_with_trailing_semicolon(self):
        # the raw statement tail as the KPP parser hands it over
        assert _is_heterogeneous("K_MDL;")

    def test_k_mdl_case_insensitive(self):
        assert _is_heterogeneous("k_mdl")

    def test_k_mdl_word_boundary_not_substring(self):
        # \b anchors: a longer identifier embedding the token stays gas-phase
        assert not _is_heterogeneous("XK_MDL")
        assert not _is_heterogeneous("K_MDLX(1.0)")


class TestSo2MultiphaseClassification:
    """14.8.0 aerosol multiphase SO2/HMS functions (Travis2025)."""

    def test_so2_uptkby_state_het(self):
        assert _is_heterogeneous("SO2uptkbyTMIO2( State_Het )")
        assert _is_heterogeneous("SO2uptkbyH2O2( State_Het )")
        assert _is_heterogeneous("SO2uptkbyO3( State_Het )")
        assert _is_heterogeneous("SO2uptkbyNO2( State_Het )")
        assert _is_heterogeneous("SO2uptkbyCH2O( State_Het )")

    def test_hms_decomp_oxidation(self):
        assert _is_heterogeneous("HMSDecomp( State_Het )")
        assert _is_heterogeneous("HMSOxidation( State_Het )")


class TestBareNameResolution:
    """resolve_geoschem_rate owns the bare K_MDL name — without the
    synthesis the identifier falls to SymPy and gets minted as a
    pseudo-species on both equation sides."""

    def test_k_mdl_bare_resolves_to_cloud_mdl(self):
        from kpp_cantera_converter.parsers.rate_solver import RateEquationSolver

        channels = RateEquationSolver().resolve_geoschem_rate("K_MDL")
        assert channels == [
            {"type": "custom-rate", "params": {"class": "gc-het-cloud-mdl"}}
        ]

    def test_k_mdl_trailing_semicolon_resolves(self):
        from kpp_cantera_converter.parsers.rate_solver import RateEquationSolver

        channels = RateEquationSolver().resolve_geoschem_rate("K_MDL;")
        assert channels is not None
        assert channels[0]["params"]["class"] == "gc-het-cloud-mdl"

    def test_bare_unknown_name_still_falls_through(self):
        from kpp_cantera_converter.parsers.rate_solver import RateEquationSolver

        # bare + matches K_MDL regex but NOT registered → None (SymPy path)
        assert RateEquationSolver().resolve_geoschem_rate("K_MDLY") is None

    def test_so2_mp_channels(self):
        from kpp_cantera_converter.parsers.rate_solver import RateEquationSolver

        solver = RateEquationSolver()
        assert solver.resolve_geoschem_rate("HMSDecomp( State_Het )") == [
            {"type": "custom-rate",
             "params": {"class": "gc-het-so2-mp", "function": "HMSDecomp",
                        "kparam": "KaqHMS"}}
        ]
        assert solver.resolve_geoschem_rate("HMSOxidation( State_Het )") == [
            {"type": "custom-rate",
             "params": {"class": "gc-het-so2-mp", "function": "HMSOxidation",
                        "kparam": "KaqHMS2"}}
        ]
