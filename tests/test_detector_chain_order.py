"""The detector dispatch order is an explicit, tested contract.

The converter's CLAUDE.md lists "Detector order in rate_detectors.py matters"
as its first Gotcha: FalloffDetector must run before ArrheniusDetector, and
ThreeBodyDetector before both, or M-dependent and pressure-dependent rates
are misclassified as plain Arrhenius.  Before this contract was explicit,
the order lived only as a literal list inside
RateEquationSolver._analyze_sympy_expr -- invisible to tests and easy to
break when inserting a new detector.

These tests pin the two dispatch chains exported by rate_detectors:

- ``EXPRESSION_PREPASS_DETECTORS``: run once on the WHOLE expression (the
  explicit third-body interaction match, e.g. k*N2 + k*O2 + k*H2O sums).
- ``TERM_DETECTORS``: run per additive term, first match wins, ending in the
  MCMCalculatedDetector catch-all.
"""

from kpp_cantera_converter.rate_detectors import (
    TERM_DETECTORS,
    EXPRESSION_PREPASS_DETECTORS,
    ArrheniusDetector,
    ExplicitThirdBodyDetector,
    FalloffDetector,
    MCMCalculatedDetector,
    RateDetector,
    SigmoidBranchingDetector,
    SunPowerPhotolysisDetector,
    ThreeBodyDetector,
    TunnelingArrheniusDetector,
    ZenithAnglePhotolysisDetector,
)

EXPECTED_TERM_ORDER = [
    ZenithAnglePhotolysisDetector,   # photolysis forms first (SUN-dependent)
    SunPowerPhotolysisDetector,
    FalloffDetector,                 # M-dependence via symbolic limits
    ThreeBodyDetector,               # plain Arrhenius * M
    SigmoidBranchingDetector,
    ArrheniusDetector,               # plain Arrhenius only after M-forms
    TunnelingArrheniusDetector,
    MCMCalculatedDetector,           # catch-all, always last
]


class TestChainsAreExplicitContracts:
    def test_prepass_is_explicit_third_body_only(self):
        assert EXPRESSION_PREPASS_DETECTORS == (ExplicitThirdBodyDetector,)

    def test_term_chain_matches_documented_order(self):
        assert list(TERM_DETECTORS) == EXPECTED_TERM_ORDER

    def test_every_detector_subclasses_base(self):
        for cls in (*EXPRESSION_PREPASS_DETECTORS, *TERM_DETECTORS):
            assert issubclass(cls, RateDetector), cls


class TestOrderingInvariants:
    """The semantic invariants behind the order (CLAUDE.md Gotcha #1).

    These hold even if a new detector is inserted, so extending the chain
    cannot silently break the falloff/three-body classification guards.
    """

    def test_falloff_runs_before_arrhenius(self):
        assert _pos(FalloffDetector) < _pos(ArrheniusDetector)

    def test_three_body_runs_before_arrhenius(self):
        assert _pos(ThreeBodyDetector) < _pos(ArrheniusDetector)

    def test_falloff_runs_before_three_body(self):
        # NOTE: the CLAUDE.md Gotcha wording ("ThreeBodyDetector before
        # both") is loose -- the code's order, pinned by every frozen YAML,
        # is Falloff(30) < ThreeBody(40) < Arrhenius(60).  A falloff's M
        # lives inside a ratio, so ThreeBody cannot steal it either way;
        # this assertion pins the order the frozen outputs were built with.
        assert _pos(FalloffDetector) < _pos(ThreeBodyDetector)

    def test_mcm_calculated_catch_all_is_last(self):
        assert TERM_DETECTORS[-1] is MCMCalculatedDetector

    def test_chain_is_sorted_by_priority(self):
        priorities = [cls.priority for cls in TERM_DETECTORS]
        assert priorities == sorted(priorities), (
            f"TERM_DETECTORS order {priorities} disagrees with the "
            "priority ClassVar -- fix the chain or the priorities"
        )

    def test_priorities_are_unique(self):
        priorities = [cls.priority for cls in TERM_DETECTORS]
        assert len(priorities) == len(set(priorities)), (
            "equal priorities make dispatch order ambiguous"
        )


def _pos(cls):
    return list(TERM_DETECTORS).index(cls)


class TestPriorityAttribute:
    def test_base_class_documents_default(self):
        assert hasattr(RateDetector, "priority")

    def test_detectors_can_be_instantiated_from_chain(self):
        """The chain is class objects; the solver binds them to an env."""
        env = {"M": None, "T": None, "SUN": None}
        instances = [cls(env) for cls in TERM_DETECTORS]
        assert all(isinstance(d, RateDetector) for d in instances)
