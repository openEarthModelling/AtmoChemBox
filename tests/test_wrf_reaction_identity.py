"""wrf_reaction_identity: the Batch8 reaction-id policy as a pure function.

Extracted from KPPtoCanteraDictTransformer._find_reactions, where it lived
inline behind a ``_wrf_active`` import: source-numbered tags rewritten to
``<NNN[:TAG]>`` by the preprocess become id ``R024`` + note ``{24:011}``;
angle labels (``<R2>``) pass through verbatim; untagged rows fall back to
sequential ids.  End-to-end coverage lives in tests/test_wrf_reaction_ids.py;
these unit tests pin the policy itself.
"""

from kpp_cantera_converter.wrf_preprocess import wrf_reaction_identity


class TestSourceNumberedTags:
    def test_tag_with_suffix(self):
        assert wrf_reaction_identity("24:011", True, 0) == ("R024", "{24:011}")

    def test_plain_number(self):
        assert wrf_reaction_identity("24", True, 0) == ("R024", "{24}")

    def test_leading_zeros_normalized_in_id_and_note(self):
        # id keeps zero padding (3 digits); the note's number is int()-stripped
        assert wrf_reaction_identity("024", True, 99) == ("R024", "{24}")

    def test_four_digit_tag(self):
        assert wrf_reaction_identity("1234", True, 0) == ("R1234", "{1234}")


class TestAngleLabels:
    def test_verbatim_pass_through(self):
        assert wrf_reaction_identity("R2", True, 1) == ("R2", None)

    def test_mixed_label_verbatim(self):
        assert wrf_reaction_identity("R1b", True, 0) == ("R1b", None)


class TestUntaggedRows:
    def test_sequential_fallback_is_zero_padded(self):
        assert wrf_reaction_identity("", False, 6) == ("R007", None)

    def test_index_is_zero_based(self):
        assert wrf_reaction_identity("", False, 0) == ("R001", None)
