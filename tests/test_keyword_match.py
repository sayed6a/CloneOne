"""Matching a name in a label without finding it inside another word."""

import pytest

from cloneone.services.keyword_match import (
    found_keyword,
    keyword_pattern,
    matches_keyword,
    matching_keywords,
)

MARKERS = ("nat", "bla", "kanr", "npt ii", "lacz")


@pytest.mark.parametrize(
    "text",
    ["terminator", "native signal", "blastocyst", "a placard", "lactose"],
)
def test_a_keyword_inside_a_word_is_not_a_match(text):
    assert not matches_keyword(text, MARKERS)


@pytest.mark.parametrize(
    "text",
    ["nat marker", "AmpR (bla)", "KanR", "NPT  II cassette", "lacZ alpha", "the NAT gene"],
)
def test_a_keyword_standing_as_a_word_is_a_match(text):
    assert matches_keyword(text, MARKERS)


def test_a_phrase_matches_across_any_whitespace():
    assert matches_keyword("npt\nii", MARKERS)
    assert matches_keyword("NPT     II", MARKERS)
    assert not matches_keyword("nptii", MARKERS)


def test_punctuation_counts_as_a_word_edge():
    assert matches_keyword("5'LTR/psi", ("ltr", "psi"))
    assert matches_keyword("marker(kanr)", MARKERS)


def test_what_was_found_can_be_asked_for():
    assert found_keyword("AmpR (bla) marker", MARKERS) == "bla"
    assert found_keyword("nothing here", MARKERS) == ""
    assert matching_keywords("bla and lacZ", MARKERS) == ["bla", "lacz"]


def test_an_empty_list_matches_nothing():
    assert not matches_keyword("anything at all", ())
    assert not matches_keyword("anything at all", ("", "   "))


def test_the_pattern_is_built_once_per_list():
    first = keyword_pattern(MARKERS)
    assert keyword_pattern(MARKERS) is first


def test_the_cost_is_a_keyword_glued_to_other_letters():
    """Documented trade-off: a missed category beats an invented one."""

    assert not matches_keyword("blaTEM-1", MARKERS)
    assert matches_keyword("blaTEM-1 ampicillin resistance", ("ampicillin",))
