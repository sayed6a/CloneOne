"""Module detection reads words, not runs of letters inside them.

The keyword lists hold short names — nat, bla, pri, psi, lac — and a plain
substring test found them inside unrelated words, so a terminator was called
a marker and a primer binding site an origin. These are the cases that were
wrong, kept here so they stay right.
"""

import pytest

from cloneone.services.plasmid_design import _module_categories


def _feature(label: str, kind: str = "misc_feature") -> dict:
    return {"type": kind, "label": label}


@pytest.mark.parametrize(
    ("label", "wrong"),
    [
        ("T7 terminator", "marker"),  # "nat" inside terminator
        ("rrnB terminator", "marker"),
        ("native signal peptide", "marker"),  # "nat" inside native
        ("primer binding site", "origin"),  # "pri" inside primer
        ("trypsin cleavage site", "packaging signal"),  # "psi" inside trypsin
        ("beta-galactosidase", "promoter"),  # "lac" inside galactosidase
        ("peptide linker", "origin"),  # "pti" inside peptide
    ],
)
def test_a_word_inside_a_word_is_not_a_match(label, wrong):
    assert wrong not in _module_categories(_feature(label))


@pytest.mark.parametrize(
    ("label", "expected"),
    [
        ("ColE1 ori", "origin"),
        ("AmpR marker", "marker"),
        ("KanR", "marker"),
        ("AmpR (bla)", "marker"),
        ("NPT II", "marker"),
        ("lacZ alpha", "marker"),
        ("lac promoter", "promoter"),
        ("T7 promoter", "promoter"),
        ("CaMV 35S promoter", "promoter"),
        ("rrnB terminator", "terminator"),
        ("SV40 polyA", "polyA"),
        ("multiple cloning site", "MCS/assembly"),
        ("Shine-Dalgarno sequence", "RBS/Kozak"),
        ("WPRE", "packaging signal"),
    ],
)
def test_what_should_be_found_is_still_found(label, expected):
    assert expected in _module_categories(_feature(label))


def test_a_system_name_names_a_promoter_only_when_nothing_else_is_said():
    """T7 is a system, not an element: it is in T7 promoter and T7 terminator."""

    assert _module_categories(_feature("T7")) == ["promoter"]
    assert _module_categories(_feature("T7 promoter")) == ["promoter"]
    assert _module_categories(_feature("T7 terminator")) == ["terminator"]
    assert _module_categories(_feature("SV40 polyA")) == ["polyA"]
    assert "promoter" not in _module_categories(_feature("SV40 polyadenylation signal"))


def test_a_feature_can_still_be_two_things_at_once():
    categories = _module_categories(_feature("marker with its own promoter"))
    assert set(categories) == {"marker", "promoter"}
