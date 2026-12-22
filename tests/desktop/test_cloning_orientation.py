"""The orientation choice, as the two cloning screens offer it.

Restriction cloning reads its orientation off the cut ends, so neither screen
offers a choice there; the overlap and Type IIS engines place the payload where
they are pointed, so there the choice has to reach the engine.
"""

from __future__ import annotations

import pytest

from cloneone.core.contracts import MoleculeType, SequenceDocument
from cloneone.desktop.tools.cds_cloning import CdsCloningPanel
from cloneone.desktop.tools.rna_cloning import RnaCloningPanel
from cloneone.legacy.sequence_utils import reverse_complement
from cloneone.services.feature_coordinates import sequence_occurrences

# One NcoI site and one XhoI site, and nothing either enzyme or BsaI cuts twice.
VECTOR = ("AGCT" * 40) + "CCATGG" + ("TTAG" * 40) + "CTCGAG" + ("GACT" * 60)
PAYLOAD = "ATGAAACGTTTAGGCATCAAGTGGTTCAACGGATTACCGGTTAACGGTTAACCGGTTAA"


def _document(name: str, sequence: str, *, topology: str = "circular") -> SequenceDocument:
    return SequenceDocument(
        name=name,
        sequence=sequence,
        molecule_type=MoleculeType.DNA,
        topology=topology,
        features=[],
    )


@pytest.fixture
def cds(qtbot, library):
    panel = CdsCloningPanel(library)
    qtbot.addWidget(panel)
    panel.set_vector(_document("vector", VECTOR), "v", "vector")
    panel.set_insert(_document("goi", PAYLOAD, topology="linear"), "i", "goi")
    return panel


@pytest.fixture
def rna(qtbot, library):
    panel = RnaCloningPanel(library)
    qtbot.addWidget(panel)
    panel.set_cassette(_document("cassette", PAYLOAD, topology="linear"), None)
    panel.set_vector(_document("vector", VECTOR), "v", "vector")
    return panel


def _choose(box, value) -> None:
    index = box.findData(value)
    assert index >= 0, f"{value!r} is not offered"
    box.setCurrentIndex(index)


# -- the choice is offered where it applies, and only there ---------------


@pytest.mark.parametrize(
    ("screen", "methods"),
    [
        ("cds", {"Gibson Assembly": True, "Golden Gate": True, "Restriction cloning": False}),
        (
            "rna",
            {
                "Gibson Assembly": True,
                "Golden Gate": True,
                "Homology / recombination": True,
                "Restriction cloning": False,
            },
        ),
    ],
)
def test_the_orientation_choice_is_shown_only_where_it_is_a_choice(
    screen, methods, cds, rna, request
):
    panel = {"cds": cds, "rna": rna}[screen]
    for method, offered in methods.items():
        _choose(panel.method_box, method)
        assert panel.orientation_row.isVisibleTo(panel) is offered, method
        assert panel.orientation_label.isVisibleTo(panel) is offered, method


def test_both_screens_start_on_the_forward_orientation(cds, rna):
    """Opening a screen and pressing on must not quietly mirror a payload."""

    for panel in (cds, rna):
        assert panel.insert_strand() == 1
        assert panel.orientation_box.currentIndex() == 0


def test_choosing_reverse_says_why_it_would_be_chosen(cds, rna):
    """A mirrored payload is unusual enough to explain itself on the screen."""

    for panel in (cds, rna):
        _choose(panel.method_box, "Gibson Assembly")
        forward_note = panel.method_note.text()
        _choose(panel.orientation_box, -1)
        reverse_note = panel.method_note.text()
        assert reverse_note != forward_note
        assert "lower strand" in reverse_note
        assert "pET" in reverse_note


# -- the choice reaches the molecule --------------------------------------


@pytest.mark.parametrize("method", ["Gibson Assembly", "Golden Gate"])
def test_the_cds_screen_builds_the_orientation_it_was_asked_for(cds, method):
    built = {}
    for strand in (1, -1):
        _choose(cds.method_box, method)
        _choose(cds.orientation_box, strand)
        cds.action_button.click()
        construct = cds.construct
        assert construct is not None and construct.success, method
        assert construct.metadata["insert_strand"] == strand
        built[strand] = construct.sequence

    assert len(built[1]) == len(built[-1])
    assert PAYLOAD in built[1]
    assert PAYLOAD not in built[-1]
    assert reverse_complement(PAYLOAD) in built[-1]


@pytest.mark.parametrize(
    "method", ["Gibson Assembly", "Golden Gate", "Homology / recombination"]
)
def test_the_rna_screen_builds_the_orientation_it_was_asked_for(rna, method):
    for strand in (1, -1):
        _choose(rna.method_box, method)
        _choose(rna.orientation_box, strand)
        rna.action_button.click()
        candidate = rna.candidate
        assert candidate is not None and candidate.success, method
        assert candidate.metadata["insert_strand"] == strand
        hits = sequence_occurrences(candidate.sequence, PAYLOAD, circular=True)
        assert [hit["strand"] for hit in hits] == [strand], method


def test_restriction_cloning_still_decides_the_strand_for_itself(rna):
    """The screen's choice is not consulted where the chemistry settles it."""

    _choose(rna.method_box, "Restriction cloning")
    _choose(rna.orientation_box, -1)
    _choose(rna.left_box, "NcoI")
    _choose(rna.right_box, "XhoI")
    rna.action_button.click()
    rna.digest_button.click()
    rna.ligate_button.click()
    construct = rna.construct
    assert construct is not None and construct.success
    # This vector runs NcoI then XhoI in its own numbering, so these ends put
    # the cassette on the upper strand whatever the hidden control was left at.
    assert construct.metadata["insert_strand"] == 1
