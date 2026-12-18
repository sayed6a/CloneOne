"""The fusion-frame warning, as the two cloning screens show it.

Cloning fimA into pET-26b(+) at NcoI and XhoI came out frameshifted, because
that site sits downstream of the vector's pelB leader and a gene cloned there
has to share the leader's reading frame. The screens said nothing.

They now say it twice - once over the prepared insert and once over the finished
construct - and put the bases that would keep the frame on the forward primer.
The construct itself is left alone: it is what those two enzymes give, and
padding it quietly would hide the choice being made.
"""

from __future__ import annotations

import pytest
from PySide6.QtWidgets import QLabel

from cloneone.core.contracts import MoleculeType, SequenceDocument
from cloneone.desktop.tools.cds_cloning import CdsCloningPanel
from cloneone.desktop.tools.rna_cloning import RnaCloningPanel

SEQUENCE_COLUMN = "Sequence 5′→3′"


def _document(name, sequence, features=(), *, topology="circular"):
    return SequenceDocument(
        name=name,
        sequence=sequence,
        molecule_type=MoleculeType.DNA,
        topology=topology,
        features=list(features),
    )


@pytest.fixture
def cds(qtbot, library, pet_like):
    panel = CdsCloningPanel(library)
    qtbot.addWidget(panel)
    panel.set_vector(_document("pET-like", pet_like.sequence, pet_like.features), "v", "pET-like")
    panel.set_insert(_document("goi", pet_like.gene, topology="linear"), "i", "goi")
    return panel


@pytest.fixture
def rna(qtbot, library, pet_like):
    panel = RnaCloningPanel(library)
    qtbot.addWidget(panel)
    panel.set_cassette(_document("cassette", pet_like.gene, topology="linear"), None)
    panel.set_vector(_document("pET-like", pet_like.sequence, pet_like.features), "v", "pET-like")
    return panel


def _choose(box, value):
    index = box.findData(value)
    if index < 0:
        index = box.findText(value)
    assert index >= 0, f"{value!r} is not offered"
    box.setCurrentIndex(index)


def _prepare(panel, left, right="XhoI"):
    _choose(panel.method_box, "Restriction cloning")
    _choose(panel.left_box, left)
    _choose(panel.right_box, right)
    panel.action_button.click()
    return panel


def _all_warnings(panel):
    """Every frame warning the screen is showing, in the order it was drawn."""

    return [bar.text() for bar in panel.fusion_notices]


def _fusion_warnings(panel):
    """Only the ones about the payload sharing a frame it is out of.

    The screens also warn about the vector's C-terminal tag, which this
    fixture's payload blocks with its own stop codon in every case, so a bare
    count of all warnings would say nothing about the fusion.
    """

    return [text for text in _all_warnings(panel) if "fuses the" in text]


def _tag_warnings(panel):
    """The ones about a tag the vector encodes after the payload."""

    return [
        text
        for text in _all_warnings(panel)
        if "is not translated" in text or "out of its frame" in text
    ]


def _primer(panel, name):
    return next(row for row in panel.primer_rows if row["Primer"] == name)[SEQUENCE_COLUMN]


# -- the warning reaches the screen ---------------------------------------


def test_cloning_at_the_leader_s_own_site_warns_about_nothing(cds):
    """NdeI removes the leader, so there is no frame to share and no warning."""

    _prepare(cds, "NdeI")
    assert cds.fusion.fuses is False
    assert _fusion_warnings(cds) == []


def test_cloning_downstream_of_the_leader_warns_on_the_prepared_insert(cds):
    _prepare(cds, "NcoI")
    assert cds.fusion.fuses is True
    assert len(_fusion_warnings(cds)) == 1
    assert "pelB signal sequence" in _fusion_warnings(cds)[0]
    assert "does not include them" in _fusion_warnings(cds)[0]
    assert all(bar.level() == "warning" for bar in cds.fusion_notices)


def test_the_warning_is_repeated_over_the_construct_people_take_away(cds):
    """Once over the prepared insert, once over the sequence that is saved."""

    _prepare(cds, "NcoI")
    cds.digest_button.click()  # "Digest and ligate": one click does both
    assert cds.construct is not None and cds.construct.success
    assert len(_fusion_warnings(cds)) == 2
    assert all("does not include them" in text for text in _fusion_warnings(cds))


def test_the_rna_screen_warns_the_same_way(rna):
    """In its own words: what it clones is a cassette, not a gene."""

    _prepare(rna, "NcoI")
    assert rna.fusion.fuses is True
    assert len(_fusion_warnings(rna)) == 1
    assert "pelB signal sequence" in _fusion_warnings(rna)[0]
    assert "fuses the cassette to" in _fusion_warnings(rna)[0]


# -- the bases go on the primer, not into the construct -------------------


def test_the_construct_the_screen_builds_is_not_padded(cds, pet_like):
    """Two bases would fix the frame, and the screen adds none of them."""

    _prepare(cds, "NcoI")
    assert cds.fusion.bases == 2
    # The prepared insert runs site, then gene, with nothing between them.
    assert "CCATGG" + pet_like.gene in cds.prepared


def test_the_forward_primer_the_screen_shows_carries_the_bases(cds, pet_like):
    """Site, then the two frame bases, then the gene."""

    _prepare(cds, "NcoI")
    assert "CCATGG" + "GG" + pet_like.gene[:6] in _primer(cds, "C-For")


def test_the_reverse_primer_is_left_alone(cds, pet_like):
    _prepare(cds, "NcoI")
    assert "GG" + pet_like.gene[:6] not in _primer(cds, "C-Rev")


def test_the_primer_anatomy_names_the_bases_as_their_own_part(cds):
    _prepare(cds, "NcoI")
    rows = cds.ladder_table.model.rows()
    assert rows[0]["Frame bases"] == "GG"
    assert rows[1]["Frame bases"] == ""


def test_nothing_is_added_where_no_fusion_was_found(cds, pet_like):
    """The gene's first base follows the NdeI site directly."""

    _prepare(cds, "NdeI")
    assert "CATATG" + pet_like.gene[:6] in _primer(cds, "C-For")
    assert cds.ladder_table.model.rows()[0]["Frame bases"] == ""


# -- it is forgotten when the plan changes --------------------------------


def test_changing_the_enzymes_forgets_the_warning(cds):
    _prepare(cds, "NcoI")
    assert cds.fusion.fuses is True
    _prepare(cds, "NdeI")
    assert cds.fusion.fuses is False
    assert _fusion_warnings(cds) == []


# -- the assembly engines warn the same way, in their own terms -----------


def _assemble(panel, method, position, *, strand=-1):
    """Point an assembly engine at a 1-based insertion position."""

    _choose(panel.method_box, method)
    _choose(panel.orientation_box, strand)
    panel.position_spin.setValue(position)
    panel.action_button.click()
    return panel


def _leader_start(pet_like):
    return next(f for f in pet_like.features if "pelB" in f["label"])["start"]


def test_gibson_at_a_point_that_keeps_the_frame_warns_about_nothing(cds, pet_like):
    _assemble(cds, "Gibson Assembly", _leader_start(pet_like) + 1)
    assert cds.construct is not None and cds.construct.success
    assert cds.fusion.fuses is False
    assert _fusion_warnings(cds) == []


def test_gibson_one_base_out_warns_and_names_the_point(cds, pet_like):
    """The position is a number the user types, so it is easy to get wrong."""

    _assemble(cds, "Gibson Assembly", _leader_start(pet_like) + 3)
    assert cds.fusion.fuses is True
    assert cds.fusion.bases == 2
    assert len(_fusion_warnings(cds)) == 1
    assert "pelB signal sequence" in _fusion_warnings(cds)[0]
    assert f"base {_leader_start(pet_like) + 3}" in _fusion_warnings(cds)[0]


def test_gibson_is_told_to_move_the_point_not_to_change_a_primer_tail_only(cds, pet_like):
    _assemble(cds, "Gibson Assembly", _leader_start(pet_like) + 3)
    note = next(
        label.text()
        for label in cds.findChildren(QLabel)
        if "Moving the insertion point" in label.text()
    )
    assert "Moving the insertion point by 2 base(s)" in note


def test_golden_gate_warns_about_its_own_overhang(cds, pet_like):
    _choose(cds.type_iis_box, "BsmBI")
    cds.left_overhang.setText("AATG")
    cds.right_overhang.setText("GCTT")
    _assemble(cds, "Golden Gate", _leader_start(pet_like) + 3)
    if not (cds.construct and cds.construct.success):
        pytest.skip("this vector cannot be cut by the Type IIS enzyme on offer")
    assert cds.fusion.fuses is True
    assert "5' fusion overhang" in cds.fusion.note


def test_the_construct_an_assembly_builds_is_not_padded_either(cds, pet_like):
    """Advice, not correction, whatever the method."""

    _assemble(cds, "Gibson Assembly", _leader_start(pet_like) + 3)
    plain = len(cds.construct.sequence)
    _assemble(cds, "Gibson Assembly", _leader_start(pet_like) + 1)
    assert cds.fusion.fuses is False
    # Same payload, same vector: the out-of-frame build is no shorter for it.
    assert len(cds.construct.sequence) == plain


# -- the tag the vector encodes after the payload -------------------------


def test_the_screen_warns_that_the_payload_s_stop_blocks_the_vector_s_tag(cds):
    """A clean NdeI clone, and the His tag is still never translated."""

    _prepare(cds, "NdeI")
    assert _fusion_warnings(cds) == []
    tags = _tag_warnings(cds)
    assert len(tags) == 1
    assert "6xHis is not translated" in tags[0]


def test_the_cds_screen_names_its_own_remove_stop_option(cds):
    """It has that control, so the advice can point at it."""

    _prepare(cds, "NdeI")
    assert any(
        "option to remove the terminal stop codon" in extra.note
        for extra in cds.fusion.extras
    )


def test_removing_the_stop_codon_clears_the_tag_warning(cds):
    """The remedy the note gives actually works, through the screen's own control."""

    cds.remove_stop_check.setChecked(True)
    _prepare(cds, "NdeI")
    assert _tag_warnings(cds) == []
    assert _fusion_warnings(cds) == []
