"""A sequence opened in its own tab: what it is, and what it looks like."""

import pytest

from cloneone.core.contracts import MoleculeType, SequenceDocument
from cloneone.desktop.sequence_window import SequenceWindow
from cloneone.desktop.tools.widgets import NoticeBar
from cloneone.services.sequence_overview import gc_percent, overview_metrics

PLASMID = ("ATGCGT" * 40) + "GAATTC" + ("TTAGCA" * 40) + "AAGCTT" + ("GGCCTA" * 40)


@pytest.fixture
def document():
    return SequenceDocument(
        name="pTest",
        sequence=PLASMID,
        molecule_type=MoleculeType.DNA,
        topology="circular",
        features=[
            {"type": "CDS", "label": "marker", "start": 10, "end": 220, "strand": 1},
            {"type": "promoter", "label": "T7", "start": 240, "end": 280, "strand": 1},
        ],
    )


@pytest.fixture
def window(qtbot, document):
    widget = SequenceWindow(document, "pTest")
    qtbot.addWidget(widget)
    return widget


# -- where the numbers are -------------------------------------------------


def _tab_named(window, title: str):
    for index in range(window.tabs.count()):
        if window.tabs.tabText(index) == title:
            return window.tabs.widget(index)
    raise AssertionError(f"no tab called {title}")


def _is_inside(child, parent) -> bool:
    while child is not None:
        if child is parent:
            return True
        child = child.parentWidget()
    return False


def test_the_numbers_head_the_sequence_tab_rather_than_a_pane_of_their_own(window):
    """One pane, not two: the numbers are a reading, so they sit with the reading."""

    assert not hasattr(window, "split")
    reading = _tab_named(window, "Sequence and translation")
    assert _is_inside(window.overview, reading)
    assert _is_inside(window.metrics, reading)
    assert _is_inside(window.composition, reading)


def test_the_other_tabs_do_not_carry_the_numbers(window):
    for title in ("Workbench", "Restriction map", "Illustration"):
        assert not _is_inside(window.overview, _tab_named(window, title))


def test_a_protein_carries_its_numbers_on_its_sequence_tab(protein_window):
    reading = _tab_named(protein_window, "Sequence")
    assert _is_inside(protein_window.overview, reading)
    assert _is_inside(protein_window.metrics, reading)


# -- what it is ------------------------------------------------------------


def test_the_numbers_above_are_the_services_numbers(window, document):
    pairs = dict(window.metrics.pairs())
    expected = dict(
        overview_metrics(
            document.sequence,
            molecule="DNA",
            topology="circular",
            features=document.features,
        )
    )
    assert pairs == expected
    assert pairs["Length"] == f"{len(PLASMID):,} bp"
    assert pairs["GC"] == f"{gc_percent(PLASMID):.1f} %"
    assert pairs["Topology"] == "Circular"
    assert pairs["Annotations"] == "2"


def test_the_composition_adds_up(window):
    rows = [window.composition.row_at(index) for index in range(window.composition.row_count())]
    assert [row["Base"] for row in rows] == ["A", "C", "G", "T"]
    counted = sum(int(row["Count"].replace(",", "")) for row in rows)
    assert counted == len(PLASMID)


# -- what it looks like ----------------------------------------------------


def test_the_sequence_is_read_with_its_translation(window):
    assert window.track.sequence() == PLASMID
    assert window.track.frame() == "+1"
    assert window.track.translation_at(0) == "M"
    window.frame_box.setCurrentIndex(window.frame_box.findData("+2"))
    assert window.track.frame() == "+2"
    assert window.track.codon_start(9) == 7
    assert window.track.sequence() == PLASMID  # reading changes nothing


def test_the_restriction_map_is_drawn_on_the_chosen_topology(window):
    window.enzymes.set_selected(["EcoRI", "HindIII"])
    window.map_topology.setCurrentIndex(window.map_topology.findData("linear"))
    window.draw_map()
    assert window._map_png is not None and window._map_png[:4] == b"\x89PNG"
    assert not window.map_view.isHidden()  # shown with its tab
    assert "drawn linear" in window.map_notice.text()
    enzymes = {window.map_table.row_at(i)["Enzyme"] for i in range(window.map_table.row_count())}
    assert {"EcoRI", "HindIII"} <= enzymes
    assert window.map_save.isEnabled()


def test_a_map_with_no_enzyme_is_refused(window):
    window.enzymes.set_selected([])
    window.draw_map()
    assert window.map_notice.level() == "error"
    assert window._map_png is None
    assert not window.map_save.isEnabled()


def test_the_illustration_is_the_services_drawing(window, document):
    from cloneone.services.plasmid_mapping import map_svg

    window.draw_illustration()
    expected = map_svg(document, list(document.features), topology="circular", title="pTest")
    assert window._illustration_svg == expected
    assert window.illustration_figure.svg() == expected
    assert window.illustration_save.isEnabled()


# -- saving what was drawn -------------------------------------------------


def test_the_map_is_saved_at_the_resolution_chosen(window, qtbot):
    saved = []
    window.saveRequested.connect(saved.append)
    window.enzymes.set_selected(["EcoRI"])
    window.map_dpi.setCurrentIndex(window.map_dpi.findData(600))
    window.draw_map()
    window.map_save.click()
    assert saved[-1].file_name.endswith("_circular_600dpi.png")
    assert saved[-1].mime == "image/png"
    assert saved[-1].data == window._map_png


def test_the_illustration_is_saved_circular_or_linear(window):
    saved = []
    window.saveRequested.connect(saved.append)
    window.illustration_dpi.setCurrentIndex(window.illustration_dpi.findData(360))
    window.draw_illustration()
    window.illustration_save.click()
    assert saved[-1].file_name == "pTest_illustration_circular_360dpi.png"
    assert saved[-1].data[:4] == b"\x89PNG"
    window.illustration_topology.setCurrentIndex(window.illustration_topology.findData("linear"))
    window.draw_illustration()
    window.illustration_save.click()
    assert saved[-1].file_name == "pTest_illustration_linear_360dpi.png"


def test_nothing_is_saved_before_anything_is_drawn(window):
    assert not window.map_save.isEnabled()
    assert not window.illustration_save.isEnabled()


# -- a protein is not a nucleic acid ---------------------------------------

EGFP = (
    "MVSKGEELFTGVVPILVELDGDVNGHKFSVSGEGEGDATYGKLTLKFICTTGKLPVPWPTLVTTLTYGVQCFSRYPDHMKQ"
    "HDFFKSAMPEGYVQERTIFFKDDGNYKTRAEVKFEGDTLVNRIELKGIDFKEDGNILGHKLEYNYNSHNVYIMADKQKNGI"
    "KVNFKIRHNIEDGSVQLADHYQQNTPIGDGPVLLPDNHYLSTQSALSKDPNEKRDHMVLLEFVTAAGITLGMDELYK"
)


def _tabs(widget) -> list[str]:
    return [widget.tabs.tabText(index) for index in range(widget.tabs.count())]


@pytest.fixture
def protein_window(qtbot):
    document = SequenceDocument(
        name="EGFP",
        sequence=EGFP,
        molecule_type=MoleculeType.PROTEIN,
        features=[{"type": "Region", "label": "chromophore", "start": 64, "end": 67}],
    )
    widget = SequenceWindow(document, "EGFP")
    qtbot.addWidget(widget)
    return widget


def test_a_protein_is_measured_by_what_a_protein_is_measured_by(protein_window):
    """GC content and a count of four bases say nothing about a protein."""

    pairs = dict(protein_window.metrics.pairs())
    assert "GC" not in pairs and "Topology" not in pairs
    assert pairs["Length"] == "239 aa"
    assert pairs["Molecular weight"] == "26.9 kDa"
    assert pairs["Theoretical pI"] == "5.58"
    assert pairs["A280 ε, reduced"] == "21,890 M⁻¹cm⁻¹"
    # Two cysteines can pair, so the other limit is worth its own number.
    assert pairs["A280 ε, cystines"] == "22,015 M⁻¹cm⁻¹"
    assert pairs["Cysteines"] == "2 (0.8 %)"
    assert pairs["Annotations"] == "1"


def test_the_protein_composition_counts_residues_not_bases(protein_window):
    table = protein_window.composition
    rows = [table.row_at(index) for index in range(table.row_count())]
    assert "Base" not in rows[0]
    assert [row["Residue"] for row in rows][:3] == ["A", "C", "D"]
    by_residue = {row["Residue"]: row for row in rows}
    assert by_residue["C"]["Count"] == "2"
    counted = sum(int(row["Count"].replace(",", "")) for row in rows)
    assert counted == len(EGFP)


def test_a_protein_has_no_restriction_map_and_no_illustration(protein_window):
    """Both tabs stay, so nobody hunts for a missing one, and both say why."""

    assert _tabs(protein_window) == ["Sequence", "Restriction map", "Illustration"]
    # The widgets that draw are not built at all for a protein.
    assert not hasattr(protein_window, "map_button")
    assert not hasattr(protein_window, "illustration_button")
    for index in (1, 2):
        page = protein_window.tabs.widget(index)
        notice = page.findChild(NoticeBar)
        assert notice.level() == "info"
        assert "Protein sequence detected" in notice.text()


def test_a_dna_record_still_gets_both_drawings(window):
    assert _tabs(window) == [
        "Workbench",
        "Sequence and translation",
        "Restriction map",
        "Illustration",
    ]
    assert hasattr(window, "map_button") and hasattr(window, "illustration_button")


def test_a_protein_is_read_as_residues_with_no_reading_frame(protein_window):
    """The track reads DNA: six frames, codons under bases, counted in bp."""

    assert not hasattr(protein_window, "track"), "no codon track for a protein"
    assert not hasattr(protein_window, "frame_box"), "no reading frame to choose"
    lines = " ".join(protein_window.residues.visible_lines())
    assert EGFP[:20] in lines.replace(" ", "")
