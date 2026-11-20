"""A sequence opened in its own tab: what it is, and what it looks like."""

import pytest

from cloneone.core.contracts import MoleculeType, SequenceDocument
from cloneone.desktop.sequence_window import SequenceWindow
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
