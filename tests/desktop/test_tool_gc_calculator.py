"""Sequence GC Calculator as a native screen.

The arithmetic is held by tests/test_sequence_composition.py. These hold
what the screen adds: the region, the window, and positions reported in the
record's own coordinates rather than the region's.
"""

from __future__ import annotations

import pytest

from cloneone.desktop.tools.gc_calculator import GcCalculatorScreen

LEFT = "GGCGGCAGCG" * 60  # GC-rich, G-leading
RIGHT = "CCTCCTACCT" * 60  # GC-rich, C-leading
SEQUENCE = LEFT + RIGHT


@pytest.fixture
def item(library):
    project = library.create_project("Genome")
    folder = library.create_folder(project, "Contigs")
    return library.new_sequence(folder, "contig", SEQUENCE)


@pytest.fixture
def screen(qtbot, library, item):
    widget = GcCalculatorScreen(library, item_id=item.item_id)
    qtbot.addWidget(widget)
    return widget


def _run(screen, qtbot):
    with qtbot.waitSignal(screen.runFinished, timeout=60000):
        screen.run_bar.button.click()


def test_the_region_starts_as_the_whole_record(screen):
    assert (screen.start.value(), screen.end.value()) == (1, len(SEQUENCE))
    assert screen.width.maximum() == len(SEQUENCE)
    assert screen.run_bar.button.isEnabled()


def test_a_region_that_starts_after_it_ends_is_refused(screen):
    screen.start.setValue(500)
    screen.end.setValue(100)
    assert not screen.run_bar.button.isEnabled()
    assert "starts after it ends" in screen.notice.text()


def test_the_counts_and_the_curve_come_back_in_record_coordinates(screen, qtbot):
    screen.start.setValue(601)
    screen.end.setValue(1200)
    _run(screen, qtbot)
    result = screen.result
    assert result["composition"].length == 600
    # Positions are the record's, not the region's: the first window centre
    # sits inside the chosen region, not at base 50.
    first = result["gc"][0][0]
    assert 601 <= first <= 1200
    assert all(601 <= position <= 1200 for position, _value in result["gc"])


def test_the_strand_switch_is_found_where_it_was_planted(screen, qtbot):
    _run(screen, qtbot)
    _low, high = screen.result["turns"]
    assert high is not None
    # G-leading for 600 bases, then C-leading: the curve turns at the switch.
    assert 500 <= high <= 700


def test_the_window_table_is_saved_as_csv(screen, qtbot):
    _run(screen, qtbot)
    with qtbot.waitSignal(screen.resultProduced, timeout=5000) as blocker:
        screen.save_buttons()[0].click()
    output = blocker.args[0]
    assert output.file_name.endswith("_gc_windows.csv")
    assert output.mime == "text/csv"
    assert output.data.decode().startswith("Window centre (1-based),GC (%)")


def test_a_protein_record_is_refused_by_name(qtbot, library):
    project = library.create_project("Proteins")
    record = library.new_sequence(project, "FimH protein", "MSHIQRETSCSRPRLNSNMDADLYG")
    widget = GcCalculatorScreen(library, item_id=record.item_id)
    qtbot.addWidget(widget)
    assert not widget.run_bar.button.isEnabled()
    assert "DNA or RNA" in widget.notice.text()
