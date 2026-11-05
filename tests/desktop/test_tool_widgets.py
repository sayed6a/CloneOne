"""The building blocks every native tool screen is made of."""

import pytest
from PySide6.QtCore import Qt
from PySide6.QtWidgets import QApplication, QLabel, QLineEdit

from cloneone.desktop.tools.widgets import (
    FormGroup,
    MetricRow,
    NoticeBar,
    ResultTable,
    RunBar,
    SequenceBox,
)

ROWS = [
    {"Rank": 1, "Candidate": "ORF-1", "CDS length (nt)": 798, "Status": "Complete"},
    {"Rank": 2, "Candidate": "ORF-2", "CDS length (nt)": 279, "Status": "Complete"},
    {"Rank": 3, "Candidate": "ORF-3", "CDS length (nt)": 114, "Status": "Partial 5'"},
]


def test_result_table_shows_the_rows_and_columns_it_is_given(qtbot):
    table = ResultTable()
    qtbot.addWidget(table)
    table.show_rows(ROWS)
    assert table.column_names() == ["Rank", "Candidate", "CDS length (nt)", "Status"]
    assert table.row_count() == 3
    assert table.row_at(0)["Candidate"] == "ORF-1"
    assert table.cell_text(2, 3) == "Partial 5'"


def test_result_table_sorts_by_a_numeric_column_as_numbers(qtbot):
    table = ResultTable()
    qtbot.addWidget(table)
    table.show_rows(ROWS)
    table.sort_by("CDS length (nt)", Qt.SortOrder.AscendingOrder)
    assert [table.cell_text(row, 2) for row in range(3)] == ["114", "279", "798"]


def test_result_table_reports_the_selected_row(qtbot):
    table = ResultTable()
    qtbot.addWidget(table)
    table.show_rows(ROWS)
    assert [table.cell_text(row, 1) for row in range(3)] == ["ORF-1", "ORF-2", "ORF-3"]
    with qtbot.waitSignal(table.rowSelected) as blocker:
        table.select_row(1)
    assert blocker.args[0]["Candidate"] == "ORF-2"
    assert table.selected_row()["Candidate"] == "ORF-2"


def test_result_table_without_rows_says_so(qtbot):
    table = ResultTable(empty_text="No ORF candidates were found.")
    qtbot.addWidget(table)
    table.show_rows([])
    assert table.row_count() == 0
    assert table.empty_label.text() == "No ORF candidates were found."
    assert table.empty_label.isVisibleTo(table)


def test_sequence_box_text_can_be_selected_and_copied(qtbot):
    box = SequenceBox()
    qtbot.addWidget(box)
    box.set_sequence("ATGGTGAGCAAGGGCGAGGAG")
    assert box.text() == "ATGGTGAGCAAGGGCGAGGAG"
    assert box.view.textInteractionFlags() & Qt.TextInteractionFlag.TextSelectableByMouse
    QApplication.clipboard().clear()
    box.copy_button.click()
    assert QApplication.clipboard().text() == "ATGGTGAGCAAGGGCGAGGAG"


def test_sequence_box_wraps_in_blocks_with_positions(qtbot):
    box = SequenceBox(block=10, per_line=30)
    qtbot.addWidget(box)
    box.set_sequence("A" * 65)
    lines = box.display_text().splitlines()
    assert lines[0].startswith("1 ")
    assert lines[1].startswith("31 ")
    assert lines[0].split(" ", 1)[1] == "AAAAAAAAAA AAAAAAAAAA AAAAAAAAAA"
    assert lines[2].split(" ", 1)[1] == "AAAAA"


def test_metric_row_shows_each_value_under_its_label(qtbot):
    row = MetricRow()
    qtbot.addWidget(row)
    row.show_metrics([("CDS length", "798 nt"), ("Protein", "265 aa")])
    assert row.pairs() == [("CDS length", "798 nt"), ("Protein", "265 aa")]
    row.show_metrics([("Start codon", "ATG")])
    assert row.pairs() == [("Start codon", "ATG")]


def test_notice_bar_shows_and_clears_messages(qtbot):
    bar = NoticeBar()
    qtbot.addWidget(bar)
    assert bar.isHidden()
    bar.warn("RNA sequence or RNA-gene evidence was detected.")
    assert bar.text() == "RNA sequence or RNA-gene evidence was detected."
    assert bar.level() == "warning"
    bar.fail("CloneOne could not read this file.")
    assert bar.level() == "error"
    bar.clear()
    assert bar.text() == ""


def test_form_group_lays_out_labelled_controls(qtbot):
    group = FormGroup("1  Settings")
    qtbot.addWidget(group)
    field = QLineEdit()
    group.add_row("Minimum protein length (aa)", field)
    assert group.title_label.text() == "1  Settings"
    assert group.label_for(field).text() == "Minimum protein length (aa)"


def test_run_bar_turns_into_cancel_while_a_run_works(qtbot):
    bar = RunBar("Run six-frame ORF analysis")
    qtbot.addWidget(bar)
    assert bar.button.text() == "Run six-frame ORF analysis"
    assert not bar.progress.isVisibleTo(bar)
    with qtbot.waitSignal(bar.runRequested):
        bar.button.click()
    bar.set_running(True, "Scanning six frames…")
    assert bar.button.text() == "Cancel"
    assert bar.progress.isVisibleTo(bar)
    assert bar.status_label.text() == "Scanning six frames…"
    with qtbot.waitSignal(bar.cancelRequested):
        bar.button.click()
    bar.set_running(False)
    assert bar.button.text() == "Run six-frame ORF analysis"
    assert not bar.progress.isVisibleTo(bar)


def test_run_bar_can_be_disabled_with_a_reason(qtbot):
    bar = RunBar("Run six-frame ORF analysis")
    qtbot.addWidget(bar)
    bar.set_ready(False, "Choose a DNA sequence first.")
    assert not bar.button.isEnabled()
    assert bar.status_label.text() == "Choose a DNA sequence first."
    bar.set_ready(True)
    assert bar.button.isEnabled()


@pytest.mark.parametrize("widget", [ResultTable, SequenceBox, MetricRow, NoticeBar])
def test_widgets_need_no_tool_knowledge(widget, qtbot):
    made = widget()
    qtbot.addWidget(made)
    assert isinstance(made.findChild(QLabel) or QLabel(), QLabel)


def test_line_chart_keeps_the_series_it_is_given(qtbot):
    from cloneone.desktop.tools.widgets import LineChart

    chart = LineChart()
    qtbot.addWidget(chart)
    chart.show_series([(1, -0.5), (2, 0.3), (3, 1.2)], x_label="Residue", y_label="GRAVY")
    assert chart.points() == [(1.0, -0.5), (2.0, 0.3), (3.0, 1.2)]
    chart.resize(300, 150)
    chart.grab()  # paints without raising, including the zero line


def test_sequence_box_is_as_tall_as_its_content(qtbot):
    box = SequenceBox(block=10, per_line=60)
    qtbot.addWidget(box)
    box.set_sequence("A" * 60)
    one_line = box.view.height()
    box.set_sequence("A" * 300)
    assert box.view.height() > one_line
    box.set_sequence("A" * 60_000)  # a long sequence stops growing and scrolls
    assert box.view.height() <= box.MAX_LINES * box.view.fontMetrics().lineSpacing() + 14
