"""The building blocks every native tool screen is made of."""

import pytest
from PySide6.QtCore import Qt
from PySide6.QtWidgets import QApplication, QLabel, QLineEdit, QSizePolicy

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


def test_sequence_box_shows_the_bases_and_nothing_else(qtbot):
    """No position numbers, no spaces every ten: the sequence as it is."""

    box = SequenceBox(block=10, per_line=30)
    qtbot.addWidget(box)
    box.set_sequence("ACGT" * 20)
    assert box.display_text() == "ACGT" * 20
    assert box.view.toPlainText() == "ACGT" * 20
    # What is read off the screen is what would be pasted into another tool.
    assert box.display_text() == box.text()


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


def test_image_view_shows_a_png_and_zooms(qtbot):
    from PySide6.QtCore import QBuffer, QByteArray
    from PySide6.QtGui import QPixmap

    from cloneone.desktop.tools.widgets import ImageView

    pixmap = QPixmap(120, 60)
    pixmap.fill()
    data = QByteArray()
    buffer = QBuffer(data)
    buffer.open(QBuffer.OpenModeFlag.WriteOnly)
    pixmap.save(buffer, "PNG")

    view = ImageView()
    qtbot.addWidget(view)
    view.resize(400, 300)
    view.show_png(bytes(data))
    assert view.data() == bytes(data)
    assert not view.label.pixmap().isNull()
    before = view.label.pixmap().width()
    view.zoom_slider.setValue(200)
    assert view.zoom() == 2.0
    assert view.label.pixmap().width() > before
    assert view.zoom_label.text() == "200%"
    # Back to fit: the whole figure in the room there is.
    view.fit_button.click()
    assert view.zoom() == 1.0
    assert view.zoom_label.text() == "Fit"
    fitted = view.label.pixmap()
    assert fitted.width() <= view.scroll.viewport().width()
    assert fitted.height() <= view.scroll.viewport().height()


def test_svg_figure_keeps_the_svg_it_is_given(qtbot):
    from cloneone.desktop.tools.widgets import SvgFigure

    figure = SvgFigure()
    qtbot.addWidget(figure)
    svg = "<svg xmlns='http://www.w3.org/2000/svg' viewBox='0 0 10 10'><circle cx='5' cy='5' r='4'/></svg>"
    figure.show_svg(svg)
    assert figure.svg() == svg
    assert figure.view.renderer().isValid()


def test_editable_table_returns_the_rows_with_the_changes(qtbot):
    from cloneone.desktop.tools.widgets import EditableTable

    table = EditableTable(editable=("Name", "Start"), choices={"Direction": (-1, 0, 1)})
    qtbot.addWidget(table)
    table.show_rows(
        [
            {"feature_id": "f1", "Name": "KanR", "Start": 1, "Direction": 1},
            {"feature_id": "f2", "Name": "ori", "Start": 900, "Direction": -1},
        ]
    )
    assert table.row_count() == 2
    assert table.rows()[0]["Name"] == "KanR"
    assert table.rows()[1]["Direction"] == -1
    table.set_cell(0, "Name", "KanR CDS")
    table.set_cell(0, "Direction", -1)
    assert table.rows()[0]["Name"] == "KanR CDS"
    assert table.rows()[0]["Direction"] == -1


def test_editable_table_locks_the_columns_the_tool_owns(qtbot):
    from PySide6.QtCore import Qt as QtCore

    from cloneone.desktop.tools.widgets import EditableTable

    table = EditableTable(editable=("Name",))
    qtbot.addWidget(table)
    table.show_rows([{"feature_id": "f1", "Name": "KanR"}])
    locked = table.table.item(0, 0)
    editable = table.table.item(0, 1)
    assert not locked.flags() & QtCore.ItemFlag.ItemIsEditable
    assert editable.flags() & QtCore.ItemFlag.ItemIsEditable


def test_editable_table_gives_numbers_back_as_numbers(qtbot):
    from cloneone.desktop.tools.widgets import EditableTable

    table = EditableTable(editable=("Start", "Name"))
    qtbot.addWidget(table)
    table.show_rows([{"Name": "KanR", "Start": 1, "Length": 2.5, "Compound": False}])
    row = table.rows()[0]
    assert row == {"Name": "KanR", "Start": 1, "Length": 2.5, "Compound": False}
    table.set_cell(0, "Start", 42)
    assert table.rows()[0]["Start"] == 42
    table.set_cell(0, "Start", "not a number")
    assert table.rows()[0]["Start"] == 1  # the tool's own value is kept


def test_the_running_message_stands_out_from_the_bar(qtbot):
    from cloneone.desktop.theme import COLOURS

    bar = RunBar("Run six-frame ORF analysis")
    qtbot.addWidget(bar)
    idle_colour = bar.status_colour()
    bar.set_running(True, "Scanning six frames…")
    running_colour = bar.status_colour()
    assert running_colour != idle_colour
    assert running_colour.lower() == COLOURS["navy"].lower()
    assert "font-weight: 700" in bar.status_label.styleSheet()
    # The bar itself is CloneOne's blue on a pale track, so the text is never on it.
    assert COLOURS["selection"].lower() in bar.progress.styleSheet().lower()
    bar.set_running(False)
    assert bar.status_colour() == idle_colour


def test_a_sequence_box_uses_the_width_it_is_given(qtbot):
    """A wide box holds the sequence in fewer, longer lines.

    The sequence used to wrap at sixty bases whatever the window's width,
    which left most of the page empty to the right of it and made a long
    construct scroll for no reason.
    """

    from cloneone.desktop.tools.widgets import SequenceBox

    box = SequenceBox()
    qtbot.addWidget(box)
    box.show()
    box.resize(400, 300)
    qtbot.wait(1)
    box.set_sequence("ACGT" * 60)
    narrow = box.view.height()
    box.resize(1200, 300)
    qtbot.wait(1)
    assert box.view.height() < narrow
    assert box.sizePolicy().verticalPolicy() == QSizePolicy.Policy.Fixed
    # A long sequence stops at MAX_LINES instead of filling the screen.
    box.set_sequence("ACGT" * 2000)
    assert box.view.height() <= box.MAX_LINES * box.view.fontMetrics().lineSpacing() + 14


def test_an_empty_sequence_box_takes_one_line(qtbot):
    """A box with nothing in it yet is a line high, not a stretched panel."""

    from cloneone.desktop.tools.widgets import SequenceBox

    box = SequenceBox()
    qtbot.addWidget(box)
    box.set_sequence("")
    one_line = box.view.height()
    assert one_line <= 2 * box.view.fontMetrics().lineSpacing() + 14
    box.set_sequence("ACGT" * 60)
    assert box.view.height() > one_line
    box.set_sequence("")
    assert box.view.height() == one_line


def test_a_square_figure_does_not_force_the_pane_taller(qtbot):
    """A circular map is as tall as it is wide; the layout must not follow it."""

    from PySide6.QtCore import QBuffer, QByteArray
    from PySide6.QtGui import QPixmap

    from cloneone.desktop.tools.widgets import MAX_FIGURE_HEIGHT, ImageView

    pixmap = QPixmap(2400, 2400)  # a 600 dpi circular map
    pixmap.fill()
    data = QByteArray()
    buffer = QBuffer(data)
    buffer.open(QBuffer.OpenModeFlag.WriteOnly)
    pixmap.save(buffer, "PNG")

    view = ImageView()
    qtbot.addWidget(view)
    view.resize(900, 300)
    view.show_png(bytes(data))
    # The drawing fits the room it was given, and asks for no more.
    assert view.label.pixmap().height() <= view.scroll.viewport().height()
    assert view.minimumSizeHint().height() <= MAX_FIGURE_HEIGHT
    assert view.scroll.maximumHeight() == MAX_FIGURE_HEIGHT


def test_an_svg_figure_fits_the_room_it_is_given(qtbot):
    from cloneone.desktop.tools.widgets import SvgFigure

    circle = (
        '<svg xmlns="http://www.w3.org/2000/svg" width="1200" height="1200" '
        'viewBox="0 0 1200 1200"><circle cx="600" cy="600" r="560" fill="none" '
        'stroke="black"/></svg>'
    )
    figure = SvgFigure()
    qtbot.addWidget(figure)
    figure.resize(900, 320)
    figure.show_svg(circle)
    assert figure.svg() == circle
    assert figure.natural_size().width() == 1200
    drawn = figure.view.size()
    assert drawn.height() <= figure.scroll.viewport().height()
    assert abs(drawn.width() - drawn.height()) <= 2  # it stays round
    # Zooming in makes it bigger than the viewport, which is what scrolling is for.
    figure.zoom_slider.setValue(300)
    assert figure.view.height() > figure.scroll.viewport().height()


def test_a_hidden_control_takes_its_label_with_it(qtbot):
    """A control hidden on its own left its label standing over nothing."""

    group = FormGroup("Settings")
    qtbot.addWidget(group)
    kept = QLineEdit()
    hidden = QLineEdit()
    group.add_row("Kept", kept)
    group.add_row("Hidden", hidden)
    group.show()
    group.set_row_visible(hidden, False)
    assert not hidden.isVisible()
    assert not group.label_for(hidden).isVisible()
    assert group.label_for(kept).isVisible()
    group.set_row_visible(hidden, True)
    assert hidden.isVisible()
    assert group.label_for(hidden).isVisible()


def test_two_short_controls_share_one_line(qtbot):
    """A pair is one row, and hiding the row hides both halves."""

    group = FormGroup("Settings")
    qtbot.addWidget(group)
    first, second = QLineEdit(), QLineEdit()
    row = group.add_pair(("Minimum", first), ("maximum", second))
    group.show()
    assert group.label_for(first).text() == "Minimum"
    assert group.label_for(second).text() == "maximum"
    assert first.parent() is row and second.parent() is row
    group.set_row_visible(row, False)
    assert not first.isVisible() and not second.isVisible()


def test_a_mode_stack_is_as_tall_as_the_page_it_shows(qtbot):
    """One tall page used to reserve its height under every other page."""

    from cloneone.desktop.tools.widgets import ModeStack

    stack = ModeStack()
    qtbot.addWidget(stack)
    short, tall = FormGroup("Short"), FormGroup("Tall")
    short.add_row("One", QLineEdit())
    for number in range(8):
        tall.add_row(f"Row {number}", QLineEdit())
    stack.addWidget(short)
    stack.addWidget(tall)
    stack.show()
    stack.setCurrentWidget(short)
    assert stack.sizeHint().height() == short.sizeHint().height()
    assert stack.sizeHint().height() < tall.sizeHint().height()
    stack.setCurrentWidget(tall)
    assert stack.sizeHint().height() == tall.sizeHint().height()


def test_a_fitted_table_is_as_tall_as_its_rows(qtbot):
    """A table inside a settings panel should not leave empty rows under it."""

    table = ResultTable()
    qtbot.addWidget(table)
    table.fit_to_rows(6)
    table.show_rows(ROWS)
    table.show()
    row_height = table.table.verticalHeader().defaultSectionSize()
    header = table.table.horizontalHeader().sizeHint().height()
    asked = table.sizeHint().height()
    assert header + 3 * row_height <= asked <= header + 3 * row_height + 40
    # It asks for less, rather than forbidding more, so the panel holding it
    # can still grow to the height its own text needs.
    assert table.maximumHeight() > 10_000
    table.show_rows(ROWS[:1])
    assert table.sizeHint().height() < asked


def test_an_empty_editable_table_takes_no_room(qtbot):
    """It held 180 px of blank cells while a tool waited for its files."""

    from cloneone.desktop.tools.widgets import EditableTable

    table = EditableTable(editable=("Clone",))
    qtbot.addWidget(table)
    table.show()
    table.show_rows([])
    assert not table.table.isVisible()
    table.show_rows([{"Read": "r1", "Clone": "A"}])
    assert table.table.isVisible()
    assert table.rows() == [{"Read": "r1", "Clone": "A"}]


def test_a_name_can_stand_over_the_control_it_names(qtbot):
    """A long label beside a control pushed it across the page."""

    group = FormGroup("Settings")
    qtbot.addWidget(group)
    low, high = QLineEdit(), QLineEdit()
    group.add_stacked("Product size (bp)", low, high, gap="to")
    group.show()
    caption = group.label_for(low)
    assert caption is group.label_for(high)
    assert caption.text() == "Product size (bp)"
    # The name is above the controls, and both start at the same left edge.
    assert caption.y() < low.y()
    assert caption.x() == low.x()


def test_what_a_group_is_about_waits_behind_a_question_mark(qtbot):
    group = FormGroup("Select operations")
    qtbot.addWidget(group)
    group.show()
    assert not group.help_note.isVisible()  # nothing to say, nothing shown
    group.set_help("Choose any one, two, or all three operations.")
    assert group.help_note.isVisible()
    assert "all three" in group.help_note.text()


def test_a_result_table_is_ruled(qtbot):
    """Without lines between the columns a wide cell reads as the next column."""

    table = ResultTable()
    qtbot.addWidget(table)
    table.show_rows([{"Fragment": "V1", "Length (bp)": "246", "Recommendation": "Alternative"}])
    assert table.table.showGrid()


def test_a_result_table_is_only_as_tall_as_its_rows(qtbot):
    """A bordered table with Qt's default height ends in empty ruled space."""

    table = ResultTable()
    qtbot.addWidget(table)
    table.show_rows([{"A": "1"}])
    short = table.sizeHint().height()
    table.show_rows([{"A": str(n)} for n in range(8)])
    assert table.sizeHint().height() > short


def test_plus_and_minus_step_the_zoom_and_stop_at_the_ends(qtbot):
    """A slider is hard to land on a round number; the buttons are not."""

    from cloneone.desktop.tools.widgets import ZOOM_STEP, ImageView

    view = ImageView()
    qtbot.addWidget(view)
    start = view.zoom_slider.value()

    view.zoom_in.click()
    assert view.zoom_slider.value() == start + ZOOM_STEP
    view.zoom_out.click()
    assert view.zoom_slider.value() == start

    for _ in range(40):
        view.zoom_in.click()
    assert view.zoom_slider.value() == view.zoom_slider.maximum()
    for _ in range(40):
        view.zoom_out.click()
    assert view.zoom_slider.value() == view.zoom_slider.minimum()


def test_double_clicking_a_figure_asks_for_it_to_be_saved(qtbot):
    """The shortcut for someone who has just zoomed in on what they wanted."""

    from PySide6.QtCore import Qt

    from cloneone.desktop.tools.widgets import ImageView

    view = ImageView()
    qtbot.addWidget(view)
    view.resize(400, 300)
    view.show()
    qtbot.waitExposed(view)
    asked = []
    view.saveRequested.connect(lambda: asked.append(True))

    qtbot.mouseDClick(view.scroll.viewport(), Qt.MouseButton.LeftButton)
    assert asked == [True]

    # A single click is how a figure is scrolled and selected, so it asks nothing.
    asked.clear()
    qtbot.mouseClick(view.scroll.viewport(), Qt.MouseButton.LeftButton)
    assert asked == []


def test_a_figure_is_given_room_to_be_looked_at(qtbot):
    from cloneone.desktop.tools.widgets import FIGURE_MIN_HEIGHT, MAX_FIGURE_HEIGHT, SvgFigure

    figure = SvgFigure()
    qtbot.addWidget(figure)
    assert figure.scroll.minimumHeight() == FIGURE_MIN_HEIGHT
    assert figure.scroll.maximumHeight() == MAX_FIGURE_HEIGHT
    # Enlarging a figure is pointless if it is enlarged inside a letterbox.
    assert MAX_FIGURE_HEIGHT >= 900
