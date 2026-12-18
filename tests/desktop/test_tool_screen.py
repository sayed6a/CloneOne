"""The frame every native tool screen is built on."""

import threading

import pytest
from PySide6.QtWidgets import QLabel, QLineEdit, QWidget

from cloneone.desktop.theme import COLOURS, stylesheet
from cloneone.desktop.tools.screen import ToolOutput, ToolScreen

EGFP = "ATGGTGAGCAAGGGCGAGGAGCTGTTCACCGGGGTGGTGCCCATCCTGGTCGAGCTGGACGGCGACGTAAACGGCCACAAGTTC"


class StubScreen(ToolScreen):
    route = "stub-tool"
    title = "Stub Tool"
    description = "A tool that counts bases."
    run_label = "Count the bases"
    method_text = "Counting is exact; it proves nothing about expression."

    def build_settings(self):
        group = self.add_settings_group("1  Settings")
        self.label_field = group.add_row("Label", QLineEdit("count"))

    def read_settings(self):
        return {"label": self.label_field.text()}

    def run(self, document, settings):
        self.ran_on_thread = threading.current_thread().name
        if settings["label"] == "boom":
            raise ValueError("The label 'boom' is not allowed.")
        return {"length": len(document.sequence), "label": settings["label"]}

    def show_results(self, result):
        self.notice.inform(f"{result['label']}: {result['length']} bases")
        self.add_save_button(
            "Save the count as CSV to library",
            lambda: ToolOutput(
                data=f"label,length\n{result['label']},{result['length']}\n".encode(),
                file_name=f"{self.document.name}_count.csv",
                mime="text/csv",
            ),
        )


@pytest.fixture
def screen(qtbot, library, write_genbank):
    project = library.create_project("P")
    folder = library.create_folder(project, "Inserts")
    write_genbank(library.root / folder / "EGFP.gb", EGFP)
    library.scan()
    record = library.index.by_path(f"{folder}/EGFP.gb")
    widget = StubScreen(library, item_id=record.item_id)
    qtbot.addWidget(widget)
    return widget, record


def test_screen_names_its_item_and_not_itself(screen):
    """The pane that holds the screen names the tool, so the screen does not."""

    widget, record = screen
    assert not hasattr(widget, "title_label")
    assert not hasattr(widget, "description_label")
    assert record.name in widget.item_label.text()
    assert widget.document.sequence == EGFP
    assert widget.run_bar.button.text() == "Count the bases"


def test_run_calls_the_tool_off_the_main_thread_and_shows_its_result(screen, qtbot):
    widget, _record = screen
    with qtbot.waitSignal(widget.runFinished, timeout=5000):
        widget.run_bar.button.click()
    assert widget.ran_on_thread != threading.main_thread().name
    assert widget.notice.text() == f"count: {len(EGFP)} bases"
    assert widget.notice.level() == "info"
    assert not widget.run_bar.progress.isVisibleTo(widget)


def test_a_failing_run_says_why_and_offers_the_button_again(screen, qtbot):
    widget, _record = screen
    widget.label_field.setText("boom")
    with qtbot.waitSignal(widget.runFinished, timeout=5000):
        widget.run_bar.button.click()
    assert widget.notice.level() == "error"
    assert widget.notice.text() == "The label 'boom' is not allowed."
    assert widget.run_bar.button.text() == "Count the bases"
    assert widget.run_bar.button.isEnabled()


def test_saving_a_result_hands_the_bytes_over(screen, qtbot):
    widget, record = screen
    with qtbot.waitSignal(widget.runFinished, timeout=5000):
        widget.run_bar.button.click()
    button = widget.save_button("Save the count as CSV to library")
    with qtbot.waitSignal(widget.resultProduced) as blocker:
        button.click()
    output, input_ids = blocker.args
    assert output.file_name == "EGFP_count.csv"
    assert output.mime == "text/csv"
    assert output.data.decode().splitlines()[1] == f"count,{len(EGFP)}"
    assert input_ids == [record.item_id]


def test_reset_clears_the_results_and_the_message(screen, qtbot):
    widget, _record = screen
    with qtbot.waitSignal(widget.runFinished, timeout=5000):
        widget.run_bar.button.click()
    assert widget.save_buttons()
    widget.reset_button.click()
    assert widget.notice.text() == ""
    assert widget.save_buttons() == []
    assert widget.result is None


def test_reset_puts_the_settings_back_and_lets_the_sequence_go(screen, qtbot):
    """Reset tool means the whole screen, not only the output under it."""

    widget, _record = screen
    widget.label_field.setText("changed")
    with qtbot.waitSignal(widget.runFinished, timeout=5000):
        widget.run_bar.button.click()

    widget.reset_button.click()

    assert widget.label_field.text() == "count"
    assert widget.document is None
    assert widget.item_id is None
    assert not widget.run_bar.button.isEnabled()
    assert "Choose" in widget.run_bar.status_label.text()


def test_reset_puts_every_kind_of_setting_back(qtbot, library):
    """Boxes, ticks, numbers, fields and lists all return to how they opened."""

    from PySide6.QtWidgets import (
        QCheckBox,
        QComboBox,
        QDoubleSpinBox,
        QListWidget,
        QSpinBox,
    )

    class ManySettings(ToolScreen):
        route = "many-settings"
        title = "Many Settings"
        needs_item = False

        def build_settings(self):
            group = self.add_settings_group("1  Settings")
            self.box = QComboBox()
            for name in ("first", "second", "third"):
                self.box.addItem(name, name)
            group.add_row("Choice", self.box)
            self.tick = QCheckBox("A preference")
            group.add_widget(self.tick)
            self.number = QSpinBox()
            self.number.setRange(0, 100)
            self.number.setValue(20)
            group.add_row("Number", self.number)
            self.decimal = QDoubleSpinBox()
            self.decimal.setValue(1.5)
            group.add_row("Decimal", self.decimal)
            self.field = group.add_row("Field", QLineEdit("start"))
            self.chooser = QListWidget()
            self.chooser.setSelectionMode(QListWidget.SelectionMode.MultiSelection)
            for name in ("one", "two", "three"):
                self.chooser.addItem(name)
            self.chooser.item(0).setSelected(True)
            group.add_row("Chooser", self.chooser)

    widget = ManySettings(library)
    qtbot.addWidget(widget)

    widget.box.setCurrentIndex(2)
    widget.tick.setChecked(True)
    widget.number.setValue(95)
    widget.decimal.setValue(9.5)
    widget.field.setText("typed over")
    widget.chooser.item(0).setSelected(False)
    widget.chooser.item(2).setSelected(True)

    widget.reset()

    assert widget.box.currentIndex() == 0
    assert not widget.tick.isChecked()
    assert widget.number.value() == 20
    assert widget.decimal.value() == 1.5
    assert widget.field.text() == "start"
    assert [item.text() for item in widget.chooser.selectedItems()] == ["one"]


def test_a_screen_is_told_when_it_has_been_reset(screen):
    """A sequence a screen loaded beside the main one is let go of there."""

    widget, _record = screen
    calls = []
    widget.on_reset = lambda: calls.append(True)
    widget.reset_button.click()
    assert calls == [True]


def test_without_a_readable_item_the_run_button_explains_itself(qtbot, library):
    widget = StubScreen(library, item_id=None)
    qtbot.addWidget(widget)
    assert not widget.run_bar.button.isEnabled()
    assert "Choose" in widget.run_bar.status_label.text()


def test_an_unreadable_item_is_reported_not_run(qtbot, library):
    project = library.create_project("P")
    folder = library.create_folder(project, "Inserts")
    (library.root / folder / "broken.gb").write_text("LOCUS nonsense\n", encoding="utf-8")
    library.scan()
    record = library.index.by_path(f"{folder}/broken.gb")
    widget = StubScreen(library, item_id=record.item_id)
    qtbot.addWidget(widget)
    assert widget.document is None
    assert widget.notice.level() == "error"
    assert not widget.run_bar.button.isEnabled()


def test_the_method_section_carries_the_tools_own_words(screen):
    widget, _record = screen
    assert widget.method_box.text() == "Counting is exact; it proves nothing about expression."


def test_the_run_button_keeps_its_blue_fill_inside_the_page(screen, qapp):
    """White Run-button text on a near-white fill is unreadable.

    The page carries its own background. If that rule were written without a
    selector, Qt would cascade it into every child widget, and the primary
    button would keep its white text on the page's pale background.
    """

    widget, _record = screen
    before = qapp.styleSheet()
    qapp.setStyleSheet(stylesheet())
    try:
        widget.show()
        image = widget.run_bar.button.grab().toImage()
    finally:
        qapp.setStyleSheet(before)
    counts: dict[str, int] = {}
    for y in range(2, image.height() - 2):
        for x in range(2, image.width() - 2):
            name = image.pixelColor(x, y).name()
            counts[name] = counts.get(name, 0) + 1
    fill, _count = max(counts.items(), key=lambda pair: pair[1])
    assert fill == COLOURS["selection"].lower()
    assert "#toolPage" in widget.findChild(QWidget, "toolPage").styleSheet()


def test_many_section_ticks_wrap_instead_of_widening_the_screen(screen):
    """Seven sections must not push the page sideways.

    The ticks sit in a flow layout, so they take a second line when the bar
    runs out of width.
    """

    widget, _record = screen
    widget.resize(700, 600)
    widget.show()
    for index in range(7):
        widget.add_result_section(f"Section number {index}", QLabel(f"body {index}"))
    widget.sections_bar.adjustSize()
    ticks = [widget.section_tick(f"Section number {index}") for index in range(7)]
    widest = max(tick.sizeHint().width() for tick in ticks)

    assert widget._sections_host.sizeHint().width() <= widget.width()
    assert widget.sections_bar.sizeHint().width() <= widget.width()
    # The bar is taller than one row of ticks, which is what wrapping looks like.
    assert widget._sections_flow.heightForWidth(widest * 3) > ticks[0].sizeHint().height()


def test_a_button_keeps_the_ampersand_in_a_tool_name(qapp):
    """Qt reads "&" as a keyboard mnemonic; a tool's name must survive it."""

    from cloneone.desktop.tools.widgets import plain_button

    button = plain_button("Find Restriction Sites & Map")
    assert button.text() == "Find Restriction Sites && Map"
    # Qt strips the marker again when it draws the label.
    assert "&" not in button.text().replace("&&", "")


def test_a_figure_keeps_its_own_proportions(qapp):
    """A QSvgWidget stretches its drawing; the figure must not let it."""

    from cloneone.desktop.tools.widgets import SvgFigure

    figure = SvgFigure()
    figure.resize(400, 400)
    figure.show_svg(
        '<svg xmlns="http://www.w3.org/2000/svg" width="200" height="100">'
        '<rect width="200" height="100" fill="#145DA0"/></svg>'
    )
    # 2:1 artwork in a 400 px-wide figure asks for half that in height.
    assert figure.view.height() == round(figure.view.width() / 2)
    figure.resize(600, 400)
    assert figure.view.height() == round(figure.view.width() / 2)


def test_a_picture_follows_the_width_it_is_given(qapp):
    """The drawn picture is rescaled when the pane changes width."""

    from PySide6.QtCore import QBuffer, QByteArray
    from PySide6.QtGui import QColor, QPixmap

    from cloneone.desktop.tools.widgets import ImageView

    source = QPixmap(40, 20)
    source.fill(QColor("#145DA0"))
    data = QByteArray()
    buffer = QBuffer(data)
    buffer.open(QBuffer.OpenModeFlag.WriteOnly)
    source.save(buffer, "PNG")
    buffer.close()

    view = ImageView()
    view.resize(400, 300)
    view.show()
    qapp.processEvents()
    view.show_png(bytes(data))
    first = view.label.pixmap().width()
    assert first > 0
    view.resize(760, 300)
    qapp.processEvents()
    assert view.label.pixmap().width() > first
    view.close()


# -- the notes, the item picker and the sequence display -------------------


def test_the_notes_are_behind_a_question_mark_beside_the_tool(screen):
    """The explanation is read before running, not found under the results."""

    widget, _record = screen
    assert widget.method_box.button.text() == "?"
    assert widget.method_box.text() == StubScreen.method_text
    # It sits in the input half, not in the output half.
    assert widget.method_box.parentWidget() is widget.input_page
    assert widget.method_box not in widget.results_page.findChildren(type(widget.method_box))


def test_a_tool_with_nothing_to_explain_shows_no_question_mark(qtbot, library):
    class Quiet(StubScreen):
        method_text = ""

    widget = Quiet(library)
    qtbot.addWidget(widget)
    assert not widget.method_box.isVisibleTo(widget)


def test_a_tool_loads_its_own_sequence(screen):
    """The tool is a piece of work on its own: it loads what it runs on."""

    widget, _record = screen
    assert widget.change_item_button.isVisibleTo(widget)
    assert widget.change_item_button.text() == "Load from library…"
    assert widget.input_group.isVisibleTo(widget)
    # A tool that loads more than one sequence does it where each belongs.
    assert widget.shows_input


# -- the two views a tool is made of ---------------------------------------


def test_a_tool_is_an_input_view_above_a_results_view(screen):
    """Loading, settings and Run above; what came back below."""

    widget, _record = screen
    assert widget.split.count() == 2
    assert widget.split.widget(0) is widget.scroll
    assert widget.split.widget(1) is widget.results_scroll
    # Either view can be put away from the bar between them.
    assert widget.split.childrenCollapsible()
    widget.minimise_settings()
    assert widget.split.sizes()[0] == 0
    widget.minimise_settings()
    assert widget.split.sizes()[0] > 0
    widget.minimise_output()
    assert widget.split.sizes()[1] == 0
    widget.minimise_output()
    assert widget.split.sizes()[1] > 0
    above = widget.input_page.findChildren(type(widget.run_bar))
    assert widget.run_bar in above
    assert widget.input_group.parentWidget() is widget.input_page
    assert widget.results_area.parentWidget() is widget.results_page
    assert widget.save_row.parentWidget() is widget.results_page
    # The output half says what it is, and says so before there is any.
    assert widget.output_heading.text() == "Output"
    assert widget.output_hint.isVisibleTo(widget.results_page)
    assert "when the tool is run" in widget.output_hint.text()


def test_running_again_replaces_the_results(screen, qtbot):
    """One run at a time: a second run shows its own results, not both."""

    widget, _record = screen
    with qtbot.waitSignal(widget.runFinished, timeout=5000):
        widget.run_bar.button.click()
    first = widget.notice.text()
    buttons = len(widget.save_buttons())
    widget.label_field.setText("second")
    with qtbot.waitSignal(widget.runFinished, timeout=5000):
        widget.run_bar.button.click()
    assert widget.notice.text() != first
    assert "second" in widget.notice.text()
    assert len(widget.save_buttons()) == buttons  # not doubled


def test_a_superseded_run_does_not_show_its_results(screen, qtbot):
    """Starting a run drops whatever the one before it would have said."""

    widget, _record = screen
    widget.start_run()
    widget.cancel_run()
    assert "cancelled" in widget.notice.text()
    with qtbot.waitSignal(widget.runFinished, timeout=5000):
        widget.run_bar.button.click()
    assert widget.result is not None


def test_the_hint_gives_way_to_the_output(screen, qtbot):
    widget, _record = screen
    assert widget.output_hint.isVisibleTo(widget.results_page)
    with qtbot.waitSignal(widget.runFinished, timeout=5000):
        widget.run_bar.button.click()
    assert not widget.output_hint.isVisibleTo(widget.results_page)
    widget.clear_results()
    assert widget.output_hint.isVisibleTo(widget.results_page)
