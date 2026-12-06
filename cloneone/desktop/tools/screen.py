"""The frame a native tool screen is built on.

A screen holds the tool's name, the library item it works on, its settings, a
Run button, its results and its Save buttons. Subclasses fill in the settings,
the calculation and how the results are shown; everything else is the same for
every tool, so the tools look and behave alike.
"""

from __future__ import annotations

from collections.abc import Callable
from dataclasses import dataclass, field

from PySide6.QtCore import Qt, Signal
from PySide6.QtWidgets import (
    QCheckBox,
    QFrame,
    QHBoxLayout,
    QLabel,
    QPushButton,
    QScrollArea,
    QSplitter,
    QSplitterHandle,
    QToolButton,
    QVBoxLayout,
    QWidget,
)

from cloneone.desktop.item_reader import read_item
from cloneone.desktop.library_store import LibraryStore
from cloneone.desktop.theme import COLOURS
from cloneone.desktop.tools.provenance import method_note
from cloneone.desktop.tools.widgets import (
    SECTION_HEADING_STYLE,
    FlowLayout,
    FormGroup,
    HelpNote,
    NoticeBar,
    RunBar,
)
from cloneone.desktop.worker import run_in_background

OUTPUT_HINT = "Output appears here when the tool is run."
# How the page is shared before anything has been run, and afterwards.
# Tall enough to hold the two keys that put one view away.
PANE_HANDLE_HEIGHT = 18
EMPTY_OUTPUT_SIZES = [640, 160]
OUTPUT_SIZES = [420, 420]


class _PaneHandle(QSplitterHandle):
    """The bar between the two views, with a key to put either one away."""

    minimiseFirst = Signal()
    minimiseSecond = Signal()

    def __init__(self, orientation, parent):
        super().__init__(orientation, parent)
        row = QHBoxLayout(self)
        row.setContentsMargins(0, 0, 0, 0)
        row.setSpacing(3)
        row.addStretch(1)
        for text, tip, signal in (
            ("▲", "Put the settings away", self.minimiseFirst),
            ("▼", "Put the output away", self.minimiseSecond),
        ):
            key = QToolButton(self)
            key.setObjectName("paneKey")
            key.setText(text)
            key.setToolTip(tip)
            key.setAccessibleName(tip)
            key.setCursor(Qt.CursorShape.ArrowCursor)
            key.clicked.connect(signal)
            row.addWidget(key)
        row.addStretch(1)


class _PaneSplitter(QSplitter):
    def createHandle(self) -> QSplitterHandle:  # Qt's own name
        return _PaneHandle(self.orientation(), self)


@dataclass(frozen=True)
class ToolOutput:
    """A file a tool produced, on its way to the Save sheet."""

    data: bytes
    file_name: str
    mime: str
    tags: tuple[str, ...] = field(default=())


class ToolScreen(QWidget):
    """Base class for the native tool screens.

    Subclasses set ``route``, ``title``, ``description``, ``run_label`` and
    ``method_text``, and implement ``build_settings``, ``read_settings``,
    ``run`` and ``show_results``.
    """

    resultProduced = Signal(object, object)  # ToolOutput, [input item ids]
    handoffRequested = Signal(str, object)  # route, payload
    runFinished = Signal()
    itemChangeRequested = Signal()

    route = ""
    title = ""
    description = ""
    run_label = "Run"
    method_text = ""
    # The science this screen calls into, so the method note can say where
    # its numbers came from and which of them are predictions. List the
    # computation modules themselves — each declares its own PROVENANCE —
    # and the note is assembled from their declarations rather than from a
    # sentence here that can drift out of step with them.
    method_sources: tuple = ()
    # A reading screen, such as a Scientific Guide, works on no library item and
    # calculates nothing: it hides the sequence row and the Run button.
    needs_item = True
    # Whether the screen offers its own "Load from library…" row. A tool that
    # loads more than one sequence does it where each one belongs instead.
    shows_input = True
    # A screen whose work begins as soon as its item is loaded has nothing to
    # run first, so it hides the Run button but keeps the sequence row.
    needs_run = True
    # What the input group is called. A tool whose item is not simply "the
    # sequence" — a backbone, a construct — says so here.
    input_title = "1  Sequence"

    def __init__(self, store: LibraryStore, item_id: str | None = None, parent=None):
        super().__init__(parent)
        self.store = store
        self.item_id: str | None = None
        self.document = None
        self.result = None
        self._save_buttons: dict[str, QPushButton] = {}
        self._build()
        self.build_settings()
        self._settings_layout.addStretch(0)
        self.set_item(item_id)

    # -- provenance --------------------------------------------------------

    def set_method_sources(self, *sources: object) -> None:
        """Rewrite the method note, citing these sources as well.

        For a screen whose references are only known once it has a result:
        pass the envelope. The declared ``method_sources`` are always
        included, so a caller never has to repeat them.
        """

        self.method_box.setText(method_note(self.method_text, *self.method_sources, *sources))

    # -- building ----------------------------------------------------------

    def _build(self) -> None:
        # The pane that holds the screen already names the tool, so the screen
        # does not name it again: the header is the Reset button alone.
        self.reset_button = QPushButton("Reset tool")
        self.reset_button.clicked.connect(self.reset)
        # What the tool does, what it does not establish and where its numbers
        # come from: read before running, not under the results.
        self.method_box = HelpNote(
            method_note(self.method_text, *self.method_sources),
            title=self.title or "About this tool",
        )
        header = QHBoxLayout()
        header.addStretch(1)
        header.addWidget(self.method_box, 0, Qt.AlignmentFlag.AlignTop)
        header.addWidget(self.reset_button, 0, Qt.AlignmentFlag.AlignTop)

        self.item_label = QLabel("")
        self.item_label.setWordWrap(True)
        # A tool is its own piece of work: the sequence it runs on is loaded
        # here, from the library, and stays loaded until another is.
        self.change_item_button = QPushButton("Load from library…")
        self.change_item_button.setObjectName("primary")
        self.change_item_button.clicked.connect(self.itemChangeRequested.emit)
        input_group = FormGroup(self.input_title)
        input_row = QWidget()
        row_layout = QHBoxLayout(input_row)
        row_layout.setContentsMargins(0, 0, 0, 0)
        row_layout.setSpacing(10)
        row_layout.addWidget(self.item_label, 1)
        row_layout.addWidget(self.change_item_button)
        input_group.add_widget(input_row)
        self.input_group = input_group

        self.notice = NoticeBar()
        self.run_bar = RunBar(self.run_label)
        self.run_bar.runRequested.connect(self.start_run)
        self.run_bar.cancelRequested.connect(self.cancel_run)

        # Only the main result is shown at first; the rest are ticked on when wanted.
        self.sections_bar = QFrame()
        self.sections_bar.setObjectName("toolSections")
        self.sections_bar.setStyleSheet(
            f"QFrame#toolSections {{ border: 1px solid {COLOURS['line']}; border-radius: 8px;"
            f" background: {COLOURS['window']}; }}"
        )
        self._sections_layout = QHBoxLayout(self.sections_bar)
        self._sections_layout.setContentsMargins(12, 8, 12, 8)
        self._sections_layout.setSpacing(14)
        self._sections_title = QLabel("Also show")
        self._sections_title.setStyleSheet(SECTION_HEADING_STYLE)
        self._sections_layout.addWidget(self._sections_title, 0, Qt.AlignmentFlag.AlignTop)
        # The ticks wrap onto a second line rather than pushing the page sideways.
        self._sections_host = QWidget()
        self._sections_flow = FlowLayout(self._sections_host)
        self._sections_layout.addWidget(self._sections_host, 1)
        self.sections_bar.hide()
        self._sections: dict[str, QCheckBox] = {}
        self._section_holders: dict[str, QWidget] = {}

        self.results_area = QWidget()
        self._results_layout = QVBoxLayout(self.results_area)
        self._results_layout.setContentsMargins(0, 0, 0, 0)
        self._results_layout.setSpacing(12)

        self.save_row = QWidget()
        self._save_layout = QHBoxLayout(self.save_row)
        self._save_layout.setContentsMargins(0, 0, 0, 0)
        self._save_layout.setSpacing(10)
        self._save_layout.addStretch(1)

        self.settings_area = QWidget()
        self._settings_layout = QVBoxLayout(self.settings_area)
        self._settings_layout.setContentsMargins(0, 0, 0, 0)
        self._settings_layout.setSpacing(12)

        # A tool is two views, one above the other: what is to be run, and
        # what came back from running it. Changing a setting above and
        # running again replaces what is below; nothing accumulates.
        self.output_heading = QLabel("Output")
        self.output_heading.setStyleSheet("font-size: 15px; font-weight: 700;")
        self.output_hint = QLabel(OUTPUT_HINT)
        self.output_hint.setObjectName("muted")
        self.output_hint.setWordWrap(True)

        self.input_page = self._build_view(
            [header, input_group, self.settings_area, self.run_bar, self.notice]
        )
        self.results_page = self._build_view(
            [
                self.output_heading,
                self.output_hint,
                self.sections_bar,
                self.results_area,
                self.save_row,
            ]
        )

        if not self.shows_input:
            # The tool loads its sequences itself, lower down: an input row
            # above them would be a second place to load the same thing.
            self.input_group.hide()
        if not self.needs_run:
            self.run_bar.hide()
        if not self.needs_item:
            self.input_group.hide()
            self.run_bar.hide()
            # Disabled too, so nothing can start a calculation that does not exist.
            self.run_bar.set_ready(False, "")

        self.scroll = self._build_scroller(self.input_page)
        self.results_scroll = self._build_scroller(self.results_page)
        self.split = _PaneSplitter(Qt.Orientation.Vertical)
        self.split.addWidget(self.scroll)
        self.split.addWidget(self.results_scroll)
        self.split.setHandleWidth(PANE_HANDLE_HEIGHT)
        # Either view can be put away from the bar between them, so the other
        # has the whole pane: the settings while a long result is read, the
        # output while the settings are set.
        self.split.setChildrenCollapsible(True)
        self.split.setStretchFactor(1, 1)
        handle = self.split.handle(1)
        if isinstance(handle, _PaneHandle):
            handle.minimiseFirst.connect(self.minimise_settings)
            handle.minimiseSecond.connect(self.minimise_output)
        # The output takes the room it needs, and no room before it exists:
        # the settings have the page until something has been run, and the
        # two share it afterwards. Once the person drags the bar, the sizes
        # are theirs and nothing moves them again.
        self._split_moved = False
        self.split.splitterMoved.connect(self._on_split_moved)
        self.split.setSizes(EMPTY_OUTPUT_SIZES)
        outer = QVBoxLayout(self)
        outer.setContentsMargins(0, 0, 0, 0)
        outer.addWidget(self.split)

    def _on_split_moved(self, _position: int, _index: int) -> None:
        self._split_moved = True

    # -- putting one view away ---------------------------------------------

    def minimise_settings(self) -> None:
        """Collapse the settings, or bring them back if they are away."""

        top, bottom = self.split.sizes()
        total = max(top + bottom, 1)
        self.split.setSizes(list(OUTPUT_SIZES) if top == 0 else [0, total])
        self._split_moved = True

    def minimise_output(self) -> None:
        """Collapse the output, or bring it back if it is away."""

        top, bottom = self.split.sizes()
        total = max(top + bottom, 1)
        self.split.setSizes(list(OUTPUT_SIZES) if bottom == 0 else [total, 0])
        self._split_moved = True

    def _share_the_page(self, *, with_output: bool) -> None:
        """Give the output half its room, unless the person has set it."""

        if self._split_moved:
            return
        self.split.setSizes(OUTPUT_SIZES if with_output else EMPTY_OUTPUT_SIZES)

    @staticmethod
    def _build_view(parts) -> QWidget:
        """One of the two views, laid out and painted like a tool page."""

        page = QWidget()
        # The selector matters: a bare "background:" would cascade into every child, and the
        # primary Run button would lose its blue fill while keeping its white text.
        page.setObjectName("toolPage")
        page.setStyleSheet(f"QWidget#toolPage {{ background: {COLOURS['panel']}; }}")
        layout = QVBoxLayout(page)
        layout.setContentsMargins(16, 14, 16, 16)
        layout.setSpacing(12)
        for part in parts:
            if isinstance(part, QWidget):
                layout.addWidget(part)
            else:
                layout.addLayout(part)
        layout.addStretch(1)
        return page

    @staticmethod
    def _build_scroller(page: QWidget) -> QScrollArea:
        scroll = QScrollArea()
        scroll.setWidgetResizable(True)
        scroll.setFrameShape(QScrollArea.Shape.NoFrame)
        scroll.setWidget(page)
        return scroll

    def set_picker_visible(self, on: bool = True) -> None:
        """Whether this screen offers to load a sequence of its own."""

        self.change_item_button.setVisible(bool(on) and self.needs_item)

    def settings_widget(self, widget: QWidget) -> QWidget:
        """A whole panel in the settings view, where a tool is one piece."""

        self._settings_layout.addWidget(widget)
        return widget

    def add_settings_group(self, title: str) -> FormGroup:
        group = FormGroup(title)
        self._settings_layout.addWidget(group)
        return group

    def add_result_widget(self, widget: QWidget) -> QWidget:
        self._results_layout.addWidget(widget)
        self.output_hint.hide()  # there is output now
        self._share_the_page(with_output=True)
        return widget

    def add_result_section(
        self, title: str, widget: QWidget, *, shown: bool = False, heading: bool = True
    ) -> QWidget:
        """A part of the results the person can tick on, off by default.

        The main result of a tool passes ``shown=True``; everything else stays
        out of the way until it is asked for, so a screen does not open with
        every table at once. A widget that already carries its own title —
        a step of a cloning run, say — passes ``heading=False``, so the name
        is not written twice.
        """
        holder = QWidget()
        layout = QVBoxLayout(holder)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.setSpacing(4)
        if heading:
            caption = QLabel(title)
            caption.setStyleSheet(SECTION_HEADING_STYLE)
            layout.addWidget(caption)
        layout.addWidget(widget)
        self._results_layout.addWidget(holder)
        holder.setVisible(shown)
        self.output_hint.hide()
        self._share_the_page(with_output=True)

        tick = QCheckBox(title)
        tick.setChecked(shown)
        tick.toggled.connect(holder.setVisible)
        self._sections_flow.addWidget(tick)
        self._sections[title] = tick
        self._section_holders[title] = holder
        self.sections_bar.show()
        return holder

    def remove_result_section(self, title: str) -> None:
        """Take a section away again, tick and all.

        A tool whose steps are run more than once replaces them rather than
        stacking a second copy under the same name. A title that is not
        there is not an error: the output may already have been cleared.
        """

        tick = self._sections.pop(title, None)
        if tick is not None:
            self._sections_flow.removeWidget(tick)
            tick.setParent(None)
            tick.deleteLater()
        holder = self._section_holders.pop(title, None)
        if holder is not None:
            self._results_layout.removeWidget(holder)
            holder.setParent(None)
            holder.deleteLater()
        if not self._sections:
            self.sections_bar.hide()

    def set_section_shown(self, title: str, on: bool) -> None:
        """Tick a section on or off as the tool itself would."""

        tick = self._sections.get(title)
        if tick is not None:
            tick.setChecked(bool(on))

    def has_result_section(self, title: str) -> bool:
        return title in self._sections

    def section_tick(self, title: str) -> QCheckBox:
        return self._sections[title]

    def shown_sections(self) -> list[str]:
        return [title for title, tick in self._sections.items() if tick.isChecked()]

    def add_save_button(self, label: str, build: Callable[[], ToolOutput]) -> QPushButton:
        button = QPushButton(label)
        button.clicked.connect(lambda: self._save(build))
        self._save_layout.insertWidget(self._save_layout.count() - 1, button)
        self._save_buttons[label] = button
        return button

    def save_button(self, label: str) -> QPushButton:
        return self._save_buttons[label]

    def save_buttons(self) -> list[QPushButton]:
        return list(self._save_buttons.values())

    # -- the library item --------------------------------------------------

    def set_item(self, item_id: str | None) -> None:
        """Load the library item this tool works on, and say what is wrong if it cannot."""
        self.item_id = item_id
        self._handed_ids = []
        if not self.needs_item:
            # A reading screen takes no item: remembering the id keeps the tool
            # pane from reloading the screen each time the selection changes.
            return
        self.document = None
        self.clear_results()
        self.notice.clear()
        record = self.store.index.get(item_id) if item_id else None
        if record is None:
            self.item_label.setText("No item chosen.")
            self.run_bar.set_ready(False, "Choose a sequence from the library first.")
            return
        self.item_label.setText(self._item_description(record))
        content = read_item(self.store.root / record.rel_path)
        if content.error or not content.documents:
            self.notice.fail(content.error or "CloneOne found no sequence record in this file.")
            self.run_bar.set_ready(False, "")
            return
        self.document = content.documents[0]
        self.on_item_loaded(self.document)

    def set_document(self, document, *, label: str = "", input_ids=()) -> None:
        """Work on a sequence that is not in the library, such as another tool's draft.

        A hand-off carries the draft itself, because a design or a generated
        construct has no library item until the person saves it. ``input_ids``
        are the library items it came from, so a result saved here is still
        linked to them.
        """

        self.item_id = None
        self._handed_ids = [str(item_id) for item_id in input_ids if item_id]
        self.document = None
        self.clear_results()
        self.notice.clear()
        if document is None:
            self.item_label.setText("No item chosen.")
            self.run_bar.set_ready(False, "Choose a sequence from the library first.")
            return
        self.item_label.setText(
            label or f"{document.name} · not saved yet · {document.length:,} bp"
        )
        self.document = document
        self.on_item_loaded(document)

    @staticmethod
    def _item_description(record) -> str:
        parts = [record.name, record.type_label]
        if record.length is not None:
            parts.append(f"{record.length:,} {record.unit}")
        return " · ".join(part for part in parts if part)

    def on_item_loaded(self, document) -> None:
        """Called when a readable item is loaded; subclasses may refuse it here."""
        self.run_bar.set_ready(True, "")

    def input_ids(self) -> list[str]:
        if self.item_id:
            return [self.item_id]
        # A handed-over draft keeps the library items it was made from.
        return list(getattr(self, "_handed_ids", []))

    # -- running -----------------------------------------------------------

    def start_run(self) -> None:
        if self.document is None:
            return
        self.notice.clear()
        self.clear_results()
        settings = self.read_settings()
        self._run_token = object()
        token = self._run_token
        self.run_bar.set_running(True, self.running_text())
        document = self.document

        def work():
            return self.run(document, settings)

        def done(result) -> None:
            if token is not self._run_token:
                return  # a cancelled or superseded run
            self.result = result
            self.run_bar.set_running(False)
            self.show_results(result)
            # Whatever shape the output took, it is here now.
            self.output_hint.hide()
            self._share_the_page(with_output=True)
            self.runFinished.emit()

        def failed(message: str) -> None:
            if token is not self._run_token:
                return
            self.run_bar.set_running(False)
            self.notice.fail(message)
            self.runFinished.emit()

        run_in_background(work, done, failed)

    def cancel_run(self) -> None:
        """Let go of the running calculation: its result is discarded."""
        self._run_token = object()
        self.run_bar.set_running(False)
        self.notice.inform("The run was cancelled.")

    def running_text(self) -> str:
        return "Working…"

    def clear_results(self) -> None:
        self.result = None
        self.output_hint.show()
        self._share_the_page(with_output=False)
        for tick in self._sections.values():
            self._sections_flow.removeWidget(tick)
            tick.setParent(None)
            tick.deleteLater()
        self._sections = {}
        self._section_holders = {}
        self.sections_bar.hide()
        while self._results_layout.count():
            item = self._results_layout.takeAt(0)
            if item.widget() is not None:
                item.widget().deleteLater()
        for button in self._save_buttons.values():
            self._save_layout.removeWidget(button)
            button.deleteLater()
        self._save_buttons = {}
        self.on_results_cleared()

    def on_results_cleared(self) -> None:
        """The output has been emptied: every widget in it is gone.

        A screen that keeps a reference to a panel it put in the output
        drops it here, so nothing points at a widget Qt has deleted.
        """

    def reset(self) -> None:
        self.clear_results()
        self.notice.clear()
        if self.document is not None:
            self.run_bar.set_ready(True, "")

    def _save(self, build: Callable[[], ToolOutput]) -> None:
        try:
            output = build()
        except Exception as exc:  # noqa: BLE001 - a failed export is user-facing.
            self.notice.fail(f"CloneOne could not prepare that file: {exc}")
            return
        self.resultProduced.emit(output, self.input_ids())

    # -- for subclasses ----------------------------------------------------

    def build_settings(self) -> None:
        """Add the tool's settings groups."""

    def read_settings(self):
        """Return the settings object the calculation needs."""
        return

    def run(self, document, settings):
        """Do the calculation. Runs on a worker thread; never touch widgets here."""
        raise NotImplementedError

    def show_results(self, result) -> None:
        """Fill the results area and add the Save buttons."""
        raise NotImplementedError
