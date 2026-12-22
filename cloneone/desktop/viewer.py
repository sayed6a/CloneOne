"""The viewer under the item list: Map, Sequence, Features and History tabs."""

from __future__ import annotations

from datetime import datetime

from PySide6.QtCore import Qt, QUrl, Signal
from PySide6.QtGui import QColor, QDesktopServices, QPixmap
from PySide6.QtWidgets import (
    QAbstractItemView,
    QComboBox,
    QHBoxLayout,
    QHeaderView,
    QLabel,
    QPushButton,
    QScrollArea,
    QStackedWidget,
    QTableWidget,
    QTableWidgetItem,
    QTabWidget,
    QVBoxLayout,
    QWidget,
)

from cloneone.core.contracts import MoleculeType, SequenceDocument
from cloneone.desktop import item_reader
from cloneone.desktop.item_list import day_month_year, length_text
from cloneone.desktop.library_store import LibraryStore
from cloneone.desktop.map_layout import TYPE_COLOURS, colour_key, feature_label
from cloneone.desktop.map_view import MapView
from cloneone.desktop.sequence_view import SequencePanel
from cloneone.desktop.trace_view import TraceView
from cloneone.desktop.worker import run_in_background

FEATURE_COLUMNS = ("Name", "Type", "Start", "End", "Strand", "Length")


def _cell(text: str, *, right: bool = False) -> QTableWidgetItem:
    item = QTableWidgetItem(text)
    item.setFlags(Qt.ItemFlag.ItemIsEnabled | Qt.ItemFlag.ItemIsSelectable)
    if right:
        item.setTextAlignment(Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter)
    return item


def _swatch(colour: str):
    pixmap = QPixmap(12, 12)
    pixmap.fill(QColor(colour))
    return pixmap


def _table(columns) -> QTableWidget:
    table = QTableWidget(0, len(columns))
    table.setHorizontalHeaderLabels(list(columns))
    table.verticalHeader().hide()
    table.setShowGrid(False)
    table.setSelectionBehavior(QAbstractItemView.SelectionBehavior.SelectRows)
    table.setEditTriggers(QAbstractItemView.EditTrigger.NoEditTriggers)
    table.horizontalHeader().setStretchLastSection(True)
    table.horizontalHeader().setSectionResizeMode(QHeaderView.ResizeMode.Interactive)
    return table


class ViewerTabs(QWidget):
    loaded = Signal(str)

    def __init__(self, store: LibraryStore, parent: QWidget | None = None):
        super().__init__(parent)
        self.store = store
        self.current_item_id: str | None = None
        self.loaded_item_id: str | None = None
        self._documents: list[SequenceDocument] = []
        self._path = None

        self.name_label = QLabel("")
        self.name_label.setStyleSheet("font-size: 15px; font-weight: 700;")
        self.sub_label = QLabel("")
        self.sub_label.setObjectName("muted")
        self.record_picker = QComboBox()
        self.record_picker.currentIndexChanged.connect(self._show_document)
        self.record_picker.hide()
        self.warning_label = QLabel("")
        self.warning_label.setWordWrap(True)
        self.warning_label.setStyleSheet("color: #5C4300; background: #FFF4D6; padding: 4px 8px;")
        self.warning_label.hide()

        header = QWidget()
        header_layout = QHBoxLayout(header)
        header_layout.setContentsMargins(16, 10, 16, 6)
        titles = QVBoxLayout()
        titles.setSpacing(0)
        titles.addWidget(self.name_label)
        titles.addWidget(self.sub_label)
        header_layout.addLayout(titles, 1)
        header_layout.addWidget(self.record_picker)

        self.map_view = MapView()
        self.map_scroll = QScrollArea()
        self.map_scroll.setWidget(self.map_view)
        self.map_scroll.setWidgetResizable(True)
        self.map_scroll.setFrameShape(QScrollArea.Shape.NoFrame)
        self.map_panel = self._build_map_panel()
        self.trace_view = TraceView()
        self.trace_scroll = QScrollArea()
        self.trace_scroll.setWidget(self.trace_view)
        self.trace_scroll.setWidgetResizable(False)
        self.message_label = QLabel("")
        self.message_label.setWordWrap(True)
        self.message_label.setAlignment(Qt.AlignmentFlag.AlignCenter)
        self.message_label.setObjectName("muted")
        self.open_button = QPushButton("Open with its usual app")
        self.open_button.clicked.connect(self._open_attachment)
        message_page = QWidget()
        message_layout = QVBoxLayout(message_page)
        message_layout.addStretch(1)
        message_layout.addWidget(self.message_label)
        message_layout.addWidget(self.open_button, 0, Qt.AlignmentFlag.AlignHCenter)
        message_layout.addStretch(1)
        self.map_page = QStackedWidget()
        for page in (self.map_panel, self.trace_scroll, message_page):
            self.map_page.addWidget(page)
        self._message_page = message_page

        # The panel, not the bare painted view: the Sequence tab offers the
        # bases as text too, so a piece of them can be selected and copied.
        self.sequence_view = SequencePanel()
        self.features_table = _table(FEATURE_COLUMNS)
        for column, width in enumerate((220, 120, 80, 80, 60)):
            self.features_table.setColumnWidth(column, width)
        self.history_table = _table(("When", "What"))
        self.history_table.setColumnWidth(0, 150)

        self.tabs = QTabWidget()
        self.tabs.setDocumentMode(True)
        layout = QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.setSpacing(0)
        layout.addWidget(header)
        layout.addWidget(self.warning_label)
        layout.addWidget(self.tabs, 1)

    def _build_map_panel(self) -> QWidget:
        """The map, with the choice of drawing it as a ring or as a line.

        The record's own topology is the default and says so. Choosing the
        other shape changes the drawing only: a region of a plasmid often
        reads better as a line, and nothing about the record is altered.
        """

        self.map_shape = QComboBox()
        self.map_shape.addItem("As the record", "")
        self.map_shape.addItem("Circular", "circular")
        self.map_shape.addItem("Linear", "linear")
        self.map_shape.setToolTip("How to draw this map; the record is not changed")
        self.map_shape.currentIndexChanged.connect(
            lambda _index: self.map_view.set_mode(str(self.map_shape.currentData()))
        )
        row = QWidget()
        line = QHBoxLayout(row)
        line.setContentsMargins(16, 8, 16, 0)
        line.setSpacing(8)
        label = QLabel("Draw as")
        label.setObjectName("muted")
        line.addWidget(label)
        line.addWidget(self.map_shape)
        line.addStretch(1)
        panel = QWidget()
        layout = QVBoxLayout(panel)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.setSpacing(4)
        layout.addWidget(row)
        layout.addWidget(self.map_scroll, 1)
        return panel

    # -- tabs --------------------------------------------------------------

    def tab_labels(self) -> list[str]:
        return [self.tabs.tabText(index) for index in range(self.tabs.count())]

    def _set_tabs(self, kind: str) -> None:
        details = ((self.features_table, "Features"), (self.history_table, "History"))
        if kind == "trace":
            pages = ((self.map_page, "Trace"), (self.sequence_view, "Base calls"), *details)
        elif kind == "attachment":
            pages = ((self.map_page, "File"), (self.history_table, "History"))
        else:
            pages = ((self.map_page, "Map"), (self.sequence_view, "Sequence"), *details)
        if self.tab_labels() == [label for _, label in pages]:
            return
        while self.tabs.count():
            self.tabs.removeTab(0)
        for widget, label in pages:
            self.tabs.addTab(widget, label)

    def _show_message(self, text: str, *, with_open: bool = False) -> None:
        self.message_label.setText(text)
        self.open_button.setVisible(with_open)
        self.map_page.setCurrentWidget(self._message_page)

    # -- showing an item ---------------------------------------------------

    def show_item(self, item_id: str) -> None:
        record = self.store.index.get(item_id)
        if record is None:
            return
        self.current_item_id = item_id
        self.loaded_item_id = None
        if not self.store.read_only:
            self.store.index.record_opened(item_id)
        self._path = self.store.item_path(record.rel_path)
        self.name_label.setText(record.name)
        parts = [record.type_label, length_text(record)]
        if record.status == "ok" and record.description:
            parts.append(record.description)
        self.sub_label.setText(" · ".join(part for part in parts if part))
        self.warning_label.hide()
        self.record_picker.hide()
        self._fill_history(item_id)
        self._set_tabs(record.kind)
        self.features_table.setRowCount(0)
        self.sequence_view.set_sequence("")
        if record.kind == "attachment":
            self._show_message(
                f"{record.type_label} file. CloneOne keeps it in the library next to your "
                "sequences.",
                with_open=True,
            )
            self._finish(item_id)
            return
        self._show_message("Reading…")
        path = self._path
        run_in_background(
            lambda: item_reader.read_item(path),
            lambda content, i=item_id: self._on_loaded(i, content),
            lambda message, i=item_id: self._on_failed(i, message),
        )

    def _finish(self, item_id: str) -> None:
        self.loaded_item_id = item_id
        self.loaded.emit(item_id)

    def _on_failed(self, item_id: str, message: str) -> None:
        if item_id == self.current_item_id:
            self._show_message(f"CloneOne could not read this file: {message}")
            self._finish(item_id)

    def _on_loaded(self, item_id: str, content: item_reader.ItemContent) -> None:
        if item_id != self.current_item_id:
            return
        if content.error:
            self._show_message(content.error)
        elif content.trace is not None:
            trace = content.trace
            self.trace_view.set_trace(trace)
            self.map_page.setCurrentWidget(self.trace_scroll)
            self.sequence_view.set_sequence(trace.sequence)
            if trace.warnings:
                self.warning_label.setText(" ".join(trace.warnings))
                self.warning_label.show()
        else:
            self._documents = content.documents
            self.record_picker.blockSignals(True)
            self.record_picker.clear()
            self.record_picker.addItems([document.name for document in self._documents])
            self.record_picker.setCurrentIndex(0)
            self.record_picker.blockSignals(False)
            self.record_picker.setVisible(len(self._documents) > 1)
            self._show_document(0)
        self._finish(item_id)

    def _show_document(self, index: int) -> None:
        if not 0 <= index < len(self._documents):
            return
        document = self._documents[index]
        self.map_view.set_document(document)
        self.map_shape.blockSignals(True)
        self.map_shape.setCurrentIndex(0)
        self.map_shape.blockSignals(False)
        self.map_view.set_mode("")
        self.map_page.setCurrentWidget(self.map_panel)
        self.sequence_view.set_sequence(document.sequence)
        self._fill_features(document)

    def _fill_features(self, document: SequenceDocument) -> None:
        unit = "aa" if document.molecule_type is MoleculeType.PROTEIN else "bp"
        rows = [f for f in document.features if str(f.get("type") or "").lower() != "source"]
        self.features_table.setRowCount(len(rows))
        for row, feature in enumerate(rows):
            start, end = int(feature.get("start", 0)), int(feature.get("end", 0))
            parts = feature.get("parts") or [{"start": start, "end": end}]
            length = sum(int(p.get("end", 0)) - int(p.get("start", 0)) for p in parts)
            strand = {1: "+", -1: "−"}.get(feature.get("strand"), "—")
            name = _cell(feature_label(feature))
            name.setIcon(_swatch(TYPE_COLOURS[colour_key(feature)]))
            self.features_table.setItem(row, 0, name)
            self.features_table.setItem(row, 1, _cell(str(feature.get("type") or "")))
            self.features_table.setItem(row, 2, _cell(f"{start + 1:,}", right=True))
            self.features_table.setItem(row, 3, _cell(f"{end:,}", right=True))
            self.features_table.setItem(row, 4, _cell(strand))
            self.features_table.setItem(row, 5, _cell(f"{length:,} {unit}", right=True))

    def _fill_history(self, item_id: str) -> None:
        entries = self.store.index.history_for(item_id)
        self.history_table.setRowCount(len(entries))
        for row, entry in enumerate(entries):
            try:
                when = day_month_year(datetime.fromisoformat(entry.at).astimezone(), with_time=True)
            except ValueError:
                when = entry.at
            self.history_table.setItem(row, 0, _cell(when))
            self.history_table.setItem(row, 1, _cell(entry.text))

    def _open_attachment(self) -> None:
        if self._path is not None:
            QDesktopServices.openUrl(QUrl.fromLocalFile(str(self._path)))
