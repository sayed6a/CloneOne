"""The plasmid workbench: one record, three ways of looking at it, one history.

A construct is held once, in a :class:`~cloneone.services.sequence_model.SequenceModel`,
and the ring, the line and the bases are three views of that one record. Picking
a gene on the map selects its bases; selecting bases shades the region on the
map; a base typed into the editor is applied to the record, which remaps the
annotations and recalculates the frames, and every view is redrawn from it.
There is no second copy of the sequence anywhere in here to fall out of step.

Down the left are the tools that ask the construct questions — where the
restriction enzymes cut it — and answer by pointing at bases, which the views
then mark and select. They read the record; they do not edit it.

Down the right, where the host asks for it, is the annotation that is chosen
and the fields that change it. Reading a plasmid is not correcting it: the
workbench a library item opens in is for looking, scanning and editing bases,
and gives the whole window to the construct. Final Construct Annotation, whose
work is correcting what the cloning produced, asks for the panel.

Nothing is written to the library until the reader asks: ``saveRequested``
carries the edited record out, and until then the original is what is on disk.
"""

from __future__ import annotations

from PySide6.QtCore import Qt, Signal
from PySide6.QtGui import QColor, QPixmap
from PySide6.QtWidgets import (
    QButtonGroup,
    QCheckBox,
    QComboBox,
    QFormLayout,
    QHBoxLayout,
    QLabel,
    QLineEdit,
    QPushButton,
    QScrollArea,
    QSizePolicy,
    QSplitter,
    QVBoxLayout,
    QWidget,
)

from cloneone.core.contracts import SequenceDocument
from cloneone.desktop import host
from cloneone.desktop.map_layout import TYPE_COLOURS, colour_key
from cloneone.desktop.map_view import MapView
from cloneone.desktop.theme import COLOURS
from cloneone.desktop.tools.sequence_track import (
    DRAG_SELECT,
    EDIT_REQUEST,
    FRAMES,
    SequenceTrackView,
)
from cloneone.desktop.tools.widgets import CheckCombo, NoticeBar
from cloneone.desktop.workbench_tools import WorkbenchTools
from cloneone.services.sequence_model import GENETIC_CODES, SequenceModel

# The GenBank feature types a reader is most likely to annotate by hand. The
# list is not a limit: a type read from a file is kept whatever it is.
FEATURE_TYPES = (
    "CDS",
    "gene",
    "promoter",
    "terminator",
    "RBS",
    "rep_origin",
    "primer_bind",
    "misc_feature",
    "protein_bind",
    "regulatory",
    "sig_peptide",
    "restriction_site",
)
VIEWS = ("Circular", "Linear", "Sequence")


def _swatch(colour: str) -> QPixmap:
    pixmap = QPixmap(12, 12)
    pixmap.fill(QColor(colour))
    return pixmap


def _in_tens(bases: str, *, limit: int = 600) -> str:
    """Bases in blocks of ten, so a long one wraps and can be counted.

    A sequence is one unbroken word, and a label will not wrap a word: without
    the spaces the panel's bases run off its edge however wide it is.
    """

    text = bases[:limit]
    blocks = " ".join(text[index : index + 10] for index in range(0, len(text), 10))
    return f"{blocks}…" if len(bases) > limit else blocks


def _muted(text: str) -> QLabel:
    label = QLabel(text)
    label.setObjectName("muted")
    return label


class FeaturePanel(QWidget):
    """What one annotation is, and the fields that change it."""

    applyRequested = Signal(dict)
    deleteRequested = Signal()
    annotateRequested = Signal(dict)

    def __init__(self, parent: QWidget | None = None):
        super().__init__(parent)
        self.title = QLabel("No annotation chosen")
        self.title.setStyleSheet("font-size: 13px; font-weight: 700;")
        self.coordinates = _muted("")
        self.name_field = QLineEdit()
        self.type_box = QComboBox()
        self.type_box.setEditable(True)
        self.type_box.addItems(FEATURE_TYPES)
        self.strand_box = QComboBox()
        for label, value in (("Forward", 1), ("Reverse", -1), ("Not stated", 0)):
            self.strand_box.addItem(label, value)
        self.start_field = QLineEdit()
        self.end_field = QLineEdit()
        self.colour_field = QLineEdit()
        self.colour_field.setPlaceholderText("As its category")
        self.description_field = QLineEdit()
        self.sequence_box = QLabel("")
        self.sequence_box.setWordWrap(True)
        self.sequence_box.setStyleSheet(
            f"font-family: {host.MONOSPACE_FONT}; font-size: 11px; color: {COLOURS['ink2']};"
        )
        self.apply_button = QPushButton("Apply")
        self.delete_button = QPushButton("Delete annotation")
        self.annotate_button = QPushButton("Annotate the selection")

        form = QFormLayout()
        form.setContentsMargins(0, 0, 0, 0)
        form.setSpacing(6)
        form.addRow("Name", self.name_field)
        form.addRow("Type", self.type_box)
        form.addRow("Strand", self.strand_box)
        form.addRow("First base", self.start_field)
        form.addRow("Last base", self.end_field)
        form.addRow("Colour", self.colour_field)
        form.addRow("Note", self.description_field)

        buttons = QHBoxLayout()
        buttons.setContentsMargins(0, 0, 0, 0)
        buttons.addWidget(self.apply_button)
        buttons.addWidget(self.delete_button)

        layout = QVBoxLayout(self)
        layout.setContentsMargins(12, 10, 12, 10)
        layout.setSpacing(8)
        layout.addWidget(self.title)
        layout.addWidget(self.coordinates)
        layout.addLayout(form)
        layout.addLayout(buttons)
        layout.addWidget(self.annotate_button)
        layout.addWidget(_muted("Its bases, read on its own strand"))
        layout.addWidget(self.sequence_box)
        layout.addStretch(1)

        self.apply_button.clicked.connect(self._apply)
        self.delete_button.clicked.connect(self.deleteRequested.emit)
        self.annotate_button.clicked.connect(self._annotate)
        self.show_nothing()

    def show_nothing(self) -> None:
        self.title.setText("No annotation chosen")
        self.coordinates.setText("Click a feature on the map, or select bases and annotate them.")
        self.sequence_box.setText("")
        for field in (self.start_field, self.end_field, self.colour_field, self.description_field):
            field.clear()
        self.name_field.clear()
        self.apply_button.setEnabled(False)
        self.delete_button.setEnabled(False)

    def show_feature(self, feature: dict, bases: str, *, unit: str = "bp") -> None:
        label = str(feature.get("label") or feature.get("type") or "annotation")
        self.title.setText(label)
        length = sum(
            int(part.get("end", 0)) - int(part.get("start", 0))
            for part in feature.get("parts") or []
        ) or int(feature.get("end", 0)) - int(feature.get("start", 0))
        strand = {1: "forward", -1: "reverse"}.get(feature.get("strand"), "strand not stated")
        parts = len(feature.get("parts") or [])
        wrapped = " · crosses the origin" if parts > 1 else ""
        self.coordinates.setText(
            f"{int(feature.get('start', 0)) + 1:,}–{int(feature.get('end', 0)):,} · "
            f"{length:,} {unit} · {strand}{wrapped}"
        )
        self.name_field.setText(label)
        self.type_box.setCurrentText(str(feature.get("type") or "misc_feature"))
        index = self.strand_box.findData(
            feature.get("strand") if feature.get("strand") in (1, -1) else 0
        )
        self.strand_box.setCurrentIndex(max(0, index))
        self.start_field.setText(str(int(feature.get("start", 0)) + 1))
        self.end_field.setText(str(int(feature.get("end", 0))))
        self.colour_field.setText(str(feature.get("colour") or ""))
        self.description_field.setText(str(feature.get("description") or ""))
        self.sequence_box.setText(_in_tens(bases))
        self.apply_button.setEnabled(True)
        self.delete_button.setEnabled(True)

    def _changes(self) -> dict:
        changes = {
            "label": self.name_field.text().strip(),
            "type": self.type_box.currentText().strip() or "misc_feature",
            "strand": self.strand_box.currentData(),
            "colour": self.colour_field.text().strip(),
            "description": self.description_field.text().strip(),
        }
        for key, field in (("start", self.start_field), ("end", self.end_field)):
            text = field.text().strip().replace(",", "")
            if text.isdigit():
                # The fields are one-based, the way the record is read.
                changes[key] = int(text) - 1 if key == "start" else int(text)
        return changes

    def _apply(self) -> None:
        self.applyRequested.emit(self._changes())

    def _annotate(self) -> None:
        changes = self._changes()
        self.annotateRequested.emit(
            {
                "label": changes["label"] or "New feature",
                "type": changes["type"],
                "strand": changes["strand"],
                "colour": changes["colour"],
                "description": changes["description"],
            }
        )


class PlasmidWorkbench(QWidget):
    """The map and the sequence of one construct, edited together."""

    #: The record was edited; the host may enable its own save action.
    documentChanged = Signal()
    #: The reader asked for the edited record to be kept.
    saveRequested = Signal(object)

    def __init__(
        self,
        document: SequenceDocument,
        parent: QWidget | None = None,
        *,
        show_feature_panel: bool = True,
        name: str = "",
    ):
        """``name`` is what the construct is called where it was opened from.

        The map is titled with it. Without one the record's own name is used,
        which for a file written elsewhere may be the writing program's name
        rather than the construct's.
        """

        super().__init__(parent)
        self.model = SequenceModel(document)
        self._name = str(name or "")
        self._selected = -1
        self._matches: list[tuple[int, int]] = []
        self._match = -1
        self._syncing = False
        # What the tools on the left were last given. An edit changes the
        # construct under them, and a site found in the sequence as it was is
        # not a site in the sequence as it is, so their answers are dropped
        # rather than left on screen pointing at the wrong bases.
        self._tools_sequence: str | None = None

        self.notice = NoticeBar()
        self.status = _muted("")
        self.map_view = MapView()
        self.map_scroll = QScrollArea()
        self.map_scroll.setWidget(self.map_view)
        self.map_scroll.setWidgetResizable(True)
        self.map_scroll.setFrameShape(QScrollArea.Shape.NoFrame)
        self.editor = SequenceTrackView()
        self.editor.set_drag_action(DRAG_SELECT)
        self.editor.set_edit_mode(EDIT_REQUEST)
        self.panel = FeaturePanel() if show_feature_panel else None
        if self.panel is not None:
            self.panel.setFixedWidth(280)

        self.tools = WorkbenchTools()
        self.tools_scroll = QScrollArea()
        self.tools_scroll.setWidget(self.tools)
        self.tools_scroll.setWidgetResizable(True)
        self.tools_scroll.setFrameShape(QScrollArea.Shape.NoFrame)
        self.tools_scroll.setMinimumWidth(190)

        self.split = QSplitter(Qt.Orientation.Vertical)
        self.split.addWidget(self.map_scroll)
        editor_box = QWidget()
        editor_layout = QVBoxLayout(editor_box)
        editor_layout.setContentsMargins(10, 6, 10, 6)
        editor_layout.setSpacing(6)
        editor_layout.addWidget(self.editor, 1)
        self.split.addWidget(editor_box)
        # The map is the point of this tab, so growing the window grows the
        # map; the editor is a few rows of bases and needs no more than that.
        self.split.setSizes([460, 200])
        self.split.setStretchFactor(0, 4)
        self.split.setStretchFactor(1, 1)

        # The tools on the left, the record in the middle, the annotation on
        # the right. Both side panels can be dragged away by the reader who
        # wants the whole window for the map.
        middle = QSplitter(Qt.Orientation.Horizontal)
        middle.addWidget(self.tools_scroll)
        middle.addWidget(self.split)
        middle.setStretchFactor(0, 0)
        middle.setStretchFactor(1, 1)
        if self.panel is not None:
            middle.addWidget(self.panel)
            middle.setStretchFactor(2, 0)
            middle.setSizes([260, 700, 280])
        else:
            middle.setSizes([260, 980])

        layout = QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.setSpacing(6)
        layout.addWidget(self._build_toolbar())
        layout.addWidget(self._build_options())
        layout.addWidget(self.notice)
        layout.addWidget(middle, 1)
        layout.addWidget(self._build_status())

        self._connect()
        self.set_view("Circular" if self.model.is_circular else "Linear")
        self._load()

    # -- the bars ----------------------------------------------------------

    def _build_toolbar(self) -> QWidget:
        bar = QWidget()
        bar.setObjectName("workbenchBar")
        row = QHBoxLayout(bar)
        row.setContentsMargins(12, 8, 12, 0)
        row.setSpacing(6)

        self.view_buttons = QButtonGroup(self)
        self.view_buttons.setExclusive(True)
        for name in VIEWS:
            button = QPushButton(name)
            button.setCheckable(True)
            button.setToolTip(
                {
                    "Circular": "Draw the construct as a ring",
                    "Linear": "Draw the construct as a line",
                    "Sequence": "The bases alone, with the map put away",
                }[name]
            )
            self.view_buttons.addButton(button)
            button.setProperty("view", name)
            row.addWidget(button)
        row.addSpacing(10)

        self.zoom_out_button = QPushButton("−")
        self.zoom_in_button = QPushButton("+")
        self.fit_button = QPushButton("Fit")
        for button in (self.zoom_out_button, self.zoom_in_button):
            button.setFixedWidth(30)
            button.setAutoRepeat(True)
        self.zoom_out_button.setToolTip("Zoom out of the map")
        self.zoom_in_button.setToolTip("Zoom into the map")
        self.fit_button.setToolTip("The whole map in the space there is")
        for button in (self.zoom_out_button, self.zoom_in_button, self.fit_button):
            row.addWidget(button)
        row.addSpacing(10)

        self.goto_field = QLineEdit()
        self.goto_field.setPlaceholderText("Go to base")
        self.goto_field.setFixedWidth(100)
        row.addWidget(self.goto_field)
        self.find_field = QLineEdit()
        self.find_field.setPlaceholderText("Find bases")
        self.find_field.setFixedWidth(150)
        row.addWidget(self.find_field)
        self.find_button = QPushButton("Find")
        row.addWidget(self.find_button)
        row.addStretch(1)

        self.undo_button = QPushButton("Undo")
        self.redo_button = QPushButton("Redo")
        self.save_button = QPushButton("Save changes")
        for button in (self.undo_button, self.redo_button, self.save_button):
            row.addWidget(button)
        return bar

    def _build_options(self) -> QWidget:
        bar = QWidget()
        row = QHBoxLayout(bar)
        row.setContentsMargins(12, 0, 12, 0)
        row.setSpacing(8)
        self.category_box = CheckCombo("All annotations")
        self.category_box.setFixedWidth(170)
        self.category_box.setToolTip("Which categories of annotation the map draws")
        row.addWidget(_muted("Show"))
        row.addWidget(self.category_box)
        self.frame_box = CheckCombo("No reading frames")
        self.frame_box.add_choices(FRAMES)
        self.frame_box.setFixedWidth(170)
        self.frame_box.setToolTip("Which reading frames are translated under the bases")
        row.addWidget(_muted("Frames"))
        row.addWidget(self.frame_box)
        self.code_box = QComboBox()
        for number, name in GENETIC_CODES.items():
            self.code_box.addItem(f"{number} · {name}", number)
        self.code_box.setToolTip("Which NCBI genetic code the translations are read with")
        row.addWidget(_muted("Code"))
        row.addWidget(self.code_box)
        self.complement_check = QCheckBox("Complement")
        self.complement_check.setToolTip("Draw the other strand under the bases")
        row.addWidget(self.complement_check)
        self.annotation_check = QCheckBox("Annotations")
        self.annotation_check.setChecked(True)
        self.annotation_check.setToolTip("Draw the annotation lanes over the bases")
        row.addWidget(self.annotation_check)
        self.origin_button = QPushButton("Set origin here")
        self.origin_button.setToolTip(
            "Renumber a circular construct from the cursor; the DNA is unchanged"
        )
        row.addWidget(self.origin_button)
        row.addStretch(1)
        return bar

    def _build_status(self) -> QWidget:
        bar = QWidget()
        bar.setSizePolicy(QSizePolicy.Policy.Expanding, QSizePolicy.Policy.Fixed)
        row = QHBoxLayout(bar)
        row.setContentsMargins(12, 0, 12, 8)
        row.addWidget(self.status, 1)
        self.history_label = _muted("")
        row.addWidget(self.history_label)
        return bar

    def _connect(self) -> None:
        self.view_buttons.buttonClicked.connect(
            lambda button: self.set_view(str(button.property("view")))
        )
        self.zoom_in_button.clicked.connect(self.map_view.zoom_in)
        self.zoom_out_button.clicked.connect(self.map_view.zoom_out)
        self.fit_button.clicked.connect(self.map_view.fit)
        self.goto_field.returnPressed.connect(self._go_to_typed_base)
        self.find_field.returnPressed.connect(self.find_next)
        self.find_button.clicked.connect(self.find_next)
        self.undo_button.clicked.connect(self.undo)
        self.redo_button.clicked.connect(self.redo)
        self.save_button.clicked.connect(self._save)
        self.category_box.selectionChanged.connect(self._apply_categories)
        self.frame_box.selectionChanged.connect(
            lambda: self.editor.set_frames_shown(self.frame_box.selected())
        )
        self.code_box.currentIndexChanged.connect(self._apply_code)
        self.complement_check.toggled.connect(self.editor.set_complement_shown)
        self.annotation_check.toggled.connect(self.editor.set_features_shown)
        self.origin_button.clicked.connect(self.set_origin_at_cursor)
        self.map_view.featureSelected.connect(self.select_feature)
        self.map_view.positionClicked.connect(self._map_position)
        self.editor.selectionChanged.connect(self._editor_selection)
        self.editor.featureChosen.connect(self.select_feature)
        self.editor.editRequested.connect(self.apply_edit)
        if self.panel is not None:
            self.panel.applyRequested.connect(self._apply_feature_changes)
            self.panel.deleteRequested.connect(self._delete_feature)
            self.panel.annotateRequested.connect(self._annotate_selection)
        self.tools.regionChosen.connect(self.select_region)
        self.tools.sitesFound.connect(self.show_sites)
        self.tools.message.connect(self.notice.inform)

    # -- loading and reloading --------------------------------------------

    def _load(self) -> None:
        """Draw the record as it stands into all three views."""

        document = self.model.document()
        selection = self.editor.selection()
        zoom = self.map_view.zoom()
        self.map_view.set_title(self._name)
        self.map_view.set_document(document)
        if zoom > 1.0:
            self.map_view.set_zoom(zoom)
        self.map_view.set_hidden_categories(self._hidden_categories())
        self._fill_categories()
        if not self.editor.sequence():
            # No region is given focus: the whole construct is the subject
            # here, so nothing is tinted as the part being worked on.
            self.editor.show_construct(
                self.model.sequence, self.model.features, focus_start=0, focus_end=0
            )
        else:
            self.editor.replace_sequence(self.model.sequence)
            self.editor.update_annotations(self.model.features)
        if selection is not None:
            start, end = selection
            self.editor.set_selection(start, min(end, self.model.length))
        if 0 <= self._selected < len(self.model.features):
            self.map_view.set_selected(self._selected)
        if self._tools_sequence != self.model.sequence:
            self._tools_sequence = self.model.sequence
            self.tools.set_model(self.model)
        # A reload hands the map a document again, which drops the site marks
        # with it. Where the sequence is the same the sites still hold, so
        # they go back; where it changed the panel has already cleared them.
        self.show_sites(self.tools.marks())
        self.tools.set_selection(self.editor.selection())
        self._show_selected()
        self._describe()

    def _fill_categories(self) -> None:
        wanted = self.map_view.categories()
        if self.category_box.choices() == wanted:
            return
        chosen = [key for key in wanted if key not in self.map_view.hidden_categories()]
        self.category_box.clear()
        self.category_box.add_choices(wanted, chosen or wanted)

    def _hidden_categories(self) -> set[str]:
        if not self.category_box.choices():
            return set()
        return set(self.category_box.choices()) - set(self.category_box.selected())

    def _apply_categories(self) -> None:
        self.map_view.set_hidden_categories(self._hidden_categories())

    def _apply_code(self) -> None:
        code = int(self.code_box.currentData() or 1)
        self.model.set_genetic_code(code)
        self.editor.set_genetic_code(code)
        self.tools.set_genetic_code(code)
        self._describe()

    def _describe(self) -> None:
        self.status.setText(f"{self.model.name} · {self.model.summary()}")
        self.history_label.setText(self.model.edits[-1] if self.model.edits else "")
        self.undo_button.setEnabled(self.model.can_undo)
        self.redo_button.setEnabled(self.model.can_redo)
        self.save_button.setEnabled(self.model.is_modified)
        self.origin_button.setEnabled(self.model.is_circular)
        warnings = self.model.warnings()
        if warnings:
            self.notice.warn(" ".join(warnings))
        else:
            self.notice.clear()

    # -- which view --------------------------------------------------------

    def view(self) -> str:
        for button in self.view_buttons.buttons():
            if button.isChecked():
                return str(button.property("view"))
        return ""

    def set_view(self, name: str) -> None:
        """Ring, line, or the bases on their own."""

        if name not in VIEWS:
            return
        for button in self.view_buttons.buttons():
            button.setChecked(button.property("view") == name)
        self.map_scroll.setVisible(name != "Sequence")
        for button in (self.zoom_in_button, self.zoom_out_button, self.fit_button):
            button.setEnabled(name != "Sequence")
        if name != "Sequence":
            self.map_view.set_mode(name.lower())

    # -- choosing a feature ------------------------------------------------

    def selected_feature(self) -> int:
        return self._selected

    def select_feature(self, index: int) -> None:
        """Pick out one annotation everywhere it is drawn."""

        if self._syncing:
            return
        self._selected = int(index)
        self._syncing = True
        try:
            self.map_view.set_selected(self._selected)
            if 0 <= self._selected < len(self.model.features):
                feature = self.model.features[self._selected]
                self.editor.select_region(int(feature["start"]), int(feature["end"]))
                self.map_view.set_selection(int(feature["start"]), int(feature["end"]))
        finally:
            self._syncing = False
        self._show_selected()

    def _show_selected(self) -> None:
        if self.panel is None:
            return
        if 0 <= self._selected < len(self.model.features):
            feature = self.model.features[self._selected]
            self.panel.show_feature(feature, self.model.feature_sequence(self._selected))
        else:
            self.panel.show_nothing()

    def _map_position(self, base: int) -> None:
        if self._syncing:
            return
        self.editor.go_to(int(base))

    def _editor_selection(self, start: int, end: int) -> None:
        self.tools.set_selection((start, end) if end > start else None)
        if self._syncing:
            return
        self._syncing = True
        try:
            self.map_view.set_selection(start, end)
        finally:
            self._syncing = False

    def show_sites(self, sites) -> None:
        """Mark the sites a scan found wherever the construct is drawn.

        The bases they were found in are tinted blue under the sequence and
        ticked on the map, so the same answer is read in the ring, the line
        and the letters rather than only in the panel's table.
        """

        marks = list(sites or ())
        self.editor.set_sites(marks)
        self.map_view.set_sites(marks)

    def select_region(self, start: int, end: int) -> None:
        """Pick out a stretch of the construct everywhere it is drawn.

        A tool on the left answers with bases, not with a widget of its own:
        a restriction site it found is shown by selecting it here, which is
        where the reader can then annotate it, cut it or read it.
        """

        self.editor.select_region(int(start), int(end))
        self.map_view.set_selection(int(start), int(end))
        self.tools.set_selection((int(start), int(end)))

    # -- editing -----------------------------------------------------------

    def apply_edit(self, detail: dict) -> None:
        """Make the edit the editor asked for, on the record itself."""

        action = str(detail.get("action") or "")
        start = int(detail.get("start", 0))
        end = int(detail.get("end", start))
        text = str(detail.get("text") or "")
        if action == "insert":
            self.model.insert(start, text)
            caret = start + len(text)
        elif action == "delete":
            self.model.delete(start, end)
            caret = start
        elif action == "replace":
            self.model.replace(start, end, text)
            caret = start + len(text)
        else:
            return
        self.editor.clear_selection()
        self._load()
        self.editor.set_caret(caret)
        self.documentChanged.emit()

    def undo(self) -> None:
        if self.model.undo():
            self._after_history()

    def redo(self) -> None:
        if self.model.redo():
            self._after_history()

    def _after_history(self) -> None:
        self.editor.clear_selection()
        if self._selected >= len(self.model.features):
            self._selected = -1
        self._load()
        self.documentChanged.emit()

    def set_origin_at_cursor(self) -> None:
        """Renumber a circular construct from where the cursor is."""

        if not self.model.is_circular:
            self.notice.inform("Only a circular construct has an origin to move.")
            return
        self.model.set_origin(self.editor.caret())
        self._selected = -1
        self.editor.clear_selection()
        self._load()
        self.editor.set_caret(0)
        self.documentChanged.emit()

    # -- annotations -------------------------------------------------------

    def _apply_feature_changes(self, changes: dict) -> None:
        if not 0 <= self._selected < len(self.model.features):
            return
        try:
            self.model.update_feature(self._selected, **changes)
        except (ValueError, IndexError) as problem:
            self.notice.fail(str(problem))
            return
        self._load()
        self.documentChanged.emit()

    def _delete_feature(self) -> None:
        if not 0 <= self._selected < len(self.model.features):
            return
        self.model.remove_feature(self._selected)
        self._selected = -1
        self._load()
        self.documentChanged.emit()

    def _annotate_selection(self, details: dict) -> None:
        """Turn the selected bases into an annotation of their own."""

        selection = self.editor.selection()
        if selection is None:
            self.notice.inform("Select the bases to annotate first.")
            return
        start, end = selection
        try:
            index = self.model.add_feature(start, end, **details)
        except ValueError as problem:
            self.notice.fail(str(problem))
            return
        self._selected = index
        self._load()
        self.select_feature(index)
        self.documentChanged.emit()

    # -- going to a base, and finding one ----------------------------------

    def _go_to_typed_base(self) -> None:
        text = self.goto_field.text().strip().replace(",", "")
        if not text.isdigit():
            self.notice.inform("Type the number of the base to go to.")
            return
        base = max(1, min(int(text), self.model.length)) - 1
        self.editor.go_to(base)
        self.map_view.set_selection(base, base + 1)
        self.notice.clear()

    def matches(self) -> list[tuple[int, int]]:
        return list(self._matches)

    def find_next(self) -> None:
        """Find the next place the motif sits, on either strand."""

        query = self.find_field.text().strip()
        if not query:
            return
        hits = self.model.find(query)
        self._matches = [(int(hit["start"]), int(hit["end"])) for hit in hits]
        self.editor.set_highlights(self._matches)
        if not self._matches:
            self.notice.inform(f"{query.upper()} is not in this construct.")
            self._match = -1
            return
        self._match = (self._match + 1) % len(self._matches)
        start, end = self._matches[self._match]
        self.editor.select_region(start, end)
        self.map_view.set_selection(start, end)
        self.notice.inform(
            f"{query.upper()}: match {self._match + 1} of {len(self._matches)}, "
            f"at base {start + 1:,}."
        )

    # -- keeping it --------------------------------------------------------

    def document(self) -> SequenceDocument:
        return self.model.document()

    def _save(self) -> None:
        self.saveRequested.emit(self.model.document())

    def legend(self) -> list[tuple[str, QPixmap]]:
        """The colours the map is using, for a host that wants to show a key."""

        return [(key, _swatch(TYPE_COLOURS[key])) for key in self.map_view.categories()]

    def category_of(self, index: int) -> str:
        if not 0 <= index < len(self.model.features):
            return ""
        return colour_key(self.model.features[index])
