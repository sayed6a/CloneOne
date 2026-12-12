"""One window on a construct: its bases, its translation and its annotations.

The view opens on the inserted gene with a margin of sequence either side, and
the whole construct can be turned through from there. Bases and the amino
acids they code for sit one above the other, so a junction can be read
directly: the codon that spans it, the residue it gives, and the annotation it
falls in.

It is editable. A base typed here changes the construct, and the panel holding
the view remaps the annotations and recalculates the checks.

A region can be selected by dragging, copied, cut, pasted over or deleted; the
complement strand and any of the six reading frames can be shown beneath the
bases. Where the view is driven by an editable record — ``set_edit_mode`` —
it asks for each edit instead of making it, so the record stays the one place
the construct is held and the annotations are remapped by whatever owns it.
"""

from __future__ import annotations

import math
from collections.abc import Mapping, Sequence

from PySide6.QtCore import QPointF, QRectF, Qt, Signal
from PySide6.QtGui import QColor, QFont, QFontMetricsF, QGuiApplication, QPainter, QPen
from PySide6.QtWidgets import (
    QHBoxLayout,
    QLabel,
    QScrollBar,
    QSizePolicy,
    QSlider,
    QVBoxLayout,
    QWidget,
)

from cloneone.desktop import host
from cloneone.desktop.map_layout import normalised_site, site_pieces
from cloneone.desktop.theme import COLOURS

# How much sequence is shown either side of the gene when the view opens.
MARGIN = 100
BASE_COLOURS = {
    "A": "#2E7D32",
    "C": "#1565C0",
    "G": "#EF6C00",
    "T": "#C62828",
    "U": "#C62828",
}
STOP_COLOUR = "#C62828"
FEATURE_ROW = 26.0
RULER_ROW = 18.0
BASE_ROW = 26.0
AMINO_ROW = 24.0
SIDE = 10.0
MIN_BASE_WIDTH = 1.4
MAX_BASE_WIDTH = 22.0
LETTER_WIDTH = 7.0  # below this, bases are drawn as coloured blocks
COMPLEMENT_ROW = 20.0
# The strip above the bases where the names of the restriction sites found are
# written. It is only asked for when there are sites to name.
SITE_ROW = 13.0
FRAME_ROW = 19.0
# The six reading frames, in the order they are always listed.
FRAMES = ("+1", "+2", "+3", "-1", "-2", "-3")
# What dragging across the bases does. Panning is the reading view's own way;
# a view opened for editing selects, as a sequence editor should.
DRAG_PAN = "pan"
DRAG_SELECT = "select"
# Whether an edit is made here or asked for. ``EDIT_REQUEST`` leaves the
# construct where it belongs: in the record the view is showing.
EDIT_LOCAL = "local"
EDIT_REQUEST = "request"


class SequenceTrackView(QWidget):
    """A movable, zoomable window on a construct, with its translation."""

    sequenceEdited = Signal(str)
    caretMoved = Signal(int)
    #: The selected region, as first and last base counted from zero; an empty
    #: region is reported as the same base twice.
    selectionChanged = Signal(int, int)
    #: An edit the reader asked for, as ``{"action", "start", "end", "text"}``.
    #: Only sent where the view does not make its own edits.
    editRequested = Signal(dict)
    #: An annotation the reader double-clicked, by its place in the list given
    #: to ``show_construct``.
    featureChosen = Signal(int)

    def __init__(self, parent: QWidget | None = None):
        super().__init__(parent)
        self._sequence = ""
        self._features: list[dict] = []
        self._frame_anchor = 0
        self._frame = ""  # "+1".."-3" when a frame was chosen; "" when anchored
        self._strand = 1
        self._show_features = True
        self._marks: list[dict] = []
        self._focus = (0, 0)
        self._offset = 0
        self._caret = 0
        self._base_width = 12.0
        self._needs_fit = True  # the first real width is what the zoom is fitted to
        self._fit_width = 0
        self._drag_from: tuple[float, int] | None = None
        self._selection: tuple[int, int] | None = None
        self._anchor = 0
        self._drag_action = DRAG_PAN
        self._edit_mode = EDIT_LOCAL
        self._frames: tuple[str, ...] = ()
        self._complement = False
        self._highlights: list[tuple[int, int]] = []
        # Restriction sites a scan found: their bases, and whose they are.
        self._sites: list[dict] = []
        self._code = 1

        self.band = _TrackBand(self)
        self.band.setFocusPolicy(Qt.FocusPolicy.StrongFocus)
        self.scrollbar = QScrollBar(Qt.Orientation.Horizontal)
        self.scrollbar.valueChanged.connect(self._on_scroll)
        self.zoom = QSlider(Qt.Orientation.Horizontal)
        self.zoom.setRange(int(MIN_BASE_WIDTH * 10), int(MAX_BASE_WIDTH * 10))
        self.zoom.setValue(int(self._base_width * 10))
        self.zoom.valueChanged.connect(self._on_zoom)
        self.position_label = QLabel("")
        self.position_label.setObjectName("muted")

        controls = QWidget()
        row = QHBoxLayout(controls)
        row.setContentsMargins(0, 0, 0, 0)
        row.setSpacing(10)
        row.addWidget(self.position_label, 1)
        zoom_caption = QLabel("Zoom")
        zoom_caption.setObjectName("muted")
        row.addWidget(zoom_caption)
        row.addWidget(self.zoom, 1)

        layout = QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.setSpacing(4)
        layout.addWidget(self.band, 1)
        layout.addWidget(self.scrollbar)
        layout.addWidget(controls)
        self.setSizePolicy(QSizePolicy.Policy.Expanding, QSizePolicy.Policy.Preferred)

    # -- what is shown -----------------------------------------------------

    def show_construct(
        self,
        sequence: str,
        features: Sequence[Mapping[str, object]] = (),
        *,
        focus_start: int | None = None,
        focus_end: int | None = None,
        frame_anchor: int | None = None,
    ) -> None:
        """Open on the gene, with ``MARGIN`` bases of context either side."""

        self._sequence = str(sequence or "").upper()
        self._features = [dict(feature) for feature in features]
        length = len(self._sequence)
        start = 0 if focus_start is None else max(0, min(int(focus_start), length))
        end = length if focus_end is None else max(start, min(int(focus_end), length))
        self._focus = (start, end)
        self._frame_anchor = int(frame_anchor if frame_anchor is not None else start) % 3
        self._caret = start
        self._offset = max(0, start - MARGIN)
        self._fit_to_focus()
        # The view is opened before Qt lays it out, so this fit may be to a
        # width that is not the real one. The first width that differs replaces
        # it; after that the zoom is the person's.
        self._needs_fit = True
        self._sync()

    def _fit_to_focus(self) -> None:
        """Choose a zoom that shows the gene's start and its margin at once."""

        wanted = min(len(self._sequence), 2 * MARGIN + 60) or 1
        self._fit_width = self.band.width()
        width = max(1, self.band.width() - 2 * SIDE)
        self._base_width = max(MIN_BASE_WIDTH, min(MAX_BASE_WIDTH, width / wanted))
        self.zoom.blockSignals(True)
        self.zoom.setValue(int(self._base_width * 10))
        self.zoom.blockSignals(False)

    def set_frame(self, frame: str) -> None:
        """Read the construct in this frame: +1 to +3 forward, −1 to −3 reverse.

        The frame changes what the codon view reads, not the construct: the
        bases stay where they are and the amino acids under them are the ones
        that frame gives.
        """

        self._frame = str(frame or "").replace("−", "-")
        self._apply_frame()
        self.band.update()
        self._describe()

    def frame(self) -> str:
        return self._frame

    def frame_anchor(self) -> int:
        """Where the codons begin: 0, 1 or 2 bases into the construct."""

        return self._frame_anchor % 3

    def _apply_frame(self) -> None:
        """Where the codons of the chosen frame begin, in plus-strand bases."""

        if not self._frame:
            return
        self._strand = -1 if self._frame.startswith("-") else 1
        digits = "".join(ch for ch in self._frame if ch.isdigit())
        offset = (max(1, int(digits or 1)) - 1) % 3
        length = len(self._sequence)
        self._frame_anchor = offset if self._strand == 1 else (length - offset) % 3

    def set_marks(self, marks: Sequence[Mapping[str, object]] = ()) -> None:
        """Places worth pointing at — the ribosome binding site, a start codon."""

        self._marks = [dict(mark) for mark in marks]
        self.band.update()

    def marks(self) -> list[dict]:
        return list(self._marks)

    def set_features_shown(self, shown: bool) -> None:
        """Draw the annotation lanes, or leave the construct unannotated."""

        self._show_features = bool(shown)
        self.band.refit()
        self.band.update()

    def features_shown(self) -> bool:
        return self._show_features

    def sequence(self) -> str:
        return self._sequence

    def caret(self) -> int:
        return self._caret

    def visible_bases(self) -> int:
        width = max(1, self.band.width() - 2 * SIDE)
        return max(1, int(width / max(self._base_width, 0.1)))

    def first_visible_base(self) -> int:
        return self._offset

    def set_offset(self, offset: int) -> None:
        last = max(0, len(self._sequence) - self.visible_bases())
        self._offset = max(0, min(int(offset), last))
        self._sync()

    def codon_start(self, index: int) -> int:
        """Where the codon containing this base begins, in plus-strand bases."""

        return index - ((index - self._frame_anchor) % 3)

    def residue_at(self, start: int, strand: int | None = None) -> str:
        """The amino acid of the codon that begins here, read on this strand."""

        codon = self._sequence[start : start + 3]
        if len(codon) < 3:
            return ""
        if (self._strand if strand is None else strand) == -1:
            codon = _reverse_complement(codon)
        return _translate_codon(codon, self._code)

    def frame_reading(self, frame: str) -> tuple[int, int]:
        """Where a named frame's codons begin, and which strand it reads.

        ``+1`` begins at the first base, ``-1`` reads the other strand from the
        far end, and the anchor is always given in plus-strand bases so that a
        residue can be put back onto the sequence.
        """

        name = str(frame or "+1").replace("\u2212", "-")
        strand = -1 if name.startswith("-") else 1
        digits = "".join(character for character in name if character.isdigit())
        offset = (max(1, int(digits or 1)) - 1) % 3
        anchor = offset if strand == 1 else (len(self._sequence) - offset) % 3
        return anchor, strand

    def translation_at(self, index: int) -> str:
        """The amino acid of the codon that contains this base, or ''."""

        return self.residue_at(self.codon_start(index))

    # -- what is selected --------------------------------------------------

    def selection(self) -> tuple[int, int] | None:
        """The selected region as (start, end), end exclusive, or ``None``."""

        return self._selection

    def selected_text(self) -> str:
        if self._selection is None:
            return ""
        start, end = self._selection
        return self._sequence[start:end]

    def set_selection(self, start: int, end: int) -> None:
        """Select the bases from ``start`` to ``end``; an empty region clears it."""

        length = len(self._sequence)
        low, high = sorted((max(0, min(int(start), length)), max(0, min(int(end), length))))
        self._selection = None if high <= low else (low, high)
        self._anchor = low
        self.band.update()
        self._describe()
        self.selectionChanged.emit(low, high)

    def clear_selection(self) -> None:
        if self._selection is None:
            return
        self._selection = None
        self.band.update()
        self._describe()
        self.selectionChanged.emit(self._caret, self._caret)

    def select_all(self) -> None:
        self.set_selection(0, len(self._sequence))

    def select_region(self, start: int, end: int) -> None:
        """Select a region and bring it into view, as choosing a feature does."""

        self.set_selection(start, end)
        self.go_to(int(start))

    def set_drag_action(self, action: str) -> None:
        """Whether dragging across the bases moves the view or selects bases."""

        self._drag_action = DRAG_SELECT if action == DRAG_SELECT else DRAG_PAN

    def drag_action(self) -> str:
        return self._drag_action

    def set_edit_mode(self, mode: str) -> None:
        """``EDIT_REQUEST``: ask for each edit rather than making it here."""

        self._edit_mode = EDIT_REQUEST if mode == EDIT_REQUEST else EDIT_LOCAL

    def edit_mode(self) -> str:
        return self._edit_mode

    # -- the other strand, the frames, and what was searched for -----------

    def set_genetic_code(self, code: int) -> None:
        """Read the codons with this NCBI table; the bases are untouched."""

        self._code = int(code)
        self.band.update()
        self._describe()

    def genetic_code(self) -> int:
        return self._code

    def set_complement_shown(self, shown: bool) -> None:
        """Draw the complement under the bases, or leave one strand alone."""

        self._complement = bool(shown)
        self.band.refit()
        self.band.update()

    def complement_shown(self) -> bool:
        return self._complement

    def set_frames_shown(self, frames) -> None:
        """Show these reading frames, in the order the six are always listed.

        With none chosen the view reads the one frame it was anchored to, which
        is what a construct opened on its gene wants.
        """

        wanted = {str(frame).replace("\u2212", "-") for frame in frames or ()}
        self._frames = tuple(frame for frame in FRAMES if frame in wanted)
        self.band.refit()
        self.band.update()
        self._describe()

    def frames_shown(self) -> tuple[str, ...]:
        return self._frames

    def set_highlights(self, ranges) -> None:
        """Mark these regions — what a search found, say — behind the bases."""

        length = len(self._sequence)
        kept = []
        for start, end in ranges or ():
            low, high = sorted((max(0, min(int(start), length)), max(0, min(int(end), length))))
            if high > low:
                kept.append((low, high))
        self._highlights = sorted(kept)
        self.band.update()

    def highlights(self) -> list[tuple[int, int]]:
        return list(self._highlights)

    def set_sites(self, sites) -> None:
        """The restriction sites to mark in blue, each named by its enzyme.

        A site is given as ``{"enzyme", "start", "end"}``, or as a bare
        ``(start, end)`` pair where the caller has no name for it. They are
        kept apart from the search highlights on purpose: a reader scanning
        for enzymes and searching for a motif at the same time has to be able
        to tell the two answers apart, so the sites are blue and the search
        stays amber.

        ``end`` runs past the last base where the site crosses the origin, and
        both stretches it covers are then tinted.
        """

        length = len(self._sequence)
        kept = []
        for site in sites or ():
            if isinstance(site, Mapping):
                start, end = int(site.get("start", 0)), int(site.get("end", 0))
                enzyme = str(site.get("enzyme") or "")
            else:
                start, end = (int(value) for value in site)
                enzyme = ""
            bounds = normalised_site(start, end, length)
            if bounds is not None:
                kept.append({"enzyme": enzyme, "start": bounds[0], "end": bounds[1]})
        self._sites = sorted(kept, key=lambda site: (site["start"], site["end"]))
        self.band.refit()
        self.band.update()

    def sites(self) -> list[dict]:
        return [dict(site) for site in self._sites]

    def feature_index_at(self, base: int) -> int:
        """Which annotation covers this base, the smallest first, or -1.

        A feature that crosses the origin is two stretches of sequence with a
        gap between them, so its parts are what is asked and not the span from
        its lowest coordinate to its highest: that span is the whole molecule.
        """

        if base < 0:
            return -1
        hits = [
            index
            for index, feature in enumerate(self._features)
            if any(start <= base < end for start, end in _feature_ranges(feature))
        ]
        if not hits:
            return -1
        return min(hits, key=lambda index: _feature_length(self._features[index]))

    def go_to(self, base: int) -> None:
        """Put the cursor on a base and centre the window on it."""

        self.set_caret(int(base))
        self.set_offset(self._caret - self.visible_bases() // 2)

    # -- editing -----------------------------------------------------------

    def _apply(self, action: str, start: int, end: int, text: str = "") -> None:
        """Make the edit, or ask for it where the record is held elsewhere."""

        detail = {"action": action, "start": int(start), "end": int(end), "text": str(text)}
        if self._edit_mode == EDIT_REQUEST:
            self.editRequested.emit(detail)
            return
        sequence = self._sequence
        if action == "insert":
            changed = sequence[:start] + text + sequence[start:]
            caret = start + len(text)
        elif action == "delete":
            changed = sequence[:start] + sequence[end:]
            caret = start
        else:
            changed = sequence[:start] + text + sequence[end:]
            caret = start + len(text)
        self._selection = None
        self._edit(changed, caret)

    def insert_text(self, text: str) -> None:
        """Put bases in at the cursor, or over the selection where there is one."""

        bases = "".join(c for c in str(text or "").upper() if c in "ACGTUNRYSWKMBDHV")
        if not bases:
            return
        if self._selection is not None:
            start, end = self._selection
            self._apply("replace", start, end, bases)
        else:
            self._apply("insert", self._caret, self._caret, bases)

    def delete_selection(self) -> bool:
        if self._selection is None:
            return False
        start, end = self._selection
        self._apply("delete", start, end)
        return True

    def copy(self) -> str:
        """Put the selected bases on the clipboard; returns what was copied."""

        text = self.selected_text()
        if text:
            QGuiApplication.clipboard().setText(text)
        return text

    def cut(self) -> str:
        text = self.copy()
        if text:
            self.delete_selection()
        return text

    def paste(self) -> None:
        self.insert_text(QGuiApplication.clipboard().text())

    # -- moving and zooming ------------------------------------------------

    def _on_scroll(self, value: int) -> None:
        self._offset = int(value)
        self.band.update()
        self._describe()

    def _on_zoom(self, value: int) -> None:
        centre = self._offset + self.visible_bases() // 2
        self._base_width = value / 10
        self._offset = max(0, centre - self.visible_bases() // 2)
        self._sync()

    def _sync(self) -> None:
        visible = self.visible_bases()
        last = max(0, len(self._sequence) - visible)
        self.scrollbar.blockSignals(True)
        self.scrollbar.setRange(0, last)
        self.scrollbar.setPageStep(max(1, visible))
        self.scrollbar.setValue(min(self._offset, last))
        self.scrollbar.blockSignals(False)
        self._offset = min(self._offset, last)
        self.band.update()
        self._describe()

    def _describe(self) -> None:
        start, end = self._focus
        shown = f"{self._offset + 1:,}–{min(len(self._sequence), self._offset + self.visible_bases()):,}"
        residue = self.translation_at(self._caret)
        selected = ""
        if self._selection is not None:
            low, high = self._selection
            selected = f" · selected {low + 1:,}\u2013{high:,} ({high - low:,} bp)"
        self.position_label.setText(
            f"Showing {shown} of {len(self._sequence):,} bp · cursor at base {self._caret + 1:,}"
            + (f" ({residue})" if residue else "")
            + selected
            + (f" · gene {start + 1:,}\u2013{end:,}" if end > start else "")
        )

    def resizeEvent(self, event) -> None:  # Qt's own name
        super().resizeEvent(event)
        if not self._fit_if_needed():
            self._sync()

    def _fit_if_needed(self) -> bool:
        """Fit the zoom to the band's first real width.

        A construct is opened before Qt has laid the view out, so the width the
        fit wants is not known yet. The first width that is a real one settles
        it; what the person zooms to afterwards is theirs.
        """

        if not self._needs_fit or self.band.width() == self._fit_width:
            return False
        self._needs_fit = False
        self._fit_to_focus()
        self._offset = max(0, self._focus[0] - MARGIN)
        self._sync()
        return True

    # -- the caret and editing --------------------------------------------

    def base_at(self, x: float) -> int:
        index = self._offset + int((x - SIDE) / max(self._base_width, 0.1))
        return max(0, min(index, max(0, len(self._sequence) - 1)))

    def set_caret(self, index: int) -> None:
        self._caret = max(0, min(int(index), len(self._sequence)))
        self._reveal(self._caret)
        self.band.update()
        self._describe()
        self.caretMoved.emit(self._caret)

    def _reveal(self, index: int) -> None:
        visible = self.visible_bases()
        if index < self._offset:
            self.set_offset(index - visible // 4)
        elif index >= self._offset + visible:
            self.set_offset(index - visible + visible // 4)

    def update_annotations(
        self,
        features: Sequence[Mapping[str, object]] = (),
        *,
        focus_start: int | None = None,
        focus_end: int | None = None,
        frame_anchor: int | None = None,
    ) -> None:
        """Take remapped annotations without moving, rezooming or re-centring."""

        self._features = [dict(feature) for feature in features]
        length = len(self._sequence)
        if focus_start is not None:
            start = max(0, min(int(focus_start), length))
            end = start if focus_end is None else max(start, min(int(focus_end), length))
            self._focus = (start, end)
        if frame_anchor is not None:
            self._frame_anchor = int(frame_anchor) % 3
        self.band.update()
        self._describe()

    def replace_sequence(self, sequence: str) -> None:
        """Take an edited sequence from outside without moving the view."""

        self._sequence = str(sequence or "").upper()
        self._caret = min(self._caret, len(self._sequence))
        self._apply_frame()
        self._sync()

    def _edit(self, sequence: str, caret: int) -> None:
        self._sequence = sequence
        self._caret = max(0, min(caret, len(sequence)))
        self._apply_frame()
        self._sync()
        self.sequenceEdited.emit(self._sequence)


class _TrackBand(QWidget):
    """The painted band: ruler, annotations, bases and amino acids."""

    def __init__(self, view: SequenceTrackView):
        super().__init__(view)
        self.view = view
        # The band is as tall as what it paints: ruler, the annotation lanes
        # where they are shown, the bases and the amino acids. It takes all
        # the width it is given.
        self.setSizePolicy(QSizePolicy.Policy.Expanding, QSizePolicy.Policy.Fixed)
        self.setCursor(Qt.CursorShape.IBeamCursor)
        self.refit()

    def refit(self) -> None:
        view = self.view
        lanes = FEATURE_ROW * 2 if view.features_shown() else 14.0
        complement = COMPLEMENT_ROW if view.complement_shown() else 0.0
        frames = view.frames_shown()
        translation = FRAME_ROW * len(frames) if frames else AMINO_ROW
        sites = SITE_ROW if view.sites() else 0.0
        self.setFixedHeight(
            int(RULER_ROW + lanes + sites + BASE_ROW + complement + translation + 16)
        )

    # -- painting ----------------------------------------------------------

    def resizeEvent(self, event) -> None:  # Qt's own name
        super().resizeEvent(event)
        self.view._fit_if_needed()

    def paintEvent(self, _event) -> None:  # Qt's own name
        painter = QPainter(self)
        painter.setRenderHint(QPainter.RenderHint.Antialiasing)
        painter.fillRect(self.rect(), QColor(COLOURS["window"]))
        view = self.view
        if not view.sequence():
            painter.end()
            return
        width = view._base_width
        first = view._offset
        count = view.visible_bases() + 1
        last = min(len(view.sequence()), first + count)

        self._paint_focus(painter, first, last, width)
        self._paint_ruler(painter, first, last, width)
        rows = self._paint_features(painter, first, last, width)
        self._paint_sites(painter, first, last, width, rows)
        self._paint_highlights(painter, first, last, width, rows)
        self._paint_selection(painter, first, last, width, rows)
        self._paint_marks(painter, first, last, width, rows)
        self._paint_bases(painter, first, last, width, rows)
        if view.complement_shown():
            self._paint_complement(painter, first, last, width, rows)
        if view.frames_shown():
            self._paint_frames(painter, first, last, width, rows)
        else:
            self._paint_translation(painter, first, last, width, rows)
        self._paint_caret(painter, first, last, width, rows)
        painter.end()

    def _x(self, index: int, first: int, width: float) -> float:
        return SIDE + (index - first) * width

    def _paint_focus(self, painter: QPainter, first: int, last: int, width: float) -> None:
        start, end = self.view._focus
        if end <= start:
            return
        left = self._x(max(start, first), first, width)
        right = self._x(min(end, last), first, width)
        if right <= left:
            return
        painter.fillRect(
            QRectF(left, 0, right - left, self.height()), QColor(COLOURS["selection_soft"])
        )

    def _paint_ruler(self, painter: QPainter, first: int, last: int, width: float) -> None:
        font = QFont()
        font.setPixelSize(10)
        painter.setFont(font)
        painter.setPen(QPen(QColor(COLOURS["muted"]), 1))
        # A label every 10, 20, 50… bases: whatever keeps them ~60 px apart.
        step = max(10, math.ceil(60 / max(width, 0.1) / 10) * 10)
        for index in range(first - first % step, last, step):
            if index < first:
                continue
            x = self._x(index, first, width)
            painter.drawLine(x, RULER_ROW - 4, x, RULER_ROW)
            painter.drawText(QRectF(x + 2, 0, 70, RULER_ROW - 4), 0, f"{index + 1:,}")

    def _paint_features(
        self, painter: QPainter, first: int, last: int, width: float
    ) -> dict[str, float]:
        """Annotation bars, each on its own lane, and where the rows below start."""

        font = QFont()
        font.setPixelSize(10)
        painter.setFont(font)
        metrics = QFontMetricsF(font)
        lanes: list[int] = []
        top = RULER_ROW + 2
        if not self.view.features_shown():
            # The construct is read without its annotations; room is left for
            # the few places the panel points at instead.
            return self._rows(top + 14.0)
        drawn = [
            (start, end, feature)
            for feature in self.view._features
            for start, end in _feature_ranges(feature)
        ]
        # Sorted by where they begin only: two annotations of the same stretch
        # — a gene and the CDS inside it, which real records are full of —
        # would otherwise be compared to each other, and they cannot be.
        for start, end, feature in sorted(drawn, key=lambda item: item[:2]):
            if end <= first or start >= last:
                continue
            lane = 0
            while lane < len(lanes) and lanes[lane] > start:
                lane += 1
            if lane == len(lanes):
                lanes.append(end)
            else:
                lanes[lane] = end
            if lane > 1:  # two lanes are shown; the rest stay in the table
                continue
            left = self._x(max(start, first), first, width)
            right = self._x(min(end, last), first, width)
            y = top + lane * FEATURE_ROW
            colour = QColor(COLOURS["selection"])
            colour.setAlpha(150)
            painter.setPen(Qt.PenStyle.NoPen)
            painter.setBrush(colour)
            painter.drawRoundedRect(QRectF(left, y, max(2.0, right - left), 13), 3, 3)
            label = str(feature.get("label") or feature.get("type") or "")
            if label and right - left > metrics.horizontalAdvance(label) + 8:
                painter.setPen(QColor("#FFFFFF"))
                painter.drawText(
                    QRectF(left + 4, y, right - left - 8, 13),
                    int(Qt.AlignmentFlag.AlignVCenter),
                    label,
                )
        used = min(2, max(1, len(lanes)))
        return self._rows(top + used * FEATURE_ROW + 4)

    def _rows(self, base_top: float) -> dict[str, float]:
        """Where the site names, the bases, the complement and the protein go."""

        complement = COMPLEMENT_ROW if self.view.complement_shown() else 0.0
        names = SITE_ROW if self.view.sites() else 0.0
        return {
            "sites": base_top,
            "bases": base_top + names,
            "complement": base_top + names + BASE_ROW,
            "amino": base_top + names + BASE_ROW + complement,
        }

    def _paint_bases(
        self, painter: QPainter, first: int, last: int, width: float, rows: dict[str, float]
    ) -> None:
        sequence = self.view.sequence()
        top = rows["bases"]
        letters = width >= LETTER_WIDTH
        font = QFont(host.MONOSPACE_FONT)
        font.setPixelSize(max(9, min(16, int(width * 1.1))))
        painter.setFont(font)
        for index in range(first, last):
            base = sequence[index]
            colour = QColor(BASE_COLOURS.get(base, COLOURS["ink2"]))
            x = self._x(index, first, width)
            if letters:
                painter.setPen(colour)
                painter.drawText(
                    QRectF(x, top, width, BASE_ROW - 4),
                    int(Qt.AlignmentFlag.AlignCenter),
                    base,
                )
            else:
                painter.setPen(Qt.PenStyle.NoPen)
                painter.setBrush(colour)
                painter.drawRect(QRectF(x, top + 4, max(1.0, width - 0.5), BASE_ROW - 12))

    def _paint_sites(
        self, painter: QPainter, first: int, last: int, width: float, rows: dict[str, float]
    ) -> None:
        """The restriction sites found, as blue DNA with the enzyme named.

        The recognition bases themselves are tinted, so the site is read on
        the sequence where the reader is already looking. The name goes in the
        strip above, and is dropped where two sites are too close together to
        write both: the blue stays, and the table has the rest.
        """

        sites = self.view.sites()
        if not sites:
            return
        font = QFont()
        font.setPixelSize(9)
        font.setBold(True)
        painter.setFont(font)
        metrics = QFontMetricsF(font)
        block_top = rows["bases"]
        block_height = rows["complement"] - rows["bases"]
        written_to = -1.0
        length = len(self.view._sequence)
        for site in sites:
            # A site that crosses the origin covers two stretches of sequence;
            # each is tinted, and the name is written against the first of them
            # that is on screen, once.
            named = False
            for start, end in site_pieces(site["start"], site["end"], length):
                if end <= first or start >= last:
                    continue
                left = self._x(max(start, first), first, width)
                right = self._x(min(end, last), first, width)
                span = max(2.0, right - left)
                painter.setPen(Qt.PenStyle.NoPen)
                painter.setBrush(QColor(COLOURS["site_soft"]))
                painter.drawRect(QRectF(left, block_top, span, block_height))
                # A rule under the recognition bases and a line round them.
                # Zoomed out, the bases are painted as solid blocks over the
                # tint and it is the outline that still says a site is here.
                painter.setBrush(QColor(COLOURS["site"]))
                painter.drawRect(QRectF(left, block_top + block_height - 2.0, span, 2.0))
                painter.setBrush(Qt.BrushStyle.NoBrush)
                painter.setPen(QPen(QColor(COLOURS["site"]), 1.0))
                painter.drawRect(QRectF(left, block_top, span, block_height))
                name = site["enzyme"]
                if not name or named:
                    continue
                needed = metrics.horizontalAdvance(name) + 6
                if left < written_to:
                    continue
                painter.setPen(QColor(COLOURS["site"]))
                painter.drawText(
                    QRectF(left, rows["sites"], max(needed, span), SITE_ROW - 2),
                    int(Qt.AlignmentFlag.AlignLeft | Qt.AlignmentFlag.AlignVCenter),
                    name,
                )
                written_to = left + needed
                named = True

    def _paint_highlights(
        self, painter: QPainter, first: int, last: int, width: float, rows: dict[str, float]
    ) -> None:
        """What a search found, marked behind the bases rather than over them."""

        if not self.view.highlights():
            return
        colour = QColor(COLOURS["banner"])
        painter.setPen(Qt.PenStyle.NoPen)
        painter.setBrush(colour)
        top = rows["bases"]
        height = rows["amino"] - top + AMINO_ROW - 6
        for start, end in self.view.highlights():
            if end <= first or start >= last:
                continue
            left = self._x(max(start, first), first, width)
            right = self._x(min(end, last), first, width)
            painter.drawRect(QRectF(left, top, max(2.0, right - left), height))

    def _paint_selection(
        self, painter: QPainter, first: int, last: int, width: float, rows: dict[str, float]
    ) -> None:
        selection = self.view.selection()
        if selection is None:
            return
        start, end = selection
        if end <= first or start >= last:
            return
        left = self._x(max(start, first), first, width)
        right = self._x(min(end, last), first, width)
        colour = QColor(COLOURS["selection"])
        colour.setAlpha(46)
        painter.setPen(Qt.PenStyle.NoPen)
        painter.setBrush(colour)
        painter.drawRect(QRectF(left, 0, max(2.0, right - left), self.height()))
        painter.setPen(QPen(QColor(COLOURS["selection"]), 1))
        for edge in (left, right):
            painter.drawLine(QPointF(edge, 0), QPointF(edge, self.height()))

    def _paint_complement(
        self, painter: QPainter, first: int, last: int, width: float, rows: dict[str, float]
    ) -> None:
        """The other strand under the first, so a site can be read either way."""

        sequence = self.view.sequence()
        top = rows["complement"]
        letters = width >= LETTER_WIDTH
        font = QFont(host.MONOSPACE_FONT)
        font.setPixelSize(max(9, min(15, int(width * 1.0))))
        painter.setFont(font)
        for index in range(first, last):
            base = sequence[index].translate(_COMPLEMENT)
            colour = QColor(BASE_COLOURS.get(base, COLOURS["ink2"]))
            colour.setAlpha(190)
            x = self._x(index, first, width)
            if letters:
                painter.setPen(colour)
                painter.drawText(
                    QRectF(x, top, width, COMPLEMENT_ROW - 3),
                    int(Qt.AlignmentFlag.AlignCenter),
                    base,
                )
            else:
                painter.setPen(Qt.PenStyle.NoPen)
                painter.setBrush(colour)
                painter.drawRect(QRectF(x, top + 3, max(1.0, width - 0.5), COMPLEMENT_ROW - 10))

    def _paint_frames(
        self, painter: QPainter, first: int, last: int, width: float, rows: dict[str, float]
    ) -> None:
        """One row for each reading frame asked for, with its residues.

        The residues are the translation of the bases above them, read on the
        frame's own strand: nothing here is an annotation, so a frame cannot
        disagree with the sequence it is drawn from.
        """

        view = self.view
        sequence = view.sequence()
        label_font = QFont()
        label_font.setPixelSize(9)
        residue_font = QFont(host.MONOSPACE_FONT)
        residue_font.setPixelSize(max(8, min(13, int(width * 1.5))))
        for row, frame in enumerate(view.frames_shown()):
            anchor, strand = view.frame_reading(frame)
            top = rows["amino"] + row * FRAME_ROW
            painter.setPen(Qt.PenStyle.NoPen)
            painter.setBrush(QColor(COLOURS["line_soft"]))
            painter.drawRect(QRectF(0, top + 1, self.width(), FRAME_ROW - 3))
            codons = max(0, (len(sequence) - anchor) // 3)
            start = first - ((first - anchor) % 3)
            painter.setFont(residue_font)
            for index in range(start, last, 3):
                if index < anchor or index + 3 > len(sequence):
                    continue
                residue = view.residue_at(index, strand)
                if not residue or width * 3 < 8:
                    continue
                number = (index - anchor) // 3
                place = number + 1 if strand == 1 else codons - number
                x = self._x(index, first, width)
                painter.setPen(QColor(STOP_COLOUR if residue == "*" else COLOURS["ink"]))
                painter.drawText(
                    QRectF(x, top, width * 3, FRAME_ROW - 2),
                    int(Qt.AlignmentFlag.AlignCenter),
                    residue,
                )
                if width * 3 >= 34 and place % 10 == 0:
                    painter.setFont(label_font)
                    painter.setPen(QColor(COLOURS["muted"]))
                    painter.drawText(
                        QRectF(x, top, width * 3, FRAME_ROW - 2),
                        int(Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignBottom),
                        f"{place}",
                    )
                    painter.setFont(residue_font)
            painter.setFont(label_font)
            painter.setPen(Qt.PenStyle.NoPen)
            painter.setBrush(QColor(COLOURS["panel"]))
            painter.drawRect(QRectF(0, top + 1, 22, FRAME_ROW - 3))
            painter.setPen(QColor(COLOURS["muted"]))
            painter.drawText(
                QRectF(0, top, 22, FRAME_ROW - 2),
                int(Qt.AlignmentFlag.AlignCenter),
                frame.replace("-", "\u2212"),
            )

    def _paint_marks(
        self, painter: QPainter, first: int, last: int, width: float, rows: dict[str, float]
    ) -> None:
        """Small flags over the bases: the RBS, the first ATG after it."""

        marks = self.view.marks()
        if not marks:
            return
        font = QFont()
        font.setPixelSize(10)
        font.setBold(True)
        painter.setFont(font)
        top = max(0.0, rows["bases"] - 13.0)
        for mark in marks:
            start = int(mark.get("start", 0))
            end = max(start + 1, int(mark.get("end", start + 1)))
            if end < first or start > last:
                continue
            colour = QColor(str(mark.get("colour") or COLOURS["navy"]))
            left = self._x(max(start, first), first, width)
            right = self._x(min(end, last), first, width)
            painter.setPen(Qt.PenStyle.NoPen)
            painter.setBrush(colour)
            painter.drawRect(QRectF(left, rows["bases"] - 3, max(2.0, right - left), 2.0))
            painter.setPen(colour)
            painter.drawText(
                QRectF(left, top, max(60.0, right - left), 12.0),
                int(Qt.AlignmentFlag.AlignLeft | Qt.AlignmentFlag.AlignVCenter),
                str(mark.get("label") or ""),
            )

    def _paint_translation(
        self, painter: QPainter, first: int, last: int, width: float, rows: dict[str, float]
    ) -> None:
        view = self.view
        sequence = view.sequence()
        top = rows["amino"]
        anchor = view._frame_anchor
        font = QFont(host.MONOSPACE_FONT)
        font.setPixelSize(max(9, min(15, int(width * 1.6))))
        painter.setFont(font)
        start = first - ((first - anchor) % 3)
        for index in range(start, last, 3):
            if index < 0 or index + 3 > len(sequence):
                continue
            residue = view.residue_at(index)
            if not residue:
                continue
            x = self._x(index, first, width)
            box = QRectF(x, top, width * 3, AMINO_ROW - 4)
            painter.setPen(Qt.PenStyle.NoPen)
            painter.setBrush(QColor(COLOURS["line_soft"]))
            painter.drawRect(QRectF(x + 0.5, top + 2, max(1.0, width * 3 - 1), AMINO_ROW - 8))
            if width * 3 < 9:
                continue
            painter.setPen(QColor(STOP_COLOUR if residue == "*" else COLOURS["ink"]))
            painter.drawText(box, int(Qt.AlignmentFlag.AlignCenter), residue)

    def _paint_caret(
        self, painter: QPainter, first: int, last: int, width: float, rows: dict[str, float]
    ) -> None:
        caret = self.view.caret()
        if not first <= caret <= last:
            return
        x = self._x(caret, first, width)
        painter.setPen(QPen(QColor(COLOURS["navy"]), 2))
        painter.drawLine(x, rows["bases"] - 2, x, rows["amino"] + AMINO_ROW - 6)

    # -- moving and editing ------------------------------------------------

    def mousePressEvent(self, event) -> None:  # Qt's own name
        self.setFocus(Qt.FocusReason.MouseFocusReason)
        view = self.view
        base = view.base_at(event.position().x())
        if event.modifiers() & Qt.KeyboardModifier.ShiftModifier:
            view.set_selection(view._anchor, base + 1)
        else:
            view._anchor = base
            view.clear_selection()
        view.set_caret(base)
        view._drag_from = (event.position().x(), view._offset)

    def mouseMoveEvent(self, event) -> None:  # Qt's own name
        view = self.view
        start = view._drag_from
        if start is None:
            return
        if view.drag_action() == DRAG_SELECT:
            base = view.base_at(event.position().x())
            view.set_selection(view._anchor, base + 1 if base >= view._anchor else base)
            view.set_caret(base)
            return
        moved = (start[0] - event.position().x()) / max(view._base_width, 0.1)
        view.set_offset(int(start[1] + moved))

    def mouseReleaseEvent(self, _event) -> None:  # Qt's own name
        self.view._drag_from = None

    def mouseDoubleClickEvent(self, event) -> None:  # Qt's own name
        """Double-click an annotation to select the whole of it."""

        view = self.view
        index = view.feature_index_at(view.base_at(event.position().x()))
        if index < 0:
            return
        ranges = _feature_ranges(view._features[index])
        # The stretch the reader double-clicked is the one selected; a feature
        # that crosses the origin has two, and they are not one region.
        base = view.base_at(event.position().x())
        start, end = next(((low, high) for low, high in ranges if low <= base < high), ranges[0])
        view.select_region(start, end)
        view.featureChosen.emit(index)

    def wheelEvent(self, event) -> None:  # Qt's own name
        steps = event.angleDelta().y() / 120
        if event.modifiers() & Qt.KeyboardModifier.ControlModifier:
            self.view.zoom.setValue(int(self.view.zoom.value() + steps * 10))
            return
        self.view.set_offset(self.view._offset - int(steps * 10))

    def keyPressEvent(self, event) -> None:  # Qt's own name
        view = self.view
        sequence = view.sequence()
        caret = view.caret()
        key = event.key()
        modifiers = event.modifiers()
        shift = bool(modifiers & Qt.KeyboardModifier.ShiftModifier)
        command = bool(
            modifiers & Qt.KeyboardModifier.ControlModifier
            or modifiers & Qt.KeyboardModifier.MetaModifier
        )
        if command and key == Qt.Key.Key_A:
            view.select_all()
        elif command and key == Qt.Key.Key_C:
            view.copy()
        elif command and key == Qt.Key.Key_X:
            view.cut()
        elif command and key == Qt.Key.Key_V:
            view.paste()
        elif key in (Qt.Key.Key_Left, Qt.Key.Key_Right, Qt.Key.Key_Home, Qt.Key.Key_End):
            wanted = {
                Qt.Key.Key_Left: caret - 1,
                Qt.Key.Key_Right: caret + 1,
                Qt.Key.Key_Home: 0,
                Qt.Key.Key_End: len(sequence),
            }[key]
            if shift:
                view.set_selection(view._anchor, wanted)
            else:
                view.clear_selection()
                view._anchor = max(0, min(wanted, len(sequence)))
            view.set_caret(wanted)
        elif key == Qt.Key.Key_Escape:
            view.clear_selection()
        elif key == Qt.Key.Key_Backspace:
            if not view.delete_selection() and caret > 0:
                view._apply("delete", caret - 1, caret)
        elif key == Qt.Key.Key_Delete:
            if not view.delete_selection() and caret < len(sequence):
                view._apply("delete", caret, caret + 1)
        else:
            text = event.text().upper()
            if text and all(base in "ACGTUNRYSWKMBDHV" for base in text):
                view.insert_text(text)
            else:
                super().keyPressEvent(event)


def _feature_ranges(feature: Mapping[str, object]) -> list[tuple[int, int]]:
    """The stretches of sequence a feature covers, its origin join included."""

    parts = feature.get("parts") or []
    ranges = []
    for part in parts:
        if not isinstance(part, Mapping):
            continue
        start, end = int(part.get("start", 0) or 0), int(part.get("end", 0) or 0)
        if end > start:
            ranges.append((start, end))
    if ranges:
        return ranges
    start, end = int(feature.get("start", 0) or 0), int(feature.get("end", 0) or 0)
    return [(start, end)] if end > start else []


def _feature_length(feature: Mapping[str, object]) -> int:
    return sum(end - start for start, end in _feature_ranges(feature))


_COMPLEMENT = str.maketrans("ACGTUNRYSWKMBDHVacgtunryswkmbdhv", "TGCAANYRSWMKVHDBtgcaanyrswmkvhdb")


def _reverse_complement(sequence: str) -> str:
    return sequence.translate(_COMPLEMENT)[::-1]


def _translate_codon(codon: str, code: int = 1) -> str:
    """One residue for one codon, through the NCBI table asked for."""

    from Bio.Data import CodonTable

    codon = codon.upper().replace("U", "T")
    if len(codon) != 3:
        return ""
    table = CodonTable.unambiguous_dna_by_id.get(int(code)) or CodonTable.unambiguous_dna_by_id[1]
    if codon in table.stop_codons:
        return "*"
    return table.forward_table.get(codon, "")
