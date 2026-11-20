"""A sequence opened in its own tab, in two views.

The view above says what the sequence is: how long, how much G and C,
circular or linear, how much of it is annotated. The view below is what it
looks like — its bases with the protein they encode, its restriction map,
and its illustration — each drawable circular or linear and savable at 360
or 600 dpi.

Nothing here changes the sequence. It is a reading window: the tools in the
middle of the window are where sequences are worked on.
"""

from __future__ import annotations

from PySide6.QtCore import Qt, Signal
from PySide6.QtWidgets import (
    QComboBox,
    QHBoxLayout,
    QLabel,
    QPushButton,
    QSplitter,
    QTabWidget,
    QVBoxLayout,
    QWidget,
)

from cloneone.core.contracts import MoleculeType, SequenceDocument
from cloneone.desktop.tools.screen import ToolOutput
from cloneone.desktop.tools.sequence_track import SequenceTrackView
from cloneone.desktop.tools.widgets import (
    FormGroup,
    ImageView,
    MetricRow,
    NoticeBar,
    ResultTable,
    SvgFigure,
)
from cloneone.services.export_branding import safe_export_stem
from cloneone.services.restriction_mapping import POPULAR_ENZYMES
from cloneone.services.sequence_overview import composition_rows, overview_metrics

TOPOLOGIES = ("circular", "linear")
RESOLUTIONS = (360, 600)
FRAMES = ("+1", "+2", "+3", "-1", "-2", "-3")
READING_NOTE = (
    "Drag to move along the sequence, scroll or Ctrl+scroll to zoom, and read the amino acids "
    "under the bases they are encoded by. This window reads; it changes nothing."
)
MAP_NOTE = (
    "The restriction map is drawn from the enzymes chosen here, on the topology chosen here. A "
    "circular map of a linear sequence, or the reverse, is a drawing choice, not a finding about "
    "the molecule."
)


class SequenceWindow(QWidget):
    """One sequence: what it is above, what it looks like below."""

    saveRequested = Signal(object)

    def __init__(self, document: SequenceDocument, name: str = "", parent: QWidget | None = None):
        super().__init__(parent)
        self.document = document
        self.name = name or document.name
        self._map_png: bytes | None = None
        self._illustration_svg = ""

        self.split = QSplitter(Qt.Orientation.Vertical)
        self.split.setHandleWidth(6)
        self.split.setChildrenCollapsible(False)
        self.split.addWidget(self._build_overview())
        self.split.addWidget(self._build_views())
        self.split.setStretchFactor(1, 1)
        self.split.setSizes([250, 540])
        layout = QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.addWidget(self.split)
        self._show_sequence()

    # -- what it is --------------------------------------------------------

    def _build_overview(self) -> QWidget:
        page = QWidget()
        layout = QVBoxLayout(page)
        layout.setContentsMargins(16, 12, 16, 8)
        layout.setSpacing(8)
        heading = QLabel(self.name)
        heading.setStyleSheet("font-size: 15px; font-weight: 700;")
        layout.addWidget(heading)
        self.metrics = MetricRow()
        layout.addWidget(self.metrics)
        self.metrics.show_metrics(
            overview_metrics(
                self.document.sequence,
                molecule=self._molecule(),
                topology=self.document.topology,
                features=self.document.features,
            )
        )
        self.composition = ResultTable(empty_text="This record holds no sequence.")
        self.composition.setMaximumHeight(160)
        self.composition.show_rows(composition_rows(self.document.sequence))
        layout.addWidget(self.composition)
        layout.addStretch(1)
        return page

    def _molecule(self) -> str:
        kind = getattr(self.document, "molecule_type", MoleculeType.DNA)
        return getattr(kind, "value", str(kind)).upper()

    # -- what it looks like ------------------------------------------------

    def _build_views(self) -> QWidget:
        self.tabs = QTabWidget()
        self.tabs.setDocumentMode(True)
        self.tabs.addTab(self._build_reading_tab(), "Sequence and translation")
        self.tabs.addTab(self._build_map_tab(), "Restriction map")
        self.tabs.addTab(self._build_illustration_tab(), "Illustration")
        return self.tabs

    def _build_reading_tab(self) -> QWidget:
        page = QWidget()
        layout = QVBoxLayout(page)
        layout.setContentsMargins(16, 12, 16, 12)
        layout.setSpacing(8)
        row = QWidget()
        line = QHBoxLayout(row)
        line.setContentsMargins(0, 0, 0, 0)
        line.addWidget(QLabel("Reading frame"))
        self.frame_box = QComboBox()
        for frame in FRAMES:
            self.frame_box.addItem(frame, frame)
        self.frame_box.currentIndexChanged.connect(
            lambda _index: self.track.set_frame(str(self.frame_box.currentData()))
        )
        line.addWidget(self.frame_box)
        line.addStretch(1)
        layout.addWidget(row)
        self.track = SequenceTrackView()
        layout.addWidget(self.track)
        note = QLabel(READING_NOTE)
        note.setObjectName("muted")
        note.setWordWrap(True)
        layout.addWidget(note)
        layout.addStretch(1)
        return page

    def _show_sequence(self) -> None:
        self.track.show_construct(self.document.sequence, self.document.features)
        self.track.set_frame("+1")

    def _build_map_tab(self) -> QWidget:
        page = QWidget()
        layout = QVBoxLayout(page)
        layout.setContentsMargins(16, 12, 16, 12)
        layout.setSpacing(8)
        group = FormGroup("Restriction map")
        layout.addWidget(group)
        group.add_row("Enzymes", self._enzyme_row())
        self.map_topology = self._topology_box()
        group.add_row("Draw as", self.map_topology)
        self.map_dpi = self._dpi_box()
        group.add_row("Resolution", self.map_dpi)
        self.map_button = QPushButton("Draw the restriction map")
        self.map_button.setObjectName("primary")
        self.map_button.clicked.connect(self.draw_map)
        group.add_widget(self.map_button)
        self.map_notice = NoticeBar()
        group.add_widget(self.map_notice)
        self.map_view = ImageView()
        self.map_view.hide()
        layout.addWidget(self.map_view)
        self.map_table = ResultTable(empty_text="No site has been looked for yet.")
        layout.addWidget(self.map_table)
        self.map_save = QPushButton("Save the restriction map to library")
        self.map_save.setEnabled(False)
        self.map_save.clicked.connect(self._save_map)
        layout.addWidget(self.map_save)
        note = QLabel(MAP_NOTE)
        note.setObjectName("muted")
        note.setWordWrap(True)
        layout.addWidget(note)
        layout.addStretch(1)
        return page

    def _enzyme_row(self) -> QWidget:
        from cloneone.desktop.tools.widgets import CheckCombo

        self.enzymes = CheckCombo("No enzyme chosen")
        self.enzymes.add_choices(list(POPULAR_ENZYMES), list(POPULAR_ENZYMES[:6]))
        return self.enzymes

    def _build_illustration_tab(self) -> QWidget:
        page = QWidget()
        layout = QVBoxLayout(page)
        layout.setContentsMargins(16, 12, 16, 12)
        layout.setSpacing(8)
        group = FormGroup("Illustration")
        layout.addWidget(group)
        self.illustration_topology = self._topology_box()
        group.add_row("Draw as", self.illustration_topology)
        self.illustration_dpi = self._dpi_box()
        group.add_row("Resolution", self.illustration_dpi)
        self.illustration_button = QPushButton("Draw the illustration")
        self.illustration_button.setObjectName("primary")
        self.illustration_button.clicked.connect(self.draw_illustration)
        group.add_widget(self.illustration_button)
        self.illustration_notice = NoticeBar()
        group.add_widget(self.illustration_notice)
        self.illustration_figure = SvgFigure()
        layout.addWidget(self.illustration_figure)
        self.illustration_save = QPushButton("Save the illustration to library")
        self.illustration_save.setEnabled(False)
        self.illustration_save.clicked.connect(self._save_illustration)
        layout.addWidget(self.illustration_save)
        layout.addStretch(1)
        return page

    def _topology_box(self) -> QComboBox:
        box = QComboBox()
        for topology in TOPOLOGIES:
            box.addItem(topology.title(), topology)
        box.setCurrentIndex(
            0 if str(self.document.topology or "linear").lower() == "circular" else 1
        )
        return box

    @staticmethod
    def _dpi_box() -> QComboBox:
        box = QComboBox()
        for dpi in RESOLUTIONS:
            box.addItem(f"{dpi} dpi", dpi)
        return box

    # -- drawing -----------------------------------------------------------

    def draw_map(self) -> None:
        """Scan for the chosen sites and draw them, at the chosen resolution."""

        from cloneone.services.restriction_mapping import (
            enzyme_display_rows,
            restriction_map_png,
            scan_restriction_sites,
        )

        enzymes = self.enzymes.selected()
        if not enzymes:
            self.map_notice.fail("Choose at least one enzyme to map.")
            return
        topology = str(self.map_topology.currentData())
        envelope = scan_restriction_sites(self.document, enzymes, topology=topology)
        rows = envelope.results["site_rows"]
        self._map_png = restriction_map_png(
            self.document.length,
            rows,
            topology=topology,
            title=self.name,
            dpi=int(self.map_dpi.currentData()),
        )
        self.map_view.show_png(self._map_png)
        self.map_view.show()
        self.map_table.show_rows(
            enzyme_display_rows([row for row in envelope.results["enzyme_rows"] if row["count"]])
        )
        self.map_notice.inform(
            f"{len(rows):,} site(s) for {len(enzymes)} enzyme(s), drawn {topology}."
        )
        self.map_save.setEnabled(True)

    def draw_illustration(self) -> None:
        """Draw the sequence's own map, with the annotations it carries."""

        from cloneone.services.plasmid_mapping import map_svg

        topology = str(self.illustration_topology.currentData())
        self._illustration_svg = map_svg(
            self.document, list(self.document.features), topology=topology, title=self.name
        )
        self.illustration_figure.show_svg(self._illustration_svg)
        self.illustration_notice.inform(
            f"{len(self.document.features):,} annotation(s), drawn {topology}."
        )
        self.illustration_save.setEnabled(True)

    # -- saving ------------------------------------------------------------

    def _stem(self) -> str:
        return safe_export_stem(self.name, fallback="sequence")

    def _save_map(self) -> None:
        if self._map_png is None:
            return
        topology = str(self.map_topology.currentData())
        dpi = int(self.map_dpi.currentData())
        self.saveRequested.emit(
            ToolOutput(
                data=self._map_png,
                file_name=f"{self._stem()}_restriction_map_{topology}_{dpi}dpi.png",
                mime="image/png",
            )
        )

    def _save_illustration(self) -> None:
        from cloneone.services.plasmid_mapping import map_png

        topology = str(self.illustration_topology.currentData())
        dpi = int(self.illustration_dpi.currentData())
        self.saveRequested.emit(
            ToolOutput(
                data=map_png(
                    self.document,
                    list(self.document.features),
                    topology=topology,
                    dpi=dpi,
                    title=self.name,
                ),
                file_name=f"{self._stem()}_illustration_{topology}_{dpi}dpi.png",
                mime="image/png",
            )
        )
