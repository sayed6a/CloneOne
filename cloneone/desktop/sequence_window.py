"""A sequence opened in its own tab, one view at a time.

Each tab has the whole window. The Sequence tab says what the record is —
how long, how much G and C, circular or linear, how much of it is annotated,
and how its bases are made up — and then reads it, the protein under the
bases that encode it. The others are the restriction map and the
illustration, each drawable circular or linear and savable at 360 or 600 dpi.

The Workbench tab is the exception, and it is the first one for a nucleic
acid: there the record is editable — bases, annotations and the origin — with
the ring, the line and the bases all reading the one record. Nothing it does
reaches the file on disk until the reader saves, and what is saved is a new
record, so the original is never overwritten from here.

The other tabs change nothing. They are reading views: the tools in the middle
of the window are where sequences are worked on.
"""

from __future__ import annotations

from PySide6.QtCore import Signal
from PySide6.QtWidgets import (
    QComboBox,
    QHBoxLayout,
    QLabel,
    QPushButton,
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
from cloneone.services.sequence_overview import (
    composition_rows,
    overview_metrics,
    protein_composition_rows,
    protein_metrics,
    protein_properties,
)

TOPOLOGIES = ("circular", "linear")
RESOLUTIONS = (360, 600)
FRAMES = ("+1", "+2", "+3", "-1", "-2", "-3")
RESIDUE_NOTE = (
    "The residues as the record holds them, numbered from the N-terminus. A reading frame and a "
    "codon translation belong to the DNA this was translated from, not to the protein itself. "
    "This window reads; it changes nothing."
)
READING_NOTE = (
    "Drag to move along the sequence, scroll or Ctrl+scroll to zoom, and read the amino acids "
    "under the bases they are encoded by. This window reads; it changes nothing."
)
MAP_NOTE = (
    "The restriction map is drawn from the enzymes chosen here, on the topology chosen here. A "
    "circular map of a linear sequence, or the reverse, is a drawing choice, not a finding about "
    "the molecule."
)
MAP_NOT_PROTEIN = (
    "A restriction enzyme cuts DNA. This record holds amino acids, which no enzyme site is "
    "written in, so there is nothing here to map. To draw a map of the DNA this protein was "
    "translated from, open that DNA record."
)
ILLUSTRATION_NOT_PROTEIN = (
    "The illustration draws features along a DNA molecule, as a circle or a line. A protein is "
    "neither, so it is not drawn here. Open the DNA record to illustrate it."
)


class SequenceWindow(QWidget):
    """One sequence: what it is above, what it looks like below."""

    saveRequested = Signal(object)

    def __init__(self, document: SequenceDocument, name: str = "", parent: QWidget | None = None):
        super().__init__(parent)
        self.document = document
        self.name = name or document.name
        self.is_protein = (
            getattr(document, "molecule_type", MoleculeType.DNA) is MoleculeType.PROTEIN
        )
        self._map_png: bytes | None = None
        self._illustration_svg = ""

        # What the record is — how long, how much G and C, how many
        # annotations — used to sit in a pane of its own above the tabs, so
        # every view was read through half a window. It is a reading of the
        # sequence, so it belongs with the sequence: it heads the Sequence
        # tab now, and each of the other tabs has the whole window to itself.
        self.overview = self._build_overview()
        layout = QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.addWidget(self._build_views())
        if not self.is_protein:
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
        self.composition = ResultTable(empty_text="This record holds no sequence.")
        # Four bases fit in a short box; twenty amino acids need a taller one.
        self.composition.setMaximumHeight(300 if self.is_protein else 160)
        layout.addWidget(self.composition)
        self._fill_overview()
        return page

    def _fill_overview(self) -> None:
        """What this record is measured by, which depends on what it is.

        GC content and a count of the four bases describe a nucleic acid. A
        protein has none of them, so it gets the numbers a protein is read
        by instead, from the same calculation the Protein Analysis tool uses.
        """

        if not self.is_protein:
            self.metrics.show_metrics(
                overview_metrics(
                    self.document.sequence,
                    molecule=self._molecule(),
                    topology=self.document.topology,
                    features=self.document.features,
                )
            )
            self.composition.show_rows(composition_rows(self.document.sequence))
            return
        # Calculated once and handed to both, so a long protein is not
        # measured twice to fill one panel.
        properties = protein_properties(self.document.sequence)
        self.metrics.show_metrics(
            protein_metrics(
                self.document.sequence,
                features=self.document.features,
                properties=properties,
            )
        )
        self.composition.show_rows(
            protein_composition_rows(self.document.sequence, properties=properties)
        )

    def _molecule(self) -> str:
        kind = getattr(self.document, "molecule_type", MoleculeType.DNA)
        return getattr(kind, "value", str(kind)).upper()

    # -- what it looks like ------------------------------------------------

    def _build_views(self) -> QWidget:
        self.tabs = QTabWidget()
        self.tabs.setDocumentMode(True)
        if self.is_protein:
            self.tabs.addTab(self._build_residue_tab(), "Sequence")
            # The tabs stay, so that nobody hunts for a missing one, and each
            # says why it has nothing to draw rather than drawing nonsense.
            self.tabs.addTab(self._build_protein_note_tab(MAP_NOT_PROTEIN), "Restriction map")
            self.tabs.addTab(self._build_protein_note_tab(ILLUSTRATION_NOT_PROTEIN), "Illustration")
            return self.tabs
        self.tabs.addTab(self._build_workbench_tab(), "Workbench")
        self.tabs.addTab(self._build_reading_tab(), "Sequence and translation")
        self.tabs.addTab(self._build_map_tab(), "Restriction map")
        self.tabs.addTab(self._build_illustration_tab(), "Illustration")
        return self.tabs

    @staticmethod
    def _build_protein_note_tab(text: str) -> QWidget:
        page = QWidget()
        layout = QVBoxLayout(page)
        layout.setContentsMargins(16, 16, 16, 16)
        notice = NoticeBar()
        notice.inform("Protein sequence detected: not a valid option here.")
        layout.addWidget(notice)
        note = QLabel(text)
        note.setObjectName("muted")
        note.setWordWrap(True)
        layout.addWidget(note)
        layout.addStretch(1)
        return page

    def _build_residue_tab(self) -> QWidget:
        """A protein read as residues, with no reading frame and no codons.

        The track below this one reads DNA: it draws the amino acids under
        the bases that encode them, counts in base pairs and offers six
        frames. A protein has been translated already, so none of that
        applies to it.
        """

        from cloneone.desktop.sequence_view import SequencePanel

        page = QWidget()
        layout = QVBoxLayout(page)
        layout.setContentsMargins(16, 12, 16, 12)
        layout.setSpacing(8)
        layout.addWidget(self.overview)
        self.residues = SequencePanel(unit="residues")
        self.residues.set_sequence(self.document.sequence)
        layout.addWidget(self.residues, 1)
        note = QLabel(RESIDUE_NOTE)
        note.setObjectName("muted")
        note.setWordWrap(True)
        layout.addWidget(note)
        return page

    def _build_reading_tab(self) -> QWidget:
        page = QWidget()
        layout = QVBoxLayout(page)
        layout.setContentsMargins(16, 12, 16, 12)
        layout.setSpacing(8)
        layout.addWidget(self.overview)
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
        # Not stretched: the track lays its rows out to a height of its own
        # and pads the middle when it is given more, which puts a field of
        # empty space between the bases and the zoom under them.
        layout.addWidget(self.track)
        note = QLabel(READING_NOTE)
        note.setObjectName("muted")
        note.setWordWrap(True)
        layout.addWidget(note)
        layout.addStretch(1)
        return page

    def _build_workbench_tab(self) -> QWidget:
        """The editable view: one record, drawn as a ring, a line and bases.

        Without the annotation editor down the side: reading a plasmid from
        the library is looking at it, and the map and the bases are what the
        window is for. Correcting the annotation is Final Construct
        Annotation's work, and that tool asks for the panel.
        """

        from cloneone.desktop.workbench import PlasmidWorkbench

        self.workbench = PlasmidWorkbench(
            self.document, show_feature_panel=False, name=self.name
        )
        self.workbench.saveRequested.connect(self._keep_edited)
        return self.workbench

    def _keep_edited(self, document: SequenceDocument) -> None:
        """Hand the edited construct out as a record to save, never in place.

        The file the window was opened from is left exactly as it was. What
        goes to the Save sheet is an annotated GenBank record of the construct
        as edited, which keeps the original and the edit side by side in the
        library — the only safe answer when a sequence has been changed by hand.
        """

        from cloneone.services.plasmid_mapping import genbank_export

        stem = safe_export_stem(self.name or document.name, fallback="sequence")
        try:
            text = genbank_export(document, document.features, topology=document.topology)
            suffix = "gb"
        except (TypeError, ValueError):
            # GenBank here is for DNA. Anything else keeps its bases in FASTA,
            # which carries no annotations and says so by being FASTA.
            lines = [f">{document.name} edited in CloneOne"]
            lines += [document.sequence[i : i + 70] for i in range(0, len(document.sequence), 70)]
            text = "\n".join(lines) + "\n"
            suffix = "fasta"
        self.saveRequested.emit(
            ToolOutput(
                data=text.encode("utf-8"),
                file_name=f"{stem}_edited.{suffix}",
                mime="text/plain",
            )
        )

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
        self.map_view.saveRequested.connect(self._save_map)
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
        self.illustration_figure.saveRequested.connect(self._save_illustration)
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

        # A double-click reaches here without the button, which is disabled
        # until something has been drawn; nothing drawn, nothing to save.
        if not self._illustration_svg:
            return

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
