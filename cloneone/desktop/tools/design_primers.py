"""Design Primers as a native screen.

Every primer, melting temperature and off-target hit comes from
``cloneone.services.primer_design``; this screen only collects the target, the
mode and its settings, and runs the design off the window's thread.
"""

from __future__ import annotations

from PySide6.QtWidgets import (
    QCheckBox,
    QComboBox,
    QDoubleSpinBox,
    QHBoxLayout,
    QLabel,
    QLineEdit,
    QListWidget,
    QPushButton,
    QSpinBox,
    QVBoxLayout,
    QWidget,
)

from cloneone.core.contracts import MoleculeType
from cloneone.desktop.tools.screen import ToolOutput, ToolScreen
from cloneone.desktop.tools.widgets import (
    FormGroup,
    MissingExtra,
    ModeStack,
    ResultTable,
    SequenceBox,
)
from cloneone.legacy.enzyme_data import conventional_site_addition_names
from cloneone.security import guarded_operation
from cloneone.services.primer3_runtime import (
    has_primer3,
    install_command,
    missing_message,
)
from cloneone.services.primer_design import (
    LONG_READ_PROFILES,
    PrimerMode,
    adaptive_detection_range,
    analyze_local_specificity,
    design_cloning_primers,
    design_detection_primers,
    design_qpcr_primers,
    design_sequencing_primers,
    off_target_site_rows,
    primer_csv,
    primer_rows,
    screen_terminal_restriction_sites,
    terminal_screen_rows,
    unintended_product_rows,
    validate_target_region,
)

METHOD = (
    "<b>Evidence, design parameters and limitations</b><br>"
    "&bull; Internal calculations use 0-based half-open intervals; displayed coordinates are "
    "1-based inclusive.<br>"
    "&bull; In-silico result — experimental validation recommended. Local off-target screening "
    "does not replace a current database search or wet-lab specificity testing.<br>"
    "&bull; No remote database is queried: the background sequences you choose are the whole "
    "search space."
)


class DesignPrimersScreen(ToolScreen):
    route = "primer-design"
    title = "Design Primers"
    description = (
        "Design detection, cloning, qPCR/TaqMan or sequencing primers with Primer3-backed "
        "thermodynamics and optional local off-target analysis. No remote database is queried."
    )
    run_label = "Design primers and run local specificity"
    method_text = METHOD

    def __init__(self, store, item_id=None, parent=None):
        self.backgrounds: list = []
        self.off_target_table: ResultTable | None = None
        self.unintended_table: ResultTable | None = None
        # Whether a chosen enzyme cuts inside the target; visibility is not a
        # reliable test, because a screen that is not on show reports hidden.
        self._confirmation_needed = False
        super().__init__(store, item_id=item_id, parent=parent)

    # -- settings ----------------------------------------------------------

    def build_settings(self) -> None:
        if not has_primer3():
            # The engine behind this tool is not here: say so once, at the top,
            # and leave the settings visible so what it would do is plain.
            group = self.add_settings_group("Primer3 is needed for this tool")
            group.add_widget(MissingExtra(missing_message(), install_command()))
        target = self.add_settings_group("2  Select target region")
        self.start = QSpinBox()
        self.end = QSpinBox()
        for box in (self.start, self.end):
            box.setRange(1, 1_000_000_000)
        target.add_pair(
            ("Target start (1-based)", self.start),
            ("end (inclusive)", self.end),
        )
        target.set_help(
            "Internal calculations use 0-based half-open intervals; displayed coordinates are "
            "1-based inclusive."
        )

        background = self.add_settings_group("3  Genome / background sequence")
        background.set_help(
            "Optional, for off-target search: a chromosome, contig or multi-record FASTA from "
            "your library. It is used only for this local specificity calculation."
        )
        self.background_list = QListWidget()
        self.background_list.setMaximumHeight(80)
        background.add_widget(self.background_list)
        buttons = QWidget()
        button_row = QHBoxLayout(buttons)
        button_row.setContentsMargins(0, 0, 0, 0)
        self.add_background_button = QPushButton("Add background from library…")
        self.add_background_button.clicked.connect(self._choose_background)
        self.clear_background_button = QPushButton("Clear")
        self.clear_background_button.clicked.connect(self._clear_backgrounds)
        button_row.addWidget(self.add_background_button)
        button_row.addWidget(self.clear_background_button)
        button_row.addStretch(1)
        background.add_widget(buttons)

        workflow = self.add_settings_group("4  Primer workflow and settings")
        self.mode_box = QComboBox()
        for item in PrimerMode:
            self.mode_box.addItem(item.value, item)
        self.mode_box.currentIndexChanged.connect(self._on_mode_changed)
        workflow.add_row("Primer mode", self.mode_box)
        self.mode_pages = ModeStack()
        workflow.add_widget(self.mode_pages)
        self._build_detection_page()
        self._build_cloning_page()
        self._build_qpcr_page()
        self._build_sequencing_page()

    def _page(self) -> tuple[QWidget, FormGroup]:
        page = QWidget()
        layout = QVBoxLayout(page)
        layout.setContentsMargins(0, 0, 0, 0)
        group = FormGroup("")
        group.title_label.hide()
        # The page is not a box inside a box: without its frame and its
        # margins, its rows start where the Primer mode row above them does.
        group.setStyleSheet("QFrame#toolFormGroup { border: 0; background: transparent; }")
        group.layout().setContentsMargins(0, 0, 0, 0)
        layout.addWidget(group)
        self.mode_pages.addWidget(page)
        return page, group

    def _build_detection_page(self) -> None:
        _page, group = self._page()
        self.detection_min = QSpinBox()
        self.detection_min.setRange(50, 20000)
        self.detection_max = QSpinBox()
        self.detection_max.setRange(50, 20000)
        self.detection_tm = QDoubleSpinBox()
        self.detection_tm.setRange(45.0, 72.0)
        self.detection_tm.setValue(60.0)
        group.add_stacked("Product size (bp)", self.detection_min, self.detection_max, gap="to")
        group.add_stacked("Target melting temperature (°C)", self.detection_tm)

    def _build_cloning_page(self) -> None:
        _page, group = self._page()
        names = tuple(conventional_site_addition_names())
        self.forward_site = QCheckBox("Add a restriction site to the forward primer")
        self.reverse_site = QCheckBox("Add a restriction site to the reverse primer")
        self.forward_enzyme = QComboBox()
        self.reverse_enzyme = QComboBox()
        self.forward_enzyme.addItems(names)
        self.reverse_enzyme.addItems(names)
        if "EcoRI" in names:
            self.forward_enzyme.setCurrentText("EcoRI")
        if "XhoI" in names:
            self.reverse_enzyme.setCurrentText("XhoI")
        for check in (self.forward_site, self.reverse_site):
            check.toggled.connect(self._prescreen)
        for box in (self.forward_enzyme, self.reverse_enzyme):
            box.currentIndexChanged.connect(lambda _index: self._prescreen())
        self.forward_addition = QLineEdit()
        self.reverse_addition = QLineEdit()
        self.forward_linker = QLineEdit()
        self.reverse_linker = QLineEdit()
        self.forward_protective = QLineEdit()
        self.forward_protective.setPlaceholderText("blank = suggest 6 nt")
        self.forward_protective.setMaximumWidth(FormGroup.COMPACT_WIDTH)
        self.reverse_protective = QLineEdit()
        self.reverse_protective.setPlaceholderText("blank = suggest 6 nt")
        self.reverse_protective.setMaximumWidth(FormGroup.COMPACT_WIDTH)
        self.start_control = QComboBox()
        self.start_control.addItems(
            ["Preserve sequence", "Add ATG if absent", "Remove existing ATG"]
        )
        self.stop_control = QComboBox()
        self.stop_control.addItems(
            ["Preserve sequence", "Add TAA if absent", "Remove existing stop"]
        )
        for box in (self.start_control, self.stop_control):
            box.currentIndexChanged.connect(lambda _index: self._prescreen())
        self.preserve_frame = QCheckBox("Check reading-frame preservation")
        self.preserve_frame.setChecked(True)
        self.min_annealing = QSpinBox()
        self.min_annealing.setRange(10, 60)
        self.min_annealing.setValue(18)
        self.max_annealing = QSpinBox()
        self.max_annealing.setRange(10, 80)
        self.max_annealing.setValue(30)
        self.cloning_tm = QDoubleSpinBox()
        self.cloning_tm.setRange(45.0, 72.0)
        self.cloning_tm.setValue(60.0)

        self.cloning_group = group
        group.add_widget(self.forward_site)
        group.add_row("Forward restriction enzyme", self.forward_enzyme)
        group.add_row("Forward protective bases", self.forward_protective)
        group.add_widget(self.reverse_site)
        group.add_row("Reverse restriction enzyme", self.reverse_enzyme)
        group.add_row("Reverse protective bases", self.reverse_protective)
        group.add_pair(
            ("Custom 5′ addition, forward", self.forward_addition),
            ("reverse", self.reverse_addition),
        )
        group.add_pair(("Linker, forward", self.forward_linker), ("reverse", self.reverse_linker))
        group.add_pair(
            ("Start codon control", self.start_control),
            ("Stop codon", self.stop_control),
        )
        group.add_widget(self.preserve_frame)
        group.add_pair(
            ("Annealing length (nt), minimum", self.min_annealing),
            ("maximum", self.max_annealing),
        )
        group.add_row("Target melting temperature (°C)", self.cloning_tm)

        self.prescreen_note = QLabel("")
        self.prescreen_note.setWordWrap(True)
        group.add_widget(self.prescreen_note)
        self.prescreen_table = ResultTable(empty_text="")
        self.prescreen_table.fit_to_rows(6)
        self.prescreen_table.hide()
        group.add_widget(self.prescreen_table)
        self.confirm_sites = QCheckBox(
            "I understand the selected enzyme(s) cut inside the target and want to continue"
        )
        self.confirm_sites.hide()
        self.confirm_sites.toggled.connect(lambda _checked: self._update_ready())
        group.add_widget(self.confirm_sites)

    def _build_qpcr_page(self) -> None:
        _page, group = self._page()
        self.qpcr_min = QSpinBox()
        self.qpcr_min.setRange(50, 1000)
        self.qpcr_min.setValue(70)
        self.qpcr_max = QSpinBox()
        self.qpcr_max.setRange(50, 1000)
        self.qpcr_max.setValue(150)
        self.qpcr_tm = QDoubleSpinBox()
        self.qpcr_tm.setRange(45.0, 72.0)
        self.qpcr_tm.setValue(60.0)
        self.taqman = QCheckBox("Design a TaqMan probe as well")
        self.reporter_dye = QComboBox()
        self.reporter_dye.addItems(["FAM", "HEX", "VIC", "Cy5"])
        self.quencher = QComboBox()
        self.quencher.addItems(["BHQ1", "BHQ2", "TAMRA", "MGB"])
        self.taqman.toggled.connect(self._on_taqman)
        group.add_pair(
            ("Product size (bp), minimum", self.qpcr_min),
            ("maximum", self.qpcr_max),
        )
        group.add_row("Target melting temperature (°C)", self.qpcr_tm)
        group.add_widget(self.taqman)
        self.reporter_row = group.label_for(group.add_row("Reporter dye", self.reporter_dye))
        self.quencher_row = group.label_for(group.add_row("Quencher", self.quencher))
        self._on_taqman(False)

    def _on_taqman(self, checked: bool) -> None:
        for widget in (self.reporter_dye, self.quencher, self.reporter_row, self.quencher_row):
            widget.setVisible(checked)

    def _build_sequencing_page(self) -> None:
        _page, group = self._page()
        self.workflow_sanger = QComboBox()
        self.workflow_sanger.addItems(["Sanger", "Long read"])
        self.workflow_sanger.currentIndexChanged.connect(lambda _index: self._on_workflow())
        self.upstream_context = QSpinBox()
        self.upstream_context.setRange(0, 1000)
        self.upstream_context.setValue(50)
        self.downstream_context = QSpinBox()
        self.downstream_context.setRange(0, 1000)
        self.downstream_context.setValue(50)
        self.platform = QComboBox()
        self.platform.addItems(list(LONG_READ_PROFILES))
        self.sequencing_forward_addition = QLineEdit()
        self.sequencing_reverse_addition = QLineEdit()
        self.sequencing_group = group
        group.add_stacked("Workflow", self.workflow_sanger)
        self.platform_row = group.add_stacked("Platform", self.platform)
        self.context_row = group.add_stacked(
            "Context (bp): upstream, downstream", self.upstream_context, self.downstream_context
        )
        self.tail_row = group.add_stacked(
            "5′ addition: forward, reverse",
            self.sequencing_forward_addition,
            self.sequencing_reverse_addition,
        )
        self._on_workflow()

    def _on_workflow(self) -> None:
        long_read = self.workflow_sanger.currentText() == "Long read"
        self.sequencing_group.set_row_visible(self.platform_row, long_read)
        self.sequencing_group.set_row_visible(self.tail_row, long_read)
        self.sequencing_group.set_row_visible(self.context_row, not long_read)

    def _on_mode_changed(self) -> None:
        self.mode_pages.setCurrentIndex(self.mode_box.currentIndex())
        self._prescreen()
        self._update_ready()

    def mode(self) -> PrimerMode:
        # PrimerMode is a str enum, and Qt hands the plain string back.
        return PrimerMode(self.mode_box.currentData())

    # -- the input ---------------------------------------------------------

    def on_item_loaded(self, document) -> None:
        if document.molecule_type is not MoleculeType.DNA:
            self.run_bar.set_ready(False, "Primer design runs on DNA.")
            return
        self.start.setMaximum(document.length)
        self.end.setMaximum(document.length)
        self.start.setValue(1)
        self.end.setValue(document.length)
        low, high = adaptive_detection_range(document.length)
        self.detection_min.setValue(low)
        self.detection_max.setValue(high)
        self._prescreen()
        self._update_ready()

    def region(self):
        if self.document is None:
            return None
        try:
            return validate_target_region(
                self.document, start_1b=self.start.value(), end_1b=self.end.value()
            )
        except (ValueError, KeyError, TypeError) as exc:
            self.notice.fail(str(exc))
            return None

    def _choose_background(self) -> None:
        from cloneone.desktop.item_reader import SEQUENCE_EXTENSIONS
        from cloneone.desktop.tools.item_picker import ItemPickerDialog

        dialog = ItemPickerDialog(
            self.store,
            extensions=SEQUENCE_EXTENSIONS,
            title="Choose a background sequence",
            parent=self,
        )
        self._background_dialog = dialog

        def chosen(_result) -> None:
            if not dialog.chosen_id:
                return
            from cloneone.desktop.item_reader import read_item

            record = self.store.index.get(dialog.chosen_id)
            content = read_item(self.store.item_path(record.rel_path))
            if content.error or not content.documents:
                self.notice.fail(content.error or "That item holds no sequence record.")
                return
            self.backgrounds.extend(content.documents)
            self.background_list.addItem(f"{record.name} · {content.documents[0].length:,} bp")

        dialog.finished.connect(chosen)
        dialog.open()

    def _clear_backgrounds(self) -> None:
        self.backgrounds = []
        self.background_list.clear()

    def on_reset(self) -> None:
        """The background genome is loaded here, so Reset tool lets go of it too."""

        self._clear_backgrounds()

    # -- the cloning pre-screen -------------------------------------------

    def _prescreen(self) -> None:
        """Warn before a chosen enzyme also cuts inside the insert, as the web page does."""
        if not hasattr(self, "confirm_sites") or self.mode() is not PrimerMode.CLONING:
            return
        # A hidden control takes its label with it.
        self.cloning_group.set_row_visible(self.forward_enzyme, self.forward_site.isChecked())
        self.cloning_group.set_row_visible(self.reverse_enzyme, self.reverse_site.isChecked())
        self.cloning_group.set_row_visible(self.forward_protective, self.forward_site.isChecked())
        self.cloning_group.set_row_visible(self.reverse_protective, self.reverse_site.isChecked())
        region = self.region() if self.document is not None else None
        forward = self.forward_enzyme.currentText() if self.forward_site.isChecked() else None
        reverse = self.reverse_enzyme.currentText() if self.reverse_site.isChecked() else None
        if region is None or not (forward or reverse):
            self.prescreen_note.setText("")
            self.prescreen_table.hide()
            self.confirm_sites.hide()
            self._confirmation_needed = False
            self._update_ready()
            return
        try:
            screen = screen_terminal_restriction_sites(
                self.document,
                region,
                forward_enzyme=forward,
                reverse_enzyme=reverse,
                start_control=self.start_control.currentText(),
                stop_control=self.stop_control.currentText(),
            )
        except (ValueError, KeyError, TypeError) as exc:
            self.prescreen_note.setText(str(exc))
            self.prescreen_table.hide()
            self.confirm_sites.hide()
            self._confirmation_needed = True  # an unreadable screen is not a pass
            self._update_ready()
            return
        rows = list(screen)
        conflicts = [row for row in rows if int(row["target_count"]) > 0]
        self.prescreen_table.show_rows(terminal_screen_rows(rows))
        self.prescreen_table.setVisible(bool(rows))
        if conflicts:
            self.prescreen_note.setText(
                "At least one selected enzyme cuts inside the cloning target. Choose another "
                "enzyme or explicitly confirm continuation."
            )
            self.confirm_sites.show()
            self._confirmation_needed = True
        else:
            self.prescreen_note.setText("No selected enzyme cuts inside the cloning target.")
            self.confirm_sites.hide()
            self.confirm_sites.setChecked(False)
            self._confirmation_needed = False
        self._update_ready()

    def _needs_confirmation(self) -> bool:
        return (
            self.mode() is PrimerMode.CLONING
            and self._confirmation_needed
            and not self.confirm_sites.isChecked()
        )

    def _update_ready(self) -> None:
        if not has_primer3():
            self.run_bar.set_ready(False, missing_message())
            return
        if self.document is None or self.document.molecule_type is not MoleculeType.DNA:
            return
        if self._needs_confirmation():
            self.run_bar.set_ready(False, "Confirm the internal restriction sites first.")
            return
        self.run_bar.set_ready(True, "")

    # -- running -----------------------------------------------------------

    def read_settings(self) -> dict:
        mode = self.mode()
        if mode is PrimerMode.DETECTION:
            settings = {
                "product_min": self.detection_min.value(),
                "product_max": self.detection_max.value(),
                "target_tm": self.detection_tm.value(),
            }
        elif mode is PrimerMode.CLONING:
            settings = {
                "forward_enzyme": (
                    self.forward_enzyme.currentText() if self.forward_site.isChecked() else None
                ),
                "reverse_enzyme": (
                    self.reverse_enzyme.currentText() if self.reverse_site.isChecked() else None
                ),
                "forward_addition": self.forward_addition.text().upper(),
                "reverse_addition": self.reverse_addition.text().upper(),
                "forward_linker": self.forward_linker.text().upper(),
                "reverse_linker": self.reverse_linker.text().upper(),
                "forward_protective": (
                    self.forward_protective.text().upper() if self.forward_site.isChecked() else ""
                ),
                "reverse_protective": (
                    self.reverse_protective.text().upper() if self.reverse_site.isChecked() else ""
                ),
                "start_control": self.start_control.currentText(),
                "stop_control": self.stop_control.currentText(),
                "preserve_reading_frame": self.preserve_frame.isChecked(),
                "confirm_internal_sites": self.confirm_sites.isChecked(),
                "min_annealing_length": self.min_annealing.value(),
                "max_annealing_length": self.max_annealing.value(),
                "target_tm": self.cloning_tm.value(),
            }
        elif mode is PrimerMode.QPCR:
            settings = {
                "product_min": self.qpcr_min.value(),
                "product_max": self.qpcr_max.value(),
                "target_tm": self.qpcr_tm.value(),
                "taqman_strategy": self.taqman.isChecked(),
            }
            if self.taqman.isChecked():
                settings["reporter_dye"] = self.reporter_dye.currentText()
                settings["quencher"] = self.quencher.currentText()
        else:
            long_read = self.workflow_sanger.currentText() == "Long read"
            settings = {"workflow": self.workflow_sanger.currentText()}
            if long_read:
                settings["platform"] = self.platform.currentText()
                settings["forward_addition"] = self.sequencing_forward_addition.text().upper()
                settings["reverse_addition"] = self.sequencing_reverse_addition.text().upper()
            else:
                settings["upstream_context"] = self.upstream_context.value()
                settings["downstream_context"] = self.downstream_context.value()
        return {
            "mode": mode,
            "settings": settings,
            "region": self.region(),
            # Read here, on the window's thread, so the calculation never
            # reaches into the widgets it is running beside.
            "backgrounds": list(self.backgrounds),
        }

    def running_text(self) -> str:
        if self.backgrounds:
            return "Designing primers and screening the background for off-target matches…"
        return "Designing primers and searching the target for off-target matches…"

    def run(self, document, prepared):
        region = prepared["region"]
        if region is None:
            raise ValueError("Choose a target region inside the sequence first.")
        mode = prepared["mode"]
        settings = prepared["settings"]
        backgrounds = prepared["backgrounds"]
        designers = {
            PrimerMode.DETECTION: design_detection_primers,
            PrimerMode.CLONING: design_cloning_primers,
            PrimerMode.QPCR: design_qpcr_primers,
            PrimerMode.SEQUENCING: design_sequencing_primers,
        }
        total = document.length + sum(item.length for item in backgrounds)
        with guarded_operation("primer_design", total):
            envelope = designers[mode](document, region, **settings)
            # The off-target search is part of designing a primer, not a
            # second thing to ask for: every design is searched against its
            # own target, and against any background that was added.
            analyze_local_specificity(envelope, document, backgrounds)
        return envelope

    # -- results -----------------------------------------------------------

    def show_results(self, envelope) -> None:
        for warning in envelope.warnings:
            self.notice.warn(warning)
        self.primer_table = ResultTable(empty_text="No primer pair satisfied these settings.")
        self.add_result_section("Primer results", self.primer_table, shown=True)
        self.primer_table.show_rows(primer_rows(envelope, self.document))

        details = QWidget()
        details_layout = QVBoxLayout(details)
        details_layout.setContentsMargins(0, 0, 0, 0)
        details_layout.setSpacing(10)
        for primer in envelope.results["primers"]:
            heading = QLabel(
                f"<b>{primer['name']}</b> · {len(primer['full_sequence']):,} nt · "
                f"Tm {primer.get('tm_c', 0):.1f} °C · GC {primer.get('gc_percent', 0):.1f}%"
            )
            heading.setWordWrap(True)
            details_layout.addWidget(heading)
            box = SequenceBox(block=10, per_line=60)
            box.set_sequence(primer["full_sequence"])
            details_layout.addWidget(box)
            for warning in primer.get("warnings", []):
                caution = QLabel(f"⚠ {warning}")
                caution.setWordWrap(True)
                details_layout.addWidget(caution)
        self.add_result_section("Primer sequences and checks", details)

        if envelope.results.get("probes"):
            probes = QWidget()
            probe_layout = QVBoxLayout(probes)
            probe_layout.setContentsMargins(0, 0, 0, 0)
            for probe in envelope.results["probes"]:
                label = QLabel(f"<b>{probe['name']}</b>")
                probe_layout.addWidget(label)
                box = SequenceBox(block=10, per_line=60)
                box.set_sequence(probe["labelled_sequence"])
                probe_layout.addWidget(box)
            self.add_result_section("TaqMan probe", probes)

        self._show_off_targets(envelope.results.get("specificity") or {})

        self.add_save_button(
            "Save primer table as CSV to library",
            lambda: ToolOutput(
                data=primer_csv(self.result, self.document).encode("utf-8"),
                file_name=f"{self.document.name}_primers.csv",
                mime="text/csv",
            ),
        )

    def _show_off_targets(self, specificity: dict) -> None:
        """What the local off-target search found, shown with the primers.

        The search is run with every design, so this section is always here
        and says what was searched even when nothing was found: an empty
        table and no statement would read as "not checked".
        """

        if not specificity:
            self.off_target_table = None
            self.unintended_table = None
            return
        self.off_target_table = ResultTable(
            empty_text="No alternative binding site above 79% identity was found."
        )
        self.unintended_table = ResultTable(
            empty_text="No facing pair of off-target sites could give a product."
        )
        panel = QWidget()
        column = QVBoxLayout(panel)
        column.setContentsMargins(0, 0, 0, 0)
        column.setSpacing(8)
        for statement in (
            specificity.get("target_statement"),
            specificity.get("background_statement"),
        ):
            if statement:
                line = QLabel(str(statement))
                line.setWordWrap(True)
                column.addWidget(line)
        column.addWidget(QLabel("<b>Individual alternative binding sites</b>"))
        column.addWidget(self.off_target_table)
        column.addWidget(QLabel("<b>Plausible unintended primer-pair products</b>"))
        column.addWidget(self.unintended_table)
        method = QLabel(str(specificity.get("method_note") or ""))
        method.setObjectName("muted")
        method.setWordWrap(True)
        column.addWidget(method)

        sites = off_target_site_rows(self.result)
        products = unintended_product_rows(self.result)
        self.off_target_table.show_rows(sites)
        self.unintended_table.show_rows(products)
        # Shown when there is something to see, so a hit is never left behind
        # a tick nobody turns on; folded away when the search came back clean.
        self.add_result_section(
            "Off-target analysis", panel, shown=bool(sites or products)
        )

    def on_results_cleared(self) -> None:
        """The output was emptied: nothing here points at a deleted widget."""

        self.off_target_table = None
        self.unintended_table = None
