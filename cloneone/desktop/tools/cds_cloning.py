"""The GOI Cloning stage of CDS Expression Cloning, natively.

The GOI is joined to a vector by the same four engines the workbench drives:
restriction cloning through its four steps and its two verifications, Gibson
assembly, Golden Gate and homology/recombination. Nothing is calculated here:
every check, ladder, digest, overhang report and ligation comes from
``cloning_tools``, ``cloning_workflow_tools``, ``golden_gate_tools`` and the
shared services.
"""

from __future__ import annotations

from PySide6.QtCore import Signal
from PySide6.QtWidgets import (
    QCheckBox,
    QComboBox,
    QHBoxLayout,
    QLabel,
    QLineEdit,
    QPushButton,
    QSpinBox,
    QTabWidget,
    QVBoxLayout,
    QWidget,
)

from cloneone.core.contracts import MoleculeType, SequenceDocument
from cloneone.desktop.item_reader import read_item
from cloneone.desktop.tools.screen import ToolOutput
from cloneone.desktop.tools.widgets import (
    SECTION_HEADING_STYLE,
    SEQUENCE_INPUT_HEIGHT,
    Disclosure,
    FormGroup,
    ImageView,
    NoticeBar,
    ResultTable,
    SequenceBox,
)
from cloneone.services.cloning_tables import (
    CLONING_METHODS,
    DIGEST_MODE_LABELS,
    FIRST_VERIFICATION_PASSED,
    GIBSON_LINEARIZATION,
    GIBSON_NOTE,
    GOLDEN_GATE_NOTE,
    INCOMPATIBLE_FRAGMENT,
    INSERT_ORIENTATION_LABELS,
    INSERT_ORIENTATION_NOTE,
    LADDER_NOTE,
    RECOMBINATION_NOTE,
    SCAN_NOTE,
    SECOND_VERIFICATION_PASSED,
    SOE_OVERLAP_HELP,
    digest_fragment_rows,
    enzyme_choice_rows,
    first_verification_rows,
    insert_input_summary,
    ladder_rows,
    recombination_fragment_rows,
    restriction_message,
    second_verification_rows,
    sequence_integrity_notes,
    vector_input_summary,
)
from cloneone.services.export_branding import safe_export_stem
from cloning_tools import gibson_design, golden_gate_design
from cloning_workflow_tools import (
    STOP_CODON_HINT,
    FusionFrame,
    design_recombination_construct,
    digest_restriction_plan,
    frame_bases_for_fusion,
    fusion_frame_in_construct,
    ligate_selected_restriction_fragment,
    prepare_insert_with_restriction_sites,
    selected_fragment_ligation_check,
    validate_restriction_plan,
    verify_prepared_restriction_plan,
)
from enzyme_data import ENZYMES, TYPE_IIS, conventional_site_addition_names
from final_review_tools import metadata_auto_annotations
from golden_gate_tools import internal_sites, overhang_report
from primer_tools import build_cloning_primer, optimize_terminal_annealing_primers, suggest_ladder
from restriction_tools import commercial_site_scan, cut_positions, restriction_sites
from sequence_utils import (
    coding_boundary_summary,
    make_genbank,
    remove_terminal_stop_codon,
    reverse_complement,
    validate_dna,
)

# The web workbench ends on its own validation step, so the shared note
# points there. The desktop tool does not repeat that step: reading the
# finished construct is Final Construct Annotation's tab.
ANNOTATE_NEXT = (
    "Recommended next step: read and annotate the ligated construct in Final Construct "
    "Annotation, in the Construct Annotation group."
)
NEED_BOTH = "Add a valid vector and GOI to configure this cloning strategy."
NEED_NAME = "Enter a GOI/insert name before creating the clone."
NOT_CIRCULAR = "The restriction-ligation engine requires a circular vector."
GOLDEN_GATE_NEEDS_CIRCULAR = "Golden Gate preparation requires a circular vector."


class CdsCloningPanel(QWidget):
    """Vector, GOI, method and the whole cloning run for a CDS construct."""

    constructReady = Signal(object)
    saveRequested = Signal(object)
    mapReady = Signal(object)

    def __init__(self, store, parent: QWidget | None = None):
        super().__init__(parent)
        self.store = store
        self.vector: SequenceDocument | None = None
        self.vector_item_id: str | None = None
        self.insert_source: SequenceDocument | None = None
        self.insert_item_id: str | None = None
        self.optimized_goi = ""
        self.prepared = ""
        self.prepared_check = None
        self.fusion = FusionFrame()
        self.fusion_notices: list = []
        self.digest = None
        self.construct = None
        self.primer_rows: list[dict] = []
        self.map_artifacts = None
        self._map_saved: set[str] = set()
        # The step groups of the workflow, so they can be folded away once
        # the construct they lead to exists.
        self.step_groups: list[FormGroup] = []
        self.construct_group: FormGroup | None = None
        self.map_group: FormGroup | None = None
        # Where a step's result is shown. A screen that offers an output
        # pane takes them; without one they stay under the settings.
        self._output = None
        self._hosted: list[tuple[str, FormGroup]] = []

        layout = QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.setSpacing(12)
        self._build_inputs(layout)
        self._build_method(layout)
        self._build_results(layout)
        self._follow_method()

    # -- the two sequences -------------------------------------------------

    def _build_inputs(self, layout) -> None:
        group = FormGroup("1  Plasmid / vector and GOI")
        layout.addWidget(group)

        # The two molecules are kept apart: one tab for the vector, one for the
        # gene, so what is being loaded is never in doubt.
        self.input_tabs = QTabWidget()
        group.add_widget(self.input_tabs)

        vector_tab = QWidget()
        vector_layout = QVBoxLayout(vector_tab)
        vector_layout.setContentsMargins(10, 10, 10, 10)
        vector_layout.setSpacing(8)
        row = QWidget()
        line = QHBoxLayout(row)
        line.setContentsMargins(0, 0, 0, 0)
        self.vector_label = QLabel("No vector chosen.")
        self.vector_label.setWordWrap(True)
        self.choose_vector_button = QPushButton("Load plasmid/vector")
        self.choose_vector_button.clicked.connect(lambda: self._choose("vector"))
        line.addWidget(self.vector_label, 1)
        line.addWidget(self.choose_vector_button)
        vector_layout.addWidget(row)
        self.circular_check = QCheckBox("Circular plasmid/vector")
        self.circular_check.setChecked(True)
        self.circular_check.toggled.connect(lambda _on: self._follow_method())
        vector_layout.addWidget(self.circular_check)
        vector_layout.addStretch(1)
        self.input_tabs.addTab(vector_tab, "Plasmid/Vector")

        insert_tab = QWidget()
        insert_layout = QVBoxLayout(insert_tab)
        insert_layout.setContentsMargins(10, 10, 10, 10)
        insert_layout.setSpacing(8)
        insert_row = QWidget()
        insert_line = QHBoxLayout(insert_row)
        insert_line.setContentsMargins(0, 0, 0, 0)
        self.insert_label = QLabel("The optimized GOI from the stage above is used.")
        self.insert_label.setWordWrap(True)
        self.choose_insert_button = QPushButton("Load GOI")
        self.choose_insert_button.clicked.connect(lambda: self._choose("insert"))
        insert_line.addWidget(self.insert_label, 1)
        insert_line.addWidget(self.choose_insert_button)
        insert_layout.addWidget(insert_row)
        name_row = QWidget()
        name_line = QHBoxLayout(name_row)
        name_line.setContentsMargins(0, 0, 0, 0)
        name_caption = QLabel("GOI / insert name")
        self.insert_name_field = QLineEdit()
        self.insert_name_field.setPlaceholderText("e.g. fimH")
        self.insert_name_field.textChanged.connect(lambda _text: self._follow_method())
        name_line.addWidget(name_caption)
        name_line.addWidget(self.insert_name_field, 1)
        insert_layout.addWidget(name_row)
        self.remove_stop_check = QCheckBox("Remove terminal stop codon for a vector-encoded tag")
        self.remove_stop_check.toggled.connect(lambda _on: self._follow_inputs())
        insert_layout.addWidget(self.remove_stop_check)
        insert_layout.addStretch(1)
        self.input_tabs.addTab(insert_tab, "Codon-optimized GOI")

        self.summary_table = ResultTable(empty_text="No sequence has been read yet.")
        self.summary_table.fit_to_rows(4)
        group.add_widget(self.summary_table)
        self.integrity_section = Disclosure("Sequence integrity notes")
        group.add_widget(self.integrity_section)
        self.integrity_label = QLabel("")
        self.integrity_label.setWordWrap(True)
        self.integrity_section.add_widget(self.integrity_label)
        self.input_notice = NoticeBar()
        group.add_widget(self.input_notice)
        self.input_group = group

    def _choose(self, which: str) -> None:
        from cloneone.desktop.tools.item_picker import ItemPickerDialog

        dialog = ItemPickerDialog(
            self.store,
            title="Choose a vector" if which == "vector" else "Choose a GOI",
            parent=self.window(),
        )
        self._dialog = dialog

        def chosen(_result) -> None:
            if not dialog.chosen_id:
                return
            record = self.store.index.get(dialog.chosen_id)
            if record is None:
                return
            content = read_item(self.store.root / record.rel_path)
            if content.error or not content.documents:
                self.input_notice.fail(content.error or "CloneOne found no sequence in that file.")
                return
            document = content.documents[0]
            if document.molecule_type is not MoleculeType.DNA:
                self.input_notice.fail("Cloning needs a DNA record.")
                return
            if which == "vector":
                self.set_vector(document, record.item_id, record.name)
            else:
                self.set_insert(document, record.item_id, record.name)

        dialog.finished.connect(chosen)
        dialog.open()

    def set_vector(self, document: SequenceDocument, item_id: str, name: str) -> None:
        self.vector = document
        self.vector_item_id = item_id
        self.vector_label.setText(
            f"{name} · {document.length:,} bp · {document.topology} · "
            f"{len(document.features)} imported annotations"
        )
        self.circular_check.setChecked(document.topology == "circular")
        self._clear_downstream()
        self._follow_inputs()

    def set_insert(self, document: SequenceDocument, item_id: str, name: str) -> None:
        self.insert_source = document
        self.insert_item_id = item_id
        self.optimized_goi = document.sequence
        self.insert_label.setText(f"{name} · {document.length:,} bp")
        if not self.insert_name_field.text().strip():
            self.insert_name_field.setText(name)
        self._clear_downstream()
        self._follow_inputs()

    def set_optimized_goi(self, sequence: str, name: str) -> None:
        """Take the optimized GOI handed down from the stage above."""

        self.insert_source = None
        self.insert_item_id = None
        self.optimized_goi = str(sequence or "")
        self.insert_label.setText(
            f"Optimized GOI from this screen · {len(self.optimized_goi):,} bp"
        )
        self.insert_name_field.setText(name)
        self._clear_downstream()
        self._follow_inputs()

    # -- what the inputs say -----------------------------------------------

    def vector_sequence(self) -> str:
        return (self.vector.sequence if self.vector else "").replace("U", "T")

    def raw_insert(self) -> str:
        return self.optimized_goi.replace("U", "T")

    def insert_sequence(self) -> str:
        """The GOI as it will be cloned, with the stop removed when asked."""

        sequence = self.raw_insert()
        if sequence and self.remove_stop_check.isChecked():
            sequence, _removed = remove_terminal_stop_codon(sequence)
        return sequence

    def insert_name(self) -> str:
        return self.insert_name_field.text().strip()

    def circular(self) -> bool:
        return self.circular_check.isChecked()

    def boundary(self) -> dict | None:
        sequence = self.raw_insert()
        if not sequence or not all(base in "ACGT" for base in sequence):
            return None
        return coding_boundary_summary(sequence)

    def _follow_inputs(self) -> None:
        """Summarize both sequences and say what their coding boundaries show."""

        rows = []
        if self.vector is not None:
            rows.append(
                vector_input_summary(
                    self.vector_sequence(),
                    name=self.vector.name,
                    circular=self.circular(),
                    annotations=len(self.vector.features),
                )
            )
        boundary = self.boundary()
        if self.raw_insert():
            rows.append(
                insert_input_summary(
                    self.insert_sequence(),
                    name=self.insert_name(),
                    boundary=boundary,
                    annotations=len(self.insert_source.features) if self.insert_source else 0,
                )
            )
            self.remove_stop_check.setEnabled(
                bool(boundary and boundary["has_terminal_stop"] and boundary["in_frame"])
            )
        self.summary_table.show_rows(rows)
        notes = sequence_integrity_notes(boundary) if self.raw_insert() else []
        self.integrity_label.setText("\n".join(f"• {note}" for note in notes))
        self.integrity_section.setVisible(bool(notes))
        self._follow_method()

    # -- the method --------------------------------------------------------

    def _build_method(self, layout) -> None:
        group = FormGroup("2  Cloning method")
        layout.addWidget(group)
        self.method_box = QComboBox()
        for method in CLONING_METHODS:
            self.method_box.addItem(method, method)
        self.method_box.currentIndexChanged.connect(lambda _index: self._follow_method())
        group.add_row("Cloning method", self.method_box)

        self.digest_mode_box = QComboBox()
        for label in DIGEST_MODE_LABELS:
            self.digest_mode_box.addItem(label, label)
        self.digest_mode_box.currentIndexChanged.connect(lambda _index: self._follow_method())
        self.digest_mode_row = group.add_row("Restriction-cloning mode", self.digest_mode_box)
        self.digest_mode_label = group.label_for(self.digest_mode_box)

        names = tuple(conventional_site_addition_names())
        self.left_box = QComboBox()
        self.right_box = QComboBox()
        for box, default in ((self.left_box, "NcoI"), (self.right_box, "XhoI")):
            for name in names:
                box.addItem(name, name)
            if default in names:
                box.setCurrentIndex(names.index(default))
            box.currentIndexChanged.connect(lambda _index: self._follow_method())
        self.left_row = group.add_row("5′ restriction enzyme", self.left_box)
        self.left_label = group.label_for(self.left_box)
        self.right_row = group.add_row("3′ restriction enzyme", self.right_box)
        self.right_label = group.label_for(self.right_box)

        self.linearization_box = QComboBox()
        for label in GIBSON_LINEARIZATION:
            self.linearization_box.addItem(label, label)
        self.linearization_box.currentIndexChanged.connect(lambda _index: self._follow_method())
        self.linearization_row = group.add_row("Vector linearization", self.linearization_box)
        self.linearization_label = group.label_for(self.linearization_box)
        self.linearize_enzyme_box = QComboBox()
        for name in ENZYMES:
            self.linearize_enzyme_box.addItem(name, name)
        self.linearize_enzyme_box.currentIndexChanged.connect(lambda _index: self._follow_method())
        self.linearize_row = group.add_row("Vector-linearization enzyme", self.linearize_enzyme_box)
        self.linearize_label = group.label_for(self.linearize_enzyme_box)

        self.position_spin = QSpinBox()
        self.position_spin.setRange(1, 1)
        self.position_row = group.add_row("Insertion position (1-based)", self.position_spin)
        self.position_label = group.label_for(self.position_spin)
        self.overlap_spin = QSpinBox()
        self.overlap_spin.setRange(15, 40)
        self.overlap_spin.setValue(20)
        self.overlap_row = group.add_row("Assembly overlap length", self.overlap_spin)
        self.overlap_label = group.label_for(self.overlap_spin)
        self.orientation_box = QComboBox()
        for index, label in enumerate(INSERT_ORIENTATION_LABELS):
            self.orientation_box.addItem(label, 1 if index == 0 else -1)
        self.orientation_box.currentIndexChanged.connect(lambda _index: self._follow_method())
        self.orientation_row = group.add_row("GOI orientation in the vector", self.orientation_box)
        self.orientation_label = group.label_for(self.orientation_box)

        self.type_iis_box = QComboBox()
        for name in TYPE_IIS:
            self.type_iis_box.addItem(name, name)
        self.type_iis_box.currentIndexChanged.connect(lambda _index: self._follow_method())
        self.type_iis_row = group.add_row("Type IIS enzyme", self.type_iis_box)
        self.type_iis_label = group.label_for(self.type_iis_box)
        self.left_overhang = QLineEdit("AATG")
        self.left_overhang.setMaxLength(4)
        self.left_overhang.textChanged.connect(lambda _text: self._follow_method())
        self.left_overhang_row = group.add_row("Left 4-nt fusion overhang", self.left_overhang)
        self.left_overhang_label = group.label_for(self.left_overhang)
        self.right_overhang = QLineEdit("GCTT")
        self.right_overhang.setMaxLength(4)
        self.right_overhang.textChanged.connect(lambda _text: self._follow_method())
        self.right_overhang_row = group.add_row("Right 4-nt fusion overhang", self.right_overhang)
        self.right_overhang_label = group.label_for(self.right_overhang)

        self.left_arm = SequenceEntry("Left homology arm")
        self.right_arm = SequenceEntry("Right homology arm")
        for arm in (self.left_arm, self.right_arm):
            arm.box.textChanged.connect(self._check)
        self.payload_check = QCheckBox("Include GOI / selection marker inside homology arms")
        self.payload_check.setChecked(True)
        self.payload_check.toggled.connect(lambda _on: self._follow_method())
        self.soe_spin = QSpinBox()
        self.soe_spin.setRange(12, 30)
        self.soe_spin.setValue(18)
        self.soe_spin.setToolTip(SOE_OVERLAP_HELP)
        for widget in (self.left_arm, self.right_arm, self.payload_check):
            group.add_widget(widget)
        self.soe_row = group.add_row("Adjacent-fragment overlap for SOE-PCR", self.soe_spin)
        self.soe_label = group.label_for(self.soe_spin)

        self.method_note = QLabel("")
        self.method_note.setObjectName("muted")
        self.method_note.setWordWrap(True)
        group.add_widget(self.method_note)
        self.enzyme_table = ResultTable(empty_text="Choose the restriction sites to use.")
        self.enzyme_table.fit_to_rows(8)
        group.add_widget(self.enzyme_table)
        self.first_table = ResultTable(empty_text="")
        self.first_table.fit_to_rows(8)
        group.add_widget(self.first_table)
        self.scan_section = Disclosure(
            "All commercially detected restriction sites in the vector and original GOI"
        )
        group.add_widget(self.scan_section)
        self.vector_scan = ResultTable(empty_text="No site was detected.")
        self.insert_scan = ResultTable(empty_text="No site was detected.")
        for table in (self.vector_scan, self.insert_scan):
            table.fit_to_rows(10)
            self.scan_section.add_widget(table)
        scan_note = QLabel(SCAN_NOTE)
        scan_note.setObjectName("muted")
        scan_note.setWordWrap(True)
        self.scan_section.add_widget(scan_note)
        self.notice = NoticeBar()
        group.add_widget(self.notice)
        self.action_button = QPushButton("Prepare")
        self.action_button.setObjectName("primary")
        self.action_button.clicked.connect(self._start)
        group.add_widget(self.action_button)
        self.method_group = group

    def method(self) -> str:
        return str(self.method_box.currentData())

    def digest_mode(self) -> str:
        return (
            "double" if str(self.digest_mode_box.currentData()).startswith("Double") else "single"
        )

    def enzymes(self) -> list[str]:
        left = str(self.left_box.currentData())
        right = left if self.digest_mode() == "single" else str(self.right_box.currentData())
        return list(dict.fromkeys([left, right]))

    def insert_strand(self) -> int:
        """Which strand of the vector the assembly engines write the GOI on.

        Restriction cloning does not read this: there the cut ends fix the
        orientation, and the ligation engine reports which strand they put the
        gene on rather than being told.
        """

        return -1 if int(self.orientation_box.currentData() or 1) == -1 else 1

    def plan(self) -> dict:
        left = str(self.left_box.currentData())
        right = left if self.digest_mode() == "single" else str(self.right_box.currentData())
        return {"mode": self.digest_mode(), "left": left, "right": right}

    def _follow_method(self) -> None:
        """Show the settings this method uses and check what can be checked now."""

        method = self.method()
        restriction = method == "Restriction cloning"
        gibson = method == "Gibson Assembly"
        golden = method == "Golden Gate"
        homology = method == "Homology / recombination"
        double = restriction and self.digest_mode() == "double"
        by_enzyme = gibson and self.linearization_box.currentData() == GIBSON_LINEARIZATION[1]

        for widget in (self.digest_mode_row, self.digest_mode_label):
            widget.setVisible(restriction)
        for widget in (self.left_row, self.left_label):
            widget.setVisible(restriction)
        self.left_label.setText(
            "5′ restriction enzyme" if double else "Restriction enzyme at both GOI ends"
        )
        for widget in (self.right_row, self.right_label):
            widget.setVisible(double)
        for widget in (self.linearization_row, self.linearization_label):
            widget.setVisible(gibson)
        for widget in (self.linearize_row, self.linearize_label):
            widget.setVisible(by_enzyme)
        for widget in (self.position_row, self.position_label):
            widget.setVisible((gibson and not by_enzyme) or golden)
        for widget in (self.overlap_row, self.overlap_label):
            widget.setVisible(gibson)
        for widget in (self.orientation_row, self.orientation_label):
            widget.setVisible(gibson or golden)
        for widget in (
            self.type_iis_row,
            self.type_iis_label,
            self.left_overhang_row,
            self.left_overhang_label,
            self.right_overhang_row,
            self.right_overhang_label,
        ):
            widget.setVisible(golden)
        for widget in (
            self.left_arm,
            self.right_arm,
            self.payload_check,
            self.soe_row,
            self.soe_label,
        ):
            widget.setVisible(homology)
        for widget in (self.enzyme_table, self.first_table, self.scan_section):
            widget.setVisible(restriction)
        note = (
            GIBSON_NOTE
            if gibson
            else GOLDEN_GATE_NOTE
            if golden
            else RECOMBINATION_NOTE
            if homology
            else ""
        )
        if (gibson or golden) and self.insert_strand() == -1:
            note = f"{note} {INSERT_ORIENTATION_NOTE}"
        self.method_note.setText(note)
        self.method_note.setVisible(bool(self.method_note.text()))
        self.action_button.setText(
            {
                "Restriction cloning": "Add selected restriction site(s) to GOI",
                "Gibson Assembly": "Create Gibson assembly model",
                "Golden Gate": "Create Golden Gate construct model",
                "Homology / recombination": "Create joined targeting construct",
            }[method]
        )
        self._check()

    def _check(self) -> None:
        """Say whether this strategy can run, in the engines' own words."""

        self.notice.clear()
        method = self.method()
        if method == "Homology / recombination":
            ready = bool(self.left_arm.sequence() and self.right_arm.sequence())
            if not ready:
                self.notice.inform("Supply both homology arms to join a targeting construct.")
            self.action_button.setEnabled(ready)
            return
        if self.vector is None or not self.raw_insert():
            self.action_button.setEnabled(False)
            self.notice.inform(NEED_BOTH)
            return
        if not self.insert_name():
            self.action_button.setEnabled(False)
            self.notice.warn(NEED_NAME)
            return
        vector_ok, _message = validate_dna(self.vector_sequence())
        insert_ok, _message = validate_dna(self.insert_sequence())
        if not (vector_ok and insert_ok):
            self.action_button.setEnabled(False)
            self.notice.fail(NEED_BOTH)
            return
        self.position_spin.setRange(1, max(1, len(self.vector_sequence())))
        if self.position_spin.value() == 1:
            self.position_spin.setValue(min(100, len(self.vector_sequence())))
        if method == "Restriction cloning":
            self._check_restriction()
        elif method == "Gibson Assembly":
            self._check_gibson()
        else:
            self._check_golden_gate()

    def _check_restriction(self) -> None:
        if not self.circular():
            self.action_button.setEnabled(False)
            self.notice.warn(NOT_CIRCULAR)
            return
        plan = self.plan()
        selected = self.enzymes()
        self.enzyme_table.show_rows(enzyme_choice_rows(selected))
        check = validate_restriction_plan(
            self.vector_sequence(),
            self.insert_sequence(),
            plan["left"],
            plan["right"],
            plan["mode"],
            True,
        )
        self.first_table.show_rows(first_verification_rows(check, selected))
        self.vector_scan.show_rows(commercial_site_scan(self.vector_sequence(), True))
        self.insert_scan.show_rows(commercial_site_scan(self.insert_sequence(), False))
        for error in check.errors:
            self.notice.fail(restriction_message(error))
        if not check.errors:
            for warning in check.warnings:
                self.notice.warn(restriction_message(warning))
        if check.valid and not check.warnings:
            self.notice.inform(FIRST_VERIFICATION_PASSED)
        self.action_button.setEnabled(bool(check.valid))

    def _check_gibson(self) -> None:
        if self.linearization_box.currentData() != GIBSON_LINEARIZATION[1]:
            self.action_button.setEnabled(True)
            return
        enzyme = str(self.linearize_enzyme_box.currentData())
        sites = restriction_sites(self.vector_sequence(), enzyme, self.circular())
        if not sites:
            self.notice.fail(
                f"No selected restriction site found in the vector for {enzyme} "
                f"({ENZYMES[enzyme]['site']}). Select another restriction site or choose PCR / "
                "sequence-defined opening."
            )
            self.action_button.setEnabled(False)
            return
        if len(sites) > 1:
            self.notice.fail(
                f"{enzyme} occurs {len(sites)} times in the vector; CloneOne requires a unique "
                "site for unambiguous restriction linearization."
            )
            self.action_button.setEnabled(False)
            return
        position = cut_positions(self.vector_sequence(), enzyme, self.circular())[0]
        self.notice.inform(
            f"Unique {enzyme} site found; vector will be modeled as opened at cut position "
            f"{position + 1}."
        )
        self.action_button.setEnabled(True)

    def _check_golden_gate(self) -> None:
        enzyme = str(self.type_iis_box.currentData())
        vector_hits = internal_sites(self.vector_sequence(), enzyme)
        insert_hits = internal_sites(self.insert_sequence(), enzyme)
        report = overhang_report(
            self.left_overhang.text().upper(), self.right_overhang.text().upper()
        )
        messages = []
        if vector_hits:
            messages.append(
                f"The vector has {len(vector_hits)} internal {enzyme} sites; select another "
                "enzyme or explicitly redesign its DNA."
            )
        if insert_hits:
            messages.append(
                f"The insert contains {len(insert_hits)} internal {enzyme} recognition site(s). "
                "Current CloneOne Golden Gate design does not automate domestication; choose "
                "another enzyme or redesign the insert."
            )
        messages.extend(report["blocking"])
        if not self.circular():
            messages.append(GOLDEN_GATE_NEEDS_CIRCULAR)
        if messages:
            self.notice.fail("\n".join(messages))
            self.action_button.setEnabled(False)
            return
        if report["advisory"]:
            # Mis-ligation risk is reported; the design stays available.
            self.notice.warn("\n".join(report["advisory"]))
        self.action_button.setEnabled(True)

    # -- running the chosen strategy ---------------------------------------

    def _build_results(self, layout) -> None:
        self.results_area = QWidget()
        self._results_layout = QVBoxLayout(self.results_area)
        self._results_layout.setContentsMargins(0, 0, 0, 0)
        self._results_layout.setSpacing(12)
        layout.addWidget(self.results_area)

    def set_output(self, screen) -> None:
        """Show each step of the run in the screen's output pane.

        The settings pane keeps what is to be run — the two sequences and
        the method — and everything the run produces goes below, each step
        its own section with its own tick, beside the primers and the AI
        review.
        """

        self._output = screen

    def forget_output_sections(self) -> None:
        """The screen emptied its output, so the step groups went with it."""

        self._hosted = []
        self._clear_downstream()

    def _clear_downstream(self) -> None:
        for title, _group in self._hosted:
            self._output.remove_result_section(title)
        self._hosted = []
        self.step_groups = []
        self.construct_group = None
        self.map_group = None
        self.map_artifacts = None
        self._map_saved = set()
        self.prepared = ""
        self.prepared_check = None
        self.fusion = FusionFrame()
        self.fusion_notices = []
        self.digest = None
        self.construct = None
        self.primer_rows = []
        while self._results_layout.count():
            item = self._results_layout.takeAt(0)
            if item.widget() is not None:
                item.widget().deleteLater()

    def _add_group(self, title: str) -> FormGroup:
        group = FormGroup(title)
        if self._output is not None:
            # The group names itself, so the section does not name it again.
            self._output.add_result_section(title, group, shown=True, heading=False)
            self._hosted.append((title, group))
        else:
            self._results_layout.addWidget(group)
        self.step_groups.append(group)
        return group

    def _fold_steps(self) -> None:
        """Once the construct exists, the steps that led to it fold away.

        What the person came for is the finished construct, so the working —
        the prepared gene, the digested sequences, the fragment chosen — is
        put out of the way rather than left in it. Nothing is lost: in the
        output pane each step is a tick away, and under the settings each
        group opens again on its own.
        """

        kept = {id(self.construct_group), id(self.map_group)}
        for title, group in self._hosted:
            if id(group) not in kept:
                self._output.set_section_shown(title, False)
        if self._output is not None:
            return
        for group in self.step_groups:
            if id(group) not in kept:
                group.set_folded(True)

    def _save_button(self, group: FormGroup, label: str, text: str, name: str, suffix: str):
        button = QPushButton(label)
        button.clicked.connect(
            lambda _checked=False: self.saveRequested.emit(
                ToolOutput(
                    data=text.encode("utf-8"),
                    file_name=safe_export_stem(name, fallback="cloneone") + suffix,
                    mime="text/plain",
                )
            )
        )
        group.add_widget(button)
        return button

    def _genbank_button(self, group: FormGroup, label: str, result, name: str):
        """Save a finished construct as GenBank, annotations and all.

        FASTA carries the bases and nothing else, so a construct saved that
        way loses the backbone's annotations and the GOI that was put into it.
        The GenBank record keeps both: the vector's own features as the
        cloning remapped them, and the gene named as the person named it.
        """

        topology = str((result.metadata or {}).get("topology") or "circular")
        goi = self.insert_name() or str((result.metadata or {}).get("goi_name") or "GOI")
        features = metadata_auto_annotations(result, goi)
        button = QPushButton(label)
        button.clicked.connect(
            lambda _checked=False: self.saveRequested.emit(
                ToolOutput(
                    data=make_genbank(result.sequence, name, topology, features).encode("utf-8"),
                    file_name=safe_export_stem(name, fallback="cloneone") + ".gb",
                    mime="text/plain",
                )
            )
        )
        group.add_widget(button)
        return button

    def _start(self) -> None:
        self._clear_downstream()
        method = self.method()
        if method == "Restriction cloning":
            self._prepare_insert()
        elif method == "Gibson Assembly":
            self._run_gibson()
        elif method == "Golden Gate":
            self._run_golden_gate()
        else:
            self._run_recombination()

    # -- restriction cloning ------------------------------------------------

    def _prepare_insert(self) -> None:
        plan = self.plan()
        insert = self.insert_sequence()
        forward, reverse = optimize_terminal_annealing_primers(insert, target_tm=60.0)
        other_forward = [] if plan["mode"] == "single" else [ENZYMES[plan["right"]]["site"]]
        other_reverse = [] if plan["mode"] == "single" else [ENZYMES[plan["left"]]["site"]]
        right_ladder = suggest_ladder(ENZYMES[plan["right"]]["site"], other_reverse, "", reverse)
        # Some sites sit inside something the vector itself encodes - the NcoI
        # site of pET-26b(+) lies downstream of its pelB leader - and a gene
        # cloned there is translated as a fusion to it. Ask the vector what
        # this pair of ends gives before building anything, so the bases that
        # keep the gene in that frame are carried by the primer rather than
        # left to be discovered in the finished construct.
        self.fusion = frame_bases_for_fusion(
            self.vector_sequence(),
            insert,
            plan["left"],
            plan["right"],
            plan["mode"],
            suggest_ladder(ENZYMES[plan["left"]]["site"], other_forward, "", forward),
            reverse_complement(right_ladder),
            True,
            self.vector.features if self.vector else None,
            hint=STOP_CODON_HINT,
        )
        # The bases go on the primer, never into the construct: what is built
        # stays the honest product of the two enzymes chosen, and the warning
        # beside it says what that costs. The ladder is checked against them
        # because the primer carries both, but it is cut away on digestion and
        # so changes nothing in the clone.
        frame_bases = self.fusion.filler
        left_ladder = suggest_ladder(
            ENZYMES[plan["left"]]["site"], other_forward, frame_bases, forward
        )
        self.prepared = prepare_insert_with_restriction_sites(
            insert,
            plan["left"],
            plan["right"],
            plan["mode"],
            left_ladder,
            reverse_complement(right_ladder),
        )
        self.prepared_check = verify_prepared_restriction_plan(
            self.vector_sequence(),
            self.prepared,
            plan["left"],
            plan["right"],
            plan["mode"],
            True,
        )
        self.primer_rows = [
            {
                "Primer": "C-For",
                "Sequence 5′→3′": build_cloning_primer(
                    forward, ENZYMES[plan["left"]]["site"], left_ladder, frame_bases
                ),
                "Restriction enzyme": plan["left"],
            },
            {
                "Primer": "C-Rev",
                "Sequence 5′→3′": build_cloning_primer(
                    reverse, ENZYMES[plan["right"]]["site"], right_ladder, ""
                ),
                "Restriction enzyme": plan["right"],
            },
        ]
        self._show_prepared(left_ladder, right_ladder, forward, reverse)

    def _assembly_fusion(self, result, position: int, remedy: str) -> None:
        """Read a designed construct for a frame its payload shares but is out of.

        The overlap and Type IIS engines put the payload where they are
        pointed, so here the frame turns on the insertion point rather than on
        a pair of cut ends. A point one base out gives the same frameshift the
        wrong cloning site does, and the construct is left uncorrected either
        way: only the remedy differs, because what the user can change differs.
        """

        if not result.success:
            self.fusion = FusionFrame()
            return
        self.fusion = fusion_frame_in_construct(
            result.sequence,
            result.features,
            self.insert_sequence(),
            site=f"Inserting at base {position + 1}",
            remedy=remedy,
            hint=STOP_CODON_HINT,
        )

    def _add_fusion_warning(self, group) -> None:
        """Say that this site fuses the gene to the vector, where it does.

        A bar of its own: the step's other notices share one label, and this is
        not a thing to be overwritten by the next message that passes.
        """

        pairs = [(self.fusion.warning, self.fusion.note)] if self.fusion.fuses else []
        pairs += [(extra.warning, extra.note) for extra in self.fusion.extras]
        for warning, text in pairs:
            bar = NoticeBar()
            group.add_widget(bar)
            bar.warn(warning)
            note = QLabel(text)
            note.setObjectName("muted")
            note.setWordWrap(True)
            group.add_widget(note)
            self.fusion_notices.append(bar)

    def _show_prepared(self, left_ladder, right_ladder, forward, reverse) -> None:
        plan = self.plan()
        group = self._add_group("3  Prepared GOI")
        note = QLabel(LADDER_NOTE)
        note.setObjectName("muted")
        note.setWordWrap(True)
        group.add_widget(note)
        self.ladder_table = ResultTable()
        group.add_widget(self.ladder_table)
        self.ladder_table.show_rows(
            ladder_rows(
                left=plan["left"],
                right=plan["right"],
                left_ladder=left_ladder,
                right_ladder=right_ladder,
                forward_annealing=forward,
                reverse_annealing=reverse,
                frame_bases=self.fusion.filler,
            )
        )
        box = SequenceBox()
        group.add_widget(box)
        box.set_sequence(self.prepared)
        self.second_table = ResultTable()
        group.add_widget(self.second_table)
        self.second_table.show_rows(
            second_verification_rows(self.prepared_check, self.enzymes(), mode=plan["mode"])
        )
        self.prepared_notice = NoticeBar()
        group.add_widget(self.prepared_notice)
        for error in self.prepared_check.errors:
            self.prepared_notice.fail(restriction_message(error))
        if not self.prepared_check.errors:
            for warning in self.prepared_check.warnings:
                self.prepared_notice.warn(restriction_message(warning))
            if self.prepared_check.valid:
                self.prepared_notice.inform(SECOND_VERIFICATION_PASSED)
        self._add_fusion_warning(group)
        self._save_button(
            group,
            "Save prepared GOI as FASTA to library",
            f">{self.insert_name()}_prepared_GOI\n{self.prepared}\n",
            f"{self.insert_name()}_prepared_GOI",
            ".fasta",
        )
        if not self.prepared_check.valid:
            return
        self.digest_button = QPushButton("Digest and ligate")
        self.digest_button.setObjectName("primary")
        self.digest_button.clicked.connect(self._digest_and_ligate)
        group.add_widget(self.digest_button)

    def _digest_and_ligate(self) -> None:
        """One step: cut both molecules, take the advised backbone and join them."""

        self._run_digest()
        if self.digest is not None and self.ligate_button.isEnabled():
            self._ligate()

    def _run_digest(self) -> None:
        plan = self.plan()
        self.digest = digest_restriction_plan(
            self.vector_sequence(),
            self.prepared,
            plan["left"],
            plan["right"],
            plan["mode"],
            True,
            self.vector.features,
        )
        group = self._add_group("4  Digested sequences")
        notice = NoticeBar()
        group.add_widget(notice)
        if not self.digest.success:
            notice.fail(self.digest.message)
            self.digest = None
            return
        notice.inform(self.digest.message)
        self.fragment_table = ResultTable()
        group.add_widget(self.fragment_table)
        self.fragment_table.show_rows(digest_fragment_rows(self.digest))
        self.fragment_box = QComboBox()
        for fragment in self.digest.vector_fragments:
            self.fragment_box.addItem(
                f"{fragment['id']} · {fragment['length']:,} bp"
                + (" · recommended" if fragment["recommended"] else ""),
                fragment["id"],
            )
        index = self.fragment_box.findData(self.digest.recommended_fragment_id)
        if index >= 0:
            self.fragment_box.setCurrentIndex(index)
        self.fragment_box.currentIndexChanged.connect(lambda _index: self._show_fragment())
        group.add_row("Vector fragment used for ligation", self.fragment_box)
        self.backbone_box = SequenceBox()
        group.add_row("Digested vector fragment", self.backbone_box)
        self.insert_box = SequenceBox()
        group.add_row("Digested GOI", self.insert_box)
        self.insert_box.set_sequence(self.digest.digested_insert)
        # Both digested sequences, as the fragment choice stands when saved.
        save = QPushButton("Save digested sequences as FASTA to library")
        save.clicked.connect(
            lambda: self.saveRequested.emit(
                ToolOutput(
                    data=self.digested_fasta().encode("utf-8"),
                    file_name=safe_export_stem(
                        f"{self.insert_name()}_digested", fallback="digested"
                    )
                    + ".fasta",
                    mime="text/plain",
                )
            )
        )
        group.add_widget(save)
        self.fragment_notice = NoticeBar()
        group.add_widget(self.fragment_notice)
        self.ligate_button = QPushButton("Ligate this fragment instead")
        self.ligate_button.clicked.connect(self._ligate)
        group.add_widget(self.ligate_button)
        self._show_fragment()

    def selected_fragment(self) -> str:
        return str(self.fragment_box.currentData())

    def digested_fasta(self) -> str:
        """The digested vector fragment now chosen, and the digested GOI."""

        name = self.insert_name() or "cloned"
        return (
            f">{name}_digested_vector_{self.selected_fragment()}\n"
            f"{self.backbone_box.text()}\n"
            f">{name}_digested_GOI\n{self.digest.digested_insert}\n"
        )

    def _show_fragment(self) -> None:
        fragment_id = self.selected_fragment()
        chosen = next(f for f in self.digest.vector_fragments if f["id"] == fragment_id)
        self.backbone_box.set_sequence(chosen["sequence"])
        ok, messages = selected_fragment_ligation_check(self.digest, fragment_id)
        self.fragment_notice.clear()
        if messages:
            self.fragment_notice.fail("\n".join(restriction_message(m) for m in messages))
        elif not ok:
            self.fragment_notice.fail(INCOMPATIBLE_FRAGMENT)
        elif chosen.get("recommendation_reason"):
            self.fragment_notice.inform(chosen["recommendation_reason"])
        self.ligate_button.setEnabled(bool(ok))

    def _ligate(self) -> None:
        result = ligate_selected_restriction_fragment(self.digest, self.selected_fragment())
        group = self._add_group("5  Cloned vector")
        notice = NoticeBar()
        group.add_widget(notice)
        if not result.success:
            notice.fail(result.message)
            return
        notice.inform(f"Ligated construct: {len(result.sequence):,} bp")
        # Said again here because this is the sequence people take away, and it
        # is the one the frame bases are missing from.
        self._add_fusion_warning(group)
        self._finish(result, group, step=6)

    # -- the final map ------------------------------------------------------

    def _build_map_step(self, step: int = 0) -> None:
        """The last thing the cloning stage draws: the construct's own map."""

        group = self._add_group(f"{step}  Final construct map" if step else "Final construct map")
        self.map_button = QPushButton("Generate final map")
        self.map_button.setObjectName("primary")
        self.map_button.clicked.connect(self._generate_map)
        group.add_widget(self.map_button)
        self.map_view = ImageView()
        self.map_view.hide()
        group.add_widget(self.map_view)
        self.map_caption = QLabel("")
        self.map_caption.setObjectName("muted")
        self.map_caption.setWordWrap(True)
        self.map_caption.hide()
        group.add_widget(self.map_caption)
        self.map_group = group

    def map_name(self) -> str:
        return f"{self.insert_name() or 'cloned'}_construct"

    def _generate_map(self) -> None:
        from visualization import final_map_artifacts

        topology = str((self.construct.metadata or {}).get("topology") or "circular")
        self.map_artifacts = final_map_artifacts(
            len(self.construct.sequence),
            self.construct.features,
            self.map_name(),
            topology=topology,
            dpi=300,
        )
        self.map_view.show_png(self.map_artifacts["preview_png"])
        self.map_view.show()
        self.map_caption.setText(
            f"{self.map_name()} · {len(self.construct.sequence):,} bp · {topology} · 300 dpi"
        )
        self.map_caption.show()
        self.map_button.setText("Regenerate final map")
        if "map" not in self._map_saved:
            self._map_saved.add("map")
            button = QPushButton("Save final map as TIFF to library")
            button.clicked.connect(
                lambda: self.saveRequested.emit(
                    ToolOutput(
                        data=self.map_artifacts["tiff"],
                        file_name=safe_export_stem(self.map_name(), fallback="construct") + ".tiff",
                        mime="image/tiff",
                    )
                )
            )
            self.map_group.add_widget(button)
        self.mapReady.emit(self.map_artifacts)

    # -- the assembly engines ----------------------------------------------

    def _run_gibson(self) -> None:
        if self.linearization_box.currentData() == GIBSON_LINEARIZATION[1]:
            enzyme = str(self.linearize_enzyme_box.currentData())
            position = cut_positions(self.vector_sequence(), enzyme, self.circular())[0]
        else:
            position = self.position_spin.value() - 1
        result, forward, reverse = gibson_design(
            self.vector_sequence(),
            self.insert_sequence(),
            int(position),
            self.overlap_spin.value(),
            self.vector.features,
            circular=self.circular(),
            strand=self.insert_strand(),
        )
        self.primer_rows = [
            {
                "Primer ID": "C-For",
                "Direction": "Forward",
                "Sequence 5′→3′": forward,
                "Notes": "5′ vector overlap + insert annealing region",
            },
            {
                "Primer ID": "C-Rev",
                "Direction": "Reverse",
                "Sequence 5′→3′": reverse,
                "Notes": "5′ vector overlap + insert annealing region",
            },
        ]
        group = self._add_group("3  Gibson assembly model")
        self._assembly_fusion(result, int(position), "position")
        self._add_fusion_warning(group)
        self._finish(result, group, step=4)

    def _run_golden_gate(self) -> None:
        enzyme = str(self.type_iis_box.currentData())
        result = golden_gate_design(
            self.vector_sequence(),
            self.insert_sequence(),
            self.position_spin.value() - 1,
            self.left_overhang.text().upper(),
            self.right_overhang.text().upper(),
            self.vector.features,
            enzyme=enzyme,
            strand=self.insert_strand(),
        )
        metadata = result.metadata or {}
        self.primer_rows = [
            {
                "Primer": f"{label} {direction}",
                "Sequence 5′→3′": (metadata.get(key) or {}).get(direction + "_primer", ""),
            }
            for key, label in (("payload_preparation", "Insert"), ("vector_preparation", "Vector"))
            for direction in ("forward", "reverse")
        ]
        group = self._add_group("3  Golden Gate construct model")
        self._assembly_fusion(result, self.position_spin.value() - 1, "overhang")
        self._add_fusion_warning(group)
        self._finish(result, group, step=4)

    def _run_recombination(self) -> None:
        payload = self.insert_sequence() if self.payload_check.isChecked() else ""
        design = design_recombination_construct(
            self.left_arm.sequence(),
            self.right_arm.sequence(),
            payload,
            "",
            "Selection marker",
            self.soe_spin.value(),
        )
        group = self._add_group("3  Joined targeting construct")
        notice = NoticeBar()
        group.add_widget(notice)
        if not design.success:
            notice.fail(design.message)
            return
        notice.inform(f"Joined targeting construct created: {len(design.construct):,} bp")
        table = ResultTable()
        group.add_widget(table)
        table.show_rows(recombination_fragment_rows(design))
        box = SequenceBox()
        group.add_widget(box)
        box.set_sequence(design.construct)
        self.recombination_design = design
        self.primer_rows = list(design.primers)
        primers = ResultTable()
        group.add_widget(primers)
        primers.show_rows(self.primer_rows)
        for note in design.notes:
            caption = QLabel(note)
            caption.setObjectName("muted")
            caption.setWordWrap(True)
            group.add_widget(caption)
        name = self.insert_name() or "targeting"
        self._save_button(
            group,
            "Save joined targeting construct as FASTA to library",
            f">{name}_targeting_construct\n{design.construct}\n",
            f"{name}_recombination_construct",
            ".fasta",
        )

    # -- the finished construct --------------------------------------------

    def _finish(self, result, group: FormGroup, *, step: int = 0) -> None:
        if not result.success:
            notice = NoticeBar()
            group.add_widget(notice)
            notice.fail(result.message)
            return
        self.construct = result
        box = SequenceBox()
        group.add_widget(box)
        box.set_sequence(result.sequence)
        # The cloning primers are not repeated here: they are the Suggested
        # Cloning Primers section, which is where they can be worked on.
        name = self.insert_name() or "cloned"
        self._save_button(
            group,
            "Save cloned vector as FASTA to library",
            f">{name}_cloned_vector\n{result.sequence}\n",
            f"{name}_cloned_vector",
            ".fasta",
        )
        self._genbank_button(
            group,
            "Save annotated cloned vector as GenBank to library",
            result,
            f"{name}_cloned_vector",
        )
        caption = QLabel(ANNOTATE_NEXT)
        caption.setObjectName("muted")
        caption.setWordWrap(True)
        group.add_widget(caption)
        self.construct_group = group
        self._build_map_step(step)
        self._fold_steps()
        # Last, so that the sections a screen adds from the construct — the
        # primers, the AI review — come after the construct and its map.
        self.constructReady.emit(result)


class SequenceEntry(QWidget):
    """A labelled DNA box for a homology arm."""

    def __init__(self, label: str, parent: QWidget | None = None):
        super().__init__(parent)
        from PySide6.QtWidgets import QTextEdit

        self.caption = QLabel(label)
        self.caption.setStyleSheet(SECTION_HEADING_STYLE)
        self.box = QTextEdit()
        self.box.setAcceptRichText(False)
        self.box.setFixedHeight(SEQUENCE_INPUT_HEIGHT)
        self.box.setPlaceholderText(f"Paste the {label.lower()} DNA…")
        self.length_label = QLabel("")
        self.length_label.setObjectName("muted")
        self.box.textChanged.connect(self._show_length)
        layout = QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.setSpacing(2)
        layout.addWidget(self.caption)
        layout.addWidget(self.box)
        layout.addWidget(self.length_label)

    def sequence(self) -> str:
        return "".join(self.box.toPlainText().split()).upper()

    def _show_length(self) -> None:
        sequence = self.sequence()
        self.length_label.setText(f"{len(sequence):,} bp" if sequence else "")
