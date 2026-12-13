"""The cloning stage of RNA Expression Cloning, natively.

The RNA cassette is joined to a vector the person supplies, by the same four
engines the web page drives: restriction cloning, Gibson, Golden Gate and
homology assembly. Nothing here calculates: every check, digest, primer and
ligation comes from ``cloning_tools``, ``cloning_workflow_tools`` and
``cloneone.services``.
"""

from __future__ import annotations

from copy import deepcopy

from PySide6.QtCore import Signal
from PySide6.QtWidgets import (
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
    FormGroup,
    HelpNote,
    ImageView,
    NoticeBar,
    ResultTable,
    SequenceBox,
    SvgFigure,
)
from cloneone.services.cloning_tables import (
    INSERT_ORIENTATION_LABELS,
    INSERT_ORIENTATION_NOTE,
)
from cloneone.services.construct_validation import finalize_construct
from cloneone.services.export_branding import safe_export_stem
from cloneone.services.project_results import fasta_record_text
from cloneone.services.rna_expression import (
    RNA_CLONING_METHODS,
    RNA_DIGEST_MODES,
    VECTOR_EVIDENCE_NOTE,
    name_rna_construct_features,
    restriction_message,
    restriction_plan_rows,
    rna_construct_metadata,
    rna_primer_rows,
    vector_architecture_rows,
    vector_fragment_rows,
)
from cloning_tools import gibson_design, golden_gate_design, homology_design
from cloning_workflow_tools import (
    FusionFrame,
    digest_restriction_plan,
    frame_bases_for_fusion,
    fusion_frame_in_construct,
    ligate_selected_restriction_fragment,
    prepare_insert_with_restriction_sites,
    restriction_digest_svg,
    selected_fragment_ligation_check,
    validate_restriction_plan,
    verify_prepared_restriction_plan,
)
from enzyme_data import ENZYMES, TYPE_IIS, conventional_site_addition_names
from primer_tools import build_cloning_primer, optimize_terminal_annealing_primers, suggest_ladder
from sequence_utils import make_genbank, reverse_complement

NO_VECTOR = "Choose the expression vector this RNA cassette goes into."
NOT_CIRCULAR_RESTRICTION = (
    "The restriction-ligation engine requires a circular vector. Choose a circular vector record."
)
NOT_CIRCULAR_GOLDEN_GATE = "Golden Gate inverse-PCR preparation requires a circular vector."
SHORT_INSERT = (
    "Terminal PCR primer design requires at least 18 nt; supply a longer precursor or "
    "processing context."
)
OVERHANG_NOTE = (
    "PCR preparation adds the displayed overhang bases outside the unchanged RNA cassette; "
    "internal sites must be absent."
)
HOMOLOGY_NOTE = (
    "This is plasmid overlap assembly. A genomic recombination design requires an explicit "
    "target locus and replacement interval."
)
DIGEST_NOTE = (
    "Type IIS top-strand fragments calculated from the prepared products and cleavage geometry."
)
LIGATION_NOTE = "This intermediate product precedes manual validation."
ROUGH_MAP_CAPTION = "Rough ligation product; not the final edited map"


class RnaCloningPanel(QWidget):
    """Vector, method, preparation, digest and ligation for one RNA cassette."""

    constructReady = Signal(object)
    saveRequested = Signal(object)

    def __init__(self, store, parent: QWidget | None = None):
        super().__init__(parent)
        self.store = store
        self.cassette: SequenceDocument | None = None
        self.plan = None
        self.vector: SequenceDocument | None = None
        self.vector_item_id: str | None = None
        self.prepared: str = ""
        self.prepared_check = None
        self.fusion = FusionFrame()
        self.fusion_notices: list = []
        self.digest = None
        self.candidate = None
        self.construct = None
        self.primer_rows: list[dict] = []
        # The workflow's step groups, folded away once the construct exists.
        self.step_groups: list[FormGroup] = []
        self.construct_group: FormGroup | None = None
        # Where a step's result is shown. A screen that offers an output
        # pane takes them; without one they stay under the settings.
        self._output = None
        self._hosted: list[tuple[str, FormGroup]] = []

        layout = QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.setSpacing(12)
        self._build_vector_group(layout)
        self._build_method_group(layout)
        self._build_results(layout)
        self._follow_method()

    # -- the vector --------------------------------------------------------

    def _build_vector_group(self, layout) -> None:
        """The two molecules, each loaded in its own tab."""

        group = FormGroup("1  Plasmid / vector and RNA cassette")
        layout.addWidget(group)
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
        self.choose_vector_button.clicked.connect(self._choose_vector)
        line.addWidget(self.vector_label, 1)
        line.addWidget(self.choose_vector_button)
        vector_layout.addWidget(row)
        self.architecture_table = ResultTable(
            empty_text="No promoter or terminator annotation was imported with this vector."
        )
        self.architecture_table.fit_to_rows(6)
        vector_layout.addWidget(self.architecture_table)
        # What the imported annotation does and does not establish waits
        # behind a "?" at the left, under the architecture it describes.
        evidence_row = QWidget()
        evidence_line = QHBoxLayout(evidence_row)
        evidence_line.setContentsMargins(0, 0, 0, 0)
        evidence_line.setSpacing(6)
        self.vector_evidence_note = HelpNote(VECTOR_EVIDENCE_NOTE, title="Vector evidence")
        caption = QLabel("What this vector's annotation establishes")
        caption.setObjectName("muted")
        evidence_line.addWidget(self.vector_evidence_note)
        evidence_line.addWidget(caption)
        evidence_line.addStretch(1)
        vector_layout.addWidget(evidence_row)
        vector_layout.addStretch(1)
        self.input_tabs.addTab(vector_tab, "Plasmid/Vector")

        cassette_tab = QWidget()
        cassette_layout = QVBoxLayout(cassette_tab)
        cassette_layout.setContentsMargins(10, 10, 10, 10)
        cassette_layout.setSpacing(8)
        cassette_row = QWidget()
        cassette_line = QHBoxLayout(cassette_row)
        cassette_line.setContentsMargins(0, 0, 0, 0)
        self.cassette_label = QLabel("No RNA cassette loaded.")
        self.cassette_label.setWordWrap(True)
        self.choose_cassette_button = QPushButton("Load RNA cassette")
        self.choose_cassette_button.clicked.connect(self._choose_cassette)
        cassette_line.addWidget(self.cassette_label, 1)
        cassette_line.addWidget(self.choose_cassette_button)
        cassette_layout.addWidget(cassette_row)
        cassette_note = QLabel(
            "The cassette is what RNA Gene Optimization prepared: the RNA gene with the "
            "components chosen for it. Its annotations are what the finished construct is "
            "validated against, so load the GenBank it saved rather than a plain FASTA where "
            "there is one."
        )
        cassette_note.setObjectName("muted")
        cassette_note.setWordWrap(True)
        cassette_layout.addWidget(cassette_note)
        cassette_layout.addStretch(1)
        self.input_tabs.addTab(cassette_tab, "RNA cassette")

    def _choose_vector(self) -> None:
        self._choose("vector")

    def _choose_cassette(self) -> None:
        self._choose("cassette")

    def _choose(self, which: str) -> None:
        from cloneone.desktop.tools.item_picker import ItemPickerDialog

        dialog = ItemPickerDialog(
            self.store,
            title=(
                "Choose an RNA expression vector"
                if which == "vector"
                else "Choose a prepared RNA cassette"
            ),
            parent=self.window(),
        )
        self._vector_dialog = dialog

        def chosen(_result) -> None:
            if not dialog.chosen_id:
                return
            record = self.store.index.get(dialog.chosen_id)
            if record is None:
                return
            content = read_item(self.store.root / record.rel_path)
            if content.error or not content.documents:
                self.notice.fail(content.error or "CloneOne found no sequence in that file.")
                return
            document = content.documents[0]
            if which == "vector":
                if document.molecule_type is not MoleculeType.DNA:
                    self.notice.fail("An RNA expression vector must be a DNA record.")
                    return
                self.set_vector(document, record.item_id, record.name)
                return
            self.set_cassette(
                SequenceDocument(
                    name=record.name,
                    sequence=document.sequence.replace("U", "T").replace("u", "t"),
                    molecule_type=MoleculeType.DNA,
                    topology="linear",
                    features=list(document.features),
                ),
                None,
            )

        dialog.finished.connect(chosen)
        dialog.open()

    def set_vector(self, document: SequenceDocument, item_id: str, name: str) -> None:
        self.vector = document
        self.vector_item_id = item_id
        self.vector_label.setText(
            f"{name} · {document.length:,} bp · {document.topology} · "
            f"{len(document.features)} imported annotations"
        )
        requirements = self.plan.results.get("vector_requirements", []) if self.plan else []
        self.architecture_table.show_rows(vector_architecture_rows(document, requirements))
        self._clear_downstream()
        self._follow_method()

    # -- the method --------------------------------------------------------

    def _build_method_group(self, layout) -> None:
        group = FormGroup("2  Cloning strategy")
        self.method_group = group
        layout.addWidget(group)
        self.method_box = QComboBox()
        for method in RNA_CLONING_METHODS:
            self.method_box.addItem(method, method)
        self.method_box.currentIndexChanged.connect(lambda _index: self._follow_method())
        group.add_row("Cloning method", self.method_box)

        self.digest_mode_box = QComboBox()
        for mode in RNA_DIGEST_MODES:
            self.digest_mode_box.addItem(mode, mode)
        self.digest_mode_box.currentIndexChanged.connect(lambda _index: self._follow_method())
        self.digest_mode_row = group.add_row("Restriction-cloning mode", self.digest_mode_box)
        self.digest_mode_label = group.label_for(self.digest_mode_box)

        names = tuple(conventional_site_addition_names())
        self.left_box = QComboBox()
        self.right_box = QComboBox()
        for box, default in ((self.left_box, "NcoI"), (self.right_box, "XhoI")):
            for name in names:
                box.addItem(name, name)
            box.setCurrentIndex(names.index(default))
            box.currentIndexChanged.connect(lambda _index: self._follow_method())
        self.left_row = group.add_row("5′ restriction enzyme", self.left_box)
        self.left_label = group.label_for(self.left_box)
        self.right_row = group.add_row("3′ restriction enzyme", self.right_box)
        self.right_label = group.label_for(self.right_box)

        self.position_spin = QSpinBox()
        self.position_spin.setRange(0, 1)
        self.position_row = group.add_row("Vector insertion position (0-based)", self.position_spin)
        self.position_label = group.label_for(self.position_spin)
        self.overlap_spin = QSpinBox()
        self.overlap_spin.setRange(15, 60)
        self.overlap_spin.setValue(25)
        self.overlap_row = group.add_row("Overlap length", self.overlap_spin)
        self.overlap_label = group.label_for(self.overlap_spin)
        self.arm_spin = QSpinBox()
        self.arm_spin.setRange(20, 80)
        self.arm_spin.setValue(40)
        self.arm_row = group.add_row("Homology-arm length", self.arm_spin)
        self.arm_label = group.label_for(self.arm_spin)
        self.orientation_box = QComboBox()
        for index, label in enumerate(INSERT_ORIENTATION_LABELS):
            self.orientation_box.addItem(label, 1 if index == 0 else -1)
        self.orientation_box.currentIndexChanged.connect(lambda _index: self._follow_method())
        self.orientation_row = group.add_row(
            "Cassette orientation in the vector", self.orientation_box
        )
        self.orientation_label = group.label_for(self.orientation_box)
        self.enzyme_box = QComboBox()
        for enzyme in TYPE_IIS:
            self.enzyme_box.addItem(enzyme, enzyme)
        self.enzyme_row = group.add_row("Type IIS enzyme", self.enzyme_box)
        self.enzyme_label = group.label_for(self.enzyme_box)
        self.left_overhang = QLineEdit("AATG")
        self.left_overhang.setMaxLength(4)
        self.left_overhang.textChanged.connect(lambda _text: self._follow_method())
        self.left_overhang_row = group.add_row("5′ overhang", self.left_overhang)
        self.left_overhang_label = group.label_for(self.left_overhang)
        self.right_overhang = QLineEdit("GCTT")
        self.right_overhang.setMaxLength(4)
        self.right_overhang.textChanged.connect(lambda _text: self._follow_method())
        self.right_overhang_row = group.add_row("3′ overhang", self.right_overhang)
        self.right_overhang_label = group.label_for(self.right_overhang)

        self.method_note = QLabel("")
        self.method_note.setObjectName("muted")
        self.method_note.setWordWrap(True)
        group.add_widget(self.method_note)
        self.plan_table = ResultTable(empty_text="Choose the restriction sites to use.")
        self.plan_table.fit_to_rows(8)
        group.add_widget(self.plan_table)
        self.notice = NoticeBar()
        group.add_widget(self.notice)
        self.action_button = QPushButton("Prepare")
        self.action_button.setObjectName("primary")
        self.action_button.clicked.connect(self._prepare)
        group.add_widget(self.action_button)

    def method(self) -> str:
        return str(self.method_box.currentData())

    def insert_strand(self) -> int:
        """Which strand of the vector the assembly engines write the cassette on.

        Restriction cloning does not read this: there the cut ends fix the
        orientation, and the ligation engine reports which strand they put the
        cassette on rather than being told.
        """

        return -1 if int(self.orientation_box.currentData() or 1) == -1 else 1

    def digest_mode(self) -> str:
        return (
            "double" if str(self.digest_mode_box.currentData()).startswith("Double") else "single"
        )

    def enzymes(self) -> list[str]:
        left = str(self.left_box.currentData())
        right = left if self.digest_mode() == "single" else str(self.right_box.currentData())
        return list(dict.fromkeys([left, right]))

    def restriction_plan(self) -> dict:
        left = str(self.left_box.currentData())
        right = left if self.digest_mode() == "single" else str(self.right_box.currentData())
        return {"mode": self.digest_mode(), "left": left, "right": right}

    def set_cassette(self, cassette: SequenceDocument, plan) -> None:
        self.cassette = cassette
        self.plan = plan
        self.cassette_label.setText(
            f"{cassette.name} · {cassette.length:,} bp · "
            f"{len(cassette.features)} imported annotations"
        )
        if self.vector is not None:
            self.set_vector(self.vector, self.vector_item_id or "", self.vector.name)
        self._clear_downstream()
        self._follow_method()

    def _follow_method(self) -> None:
        """Show the settings this method uses, and check what can be checked now."""

        method = self.method()
        restriction = method == "Restriction cloning"
        double = restriction and self.digest_mode() == "double"
        gibson = method == "Gibson Assembly"
        golden = method == "Golden Gate"
        homology = method == "Homology / recombination"
        for widget in (self.digest_mode_row, self.digest_mode_label):
            widget.setVisible(restriction)
        for widget in (self.left_row, self.left_label):
            widget.setVisible(restriction)
        self.left_label.setText(
            "5′ restriction enzyme" if double else "Restriction enzyme at both cassette ends"
        )
        for widget in (self.right_row, self.right_label):
            widget.setVisible(double)
        for widget in (self.position_row, self.position_label):
            widget.setVisible(not restriction)
        for widget in (self.overlap_row, self.overlap_label):
            widget.setVisible(gibson)
        for widget in (self.arm_row, self.arm_label):
            widget.setVisible(homology)
        for widget in (self.orientation_row, self.orientation_label):
            widget.setVisible(not restriction)
        for widget in (
            self.enzyme_row,
            self.enzyme_label,
            self.left_overhang_row,
            self.left_overhang_label,
            self.right_overhang_row,
            self.right_overhang_label,
        ):
            widget.setVisible(golden)
        note = OVERHANG_NOTE if golden else HOMOLOGY_NOTE if homology else ""
        if not restriction and self.insert_strand() == -1:
            note = f"{note} {INSERT_ORIENTATION_NOTE}".strip()
        self.method_note.setText(note)
        self.method_note.setVisible(bool(self.method_note.text()))
        self.action_button.setText(
            {
                "Restriction cloning": "Prepare RNA cassette with selected sites",
                "Gibson Assembly": "Prepare Gibson assembly",
                "Golden Gate": "Prepare Golden Gate construct",
                "Homology / recombination": "Prepare homology/recombination construct",
            }[method]
        )
        self.plan_table.setVisible(restriction)
        self._check()

    def _vector_sequence(self) -> str:
        return (self.vector.sequence if self.vector else "").replace("U", "T")

    def _insert_sequence(self) -> str:
        return (self.cassette.sequence if self.cassette else "").replace("U", "T")

    def _check(self) -> None:
        """Say whether this strategy can run, in the engine's own words."""

        self.notice.clear()
        if self.vector is None or self.cassette is None:
            self.action_button.setEnabled(False)
            self.notice.inform(NO_VECTOR)
            return
        vector_sequence = self._vector_sequence()
        self.position_spin.setRange(0, max(0, len(vector_sequence)))
        if self.position_spin.value() == 0:
            self.position_spin.setValue(min(len(vector_sequence), len(vector_sequence) // 2))
        circular = self.vector.topology == "circular"
        method = self.method()
        if method == "Golden Gate" and not circular:
            self.action_button.setEnabled(False)
            self.notice.warn(NOT_CIRCULAR_GOLDEN_GATE)
            return
        if method != "Restriction cloning":
            enabled = True
            if method == "Golden Gate":
                enabled = (
                    len(self.left_overhang.text()) == 4 and len(self.right_overhang.text()) == 4
                )
            self.action_button.setEnabled(enabled)
            return
        if not circular:
            self.action_button.setEnabled(False)
            self.notice.warn(NOT_CIRCULAR_RESTRICTION)
            self.plan_table.show_rows([])
            return
        plan = self.restriction_plan()
        check = validate_restriction_plan(
            vector_sequence,
            self._insert_sequence(),
            plan["left"],
            plan["right"],
            plan["mode"],
            circular,
        )
        self.plan_table.show_rows(
            restriction_plan_rows(
                vector_sequence,
                self.enzymes(),
                check,
                mode=plan["mode"],
                circular=circular,
            )
        )
        for error in check.errors:
            self.notice.fail(restriction_message(error))
        for warning in check.warnings:
            if not check.errors:
                self.notice.warn(restriction_message(warning))
        if check.valid and len(self._insert_sequence()) < 18:
            self.notice.inform(SHORT_INSERT)
            self.action_button.setEnabled(False)
            return
        self.action_button.setEnabled(bool(check.valid))

    # -- preparing ---------------------------------------------------------

    def _build_results(self, layout) -> None:
        self.results_area = QWidget()
        self._results_layout = QVBoxLayout(self.results_area)
        self._results_layout.setContentsMargins(0, 0, 0, 0)
        self._results_layout.setSpacing(12)
        layout.addWidget(self.results_area)

    def set_output(self, screen) -> None:
        """Show each step of the run in the screen's output pane.

        The settings pane keeps what is to be run — the cassette, the vector
        and the method — and everything the run produces goes below, each
        step its own section with its own tick.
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
        self.prepared = ""
        self.prepared_check = None
        self.fusion = FusionFrame()
        self.fusion_notices = []
        self.digest = None
        self.candidate = None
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
        """The steps that led to the construct are put out of the way.

        In the output pane each one is a tick away; under the settings each
        group folds behind its own title. Nothing is lost either way.
        """

        for title, group in self._hosted:
            if group is not self.construct_group:
                self._output.set_section_shown(title, False)
        if self._output is not None:
            return
        for group in self.step_groups:
            if group is not self.construct_group:
                group.set_folded(True)

    def _save_row(self, group: FormGroup, label: str, sequence: str, name: str) -> QPushButton:
        button = QPushButton(label)
        button.clicked.connect(
            lambda _checked=False: self.saveRequested.emit(
                ToolOutput(
                    data=fasta_record_text(
                        sequence, record_name=name, molecule_type=MoleculeType.DNA
                    ).encode("utf-8"),
                    file_name=safe_export_stem(name, fallback="rna_construct") + ".fasta",
                    mime="text/plain",
                )
            )
        )
        group.add_widget(button)
        return button

    def _genbank_row(self, group: FormGroup, label: str, result, name: str) -> QPushButton:
        """The finished RNA construct as GenBank, with its annotations kept.

        ``finalize_construct`` has already mapped the cassette's features onto
        the construct, and FASTA would throw every one of them away.
        """

        topology = str((result.metadata or {}).get("topology") or "circular")
        features = [dict(feature) for feature in (result.features or [])]
        button = QPushButton(label)
        button.clicked.connect(
            lambda _checked=False: self.saveRequested.emit(
                ToolOutput(
                    data=make_genbank(result.sequence, name, topology, features).encode("utf-8"),
                    file_name=safe_export_stem(name, fallback="rna_construct") + ".gb",
                    mime="text/plain",
                )
            )
        )
        group.add_widget(button)
        return button

    def _prepare(self) -> None:
        self._clear_downstream()
        if self.method() == "Restriction cloning":
            self._prepare_restriction()
            return
        self._prepare_assembly()

    def _prepare_restriction(self) -> None:
        plan = self.restriction_plan()
        insert = self._insert_sequence()
        vector_sequence = self._vector_sequence()
        circular = self.vector.topology == "circular"
        forward, reverse = optimize_terminal_annealing_primers(insert, target_tm=60.0)
        other_forward = [] if plan["mode"] == "single" else [ENZYMES[plan["right"]]["site"]]
        right_ladder = suggest_ladder(
            ENZYMES[plan["right"]]["site"],
            [] if plan["mode"] == "single" else [ENZYMES[plan["left"]]["site"]],
            "",
            reverse,
        )
        # Ask the vector whether these ends fuse the cassette to something it
        # already encodes. Nothing is added to the construct - the bases ride
        # on the forward primer and the warning rides with the results.
        self.fusion = frame_bases_for_fusion(
            vector_sequence,
            insert,
            plan["left"],
            plan["right"],
            plan["mode"],
            suggest_ladder(ENZYMES[plan["left"]]["site"], other_forward, "", forward),
            reverse_complement(right_ladder),
            circular,
            self.vector.features if self.vector else None,
            "cassette",
        )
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
            vector_sequence, self.prepared, plan["left"], plan["right"], plan["mode"], circular
        )
        self.primer_rows = [
            {
                "Primer": "RNA-For",
                "Sequence 5′→3′": build_cloning_primer(
                    forward, ENZYMES[plan["left"]]["site"], left_ladder, frame_bases
                ),
                "Restriction enzyme": plan["left"],
            },
            {
                "Primer": "RNA-Rev",
                "Sequence 5′→3′": build_cloning_primer(
                    reverse, ENZYMES[plan["right"]]["site"], right_ladder, ""
                ),
                "Restriction enzyme": plan["right"],
            },
        ]
        self._show_prepared()

    def _assembly_fusion(self, result, position: int, remedy: str) -> None:
        """Read a designed construct for a frame its payload shares but is out of."""

        if not result.success:
            self.fusion = FusionFrame()
            return
        self.fusion = fusion_frame_in_construct(
            result.sequence,
            result.features,
            self._insert_sequence(),
            site=f"Inserting at base {position + 1}",
            subject="cassette",
            remedy=remedy,
        )

    def _add_fusion_warning(self, group) -> None:
        """Say that this site fuses the cassette to the vector, where it does.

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

    def _show_prepared(self) -> None:
        plan = self.restriction_plan()
        group = self._add_group("3  Prepared RNA cassette")
        caption = QLabel(
            f"{self.cassette.name} · {len(self.prepared):,} bp · {plan['mode']} restriction · "
            + ", ".join(self.enzymes())
        )
        caption.setObjectName("muted")
        group.add_widget(caption)
        box = SequenceBox()
        group.add_widget(box)
        box.set_sequence(self.prepared)
        self.prepared_notice = NoticeBar()
        group.add_widget(self.prepared_notice)
        for error in self.prepared_check.errors:
            self.prepared_notice.fail(restriction_message(error))
        for warning in self.prepared_check.warnings:
            if not self.prepared_check.errors:
                self.prepared_notice.warn(restriction_message(warning))
        self._add_fusion_warning(group)
        counts = QLabel(
            "Prepared recognition-site counts: "
            + ", ".join(
                f"{enzyme}: {self.prepared_check.prepared_counts.get(enzyme, 0)}"
                for enzyme in self.enzymes()
            )
        )
        counts.setObjectName("muted")
        counts.setWordWrap(True)
        group.add_widget(counts)
        self.prepared_table = ResultTable(empty_text="No primer was needed.")
        group.add_widget(self.prepared_table)
        self.prepared_table.show_rows(self.primer_rows)
        self._save_row(
            group,
            "Save prepared RNA cassette as FASTA to library",
            self.prepared,
            self.cassette.name + "_prepared",
        )
        if not self.prepared_check.valid:
            return
        self.digest_button = QPushButton("Digest vector and prepared RNA cassette")
        self.digest_button.setObjectName("primary")
        self.digest_button.clicked.connect(self._run_digest)
        group.add_widget(self.digest_button)

    def _run_digest(self) -> None:
        plan = self.restriction_plan()
        self.digest = digest_restriction_plan(
            self._vector_sequence(),
            self.prepared,
            plan["left"],
            plan["right"],
            plan["mode"],
            self.vector.topology == "circular",
            self.vector.features,
        )
        group = self._add_group("4  Digest")
        if not self.digest.success:
            notice = NoticeBar()
            group.add_widget(notice)
            notice.fail(self.digest.message)
            self.digest = None
            return
        self.fragment_box = QComboBox()
        for fragment in self.digest.vector_fragments:
            self.fragment_box.addItem(str(fragment["id"]), fragment["id"])
        recommended = self.digest.recommended_fragment_id
        index = self.fragment_box.findData(recommended)
        if index >= 0:
            self.fragment_box.setCurrentIndex(index)
        self.fragment_box.currentIndexChanged.connect(lambda _index: self._show_fragment())
        group.add_row("Vector fragment used for ligation", self.fragment_box)
        self.fragment_table = ResultTable()
        group.add_widget(self.fragment_table)
        self.fragment_table.show_rows(vector_fragment_rows(self.digest))
        self.digest_figure = SvgFigure()
        group.add_widget(self.digest_figure)
        self.digest_notice = NoticeBar()
        group.add_widget(self.digest_notice)
        self.ligate_button = QPushButton("Ligate and create final RNA construct")
        self.ligate_button.setObjectName("primary")
        self.ligate_button.clicked.connect(self._ligate)
        group.add_widget(self.ligate_button)
        self.digest_group = group
        self._show_fragment()

    def selected_fragment(self) -> str:
        return str(self.fragment_box.currentData())

    def _show_fragment(self) -> None:
        fragment_id = self.selected_fragment()
        self.digest_figure.show_svg(restriction_digest_svg(self.digest, fragment_id, "digest"))
        ok, messages = selected_fragment_ligation_check(self.digest, fragment_id)
        self.digest_notice.clear()
        for message in messages:
            self.digest_notice.fail(restriction_message(message))
        self.ligate_button.setEnabled(bool(ok))

    def _ligate(self) -> None:
        self._finish(ligate_selected_restriction_fragment(self.digest, self.selected_fragment()))

    # -- the assembly engines ---------------------------------------------

    def _prepare_assembly(self) -> None:
        method = self.method()
        vector_sequence = self._vector_sequence()
        insert = self._insert_sequence()
        position = self.position_spin.value()
        circular = self.vector.topology == "circular"
        self.primer_rows = []
        if method == "Gibson Assembly":
            result, forward, reverse = gibson_design(
                vector_sequence,
                insert,
                position,
                self.overlap_spin.value(),
                self.vector.features,
                circular=circular,
                strand=self.insert_strand(),
            )
            self.primer_rows = self._cassette_primers(forward, reverse)
        elif method == "Golden Gate":
            enzyme = str(self.enzyme_box.currentData())
            result = golden_gate_design(
                vector_sequence,
                insert,
                position,
                self.left_overhang.text().upper(),
                self.right_overhang.text().upper(),
                self.vector.features,
                enzyme=enzyme,
                strand=self.insert_strand(),
            )
            result.metadata = dict(result.metadata or {}, enzyme=enzyme)
        else:
            result, forward, reverse = homology_design(
                vector_sequence,
                insert,
                position,
                self.arm_spin.value(),
                self.vector.features,
                circular=circular,
                strand=self.insert_strand(),
            )
            self.primer_rows = self._cassette_primers(forward, reverse)
        self.candidate = result
        # The insertion point decides the frame here, as the cut ends do in
        # restriction cloning. Golden Gate can carry the correction on its
        # fusion overhang; the overlap engines carry it on the primer tail.
        remedy = "overhang" if method == "Golden Gate" else "position"
        self._assembly_fusion(result, position, remedy)
        self._show_candidate()

    @staticmethod
    def _cassette_primers(forward: str, reverse: str) -> list[dict]:
        return [
            {"Primer": "RNA cassette forward", "Sequence 5′→3′": forward},
            {"Primer": "RNA cassette reverse", "Sequence 5′→3′": reverse},
        ]

    def _show_candidate(self) -> None:
        group = self._add_group("3  Prepared RNA cassette")
        notice = NoticeBar()
        group.add_widget(notice)
        if not self.candidate.success:
            notice.fail(self.candidate.message)
            self.candidate = None
            return
        metadata = self.candidate.metadata or {}
        payload = metadata.get("payload_preparation", {})
        prepared = payload.get("pcr_product") or metadata.get("insert_fragment")
        if prepared:
            caption = QLabel(f"{self.cassette.name} · {self.method()} · {len(prepared):,} bp")
            caption.setObjectName("muted")
            group.add_widget(caption)
            box = SequenceBox()
            group.add_widget(box)
            box.set_sequence(prepared)
            self._save_row(
                group,
                "Save prepared RNA cassette as FASTA to library",
                prepared,
                self.cassette.name + "_prepared",
            )
        if self.primer_rows:
            table = ResultTable()
            group.add_widget(table)
            table.show_rows(self.primer_rows)
        self._add_fusion_warning(group)
        if payload.get("top_strand_fragment"):
            digest_group = self._add_group("4  Digest")
            caption = QLabel(DIGEST_NOTE)
            caption.setObjectName("muted")
            caption.setWordWrap(True)
            digest_group.add_widget(caption)
            self._save_row(
                digest_group,
                "Save digested RNA cassette as FASTA to library",
                payload["top_strand_fragment"],
                self.cassette.name + "_digested",
            )
            backbone = (metadata.get("vector_preparation") or {}).get("top_strand_fragment")
            if backbone:
                self._save_row(
                    digest_group,
                    "Save digested vector fragment as FASTA to library",
                    backbone,
                    self.vector.name + "_digested",
                )
        ligate_group = self._add_group("5  Ligation and clone")
        self.assemble_button = QPushButton("Assemble and validate the final RNA construct")
        self.assemble_button.setObjectName("primary")
        self.assemble_button.clicked.connect(lambda: self._finish(self.candidate))
        ligate_group.add_widget(self.assemble_button)
        self.assemble_notice = NoticeBar()
        ligate_group.add_widget(self.assemble_notice)

    # -- the finished construct -------------------------------------------

    def _finish(self, result) -> None:
        """Close the construct, record its provenance and show it."""

        topology = (result.metadata or {}).get("topology", "circular")
        result = finalize_construct(result, self.cassette, circular=topology == "circular")
        group = self._add_group("6  Final RNA construct")
        self.construct_group = group
        notice = NoticeBar()
        group.add_widget(notice)
        if not result.success:
            notice.fail(result.message)
            return
        rows = rna_primer_rows(result.metadata or {}, deepcopy(self.primer_rows))
        self.primer_rows = rows
        result.metadata = rna_construct_metadata(
            result,
            self.cassette,
            vector=self.vector,
            plan=self.plan,
            primer_rows=rows,
            restriction_plan=(
                self.restriction_plan() if self.method() == "Restriction cloning" else {}
            ),
        )
        name_rna_construct_features(result, self.cassette)
        self.construct = result
        # Said again here because this is the sequence people take away, and it
        # is the one the frame bases are missing from.
        self._add_fusion_warning(group)

        caption = QLabel(f"Ligated sequence · {len(result.sequence):,} bp. {LIGATION_NOTE}")
        caption.setObjectName("muted")
        caption.setWordWrap(True)
        group.add_widget(caption)
        box = SequenceBox()
        group.add_widget(box)
        box.set_sequence(result.sequence)
        construct_name = (
            str((result.metadata or {}).get("goi_name") or "RNA") + "_ligated_construct"
        )
        self._save_row(
            group, "Save ligated RNA construct as FASTA to library", result.sequence, construct_name
        )
        self._genbank_row(
            group,
            "Save annotated RNA construct as GenBank to library",
            result,
            construct_name,
        )
        if rows:
            table = ResultTable()
            group.add_widget(table)
            table.show_rows(rows)
        if (result.metadata or {}).get("topology") == "circular":
            self.map_button = QPushButton("Generate rough circular construct map (600 dpi)")
            self.map_button.clicked.connect(lambda: self._draw_rough_map(construct_name))
            group.add_widget(self.map_button)
            self.map_view = ImageView()
            self.map_view.hide()
            group.add_widget(self.map_view)
            self.map_caption = QLabel(ROUGH_MAP_CAPTION)
            self.map_caption.setObjectName("muted")
            self.map_caption.hide()
            group.add_widget(self.map_caption)
        self._fold_steps()
        # Last, so that whatever a screen adds from the construct comes
        # after the construct itself.
        self.constructReady.emit(result)

    def _draw_rough_map(self, name: str) -> None:
        from visualization import final_map_artifacts

        artifacts = final_map_artifacts(
            len(self.construct.sequence),
            self.construct.features,
            name,
            topology="circular",
            dpi=600,
        )
        self.map_view.show_png(artifacts["preview_png"])
        self.map_view.show()
        self.map_caption.show()
        self.map_button.setText("Regenerate rough circular construct map (600 dpi)")
        self.saveRequested.emit(
            ToolOutput(
                data=artifacts["tiff"],
                file_name=safe_export_stem(name, fallback="rna_construct") + ".tiff",
                mime="image/tiff",
            )
        )
