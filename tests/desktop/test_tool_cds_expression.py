"""CDS Expression Cloning as a native screen: the cloning workflow."""

from pathlib import Path

import pytest
from PySide6.QtWidgets import QLabel

from cloneone import desktop_bridge as bridge
from cloneone.desktop.tools.cds_expression import CdsExpressionScreen
from cloneone.legacy.cloning_workflow_tools import validate_restriction_plan

ROOT = Path(__file__).resolve().parents[2]
TOKEN = "desktop-test-token"

KANR = (
    "ATGAGCCATATTCAACGGGAAACGTCTTGCTCGAGGCCGCGATTAAATTCCAACATGGATGCTGATTTATATGGGTATAAATGG"
    "GCTCGCGATAATGTCGGGCAATCAGGTGCGACAATCTATCGATTGTATGGGAAGCCCGATGCGCCAGAGTTGTTTCTGAAACAT"
    "GGCAAAGGTAGCGTTGCCAATGATGTTACAGATGAGATGGTCAGACTAAACTGGCTGACGGAATTTATGCCTCTTCCGACCATC"
    "AAGCATTTTATCCGTACTCCTGATGATGCATGGTTACTCACCACTGCGATCCCCGGTAAAACAGCATTCCAGGTATTAGAAGAA"
    "TATCCTGATTCAGGTGAAAATATTGTTGATGCGCTGGCAGTGTTCCTGCGCCGGTTGCATTCGATTCCTGTTTGTAATTGTCCT"
    "TTTAACAGCGATCGCGTATTTCGTCTCGCTCAGGCGCAATCACGAATGAATAACGGTTTGGTTGATGCGAGTGATTTTGATGAC"
    "GAGCGTAATGGTTGGCCTGTTGAACAAGTCTGGAAAGAAATGCATAAGTTTTTGCCATTCTCACCGGATTCAGTCGTCACTCAT"
    "GGTGATTTCTCACTTGATAACCTTATTTTTGACGAGGGGAAATTAATAGGTTGTATTGATGTTGGACGAGTCGGAATCGCAGAC"
    "CGATACCAGGATCTTGCCATCCTATGGAACTGCCTCGGTGAGTTTTCTCCTTCATTACAGAAACGGCTTTTTCAAAAATATGGT"
    "ATTGATAATCCTGATATGAATAAATTGCAGTTTCATTTGATGCTCGATGAGTTTTTCTAA"
)


@pytest.fixture(autouse=True)
def desktop_env(library, monkeypatch):
    monkeypatch.setenv(bridge.ENV_DESKTOP, "1")
    monkeypatch.setenv(bridge.ENV_TOKEN, TOKEN)
    monkeypatch.setenv(bridge.ENV_ROOT, str(library.root))


@pytest.fixture
def goi_item(library, write_genbank):
    project = library.create_project("P")
    folder = library.create_folder(project, "GOI")
    write_genbank(
        library.root / folder / "KanR.gb",
        KANR,
        features=(("CDS", 0, len(KANR), 1, "KanR"),),
    )
    library.scan()
    return library.index.by_path(f"{folder}/KanR.gb")


@pytest.fixture
def screen(qtbot, library, goi_item):
    widget = CdsExpressionScreen(library, item_id=goi_item.item_id)
    qtbot.addWidget(widget)
    return widget


# Reading the finished construct base by base is Final Construct Annotation's
# work, so the cloning screen does not show the review panel. What a cloning
# run produces must still stand up to that reading, so these tests load the
# panel on the construct exactly as that tool does.
_PANELS = []


def _review(screen):
    from cloneone.desktop.tools.construct_review import ConstructReviewPanel

    construct = screen.cloning_panel.construct
    assert construct is not None and construct.success
    gene = screen.document.sequence if screen.document else ""
    found = construct.sequence.upper().find(gene[:30].upper()) if gene else -1
    panel = ConstructReviewPanel(rna=False)
    panel.saveRequested.connect(
        lambda output: screen.resultProduced.emit(output, screen.input_ids())
    )
    _PANELS.append(panel)
    panel.load(
        construct,
        circular=(construct.metadata or {}).get("topology") == "circular",
        frame_anchor=found if found >= 0 else None,
        gene_sequence=gene,
    )
    return panel


# -- the GOI Cloning stage -------------------------------------------------

# NcoI and HindIII, each once; KanR carries neither, but it does carry XhoI,
# which the engine refuses — so this pair is the one a cloner would choose.
VECTOR = ("AGCT" * 60) + "CCATGG" + ("TTAG" * 60) + "AAGCTT" + ("GACT" * 80)


@pytest.fixture
def vector_document(library, goi_item, write_genbank):
    write_genbank(
        library.root / "P/GOI/vector.gb",
        VECTOR,
        topology="circular",
        features=(("rep_origin", 10, 60, 1, "ColE1 ori"),),
    )
    library.scan()
    from cloneone.desktop.item_reader import read_item

    record = library.index.by_path("P/GOI/vector.gb")
    return record, read_item(library.root / record.rel_path).documents[0]


def _cloning(screen, qtbot, vector_document):
    record, document = vector_document
    panel = screen.cloning_panel
    panel.set_vector(document, record.item_id, record.name)
    panel.right_box.setCurrentIndex(panel.right_box.findData("HindIII"))
    return panel


def test_the_cloning_stage_takes_the_optimized_goi(screen, qtbot):
    panel = screen.cloning_panel
    assert panel.raw_insert() == KANR
    assert panel.insert_name() == "KanR"
    assert not screen.run_bar.isVisibleTo(screen)
    assert not panel.action_button.isEnabled()
    assert "valid vector and GOI" in panel.notice.text()


def test_the_cloning_methods_are_the_services_methods(screen, qtbot):
    from cloneone.services.cloning_tables import CLONING_METHODS

    panel = screen.cloning_panel
    methods = [panel.method_box.itemText(i) for i in range(panel.method_box.count())]
    assert methods == list(CLONING_METHODS)


def test_both_sequences_are_summarised(screen, qtbot, vector_document):
    from cloneone.services.cloning_tables import insert_input_summary, vector_input_summary

    panel = _cloning(screen, qtbot, vector_document)
    rows = [panel.summary_table.row_at(i) for i in range(panel.summary_table.row_count())]
    assert rows[0] == vector_input_summary(
        panel.vector_sequence(), name="vector", circular=True, annotations=1
    )
    assert rows[1] == insert_input_summary(
        panel.insert_sequence(), name="KanR", boundary=panel.boundary(), annotations=0
    )
    assert rows[1]["5′ codon"] == "ATG"
    assert rows[1]["Frame"] == "In frame"


def test_restriction_cloning_verifies_the_sites_first(screen, qtbot, vector_document):
    from cloneone.services.cloning_tables import enzyme_choice_rows, first_verification_rows

    panel = _cloning(screen, qtbot, vector_document)
    assert [
        panel.enzyme_table.row_at(i) for i in range(panel.enzyme_table.row_count())
    ] == enzyme_choice_rows(panel.enzymes())
    check = validate_restriction_plan(
        panel.vector_sequence(),
        panel.insert_sequence(),
        panel.plan()["left"],
        panel.plan()["right"],
        panel.plan()["mode"],
        True,
    )
    assert [
        panel.first_table.row_at(i) for i in range(panel.first_table.row_count())
    ] == first_verification_rows(check, panel.enzymes())
    assert panel.action_button.isEnabled()
    assert "First verification passed" in panel.notice.text()


def test_restriction_cloning_reaches_a_cloned_vector(screen, qtbot, vector_document):
    from cloneone.services.cloning_tables import digest_fragment_rows, second_verification_rows

    panel = _cloning(screen, qtbot, vector_document)
    panel.action_button.click()
    assert panel.prepared_check.valid
    assert [
        panel.second_table.row_at(i) for i in range(panel.second_table.row_count())
    ] == second_verification_rows(panel.prepared_check, panel.enzymes(), mode=panel.digest_mode())
    assert [row["Primer"] for row in panel.primer_rows] == ["C-For", "C-Rev"]
    panel.digest_button.click()
    assert panel.digest.success
    assert [
        panel.fragment_table.row_at(i) for i in range(panel.fragment_table.row_count())
    ] == digest_fragment_rows(panel.digest)
    assert panel.construct is not None and panel.construct.success
    # The digest step reports sequences, not drawings: the chosen backbone and
    # the digested gene, and both of them as one FASTA.
    fragment = next(
        f for f in panel.digest.vector_fragments if f["id"] == panel.selected_fragment()
    )
    assert panel.backbone_box.text() == fragment["sequence"]
    assert panel.insert_box.text() == panel.digest.digested_insert
    assert panel.digested_fasta().count(">") == 2
    assert panel.digest.digested_insert in panel.digested_fasta()


def _buttons(group) -> list[str]:
    from PySide6.QtWidgets import QPushButton

    return [child.text() for child in group.findChildren(QPushButton) if child.text()]


def test_the_cloned_vector_is_offered_as_genbank_as_well_as_fasta(screen, qtbot, vector_document):
    """FASTA loses the annotations; the construct is offered annotated too."""

    panel = _cloning(screen, qtbot, vector_document)
    panel.action_button.click()
    panel.digest_button.click()
    labels = _buttons(panel.construct_group)
    assert "Save cloned vector as FASTA to library" in labels
    assert "Save annotated cloned vector as GenBank to library" in labels


def test_the_saved_genbank_carries_the_backbone_and_the_gene(
    screen, qtbot, vector_document, library
):
    """The point of the format: what FASTA would have thrown away.

    The vector's own annotation has been remapped onto the construct by the
    cloning, and the gene that was put in is named as the person named it.
    Both have to be in the file, over the right bases.
    """

    import io

    from Bio import SeqIO
    from PySide6.QtWidgets import QPushButton

    panel = _cloning(screen, qtbot, vector_document)
    panel.action_button.click()
    panel.digest_button.click()
    saved = []
    panel.saveRequested.connect(saved.append)
    button = next(
        child
        for child in panel.construct_group.findChildren(QPushButton)
        if child.text() == "Save annotated cloned vector as GenBank to library"
    )
    button.click()
    assert len(saved) == 1
    output = saved[0]
    assert output.file_name.endswith(".gb")
    record = SeqIO.read(io.StringIO(output.data.decode("utf-8")), "genbank")
    assert str(record.seq).upper() == panel.construct.sequence.upper()
    assert record.annotations["topology"] == "circular"
    labels = {str((feature.qualifiers.get("label") or [""])[0]) for feature in record.features}
    assert "ColE1 ori" in labels  # the backbone annotation, remapped
    assert panel.insert_name() in labels  # the gene, where the ligation put it
    gene = next(
        feature
        for feature in record.features
        if str((feature.qualifiers.get("label") or [""])[0]) == panel.insert_name()
    )
    assert str(gene.extract(record.seq)).upper() == panel.digest.digested_insert.upper()


def test_a_linear_vector_cannot_be_ligated(screen, qtbot, vector_document):
    panel = _cloning(screen, qtbot, vector_document)
    panel.circular_check.setChecked(False)
    assert not panel.action_button.isEnabled()
    assert "circular vector" in panel.notice.text()


def test_gibson_offers_both_ways_of_opening_the_vector(screen, qtbot, vector_document):
    from cloneone.services.cloning_tables import GIBSON_LINEARIZATION

    panel = _cloning(screen, qtbot, vector_document)
    panel.method_box.setCurrentIndex(panel.method_box.findData("Gibson Assembly"))
    assert panel.overlap_spin.isVisibleTo(panel)
    assert not panel.left_box.isVisibleTo(panel)
    panel.linearization_box.setCurrentIndex(
        panel.linearization_box.findData(GIBSON_LINEARIZATION[1])
    )
    assert panel.linearize_enzyme_box.isVisibleTo(panel)
    # NcoI cuts this vector exactly once, so the opening position is unambiguous.
    panel.linearize_enzyme_box.setCurrentIndex(panel.linearize_enzyme_box.findData("NcoI"))
    assert panel.action_button.isEnabled()
    assert "Unique NcoI site found" in panel.notice.text()
    panel.action_button.click()
    assert panel.construct is not None and panel.construct.success


def test_golden_gate_refuses_an_internal_type_iis_site(screen, qtbot, vector_document):
    panel = _cloning(screen, qtbot, vector_document)
    panel.method_box.setCurrentIndex(panel.method_box.findData("Golden Gate"))
    assert panel.type_iis_box.isVisibleTo(panel)
    panel.left_overhang.setText("AAT")  # three bases is not a fusion overhang
    assert not panel.action_button.isEnabled()
    assert panel.notice.level() == "error"


def test_homology_recombination_joins_the_supplied_arms(screen, qtbot):
    panel = screen.cloning_panel
    panel.method_box.setCurrentIndex(panel.method_box.findData("Homology / recombination"))
    assert panel.left_arm.isVisibleTo(panel)
    assert not panel.action_button.isEnabled()
    panel.left_arm.box.setPlainText("ACGT" * 30)
    panel.right_arm.box.setPlainText("TGCA" * 30)
    assert panel.action_button.isEnabled()
    panel.action_button.click()
    assert panel.recombination_design.success
    assert panel.primer_rows


def test_the_cloned_construct_is_read_the_way_annotation_reads_it(screen, qtbot, vector_document):
    panel = _cloning(screen, qtbot, vector_document)
    panel.action_button.click()
    panel.digest_button.click()
    review = _review(screen)
    assert review is not None and not review.rna
    assert review.construct.sequence == panel.construct.sequence
    assert review.ready()
    # The reading frame is the only thing chosen here: not the genetic code,
    # not the annotation to validate, not a restriction site to highlight.
    assert review.frame_box.isVisibleTo(review)
    for hidden in (review.code_box, review.goi_box, review.enzyme_list, review.site_box):
        assert not hidden.isVisibleTo(review)


# -- the primer and AI review stages --------------------------------------


def _full_workflow(screen, qtbot, vector_document):
    panel = _cloning(screen, qtbot, vector_document)
    panel.action_button.click()
    panel.digest_button.click()
    return panel


def test_the_primer_stage_opens_on_the_validated_construct(screen, qtbot, vector_document):
    from cloneone.services.primer_design import PRIMER_PURPOSES, default_primer_target

    panel = _full_workflow(screen, qtbot, vector_document)
    primers = screen.primers_panel
    assert primers is not None
    assert primers.document.sequence == panel.construct.sequence
    purposes = [primers.purpose_box.itemText(i) for i in range(primers.purpose_box.count())]
    assert purposes == list(PRIMER_PURPOSES)
    start, end = default_primer_target(panel.construct, primers.document.length)
    assert (primers.start_spin.value(), primers.end_spin.value()) == (start, end)
    # The cloning primers travel with the construct.
    assert primers.transferred_table.row_count() == len(panel.primer_rows)
    assert primers.design_button.isEnabled()


def test_the_primer_settings_follow_the_purpose(screen, qtbot, vector_document):
    _full_workflow(screen, qtbot, vector_document)
    primers = screen.primers_panel
    assert primers.tm_spin.isVisibleTo(primers)
    assert not primers.upstream_spin.isVisibleTo(primers)
    primers.purpose_box.setCurrentIndex(primers.purpose_box.findData("Sanger sequencing primers"))
    assert primers.upstream_spin.isVisibleTo(primers)
    assert primers.settings() == {"upstream_context": 200, "downstream_context": 200}
    primers.purpose_box.setCurrentIndex(primers.purpose_box.findData("Restriction cloning primers"))
    assert primers.forward_enzyme.isVisibleTo(primers)
    assert primers.settings()["forward_enzyme"] == "EcoRI"


def test_the_designed_primers_are_the_services_primers(screen, qtbot, vector_document):
    from cloneone.services.primer_design import design_primers_for_purpose, primer_rows

    _full_workflow(screen, qtbot, vector_document)
    primers = screen.primers_panel
    primers.design_button.click()
    expected = design_primers_for_purpose(
        primers.document, primers.region(), primers.purpose(), primers.settings()
    )
    assert [
        primers.primer_table.row_at(i) for i in range(primers.primer_table.row_count())
    ] == primer_rows(expected, primers.document)
    assert primers.primer_table.row_count() > 0


def test_the_primer_stage_offers_the_same_ten_files(screen, qtbot, vector_document):
    _full_workflow(screen, qtbot, vector_document)
    primers = screen.primers_panel
    primers.design_button.click()
    labels = [label for label, _data, _name, _mime in primers.exports()]
    assert labels == [
        "primer table as CSV",
        "primers as FASTA",
        "amplicons as FASTA",
        "final construct as FASTA",
        "annotated construct as GenBank",
        "design audit as JSON",
        "primer design workbook as XLSX",
        "map as SVG",
        "map as PNG",
        "full report as Markdown",
    ]
    saved = []
    screen.resultProduced.connect(lambda output, ids: saved.append(output))
    primers.export_buttons["primer table as CSV"].click()
    from cloneone.services.primer_design import primer_csv

    assert saved[-1].data.decode() == primer_csv(primers.envelope, primers.document)
    primers.export_buttons["primer design workbook as XLSX"].click()
    assert saved[-1].data[:2] == b"PK"
    primers.export_buttons["map as PNG"].click()
    assert saved[-1].data[:4] == b"\x89PNG"


def test_an_impossible_primer_target_is_refused(screen, qtbot, vector_document):
    _full_workflow(screen, qtbot, vector_document)
    primers = screen.primers_panel
    primers.start_spin.setValue(primers.document.length)
    primers.end_spin.setValue(1)
    assert not primers.design_button.isEnabled()
    assert primers.notice.level() == "error"


def test_ai_review_refuses_an_empty_request_and_sends_nothing(screen, qtbot, vector_document):
    from cloneone.ai.requests import DATA_LEVELS, REVIEW_TASKS

    _full_workflow(screen, qtbot, vector_document)
    ai = screen.ai_panel
    assert ai.task_list.count() == len(REVIEW_TASKS)
    assert ai.level_box.count() == len(DATA_LEVELS) + 1  # plus "Select what may be included"
    ai.preview_button.click()
    assert ai.preview is None
    assert ai.preview_notice.level() == "error"

    ai.task_list.item(0).setSelected(True)
    ai.reviewer_list.item(0).setSelected(True)
    ai.model_fields["OpenAI"].setText("a-model-id")
    ai.level_box.setCurrentIndex(1)
    ai.set_content("ATGC")
    ai.consent_check.setChecked(True)
    ai.preview_button.click()
    assert ai.preview is not None
    # The preview is a preview: the panel says it has not been sent.
    assert "has not been sent" in ai.preview_notice.text()
    saved = []
    screen.resultProduced.connect(lambda output, ids: saved.append(output))
    ai.save_button.click()
    assert saved[-1].file_name.endswith(".json")
    assert saved[-1].mime == "application/json"


def test_every_stage_is_in_the_output_once_the_workflow_is_run(screen, qtbot, vector_document):
    """Each step of the run is a section of the output, with its own tick."""

    _full_workflow(screen, qtbot, vector_document)
    for title in (
        "3  Prepared GOI",
        "4  Digested sequences",
        "5  Cloned vector",
        "Suggested Cloning Primers",
        "AI Review",
    ):
        assert title in screen._sections
    # Validation is not repeated here: it is Final Construct Annotation's tab.
    assert "Final Construct Validation" not in screen._sections
    # Neither is the illustration: it is drawn there, over the corrected annotation.
    assert "6  Final construct map" not in screen._sections
    # What is left open is the construct itself; the working is a tick away.
    assert screen.shown_sections() == ["5  Cloned vector"]


# -- the reading frame at the junction ------------------------------------
#
# A vector with a ribosome binding site and a signal peptide, then NcoI: the
# pET-26b(+) geometry that makes the gene land out of frame.

LEADER = "ATGAAATACCTGCTGCCGACCGCGGCGGCAGGTCTGCTGCTGCTGGCAGCCCAGCCGGCGATGGCC"
RBS_SITE = "AAGGAG"


def _leader_vector(extra: str) -> tuple[str, tuple]:
    """RBS, a signal peptide, `extra` bases, then NcoI, then the backbone."""

    head = "AGCT" * 40
    prefix = head + RBS_SITE + "AATT"
    sequence = prefix + LEADER + extra + "CCATGG" + ("TTAG" * 60) + "AAGCTT" + ("GACT" * 80)
    leader_start = len(prefix)
    features = (
        ("RBS", len(head), len(head) + len(RBS_SITE), 1, "RBS"),
        ("CDS", leader_start, leader_start + len(LEADER), 1, "pelB signal sequence"),
    )
    return sequence, features


@pytest.fixture
def leader_vector(library, goi_item, write_genbank):
    """A vector whose NcoI site leaves the gene one base out of frame."""

    from cloneone.desktop.item_reader import read_item

    sequence, features = _leader_vector("G")
    write_genbank(
        library.root / "P/GOI/leader.gb", sequence, topology="circular", features=features
    )
    library.scan()
    record = library.index.by_path("P/GOI/leader.gb")
    return record, read_item(library.root / record.rel_path).documents[0]


def _prepare_against_leader(screen, leader_vector):
    record, document = leader_vector
    panel = screen.cloning_panel
    panel.set_vector(document, record.item_id, record.name)
    panel.left_box.setCurrentIndex(panel.left_box.findData("NcoI"))
    panel.right_box.setCurrentIndex(panel.right_box.findData("HindIII"))
    panel.action_button.click()
    return panel


def test_no_frame_step_stands_between_the_plan_and_the_digest(screen, leader_vector):
    """Nothing is added to the construct before it is made: the check comes after."""

    panel = _prepare_against_leader(screen, leader_vector)
    assert not hasattr(panel, "frame_check")
    assert not hasattr(panel, "primer_fix_button")
    assert not hasattr(panel, "insert_fix_button")
    assert panel.digest_button.isEnabled()
    assert all("Frame bases" not in row for row in panel.primer_rows)


def test_the_integrity_check_reads_the_finished_construct(screen, leader_vector):
    """Run from the validation view, on the construct, changing nothing."""

    from cloneone.services.frame_integrity import SHIFTED, check_frame_integrity

    panel = _prepare_against_leader(screen, leader_vector)
    panel.digest_button.click()
    review = _review(screen)
    assert review.integrity is None
    before = review.construct.sequence
    review.integrity_button.click()
    check = review.integrity
    assert check is not None
    assert review.construct.sequence == before  # nothing was added or removed
    assert check == check_frame_integrity(
        before, review.construct.features, gene_sequence=screen.document.sequence
    )
    # This vector's NcoI junction leaves the gene out of the leader's frame.
    assert check.status == SHIFTED
    assert not check.ok
    assert check.bases_to_add in (1, 2)
    assert review.integrity_table.row_count() > 0
    assert review.integrity_notice.level() == "warning"
    assert "base(s) between the cloning site" in review.integrity_advice.text()


def test_the_check_moves_the_view_to_the_frame_it_found(screen, leader_vector):
    """The view shows what is translated, with the binding site and ATG marked."""

    panel = _prepare_against_leader(screen, leader_vector)
    panel.digest_button.click()
    review = _review(screen)
    review.integrity_button.click()
    check = review.integrity
    assert review.track.frame() == f"+{check.start % 3 + 1}"
    assert review.frame_box.currentData() == review.track.frame()
    labels = [mark["label"] for mark in review.track.marks()]
    assert any(label.startswith("RBS") for label in labels)
    assert any(label.startswith("first ATG") for label in labels)


def test_a_gene_in_frame_passes_the_check(screen, library, write_genbank):
    """Three whole codons between the leader and the site: nothing to report."""

    from cloneone.desktop.item_reader import read_item
    from cloneone.services.frame_integrity import INTACT

    sequence, features = _leader_vector("GGGCCC")
    write_genbank(
        library.root / "P/GOI/inframe.gb", sequence, topology="circular", features=features
    )
    library.scan()
    record = library.index.by_path("P/GOI/inframe.gb")
    document = read_item(library.root / record.rel_path).documents[0]
    panel = _prepare_against_leader(screen, (record, document))
    panel.digest_button.click()
    review = _review(screen)
    review.integrity_button.click()
    assert review.integrity.status == INTACT
    assert review.integrity.ok
    assert review.integrity.gene_protein_found
    assert review.integrity_notice.level() == "info"


def test_digest_and_ligation_are_one_step(screen, qtbot, vector_document):
    """One press cuts both molecules, takes the advised backbone and joins them."""

    panel = _cloning(screen, qtbot, vector_document)
    panel.action_button.click()
    assert panel.digest_button.text() == "Digest and ligate"
    panel.digest_button.click()
    assert panel.digest is not None and panel.digest.success
    assert panel.construct is not None and panel.construct.success
    # The backbone fragment is still open to change.
    assert panel.fragment_box.currentData() == panel.digest.recommended_fragment_id
    assert panel.ligate_button.text() == "Ligate this fragment instead"


# -- where the illustration is drawn, and the order the steps come in -------


def test_the_cloning_stage_does_not_draw_the_illustration(screen, qtbot, vector_document):
    """The ligation product is not illustrated here, and says where it is.

    An illustration drawn straight off the ligation product is drawn from
    features that have not been read or corrected yet, so it is drawn once,
    in Final Construct Annotation, and this stage points there.
    """

    panel = _full_workflow(screen, qtbot, vector_document)
    for attribute in ("map_button", "map_view", "map_caption", "map_group", "map_artifacts"):
        assert not hasattr(panel, attribute)
    note = next(
        label.text()
        for label in panel.construct_group.findChildren(QLabel)
        if "Recommended next step" in label.text()
    )
    assert "Final Construct Annotation" in note
    assert "illustration is drawn" in note


def test_the_output_follows_the_order_of_the_run(screen, qtbot, vector_document):
    """Prepared GOI, digested sequences, cloned vector, primers, review."""

    _full_workflow(screen, qtbot, vector_document)
    assert list(screen._sections) == [
        "3  Prepared GOI",
        "4  Digested sequences",
        "5  Cloned vector",
        "Suggested Cloning Primers",
        "AI Review",
    ]


# -- the construct reading view --------------------------------------------


def test_the_validation_view_opens_on_the_insert(screen, qtbot, vector_document):
    """Bases and amino acids in one window, opened on the cloned gene."""

    from cloneone.desktop.tools.sequence_track import MARGIN

    _full_workflow(screen, qtbot, vector_document)
    review = _review(screen)
    track = review.track
    assert track is not None and review.editor is None
    goi = next(f for f in review.construct.features if f.get("cloneone_goi"))
    assert track.sequence() == review.construct.sequence.upper()
    # The window opens a margin upstream of the insert, and reads it in the
    # frame the construct is translated in: the gene's own ATG is a start codon.
    assert track.first_visible_base() == max(0, int(goi["start"]) - MARGIN)
    gene = screen.document.sequence.upper()
    at = review.construct.sequence.upper().find(gene[:30])
    assert at >= 0
    assert track.translation_at(at) == "M"
    assert track.translation_at(at + 3) == "S"  # KanR: M S H I ...
    assert "gene" in track.position_label.text()


def test_the_view_can_be_moved_and_zoomed(screen, qtbot, vector_document):
    _full_workflow(screen, qtbot, vector_document)
    review = _review(screen)
    track = review.track
    track.band.resize(880, 260)
    track.zoom.setValue(track.zoom.minimum())
    track._sync()
    whole = track.visible_bases()
    track.zoom.setValue(track.zoom.maximum())
    assert track.visible_bases() < whole
    track.set_offset(0)
    assert track.first_visible_base() == 0
    # Moving and zooming change the window, never the construct.
    assert track.sequence() == review.construct.sequence.upper()


def test_a_base_typed_in_the_view_changes_the_construct(screen, qtbot, vector_document):
    """The view is the editor: a typed base goes through the same review."""

    _full_workflow(screen, qtbot, vector_document)
    review = _review(screen)
    length = len(review.construct.sequence)
    assert review.ready()
    review.track.set_caret(0)
    review.track._edit("G" + review.track.sequence(), 1)
    assert review.stale and not review.ready()
    review.refresh_translation()
    assert len(review.construct.sequence) == length + 1
    assert review.ready()
    review.undo_button.click()
    assert review.construct.sequence == review.original.sequence


def test_validation_drops_the_annotation_editor_but_draws_the_map(
    screen, qtbot, vector_document
):
    """Features are not added here, but the illustration is drawn here.

    This is the one place the construct is illustrated, from the annotation
    as it has been read and corrected, so the map and its TIFF export are
    part of the review rather than of the cloning stage.
    """

    _full_workflow(screen, qtbot, vector_document)
    review = _review(screen)
    assert review.goi_name_field is None
    assert not hasattr(review, "new_label")
    assert review.map_button is not None
    assert set(review.export_buttons) == {"fasta", "genbank", "tiff"}
    # The construct is read without its annotations; the export still has them.
    assert review.features_table is None
    assert not review.track.features_shown()
    assert "LOCUS" in review.exports()["genbank"]
    assert any(
        feature.get("label") for feature in review.construct.features
    )  # they are on the construct, just not drawn over it


def test_the_sequence_exports_still_need_the_acknowledgement(screen, qtbot, vector_document):
    saved = []
    screen.resultProduced.connect(lambda output, _ids: saved.append(output))
    _full_workflow(screen, qtbot, vector_document)
    review = _review(screen)
    assert not review.export_buttons["fasta"].isEnabled()
    review.ack_check.setChecked(True)
    assert review.export_buttons["fasta"].isEnabled()
    expected = review.exports()
    review.export_buttons["genbank"].click()
    assert saved[-1].data.decode() == expected["genbank"]


def test_the_vector_and_the_gene_are_two_tabs(screen, qtbot, vector_document):
    """One tab loads the plasmid, the other loads the gene."""

    panel = screen.cloning_panel
    titles = [panel.input_tabs.tabText(index) for index in range(panel.input_tabs.count())]
    assert titles == ["Plasmid/Vector", "Codon-optimized GOI"]
    assert panel.choose_vector_button.text() == "Load plasmid/vector"
    assert panel.choose_insert_button.text() == "Load GOI"
    # Each control sits in the tab it belongs to.
    vector_tab, insert_tab = (panel.input_tabs.widget(i) for i in range(2))
    assert panel.circular_check.parentWidget() is vector_tab
    assert panel.insert_name_field.parentWidget() in insert_tab.findChildren(type(insert_tab))
    assert panel.remove_stop_check.parentWidget() is insert_tab


def test_the_frame_choice_changes_what_the_codon_view_reads(screen, qtbot, vector_document):
    """+1 to +3 and the reverse frames move the codons, not the construct."""

    _full_workflow(screen, qtbot, vector_document)
    review = _review(screen)
    track = review.track
    sequence = track.sequence()
    review.frame_box.setCurrentIndex(review.frame_box.findData("+1"))
    assert track.frame() == "+1"
    assert track.codon_start(9) == 9
    review.frame_box.setCurrentIndex(review.frame_box.findData("+2"))
    assert track.codon_start(9) == 7
    assert track.sequence() == sequence  # the construct itself is untouched
    # A reverse frame reads the other strand, in place.
    review.frame_box.setCurrentIndex(review.frame_box.findData("-1"))
    from cloneone.desktop.tools.sequence_track import _reverse_complement, _translate_codon

    start = track.codon_start(len(sequence) - 2)
    assert track.residue_at(start) == _translate_codon(
        _reverse_complement(sequence[start : start + 3])
    )


def test_the_view_marks_the_rbs_and_the_first_atg(screen, leader_vector):
    """What the frame turns on is marked; nothing else is drawn on it."""

    from cloneone.services.frame_integrity import ribosome_binding_site

    panel = _prepare_against_leader(screen, leader_vector)
    panel.digest_button.click()
    review = _review(screen)
    labels = [mark["label"] for mark in review.track.marks()]
    assert any(label.startswith("RBS") for label in labels)
    assert any(label.startswith("first ATG") for label in labels)
    sequence = review.construct.sequence.upper()
    goi = next(f for f in review.construct.features if f.get("cloneone_goi"))
    expected = ribosome_binding_site(sequence, review.construct.features, before=int(goi["start"]))
    assert expected is not None
    assert (review.track.marks()[0]["start"], review.track.marks()[0]["end"]) == expected[:2]


def test_the_working_is_put_away_once_the_construct_exists(screen, qtbot, vector_document):
    """The cloning result is the construct; the steps to it are a tick away."""

    panel = _cloning(screen, qtbot, vector_document)
    panel.action_button.click()
    assert screen.shown_sections() == ["3  Prepared GOI"]
    panel.digest_button.click()
    # The construct stays open; the working is unticked.
    assert screen.shown_sections() == ["5  Cloned vector"]
    for title in ("3  Prepared GOI", "4  Digested sequences"):
        assert title in screen._sections
    # Nothing is lost: a step comes back on its tick.
    screen.section_tick("3  Prepared GOI").setChecked(True)
    assert "3  Prepared GOI" in screen.shown_sections()


def test_the_plasmid_and_the_gene_are_loaded_in_their_own_tabs(screen):
    """Protein CDS asks for no sequence of its own: its two tabs do."""

    assert screen.shows_input is False
    assert not screen.input_group.isVisibleTo(screen)
    panel = screen.cloning_panel
    assert panel is not None  # the stage is there before anything is loaded
    titles = [panel.input_tabs.tabText(i) for i in range(panel.input_tabs.count())]
    assert titles == ["Plasmid/Vector", "Codon-optimized GOI"]
    assert panel.choose_vector_button.text() == "Load plasmid/vector"
    assert panel.choose_insert_button.text() == "Load GOI"


def test_the_suggested_primers_wait_for_primer3(screen, qtbot, vector_document, monkeypatch):
    """The cloning primers use the same engine, so they ask for it the same way."""

    from cloneone.desktop.tools.cds_primers import SuggestedPrimersPanel
    from cloneone.desktop.tools.widgets import MissingExtra
    from cloneone.services.primer3_runtime import install_command

    monkeypatch.setattr("cloneone.desktop.tools.cds_primers.has_primer3", lambda: False)
    panel = SuggestedPrimersPanel()
    qtbot.addWidget(panel)
    said = panel.findChildren(MissingExtra)
    assert len(said) == 1
    assert said[0].command.text() == install_command()
    assert not panel.design_button.isEnabled()
    # The cloning itself is untouched: only the primer design waits.
    cloning = _full_workflow(screen, qtbot, vector_document)
    assert cloning.construct is not None and cloning.construct.success
    assert cloning.primer_rows  # the cloning primers themselves are built without it


def test_the_cloning_primers_are_shown_once(screen, qtbot, vector_document):
    """In their own section, not again under the construct they came with."""

    from cloneone.desktop.tools.widgets import ResultTable

    panel = _full_workflow(screen, qtbot, vector_document)
    assert [row["Primer"] for row in panel.primer_rows] == ["C-For", "C-Rev"]
    # The cloned vector holds the construct, not a copy of the primer table.
    tables = panel.construct_group.findChildren(ResultTable)
    assert tables == []
    # They are in the section that can work on them, carried in whole.
    assert screen.primers_panel.transferred_rows == panel.primer_rows
    assert "Suggested Cloning Primers" in screen._sections
