"""CDS Expression Cloning as a native screen: the cloning workflow."""

from pathlib import Path

import pytest

from cloneone import desktop_bridge as bridge
from cloneone.desktop.tools.cds_expression import CdsExpressionScreen
from cloning_workflow_tools import validate_restriction_plan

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
    panel.ligate_button.click()
    assert panel.construct is not None and panel.construct.success
    # The engines wrap their drawings in the HTML a web page embeds them with.
    assert panel.circle_figure.drawing(panel.circle_figure.svg()).startswith("<svg")
    assert panel.digest_figure.drawing(panel.digest_figure.svg()).startswith("<svg")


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


def test_the_cloned_construct_opens_in_the_validation_stage(screen, qtbot, vector_document):
    panel = _cloning(screen, qtbot, vector_document)
    panel.action_button.click()
    panel.digest_button.click()
    panel.ligate_button.click()
    review = screen.review_panel
    assert review is not None and not review.rna
    assert review.construct.sequence == panel.construct.sequence
    assert review.ready()
    # A CDS review translates: the reading frame and genetic code are offered.
    assert review.frame_box.isVisibleTo(review)
    assert review.code_box.isVisibleTo(review)


# -- the primer and AI review stages --------------------------------------


def _full_workflow(screen, qtbot, vector_document):
    panel = _cloning(screen, qtbot, vector_document)
    panel.action_button.click()
    panel.digest_button.click()
    panel.ligate_button.click()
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


def test_every_stage_is_on_the_screen_once_the_workflow_is_run(screen, qtbot, vector_document):
    """The stages, with only the main result of each opened."""

    _full_workflow(screen, qtbot, vector_document)
    for title in ("Final Construct Validation", "Suggested Cloning Primers", "AI Review"):
        assert title in screen._sections
    assert screen.shown_sections() == ["Final Construct Validation"]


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


def test_a_junction_that_breaks_the_frame_is_reported(screen, leader_vector):
    """The gene must continue the reading frame of what the vector encodes."""

    from cloneone.services.reading_frame import SHIFTED, frame_rows

    panel = _prepare_against_leader(screen, leader_vector)
    check = panel.frame_check
    assert check is not None
    assert check.status == SHIFTED
    assert check.bases_to_add in (1, 2)
    assert check.driver_label == "pelB signal sequence"
    assert check.rbs_label == "RBS"
    assert not check.ok
    rows = [panel.frame_table.row_at(i) for i in range(panel.frame_table.row_count())]
    assert rows == frame_rows(check)
    assert panel.primer_fix_button.text().startswith(f"Add {check.bases_to_add} base")


def test_the_primer_route_puts_the_gene_back_in_frame(screen, leader_vector):
    from cloneone.services.reading_frame import IN_FRAME

    panel = _prepare_against_leader(screen, leader_vector)
    wanted = panel.frame_check.bases_to_add
    panel.primer_fix_button.click()
    assert panel.frame_check.status == IN_FRAME
    assert panel.frame_check.bases_to_add == 0
    assert len(panel.frame_bases) == wanted
    # The forward primer carries them, between the site and the annealing region.
    forward = panel.primer_rows[0]
    assert forward["Frame bases"] == panel.frame_bases
    assert panel.frame_bases in forward["Sequence 5′→3′"]


def test_the_insert_route_leaves_the_primer_alone(screen, leader_vector):
    """The same construct, but the insert you supply carries the bases."""

    from cloneone.services.reading_frame import IN_FRAME

    panel = _prepare_against_leader(screen, leader_vector)
    panel.insert_fix_button.click()
    assert panel.frame_check.status == IN_FRAME
    assert panel.primer_rows[0]["Frame bases"] == "none"
    assert panel.frame_bases  # still in the prepared product


def test_both_routes_build_the_same_construct(screen, leader_vector, qtbot, library):
    panel = _prepare_against_leader(screen, leader_vector)
    panel.primer_fix_button.click()
    panel.digest_button.click()
    by_primer = panel.construct.sequence

    second = CdsExpressionScreen(library, item_id=screen.item_id)
    qtbot.addWidget(second)
    other = _prepare_against_leader(second, leader_vector)
    other.insert_fix_button.click()
    other.digest_button.click()
    assert other.construct.sequence == by_primer


def test_a_gene_already_in_frame_needs_no_bases(screen, library, write_genbank):
    """Three whole codons between the leader and the site: nothing to do."""

    from cloneone.desktop.item_reader import read_item
    from cloneone.services.reading_frame import IN_FRAME

    sequence, features = _leader_vector("GGGCCC")
    write_genbank(
        library.root / "P/GOI/inframe.gb", sequence, topology="circular", features=features
    )
    library.scan()
    record = library.index.by_path("P/GOI/inframe.gb")
    document = read_item(library.root / record.rel_path).documents[0]
    panel = _prepare_against_leader(screen, (record, document))
    assert panel.frame_check.status == IN_FRAME
    assert panel.frame_check.bases_to_add == 0
    assert not hasattr(panel, "primer_fix_button")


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
