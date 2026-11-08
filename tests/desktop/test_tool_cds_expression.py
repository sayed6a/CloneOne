"""CDS Expression Cloning as a native screen: the GOI Optimization stage."""

from pathlib import Path

import pytest

from cloneone import desktop_bridge as bridge
from cloneone.desktop.tools.cds_expression import CdsExpressionScreen
from cloneone.services.expression import (
    C_TAG_STOP_WARNING,
    CODON_STRATEGY_LABELS,
    DEFAULT_AVOID_SITES,
    FINAL_STOP_CHOICES,
    START_CODON_ACTIONS,
    buffer_guidance_rows,
    codon_strategy_for,
    expression_risk_rows,
    optimization_metric_rows,
    protein_property_metrics,
    run_expression_design,
)
from cloneone.services.expression_preflight import inspect_expression_input
from cloning_workflow_tools import validate_restriction_plan
from expression_architecture import DONOR_GROUPS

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


def _run(widget, qtbot):
    with qtbot.waitSignal(widget.runFinished, timeout=120000):
        widget.run_bar.button.click()


def test_the_choices_are_the_services_choices(screen):
    donors = [screen.donor_box.itemText(i) for i in range(screen.donor_box.count())]
    assert donors == list(DONOR_GROUPS)
    starts = [screen.start_box.itemText(i) for i in range(screen.start_box.count())]
    assert starts == list(START_CODON_ACTIONS)
    strategies = [screen.strategy_box.itemText(i) for i in range(screen.strategy_box.count())]
    assert strategies == list(CODON_STRATEGY_LABELS)
    stops = [screen.final_stop_box.itemText(i) for i in range(screen.final_stop_box.count())]
    assert stops == list(FINAL_STOP_CHOICES)
    assert set(screen.avoid_sites()) == set(DEFAULT_AVOID_SITES)
    assert screen.strategy_box.currentData() == "Balanced optimization"


def test_the_opened_cds_is_read_and_named(screen):
    assert screen.goi_name() == "KanR"
    assert len(screen.sequence()) == len(KANR)
    assert "already begins with ATG" in screen.start_note.text()
    assert screen.remove_stop_check.isEnabled()  # KanR ends in TAA
    assert screen.transition_label.text()
    assert screen.blockers() == []
    assert screen.run_bar.button.isEnabled()


def test_a_cds_needs_a_name(screen):
    screen.goi_name_field.clear()
    assert any("gene name" in text for text in screen.blockers())
    assert not screen.run_bar.button.isEnabled()


def test_a_sequence_that_is_not_a_cds_is_refused(qtbot, library, write_genbank, desktop_env):
    project = library.create_project("Q")
    folder = library.create_folder(project, "GOI")
    write_genbank(library.root / folder / "partial.gb", "ATGAAAC")  # not a multiple of three
    library.scan()
    record = library.index.by_path(f"{folder}/partial.gb")
    widget = CdsExpressionScreen(library, item_id=record.item_id)
    qtbot.addWidget(widget)
    assert any("divisible by 3" in text for text in widget.blockers())
    assert not widget.run_bar.button.isEnabled()


def test_a_c_terminal_tag_needs_the_stop_removed(screen):
    if screen.c_list.count() == 0:
        pytest.skip("this host offers no C-terminal component")
    screen.c_list.item(0).setSelected(True)
    assert C_TAG_STOP_WARNING in screen.blockers()
    assert screen.component_notice.level() == "warning"
    screen.remove_stop_check.setChecked(True)
    assert C_TAG_STOP_WARNING not in screen.blockers()


def test_strong_optimization_says_so_before_it_runs(screen):
    screen.strategy_box.setCurrentIndex(screen.strategy_box.findData("Strong optimization"))
    assert screen.strategy_notice.level() == "warning"
    assert "largest synonymous change set" in screen.strategy_notice.text()
    assert screen.read_settings().codon_strategy == codon_strategy_for("Strong optimization")


def test_the_preflight_is_the_services_preflight(screen):
    preflight = screen.run_preflight()
    expected = inspect_expression_input(
        KANR,
        donor_group=screen.donor_group(),
        recipient=screen.host_selector.recipient(),
        source_record=screen.source_record,
    )
    assert preflight["blockers"] == expected["blockers"]
    assert preflight["scope"] == expected["scope"]


def test_optimizing_gives_the_services_design(screen, qtbot):
    settings = screen.read_settings()
    _run(screen, qtbot)
    expected = run_expression_design(settings)
    assert screen.result.optimization.optimized == expected.optimization.optimized
    assert screen.result.optimization.protein_unchanged
    assert screen.metrics.pairs() == protein_property_metrics(screen.result.assessment)
    assert [
        screen.risk_table.row_at(index) for index in range(screen.risk_table.row_count())
    ] == expression_risk_rows(screen.result.assessment)
    assert [
        screen.buffer_table.row_at(index) for index in range(screen.buffer_table.row_count())
    ] == buffer_guidance_rows(screen.result.buffer_guidance)
    assert [
        screen.optimization_table.row_at(index)
        for index in range(screen.optimization_table.row_count())
    ] == optimization_metric_rows(screen.result.design, screen.result.optimization)


def test_the_screen_opens_on_the_final_sequence_only(screen, qtbot):
    _run(screen, qtbot)
    assert screen.shown_sections() == ["Final coding sequence"]
    assert "Modification log" in screen._sections
    assert "Purification guide" in screen._sections
    assert screen.optimized_box.text() == screen.result.optimization.optimized


def test_the_exports_are_the_optimized_goi_and_its_report(screen, qtbot):
    _run(screen, qtbot)
    saved = []
    screen.resultProduced.connect(lambda output, ids: saved.append(output))
    screen.save_button("Save optimized GOI as FASTA to library").click()
    assert saved[-1].data.decode().splitlines()[1] == screen.result.optimization.optimized
    assert saved[-1].file_name == "KanR_optimize_goi.fasta"
    screen.save_button("Save GOI expression report (.zip) to library").click()
    assert saved[-1].data[:2] == b"PK"  # a zip archive
    assert saved[-1].file_name == "KanR_expression_report.zip"


def test_an_rna_gene_is_sent_to_the_other_workflow(qtbot, library, write_genbank, desktop_env):
    """GOI Optimization does not optimize functional RNA; it says so."""

    trna = "GGGCGTGTGGCGTAGTCGGTAGCGCGCTCCCTTAGCATGGGAGAGGTCTCCGGTTCGATTCCGGACTCGTCCA"
    project = library.create_project("R")
    folder = library.create_folder(project, "RNA")
    write_genbank(
        library.root / folder / "trna.gb", trna, features=(("tRNA", 0, len(trna), 1, "tRNA-Ala"),)
    )
    library.scan()
    record = library.index.by_path(f"{folder}/trna.gb")
    widget = CdsExpressionScreen(library, item_id=record.item_id)
    qtbot.addWidget(widget)
    assert widget.is_rna_like()
    assert "RNA Expression Cloning" in widget.notice.text()


def test_both_screens_optimize_the_same_gene(library, goi_item, qtbot):
    """The same CDS and the same settings, in the workbench and on the Mac screen."""

    from streamlit.testing.v1 import AppTest

    app = AppTest.from_file(str(ROOT / "tests" / "desktop_engine_app.py"), default_timeout=300)
    app.session_state["desktop_route_fixture"] = "cds-expression-cloning"
    app.query_params["token"] = TOKEN
    app.query_params["item"] = goi_item.item_id
    app.session_state["expr_cds"] = KANR
    app.session_state["expr_goi_name_v293"] = "KanR"
    app.run()
    assert not app.exception
    # The page recomputes the suggested gene name from the sequence, so the
    # name is typed into its field rather than pre-seeded in session state.
    app.text_input(key="expr_goi_name_v293").set_value("KanR").run()
    app.button(key="run_expression_v210").click().run()
    assert not app.exception
    assert not [error.value for error in app.error]
    web_design = app.session_state["expr_design_v22"]
    web_opt = app.session_state["expr_opt_v22"]
    web_assess = app.session_state["expr_assess_v22"]

    screen = CdsExpressionScreen(library, item_id=goi_item.item_id)
    qtbot.addWidget(screen)
    hosts = screen.host_selector.host_box
    hosts.setCurrentIndex(hosts.findText(app.session_state["expr_host_selected_v22"]))
    _run(screen, qtbot)

    assert screen.result.optimization.optimized == web_opt.optimized
    assert screen.result.design.preoptimization_cds == web_design.preoptimization_cds
    assert protein_property_metrics(screen.result.assessment) == protein_property_metrics(
        web_assess
    )
    assert expression_risk_rows(screen.result.assessment) == expression_risk_rows(web_assess)
    assert optimization_metric_rows(
        screen.result.design, screen.result.optimization
    ) == optimization_metric_rows(web_design, web_opt)


# -- the GOI Cloning stage -------------------------------------------------

VECTOR = ("AGCT" * 60) + "CCATGG" + ("TTAG" * 60) + "CTCGAG" + ("GACT" * 80)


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
    _run(screen, qtbot)
    record, document = vector_document
    panel = screen.cloning_panel
    panel.set_vector(document, record.item_id, record.name)
    return panel


def test_the_cloning_stage_takes_the_optimized_goi(screen, qtbot):
    _run(screen, qtbot)
    panel = screen.cloning_panel
    assert panel.raw_insert() == screen.result.optimization.optimized
    assert panel.insert_name() == "KanR"
    assert "Optimized GOI" in panel.insert_label.text()
    assert not panel.action_button.isEnabled()
    assert "valid vector and GOI" in panel.notice.text()


def test_the_cloning_methods_are_the_services_methods(screen, qtbot):
    from cloneone.services.cloning_tables import CLONING_METHODS

    _run(screen, qtbot)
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
    _run(screen, qtbot)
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
