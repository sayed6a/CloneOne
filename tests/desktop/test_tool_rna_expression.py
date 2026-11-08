"""RNA Expression Cloning as a native screen, against the web page."""

from pathlib import Path

import pytest

from cloneone import desktop_bridge as bridge
from cloneone.core.contracts import MoleculeType
from cloneone.desktop.item_reader import read_item
from cloneone.desktop.tools.rna_expression import RnaExpressionScreen
from cloneone.services.rna_analysis import RNA_SOURCE_TAXA, rna_category_options
from cloneone.services.rna_expression import (
    RNA_CLONING_METHODS,
    RNA_OBJECTIVES,
    RNA_TERMINATOR_MODES,
    RNAExpressionRequest,
    cassette_fasta,
    plan_rna_expression,
    restriction_plan_rows,
    rna_expression_plan_csv,
    vector_architecture_rows,
    vector_fragment_rows,
)

ROOT = Path(__file__).resolve().parents[2]
TOKEN = "desktop-test-token"

TRNA = "GGGCGTGTGGCGTAGTCGGTAGCGCGCTCCCTTAGCATGGGAGAGGTCTCCGGTTCGATTCCGGACTCGTCCA"
GENE = "ACGT" * 25 + TRNA + "ACGT" * 25
# One NcoI site and one XhoI site, and nothing else either enzyme cuts.
VECTOR = ("AGCT" * 40) + "CCATGG" + ("TTAG" * 40) + "CTCGAG" + ("GACT" * 60)
VECTOR_FEATURES = (
    ("promoter", 10, 40, 1, "T7 promoter"),
    ("terminator", 500, 530, 1, "T7 terminator"),
)


@pytest.fixture(autouse=True)
def desktop_env(library, monkeypatch):
    monkeypatch.setenv(bridge.ENV_DESKTOP, "1")
    monkeypatch.setenv(bridge.ENV_TOKEN, TOKEN)
    monkeypatch.setenv(bridge.ENV_ROOT, str(library.root))


@pytest.fixture
def gene_item(library, write_genbank):
    project = library.create_project("P")
    folder = library.create_folder(project, "RNA")
    write_genbank(
        library.root / folder / "trna.gb",
        GENE,
        features=(("tRNA", 100, 100 + len(TRNA), 1, "tRNA-Ala"),),
    )
    write_genbank(
        library.root / folder / "vector.gb",
        VECTOR,
        topology="circular",
        features=VECTOR_FEATURES,
    )
    library.scan()
    return library.index.by_path(f"{folder}/trna.gb")


@pytest.fixture
def vector_document(library, gene_item):
    record = library.index.by_path("P/RNA/vector.gb")
    return record, read_item(library.root / record.rel_path).documents[0]


@pytest.fixture
def screen(qtbot, library, gene_item):
    widget = RnaExpressionScreen(library, item_id=gene_item.item_id)
    qtbot.addWidget(widget)
    return widget


def _plan_csv(envelope) -> list[str]:
    """The plan CSV without the web page's cache key.

    "Parent Fingerprint" identifies a Streamlit session's inputs so the page
    can drop stale results. A native screen holds its state in its widgets and
    records no such key, so it cannot match and is not part of the science.
    """

    return [
        line
        for line in rna_expression_plan_csv(envelope).splitlines()
        if not line.startswith("Parent Fingerprint,")
    ]


def _run(widget, qtbot):
    with qtbot.waitSignal(widget.runFinished, timeout=120000):
        widget.run_bar.button.click()


def _cassette(widget, qtbot):
    _run(widget, qtbot)
    widget._finalize_cassette()
    return widget.cassette


def _clone(widget, qtbot, vector_document):
    """Carry one RNA cassette through restriction cloning to a final construct."""

    _cassette(widget, qtbot)
    record, document = vector_document
    panel = widget.cloning_panel
    panel.set_vector(document, record.item_id, record.name)
    panel.action_button.click()
    panel.digest_button.click()
    panel.ligate_button.click()
    return panel


# -- choosing the RNA ------------------------------------------------------


def test_the_choices_are_the_services_choices(screen):
    taxa = [screen.taxon_box.itemText(i) for i in range(screen.taxon_box.count())]
    assert taxa == list(RNA_SOURCE_TAXA)
    objectives = [screen.objective_box.itemText(i) for i in range(screen.objective_box.count())]
    assert objectives == list(RNA_OBJECTIVES)
    # The category list follows the chosen taxon.
    screen.taxon_box.setCurrentIndex(taxa.index("Mammal"))
    classes = [screen.class_box.itemText(i) for i in range(screen.class_box.count())]
    assert classes == list(rna_category_options("Mammal"))


def test_an_annotated_rna_feature_is_found_and_extracted(screen):
    assert screen.scope_box.currentIndex() == 1
    assert [screen.feature_box.itemText(i) for i in range(screen.feature_box.count())] == [
        f"tRNA-Ala · 101–{100 + len(TRNA)}"
    ]
    assert screen.resolved is not None
    assert screen.resolved["dna_insert"] == TRNA
    assert "RNA feature" in screen.basis_label.text()
    assert screen.run_bar.button.isEnabled()


def test_the_whole_record_can_be_used_instead(screen):
    """Without a feature to read the strand from, the strand must be stated."""

    screen.scope_box.setCurrentIndex(0)
    assert screen.resolved is None
    assert "Specify the intended strand" in screen.run_bar.status_label.text()
    assert not screen.flank5_spin.isVisibleTo(screen)

    screen.orientation_box.setCurrentIndex(0)
    assert screen.resolved["dna_insert"] == GENE
    assert screen.run_bar.button.isEnabled()


def test_a_precursor_flank_lengthens_the_extracted_rna(screen):
    screen.flank5_spin.setValue(12)
    screen.flank3_spin.setValue(9)
    assert len(screen.resolved["dna_insert"]) == len(TRNA) + 21


def test_the_annotation_evidence_is_reported_apart_from_the_choice(screen):
    assert "RNA evidence:" in screen.evidence_label.text()
    assert screen.classification["rna_class"] == "tRNA"
    # The chosen category defaults to the uncertain one, so the difference is said out loud.
    assert screen.manual_override()
    assert "recorded separately" in screen.evidence_label.text()


def test_a_protein_item_is_refused(qtbot, library, desktop_env):
    project = library.create_project("Q")
    folder = library.create_folder(project, "Proteins")
    (library.root / folder / "p.faa").write_text(">p\nMLLQPWIRSEFYH\n")
    library.scan()
    record = library.index.by_path(f"{folder}/p.faa")
    widget = RnaExpressionScreen(library, item_id=record.item_id)
    qtbot.addWidget(widget)
    assert not widget.run_bar.button.isEnabled()
    assert "DNA or RNA" in widget.run_bar.status_label.text()


# -- the plan and the cassette --------------------------------------------


def test_the_plan_is_the_services_plan(screen, qtbot):
    settings = screen.read_settings()
    _run(screen, qtbot)
    expected = plan_rna_expression(RNAExpressionRequest(**settings))
    assert screen.result.results["polymerase"] == expected.results["polymerase"]
    assert screen.result.results["components"] == expected.results["components"]
    assert screen.result.results["vector_requirements"] == expected.results["vector_requirements"]
    assert screen.shown_sections() == ["Planned expression architecture"]
    assert dict(screen.metrics.pairs())["RNA insert"] == f"{len(TRNA):,} bp"


def test_the_cassette_is_assembled_from_the_resolved_rna(screen, qtbot):
    cassette = _cassette(screen, qtbot)
    assert cassette.sequence == TRNA
    assert cassette.annotations["rna_input_orientation"] == screen.orientation()
    assert cassette.annotations["vector_promoter_terminator_not_bundled"]
    assert "Save RNA cassette as FASTA to library" in [
        button.text() for button in screen.save_buttons()
    ]


def test_a_chosen_terminator_must_be_supplied(screen, qtbot):
    _run(screen, qtbot)
    screen.terminator_box.setCurrentIndex(screen.terminator_box.findData(RNA_TERMINATOR_MODES[2]))
    assert screen.terminator_text.isVisibleTo(screen.cassette_group)
    screen._finalize_cassette()
    assert screen.cassette is None
    assert "before finalizing" in screen.cassette_notice.text()


def test_the_plan_csv_and_cassette_fasta_are_the_service_files(screen, qtbot):
    _cassette(screen, qtbot)
    saved = []
    screen.resultProduced.connect(lambda output, ids: saved.append(output))
    screen.save_button("Save RNA expression plan as CSV to library").click()
    assert saved[-1].data.decode() == rna_expression_plan_csv(screen.result)
    screen.save_button("Save RNA cassette as FASTA to library").click()
    assert saved[-1].data.decode() == cassette_fasta(screen.cassette)


# -- the cloning stage -----------------------------------------------------


def test_the_cloning_stage_waits_for_a_vector(screen, qtbot):
    _cassette(screen, qtbot)
    panel = screen.cloning_panel
    methods = [panel.method_box.itemText(i) for i in range(panel.method_box.count())]
    assert methods == list(RNA_CLONING_METHODS)
    assert not panel.action_button.isEnabled()
    assert "Choose the expression vector" in panel.notice.text()


def test_the_vector_architecture_is_the_services_rows(screen, qtbot, vector_document):
    _cassette(screen, qtbot)
    record, document = vector_document
    panel = screen.cloning_panel
    panel.set_vector(document, record.item_id, record.name)
    rows = [
        panel.architecture_table.row_at(index)
        for index in range(panel.architecture_table.row_count())
    ]
    assert rows == vector_architecture_rows(document, screen.result.results["vector_requirements"])
    assert {row["Feature"] for row in rows} >= {"T7 promoter", "T7 terminator"}


def test_restriction_cloning_checks_the_sites_before_preparing(screen, qtbot, vector_document):
    _cassette(screen, qtbot)
    record, document = vector_document
    panel = screen.cloning_panel
    panel.set_vector(document, record.item_id, record.name)
    rows = [panel.plan_table.row_at(i) for i in range(panel.plan_table.row_count())]
    assert [row["Enzyme"] for row in rows] == ["NcoI", "XhoI"]
    assert all(row["Vector sites (required 1)"] == 1 for row in rows)
    assert all(row["Internal cassette sites (required 0)"] == 0 for row in rows)
    assert panel.action_button.isEnabled()


def test_a_single_site_vector_is_refused_with_the_engines_message(
    screen, qtbot, library, write_genbank, desktop_env
):
    _cassette(screen, qtbot)
    folder = "P/RNA"
    # Two NcoI sites: the engine cannot place a directional insert.
    write_genbank(
        library.root / folder / "twice.gb",
        ("AGCT" * 20) + "CCATGG" + ("TTAG" * 20) + "CCATGG" + ("GACT" * 20),
        topology="circular",
    )
    library.scan()
    record = library.index.by_path(f"{folder}/twice.gb")
    document = read_item(library.root / record.rel_path).documents[0]
    panel = screen.cloning_panel
    panel.set_vector(document, record.item_id, record.name)
    assert not panel.action_button.isEnabled()
    assert panel.notice.level() == "error"


def test_a_linear_vector_cannot_be_ligated(screen, qtbot, library, write_genbank, desktop_env):
    _cassette(screen, qtbot)
    write_genbank(library.root / "P/RNA/linear.gb", VECTOR, topology="linear")
    library.scan()
    record = library.index.by_path("P/RNA/linear.gb")
    document = read_item(library.root / record.rel_path).documents[0]
    panel = screen.cloning_panel
    panel.set_vector(document, record.item_id, record.name)
    assert not panel.action_button.isEnabled()
    assert "circular vector" in panel.notice.text()


def test_restriction_cloning_reaches_a_final_construct(screen, qtbot, vector_document):
    panel = _clone(screen, qtbot, vector_document)
    assert panel.prepared_check.valid
    assert panel.digest.success
    assert [
        row["Fragment"]
        for row in (panel.fragment_table.row_at(i) for i in range(panel.fragment_table.row_count()))
    ] == [row["Fragment"] for row in vector_fragment_rows(panel.digest)]
    assert panel.construct is not None and panel.construct.success
    assert panel.construct.metadata["review_kind"] == "rna"
    assert panel.construct.metadata["goi_name"] == screen.cassette.name
    assert [row["Primer"] for row in panel.primer_rows][:2] == ["RNA-For", "RNA-Rev"]


def test_the_restriction_rows_are_the_services_rows(screen, qtbot, vector_document):
    _cassette(screen, qtbot)
    record, document = vector_document
    panel = screen.cloning_panel
    panel.set_vector(document, record.item_id, record.name)
    from cloning_workflow_tools import validate_restriction_plan

    plan = panel.restriction_plan()
    check = validate_restriction_plan(
        document.sequence, screen.cassette.sequence, plan["left"], plan["right"], plan["mode"], True
    )
    rows = [panel.plan_table.row_at(i) for i in range(panel.plan_table.row_count())]
    assert rows == restriction_plan_rows(
        document.sequence, panel.enzymes(), check, mode=plan["mode"], circular=True
    )


def test_gibson_assembly_prepares_its_own_product(screen, qtbot, vector_document):
    _cassette(screen, qtbot)
    record, document = vector_document
    panel = screen.cloning_panel
    panel.set_vector(document, record.item_id, record.name)
    panel.method_box.setCurrentIndex(panel.method_box.findData("Gibson Assembly"))
    assert panel.overlap_spin.isVisibleTo(panel)
    assert not panel.left_box.isVisibleTo(panel)
    panel.action_button.click()
    assert panel.candidate is not None and panel.candidate.success
    assert [row["Primer"] for row in panel.primer_rows] == [
        "RNA cassette forward",
        "RNA cassette reverse",
    ]
    panel.assemble_button.click()
    assert panel.construct is not None and panel.construct.success


# -- the final construct validation stage ---------------------------------


def test_the_review_stage_opens_on_the_finished_construct(screen, qtbot, vector_document):
    panel = _clone(screen, qtbot, vector_document)
    review = screen.review_panel
    assert review is not None and review.rna
    assert review.construct.sequence == panel.construct.sequence
    assert not review.stale and review.ready()
    assert review.checks_table.row_count() > 0
    assert review.transcript_box.text() == TRNA.replace("T", "U")
    # An RNA review translates nothing: the reading frame and code are hidden.
    assert not review.frame_box.isVisibleTo(review)
    assert not review.code_box.isVisibleTo(review)


def test_editing_the_dna_holds_the_findings_back_until_it_is_rechecked(
    screen, qtbot, vector_document
):
    _clone(screen, qtbot, vector_document)
    review = screen.review_panel
    before = review.checks_table.row_count()
    review.editor.setPlainText(review.editor.toPlainText() + "\nAAAA")
    assert review.stale
    assert not review.ready()
    assert not review.map_button.isEnabled()
    review.refresh_translation()
    assert not review.stale
    assert len(review.construct.sequence) == len(screen.review_panel.original.sequence) + 4
    assert review.checks_table.row_count() == before
    # The edit can be taken back.
    review.undo_button.click()
    assert review.construct.sequence == review.original.sequence


def test_unreadable_dna_is_refused_in_the_engines_words(screen, qtbot, vector_document):
    _clone(screen, qtbot, vector_document)
    review = screen.review_panel
    review.editor.setPlainText("ACGT ZZZZ")
    review.refresh_translation()
    assert review.editor_error
    assert review.editor_notice.level() == "error"
    assert not review.ready()


def test_an_added_feature_appears_in_the_annotation_table(screen, qtbot, vector_document):
    _clone(screen, qtbot, vector_document)
    review = screen.review_panel
    before = review.features_table.row_count()
    review.new_label.setText("test marker")
    review.new_start.setValue(5)
    review.new_end.setValue(40)
    review.add_feature_button.click()
    assert review.features_table.row_count() == before + 1
    names = {
        review.features_table.row_at(index)["Name"]
        for index in range(review.features_table.row_count())
    }
    assert "test marker" in names


def test_the_exports_need_the_acknowledgement(screen, qtbot, vector_document):
    _clone(screen, qtbot, vector_document)
    review = screen.review_panel
    assert not review.map_button.isEnabled()
    assert not review.export_buttons["fasta"].isEnabled()
    review.ack_check.setChecked(True)
    assert review.map_button.isEnabled()
    assert review.export_buttons["fasta"].isEnabled()
    # The illustration can only be saved once it has been drawn.
    assert not review.export_buttons["tiff"].isEnabled()


def test_the_three_exports_are_the_service_exports(screen, qtbot, vector_document):
    _clone(screen, qtbot, vector_document)
    review = screen.review_panel
    review.ack_check.setChecked(True)
    saved = []
    screen.resultProduced.connect(lambda output, ids: saved.append(output))
    expected = review.exports()
    review.export_buttons["fasta"].click()
    assert saved[-1].data.decode() == expected["fasta"]
    review.export_buttons["genbank"].click()
    assert saved[-1].data.decode() == expected["genbank"]
    review.map_button.click()
    assert review.map_artifacts is not None
    review.export_buttons["tiff"].click()
    assert saved[-1].data == review.map_artifacts["tiff"]
    assert saved[-1].file_name.endswith("_circular.tiff")


def test_the_construct_can_be_opened_in_another_tool(screen, qtbot, vector_document):
    _clone(screen, qtbot, vector_document)
    handed = []
    screen.handoffRequested.connect(lambda route, payload: handed.append((route, payload)))
    screen.handoff_button.click()
    route, payload = handed[0]
    assert route == "plasmid-map"
    assert payload["document"].sequence == screen.construct.sequence
    assert payload["document"].molecule_type is MoleculeType.DNA
    assert payload["input_ids"] == screen.input_ids()


def test_both_screens_plan_and_assemble_the_same_cassette(library, gene_item, qtbot):
    """The same tRNA gene, the same defaults, both ways."""

    from streamlit.testing.v1 import AppTest

    app = AppTest.from_file(str(ROOT / "tests" / "desktop_engine_app.py"), default_timeout=300)
    app.session_state["desktop_route_fixture"] = "rna-expression-cloning"
    app.query_params["token"] = TOKEN
    app.query_params["item"] = gene_item.item_id
    app.run()
    assert not app.exception
    app.button(key="rna_expression_plan_run_v130").click().run()
    assert not app.exception
    web_plan = app.session_state["rna_expression_plan_v130"]
    app.button(key="rna_expression_cassette_build_v130").click().run()
    assert not app.exception
    web_cassette = app.session_state["rna_expression_cassette_v130"]

    screen = RnaExpressionScreen(library, item_id=gene_item.item_id)
    qtbot.addWidget(screen)
    # The two pages open on a different default host; parity is about the
    # same inputs, so the web page's host is chosen here too.
    hosts = screen.host_selector.host_box
    hosts.setCurrentIndex(hosts.findText(web_plan.settings["host"]))
    cassette = _cassette(screen, qtbot)

    assert screen.read_settings()["host"] == web_plan.settings["host"]
    assert screen.result.results["polymerase"] == web_plan.results["polymerase"]
    assert screen.result.results["components"] == web_plan.results["components"]
    assert screen.result.results["vector_requirements"] == web_plan.results["vector_requirements"]
    assert screen.result.warnings == web_plan.warnings
    assert _plan_csv(screen.result) == _plan_csv(web_plan)
    assert cassette.sequence == web_cassette.sequence
    assert cassette.name == web_cassette.name
    assert cassette_fasta(cassette) == cassette_fasta(web_cassette)
    assert cassette.annotations["mature_rna"] == web_cassette.annotations["mature_rna"]
    assert (
        cassette.annotations["intended_rna_transcript"]
        == web_cassette.annotations["intended_rna_transcript"]
    )


def test_the_digest_figure_survives_its_html_wrapper(screen, qtbot, vector_document):
    """The engines wrap a drawing in HTML; the figure must still show the drawing."""

    panel = _clone(screen, qtbot, vector_document)
    assert panel.digest_figure.svg().startswith("<div")
    assert panel.digest_figure.drawing(panel.digest_figure.svg()).startswith("<svg")
    assert panel.digest_figure.stack.currentWidget() is panel.digest_figure.view
