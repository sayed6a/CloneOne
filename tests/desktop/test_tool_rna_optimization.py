"""RNA Gene Optimization as a native screen, against the web page."""

from pathlib import Path

import pytest

from cloneone import desktop_bridge as bridge
from cloneone.core.contracts import MoleculeType
from cloneone.desktop.item_reader import read_item
from cloneone.desktop.tools.rna_optimization import RnaOptimizationScreen
from cloneone.services.rna_analysis import RNA_SOURCE_TAXA, rna_category_options
from cloneone.services.rna_expression import (
    RNA_OBJECTIVES,
    RNA_TERMINATOR_MODES,
    RNAExpressionRequest,
    cassette_fasta,
    plan_rna_expression,
    rna_expression_plan_csv,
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
    widget = RnaOptimizationScreen(library, item_id=gene_item.item_id)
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
    (library.root / folder / "p.faa").write_text(">p\nMLLQPWIRSEFYH\n", encoding="utf-8")
    library.scan()
    record = library.index.by_path(f"{folder}/p.faa")
    widget = RnaOptimizationScreen(library, item_id=record.item_id)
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


# -- the final construct validation stage ---------------------------------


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

    screen = RnaOptimizationScreen(library, item_id=gene_item.item_id)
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


# -- the way on to cloning -------------------------------------------------


def test_the_prepared_cassette_is_handed_to_rna_cds(screen, qtbot):
    """The tool prepares the cassette; RNA CDS clones it."""

    cassette = _cassette(screen, qtbot)
    assert screen.handoff_button.text() == "Clone this cassette in RNA CDS"
    with qtbot.waitSignal(screen.handoffRequested) as blocker:
        screen.handoff_button.click()
    route, payload = blocker.args
    assert route == "rna-expression-cloning"
    document = payload["document"]
    assert document.sequence == cassette.sequence
    assert document.molecule_type is MoleculeType.DNA
    assert "not saved yet" in payload["label"]


def test_the_cassette_saves_its_annotations_too(screen, qtbot):
    """A FASTA keeps the bases; the GenBank keeps what RNA CDS validates."""

    saved = []
    screen.resultProduced.connect(lambda output, _ids: saved.append(output))
    cassette = _cassette(screen, qtbot)
    screen.save_button("Save RNA cassette as GenBank to library").click()
    text = saved[-1].data.decode()
    assert saved[-1].file_name.endswith(".gb")
    assert "LOCUS" in text
    for feature in cassette.features:
        label = str(feature.get("label") or "")
        if label:
            assert label in text
