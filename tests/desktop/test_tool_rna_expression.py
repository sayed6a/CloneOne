"""RNA CDS as a native screen: cloning a prepared RNA cassette."""

from pathlib import Path

import pytest

from cloneone import desktop_bridge as bridge
from cloneone.core.contracts import MoleculeType
from cloneone.desktop.item_reader import read_item
from cloneone.desktop.tools.rna_expression import RnaExpressionScreen
from cloneone.desktop.tools.rna_optimization import RnaOptimizationScreen
from cloneone.services.rna_expression import (
    RNA_CLONING_METHODS,
    restriction_plan_rows,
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
def cassette_item(qtbot, library, gene_item, write_genbank):
    """A cassette prepared by RNA Gene Optimization and kept in the library.

    The two tools meet here: what one prepares is what the other clones.
    """

    optimizer = RnaOptimizationScreen(library, item_id=gene_item.item_id)
    qtbot.addWidget(optimizer)
    with qtbot.waitSignal(optimizer.runFinished, timeout=120000):
        optimizer.run_bar.button.click()
    optimizer._finalize_cassette()
    cassette = optimizer.cassette
    write_genbank(
        library.root / "Sequence Library/P/RNA/cassette.gb",
        cassette.sequence,
        features=[
            (
                str(feature.get("type") or "misc_feature"),
                int(feature.get("start") or 0),
                int(feature.get("end") or 0),
                int(feature.get("strand") or 1),
                str(feature.get("label") or ""),
            )
            for feature in cassette.features
        ],
    )
    library.scan()
    return library.index.by_path("Sequence Library/P/RNA/cassette.gb")


@pytest.fixture
def vector_document(library, gene_item):
    record = library.index.by_path("Sequence Library/P/RNA/vector.gb")
    return record, read_item(library.root / record.rel_path).documents[0]


@pytest.fixture
def screen(qtbot, library, cassette_item):
    widget = RnaExpressionScreen(library, item_id=cassette_item.item_id)
    qtbot.addWidget(widget)
    return widget


def _clone(widget, vector_document):
    """Carry the loaded cassette through restriction cloning to a construct."""

    record, document = vector_document
    panel = widget.cloning_panel
    panel.set_vector(document, record.item_id, record.name)
    panel.action_button.click()
    panel.digest_button.click()
    panel.ligate_button.click()
    return panel


# Reading the finished construct is Final Construct Annotation's work, so the
# cloning screen does not show the review panel. What a cloning run produces
# must still stand up to that reading, so these tests load the panel on the
# construct exactly as that tool does.
_PANELS = []


def _review(screen):
    from cloneone.desktop.tools.construct_review import ConstructReviewPanel

    construct = screen.cloning_panel.construct
    assert construct is not None and construct.success
    panel = ConstructReviewPanel(rna=True)
    panel.saveRequested.connect(
        lambda output: screen.resultProduced.emit(output, screen.input_ids())
    )
    _PANELS.append(panel)
    panel.load(construct, circular=(construct.metadata or {}).get("topology") == "circular")
    return panel


# -- the cassette this tool starts from ------------------------------------


def test_the_cloning_stage_opens_on_the_loaded_cassette(screen, cassette_item):
    """No planning here: the cassette is taken as it was prepared."""

    assert screen.needs_run is False
    assert screen.cloning_panel is not None
    assert screen.cassette.sequence == screen.document.sequence
    assert screen.cloning_panel.cassette.sequence == screen.document.sequence
    assert screen.cloning_panel.plan is None
    assert "RNA Gene Optimization" in screen.notice.text()


# -- the cloning stage -----------------------------------------------------


def test_the_cloning_stage_waits_for_a_vector(screen, qtbot):
    panel = screen.cloning_panel
    methods = [panel.method_box.itemText(i) for i in range(panel.method_box.count())]
    assert methods == list(RNA_CLONING_METHODS)
    assert not panel.action_button.isEnabled()
    assert "Choose the expression vector" in panel.notice.text()


def test_the_vector_architecture_is_the_services_rows(screen, qtbot, vector_document):
    record, document = vector_document
    panel = screen.cloning_panel
    panel.set_vector(document, record.item_id, record.name)
    rows = [
        panel.architecture_table.row_at(index)
        for index in range(panel.architecture_table.row_count())
    ]
    assert rows == vector_architecture_rows(document, [])
    assert {row["Feature"] for row in rows} >= {"T7 promoter", "T7 terminator"}


def test_restriction_cloning_checks_the_sites_before_preparing(screen, qtbot, vector_document):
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
    folder = "Sequence Library/P/RNA"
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
    write_genbank(library.root / "Sequence Library/P/RNA/linear.gb", VECTOR, topology="linear")
    library.scan()
    record = library.index.by_path("Sequence Library/P/RNA/linear.gb")
    document = read_item(library.root / record.rel_path).documents[0]
    panel = screen.cloning_panel
    panel.set_vector(document, record.item_id, record.name)
    assert not panel.action_button.isEnabled()
    assert "circular vector" in panel.notice.text()


def test_restriction_cloning_reaches_a_final_construct(screen, qtbot, vector_document):
    panel = _clone(screen, vector_document)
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


def test_the_rna_construct_is_offered_as_genbank_as_well_as_fasta(screen, qtbot, vector_document):
    """The cassette's features are mapped onto the construct; FASTA loses them."""

    import io

    from Bio import SeqIO
    from PySide6.QtWidgets import QPushButton

    panel = _clone(screen, vector_document)
    labels = [
        child.text() for child in panel.construct_group.findChildren(QPushButton) if child.text()
    ]
    assert "Save ligated RNA construct as FASTA to library" in labels
    assert "Save annotated RNA construct as GenBank to library" in labels
    saved = []
    panel.saveRequested.connect(saved.append)
    next(
        child
        for child in panel.construct_group.findChildren(QPushButton)
        if child.text() == "Save annotated RNA construct as GenBank to library"
    ).click()
    assert len(saved) == 1 and saved[0].file_name.endswith(".gb")
    record = SeqIO.read(io.StringIO(saved[0].data.decode("utf-8")), "genbank")
    assert str(record.seq).upper() == panel.construct.sequence.upper()
    assert len(record.features) == len(panel.construct.features)
    assert record.features  # the cassette came through annotated, not bare


def test_the_restriction_rows_are_the_services_rows(screen, qtbot, vector_document):
    record, document = vector_document
    panel = screen.cloning_panel
    panel.set_vector(document, record.item_id, record.name)
    from cloneone.legacy.cloning_workflow_tools import validate_restriction_plan

    plan = panel.restriction_plan()
    check = validate_restriction_plan(
        document.sequence, screen.cassette.sequence, plan["left"], plan["right"], plan["mode"], True
    )
    rows = [panel.plan_table.row_at(i) for i in range(panel.plan_table.row_count())]
    assert rows == restriction_plan_rows(
        document.sequence, panel.enzymes(), check, mode=plan["mode"], circular=True
    )


def test_gibson_assembly_prepares_its_own_product(screen, qtbot, vector_document):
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


# -- the review stage ------------------------------------------------------


def test_the_finished_construct_is_read_the_way_annotation_reads_it(screen, qtbot, vector_document):
    panel = _clone(screen, vector_document)
    review = _review(screen)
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
    _clone(screen, vector_document)
    review = _review(screen)
    before = review.checks_table.row_count()
    review.editor.setPlainText(review.editor.toPlainText() + "\nAAAA")
    assert review.stale
    assert not review.ready()
    assert not review.map_button.isEnabled()
    review.refresh_translation()
    assert not review.stale
    assert len(review.construct.sequence) == len(review.original.sequence) + 4
    assert review.checks_table.row_count() == before
    # The edit can be taken back.
    review.undo_button.click()
    assert review.construct.sequence == review.original.sequence


def test_unreadable_dna_is_refused_in_the_engines_words(screen, qtbot, vector_document):
    _clone(screen, vector_document)
    review = _review(screen)
    review.editor.setPlainText("ACGT ZZZZ")
    review.refresh_translation()
    assert review.editor_error
    assert review.editor_notice.level() == "error"
    assert not review.ready()


def test_an_added_feature_appears_in_the_annotation_table(screen, qtbot, vector_document):
    _clone(screen, vector_document)
    review = _review(screen)
    before = review.features_table.row_count()
    review.new_label.setText("test marker")
    review.new_start.setValue(5)
    review.new_end.setValue(40)
    review.add_feature_button.click()
    assert review.features_table.row_count() > before
    names = {
        review.features_table.row_at(index)["Name"]
        for index in range(review.features_table.row_count())
    }
    assert "test marker" in names


def test_the_exports_need_the_acknowledgement(screen, qtbot, vector_document):
    _clone(screen, vector_document)
    review = _review(screen)
    assert not review.map_button.isEnabled()
    assert not review.export_buttons["fasta"].isEnabled()
    review.ack_check.setChecked(True)
    assert review.map_button.isEnabled()
    assert review.export_buttons["fasta"].isEnabled()
    # The illustration can only be saved once it has been drawn.
    assert not review.export_buttons["tiff"].isEnabled()


def test_the_three_exports_are_the_service_exports(screen, qtbot, vector_document):
    _clone(screen, vector_document)
    review = _review(screen)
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
    _clone(screen, vector_document)
    handed = []
    screen.handoffRequested.connect(lambda route, payload: handed.append((route, payload)))
    screen.handoff_button.click()
    route, payload = handed[0]
    assert route == "plasmid-map"
    assert payload["document"].sequence == screen.construct.sequence
    assert payload["document"].molecule_type is MoleculeType.DNA
    assert payload["input_ids"] == screen.input_ids()


def test_the_digest_figure_survives_its_html_wrapper(screen, qtbot, vector_document):
    """The engines wrap a drawing in HTML; the figure must still show the drawing."""

    panel = _clone(screen, vector_document)
    assert panel.digest_figure.svg().startswith("<div")
    assert panel.digest_figure.drawing(panel.digest_figure.svg()).startswith("<svg")
    assert panel.digest_figure.stack.currentWidget() is panel.digest_figure.view


def test_the_plasmid_and_the_cassette_are_loaded_in_their_own_tabs(screen):
    """RNA CDS asks for no sequence of its own: its two tabs do."""

    assert screen.shows_input is False
    assert not screen.input_group.isVisibleTo(screen)
    panel = screen.cloning_panel
    titles = [panel.input_tabs.tabText(i) for i in range(panel.input_tabs.count())]
    assert titles == ["Plasmid/Vector", "RNA cassette"]
    assert panel.choose_vector_button.text() == "Load plasmid/vector"
    assert panel.choose_cassette_button.text() == "Load RNA cassette"
    assert screen.document.name in panel.cassette_label.text()
