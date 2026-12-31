"""Eukaryotic CDS & Transcript Analysis as a native screen, against the web page."""

from pathlib import Path

import pytest
from streamlit.testing.v1 import AppTest

from cloneone import desktop_bridge as bridge
from cloneone.desktop.tools.eukaryotic_sequence import EukaryoticSequenceScreen
from cloneone.services.eukaryotic_analysis import (
    TRANSCRIPT_ALIGNMENT_INPUT_TYPE,
    architecture_rows,
    cds_candidate_rows,
    eukaryotic_sequence_csv,
    inspect_eukaryotic_sequence,
    peptide_product_rows,
    splice_model_rows,
    translate_eukaryotic_candidate,
    ucsc_browser_url,
)

ROOT = Path(__file__).resolve().parents[2]
DESKTOP_APP = ROOT / "tests" / "desktop_engine_app.py"
TOKEN = "desktop-test-token"

EXON_1 = "ATG" + "AAA" * 20 + "CAG"
INTRON = "GT" + "T" * 40 + "AG"
EXON_2 = "GGG" * 5 + "TAA"
GENE = EXON_1 + INTRON + EXON_2


def _write_joined_cds(path: Path) -> Path:
    """A GenBank gene whose CDS is one joined feature of two exons."""

    from Bio import SeqIO
    from Bio.Seq import Seq
    from Bio.SeqFeature import CompoundLocation, FeatureLocation, SeqFeature
    from Bio.SeqRecord import SeqRecord

    record = SeqRecord(Seq(GENE), id="annotated", name="annotated", description="annotated gene")
    record.annotations["molecule_type"] = "DNA"
    record.annotations["topology"] = "linear"
    record.features.append(
        SeqFeature(
            CompoundLocation(
                [
                    FeatureLocation(0, len(EXON_1), strand=1),
                    FeatureLocation(len(EXON_1) + len(INTRON), len(GENE), strand=1),
                ]
            ),
            type="CDS",
            qualifiers={"label": ["annotated CDS"]},
        )
    )
    path.parent.mkdir(parents=True, exist_ok=True)
    SeqIO.write(record, path, "genbank")
    return path


@pytest.fixture
def gene_item(library, monkeypatch):
    project = library.create_project("P")
    folder = library.create_folder(project, "Genes")
    _write_joined_cds(library.root / folder / "annotated_gene.gb")
    library.scan()
    monkeypatch.setenv(bridge.ENV_DESKTOP, "1")
    monkeypatch.setenv(bridge.ENV_TOKEN, TOKEN)
    monkeypatch.setenv(bridge.ENV_ROOT, str(library.root))
    return library.index.by_path(f"{folder}/annotated_gene.gb")


@pytest.fixture
def screen(qtbot, library, gene_item):
    widget = EukaryoticSequenceScreen(library, item_id=gene_item.item_id)
    qtbot.addWidget(widget)
    widget.input_type_box.setCurrentIndex(widget.input_type_box.findData("Annotated genomic DNA"))
    return widget


def _run(widget, qtbot):
    with qtbot.waitSignal(widget.runFinished, timeout=120000):
        widget.run_bar.button.click()


def test_only_the_evidence_the_interpretation_uses_is_offered(screen):
    assert screen.annotation_group.isVisibleTo(screen)
    assert not screen.transcript_group.isVisibleTo(screen)
    screen.input_type_box.setCurrentIndex(
        screen.input_type_box.findData(TRANSCRIPT_ALIGNMENT_INPUT_TYPE)
    )
    assert screen.transcript_group.isVisibleTo(screen)
    assert not screen.annotation_group.isVisibleTo(screen)


def test_aligning_to_a_transcript_needs_the_transcript_first(screen):
    screen.input_type_box.setCurrentIndex(
        screen.input_type_box.findData(TRANSCRIPT_ALIGNMENT_INPUT_TYPE)
    )
    assert not screen.run_bar.button.isEnabled()
    assert "transcript" in screen.run_bar.status_label.text()


def test_the_models_and_candidates_are_the_services_rows(screen, qtbot):
    _run(screen, qtbot)
    expected = inspect_eukaryotic_sequence(screen.document, **screen.read_settings())
    models = expected.results["splice_models"]
    assert [
        screen.model_table.row_at(index) for index in range(screen.model_table.row_count())
    ] == splice_model_rows(models)
    assert [
        screen.architecture_table.row_at(index)
        for index in range(screen.architecture_table.row_count())
    ] == architecture_rows(models)
    assert [
        screen.candidate_table.row_at(index) for index in range(screen.candidate_table.row_count())
    ] == cds_candidate_rows(expected.results["cds_candidates"])
    assert dict(screen.metrics.pairs())["Exons"] == "2"
    assert dict(screen.metrics.pairs())["Introns"] == "1"


def test_the_screen_opens_on_one_section_only(screen, qtbot):
    _run(screen, qtbot)
    assert screen.shown_sections() == ["Exon and intron models"]
    assert "Whole-locus gene model" in screen._sections
    assert "Complete exon and intron coordinate list" in screen._sections


def test_the_gene_model_picture_is_drawn(screen, qtbot):
    _run(screen, qtbot)
    assert screen.model_image.data().startswith(b"\x89PNG")


def test_translation_waits_for_the_button(screen, qtbot):
    _run(screen, qtbot)
    assert screen.protein is None
    assert not screen.protein_box.isVisibleTo(screen)
    assert screen.translate_button.text() == "Translate selected joined CDS"

    screen.translate_button.click()
    candidate = screen.selected_candidate()
    expected = translate_eukaryotic_candidate(
        screen.analysis_document, candidate, genetic_code=screen.genetic_code()
    )
    assert screen.protein.sequence == expected.sequence
    assert candidate["sequence"] == EXON_1 + EXON_2
    assert [
        screen.product_rows_table.row_at(index)
        for index in range(screen.product_rows_table.row_count())
    ] == peptide_product_rows(screen.generated_products)
    assert "Save generated protein as FASTA to library" in [
        button.text() for button in screen.save_buttons()
    ]


def test_changing_the_candidate_drops_the_old_protein(screen, qtbot):
    """A shown protein must always belong to the candidate now selected.

    This gene offers one candidate, so the selection is changed the way the
    combo box changes it: by the slot its signal is wired to.
    """

    _run(screen, qtbot)
    screen.translate_button.click()
    assert screen.protein is not None
    assert screen.protein_box.isVisibleTo(screen)

    screen._show_candidate()
    assert screen.protein is None
    assert screen.generated_products == []
    assert not screen.protein_box.isVisibleTo(screen)
    assert not screen.handoff_row.isVisibleTo(screen)


def test_the_analysis_csv_is_the_service_csv(screen, qtbot):
    _run(screen, qtbot)
    saved = []
    screen.resultProduced.connect(lambda output, ids: saved.append(output))
    screen.save_button("Save sequence analysis as CSV to library").click()
    assert saved[0].data.decode() == eukaryotic_sequence_csv(screen.result)
    # The suggested name follows the record's metadata name, not the file stem.
    assert saved[0].file_name == "annotated_eukaryotic_analysis.csv"
    assert GENE not in saved[0].data.decode()


def test_the_ucsc_link_carries_coordinates_only(screen, qtbot):
    _run(screen, qtbot)
    screen.assembly_field.setText("hg38")
    screen.chromosome_field.setText("chr7")
    screen.locus_start.setValue(10)
    screen.locus_end.setValue(80)
    url = screen.ucsc_url()
    assert url == ucsc_browser_url(assembly="hg38", chromosome="chr7", start=10, end=80)
    assert GENE not in url
    assert EXON_1 not in url


def test_both_screens_read_the_same_gene(library, gene_item, qtbot):
    app = AppTest.from_file(str(DESKTOP_APP), default_timeout=300)
    app.session_state["desktop_route_fixture"] = "eukaryotic-sequence-analysis"
    app.query_params["token"] = TOKEN
    app.query_params["item"] = gene_item.item_id
    app.run()
    assert not app.exception
    app.selectbox(key="eukaryotic_sequence_input_type_v2190").set_value(
        "Annotated genomic DNA"
    ).run()
    app.button(key="eukaryotic_sequence_run_v2190").click().run()
    assert not app.exception
    web = app.session_state["eukaryotic_sequence_result_v2190"]

    widget = EukaryoticSequenceScreen(library, item_id=gene_item.item_id)
    qtbot.addWidget(widget)
    widget.input_type_box.setCurrentIndex(widget.input_type_box.findData("Annotated genomic DNA"))
    _run(widget, qtbot)
    assert splice_model_rows(widget.result.results["splice_models"]) == splice_model_rows(
        web.results["splice_models"]
    )
    assert cds_candidate_rows(widget.result.results["cds_candidates"]) == cds_candidate_rows(
        web.results["cds_candidates"]
    )
    assert eukaryotic_sequence_csv(widget.result) == eukaryotic_sequence_csv(web)


def _joined_exon_button(widget):
    return next(
        (
            button
            for button in widget.save_buttons()
            if button.text() == "Save joined exon sequence as FASTA to library"
        ),
        None,
    )


def test_the_joined_exon_export_is_offered_for_a_two_exon_model(screen, qtbot):
    _run(screen, qtbot)
    button = _joined_exon_button(screen)
    assert button is not None
    assert not button.isHidden()
    # The export the button promises really is produced.
    produced = []
    screen.resultProduced.connect(lambda output, ids: produced.append(output))
    button.click()
    assert produced and produced[0].file_name.endswith("_joined_exons.fna")
    assert produced[0].data.startswith(b">")


def test_a_single_exon_model_is_not_offered_a_joined_exon_export(qtbot, library, monkeypatch):
    """The export joins exons, so a one-exon model has nothing to join.

    The button used to be offered whenever there was any CDS candidate and then
    failed on every click, because the service requires two exons or more.
    """

    project = library.create_project("Q")
    folder = library.create_folder(project, "Genes")
    (library.root / folder / "cds.fasta").write_text(">cds\n" + EXON_1 + EXON_2 + "\n", encoding="utf-8")
    library.scan()
    monkeypatch.setenv(bridge.ENV_DESKTOP, "1")
    monkeypatch.setenv(bridge.ENV_TOKEN, TOKEN)
    monkeypatch.setenv(bridge.ENV_ROOT, str(library.root))
    record = library.index.by_path(f"{folder}/cds.fasta")
    widget = EukaryoticSequenceScreen(library, item_id=record.item_id)
    qtbot.addWidget(widget)
    with qtbot.waitSignal(widget.runFinished, timeout=120000):
        widget.run_bar.button.click()

    assert widget.result is not None
    assert widget.result.results.get("cds_candidates"), "this input should give a candidate"
    button = _joined_exon_button(widget)
    assert button is None or button.isHidden()
    # Whatever is still on the screen, every offered export must work.
    for offered in widget.save_buttons():
        if offered.isHidden():
            continue
        produced = []
        # produced bound explicitly: the loop rebinds it for the next button.
        widget.resultProduced.connect(
            lambda output, ids, produced=produced: produced.append(output)
        )
        offered.click()
        assert produced, f"{offered.text()} produced nothing: {widget.notice.text()}"
