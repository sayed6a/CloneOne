"""ORF Finder as a native screen: same settings, same candidates, same files."""

import pytest

from cloneone.desktop.tools.orf_finder import OrfFinderScreen
from cloneone.services.orf_analysis import (
    OrfSettings,
    SequenceClass,
    StartCodonPolicy,
    analyze_orfs,
)
from cloneone.services.orf_exports import candidate_csv, candidate_dna_fasta, candidate_table_rows

# A gene with a clear methionine-start-to-stop reading frame, and a short RNA-like record.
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


@pytest.fixture
def screen(qtbot, library, write_genbank):
    project = library.create_project("P")
    folder = library.create_folder(project, "Inserts")
    write_genbank(library.root / folder / "KanR.gb", KANR)
    library.scan()
    record = library.index.by_path(f"{folder}/KanR.gb")
    widget = OrfFinderScreen(library, item_id=record.item_id)
    qtbot.addWidget(widget)
    return widget, record


def _run(widget, qtbot):
    with qtbot.waitSignal(widget.runFinished, timeout=30000):
        widget.run_bar.button.click()


def test_settings_become_orf_settings(screen):
    widget, _record = screen
    settings = widget.read_settings()
    assert isinstance(settings, OrfSettings)
    assert settings.genetic_code == 11
    assert settings.start_codon_policy is StartCodonPolicy.TABLE_STARTS
    assert settings.sequence_class is SequenceClass.AUTO
    widget.minimum_length.setValue(50)
    widget.partial_check.setChecked(False)
    widget.code_box.setCurrentIndex(widget.code_box.findData(1))
    changed = widget.read_settings()
    assert changed.minimum_protein_length == 50
    assert changed.include_partial_orfs is False
    assert changed.genetic_code == 1


def test_the_candidate_table_matches_the_shared_rows(screen, qtbot):
    widget, _record = screen
    _run(widget, qtbot)
    expected = candidate_table_rows(widget.result, show_protein_length=False)
    assert widget.table.row_count() == len(expected)
    assert widget.table.column_names() == list(expected[0])
    assert widget.table.row_at(0) == expected[0]
    classification = widget.result.results["classification"]
    assert widget.classification_label.text() == (
        f"Sequence type: {classification['resolved']} · {classification['confidence']} · "
        f"Basis: {classification['basis']}"
    )


def test_selecting_a_candidate_shows_its_details_and_dna(screen, qtbot):
    widget, _record = screen
    _run(widget, qtbot)
    widget.table.select_row(0)
    candidate = widget.selected_candidate()
    assert candidate["candidate_id"] == widget.table.row_at(0)["Candidate"]
    assert widget.sequence_box.text() == candidate["dna_sequence"]
    labels = dict(widget.metrics.pairs())
    assert labels["CDS length"] == f"{candidate['cds_length_nt']:,} nt"
    assert labels["Start codon"] == candidate["start_codon"]


def test_a_complete_orf_may_be_sent_to_translate(screen, qtbot):
    widget, _record = screen
    _run(widget, qtbot)
    widget.table.select_row(0)
    candidate = widget.selected_candidate()
    assert candidate["start_complete"] and candidate["stop_complete"]
    assert widget.translate_button.isEnabled()
    with qtbot.waitSignal(widget.handoffRequested) as blocker:
        widget.translate_button.click()
    route, payload = blocker.args
    assert route == "dna-translation"
    assert payload["candidate_id"] == candidate["candidate_id"]
    assert payload["item_id"] == widget.item_id


def test_a_partial_orf_may_not_be_sent_to_translate(screen, qtbot):
    widget, _record = screen
    _run(widget, qtbot)
    rows = [widget.table.row_at(row) for row in range(widget.table.row_count())]
    partial = next((index for index, row in enumerate(rows) if "Partial" in row["Status"]), None)
    if partial is None:
        pytest.skip("this sequence has no partial ORF")
    widget.table.select_row(partial)
    assert not widget.translate_button.isEnabled()


def test_the_saved_files_are_the_web_files(screen, qtbot):
    widget, record = screen
    _run(widget, qtbot)
    widget.table.select_row(0)
    envelope = analyze_orfs(widget.document, widget.read_settings())
    with qtbot.waitSignal(widget.resultProduced) as csv_save:
        widget.save_button("Save ORF candidates as CSV to library").click()
    output, input_ids = csv_save.args
    assert output.data.decode() == candidate_csv(envelope)
    assert output.file_name == f"{widget.document.name}_orf_candidates.csv"
    assert input_ids == [record.item_id]
    with qtbot.waitSignal(widget.resultProduced) as fasta_save:
        widget.save_button("Save selected ORF DNA as FASTA to library").click()
    fasta, _ids = fasta_save.args
    assert fasta.data.decode() == candidate_dna_fasta(widget.document, widget.selected_candidate())


def test_an_rna_like_record_is_flagged_before_running(qtbot, library, write_genbank):
    project = library.create_project("P")
    folder = library.create_folder(project, "Inserts")
    # A tRNA gene: ORF-like stretches in it must not be read as coding.
    trna = "GGGGCTATAGCTCAGCTGGGAGAGCGCTTGCATGGCATGCAAGAGGTCAGCGGTTCGATCCCGCTTAGCTCCACCA"
    path = library.root / folder / "trna.gb"
    write_genbank(path, trna, features=(("tRNA", 0, len(trna), 1, "tRNA-Ala"),))
    library.scan()
    record = library.index.by_path(f"{folder}/trna.gb")
    widget = OrfFinderScreen(library, item_id=record.item_id)
    qtbot.addWidget(widget)
    assert widget.notice.level() == "warning"
    assert "RNA" in widget.notice.text()


def test_the_method_section_keeps_the_tools_own_words_and_links(screen, qtbot):
    widget, _record = screen
    _run(widget, qtbot)
    text = widget.method_box.text()
    assert "0-based half-open" in text
    assert "1-based inclusive" in text
    assert "href=" in text  # the references from the result envelope
