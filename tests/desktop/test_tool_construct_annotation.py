"""Final Construct Annotation: a finished construct, read from the library.

The review panel itself is covered by the cloning tools' tests. These hold
what is new: that a construct can be reached without cloning it again, that
it is read in the gene's own frame, and that what comes out is saved beside
what went in rather than over it.
"""

from __future__ import annotations

import pytest

from cloneone.desktop.tools.construct_annotation import ConstructAnnotationScreen

GENE = (
    "ATGAGCCATATTCAACGGGAAACGTCTTGCTCGAGGCCGCGATTAAATTCCAACATGGATGCTGATTTATATGGG"
    "TATAAATGGGCTCGCGATAATGTCGGGCAATCAGGTGCGACAATCTATCGATTGTATGGGAAGCCCGATTAA"
)
BEFORE = "TTGACAATTAATCATCGGCTCGTATAATGTGTGGAATTGTGAGCGGATAACAATTTCACACAGGAAACAG"
AFTER = "GCTTGGATTCTCACCAATAAAAAACGCCCGGCGGCAACCGAGCGTTCTGAACAAATCCAGATGGAGTTCTGAGG"
CONSTRUCT = BEFORE + GENE + AFTER


@pytest.fixture
def construct_item(library, write_genbank):
    project = library.create_project("Cloning run")
    folder = library.create_folder(project, "Constructs")
    write_genbank(
        library.root / folder / "pET26b-fimH.gb",
        CONSTRUCT,
        topology="circular",
        features=(
            ("promoter", 0, len(BEFORE), 1, "T7 promoter"),
            ("CDS", len(BEFORE), len(BEFORE) + len(GENE), 1, "fimH"),
            ("terminator", len(BEFORE) + len(GENE), len(CONSTRUCT), 1, "T7 terminator"),
        ),
    )
    library.scan()
    return library.index.by_path(f"{folder}/pET26b-fimH.gb")


@pytest.fixture
def screen(qtbot, library, construct_item):
    widget = ConstructAnnotationScreen(library, item_id=construct_item.item_id)
    qtbot.addWidget(widget)
    return widget


def _read(screen, qtbot):
    with qtbot.waitSignal(screen.runFinished, timeout=60000):
        screen.run_bar.button.click()


def test_a_construct_is_reached_from_the_library_without_cloning_it_again(screen, qtbot):
    assert screen.run_bar.button.isEnabled()
    assert "circular" in screen.summary_note.text()
    assert "3 annotated features" in screen.summary_note.text()
    _read(screen, qtbot)
    panel = screen.review_panel
    assert panel is not None
    assert len(panel.construct.sequence) == len(CONSTRUCT)
    assert [feature.get("label") for feature in panel.construct.features] == [
        "T7 promoter",
        "fimH",
        "T7 terminator",
    ]


def test_the_construct_is_read_in_the_genes_own_frame(screen, qtbot):
    """The record starts where it starts; the gene decides the codons."""

    screen.show()
    qtbot.wait(1)
    _read(screen, qtbot)
    panel = screen.review_panel
    # The promoter is not a whole number of codons, so reading from base 1
    # would read the gene out of frame.
    assert len(BEFORE) % 3 != 0
    assert panel.frame_anchor == len(BEFORE)
    assert panel.gene_sequence == GENE
    assert panel.frame_box.currentText() == f"+{len(BEFORE) % 3 + 1}"


def test_what_is_saved_is_named_beside_the_original_not_over_it(screen, qtbot, library):
    _read(screen, qtbot)
    panel = screen.review_panel
    assert panel.name_field.text() == "pET26b-fimH annotated"
    # The GenBank it exports carries the construct, under that name.
    genbank = panel.exports()["genbank"]
    assert "LOCUS" in genbank
    assert GENE[:30].lower() in genbank.lower().replace("\n", "").replace(" ", "")


def test_the_annotated_construct_is_saved_into_the_sequence_library(library, construct_item):
    """A .gb is a sequence, so it lands beside the record it came from."""

    assert library.library_for_file("pET26b-fimH annotated.gb") == "Sequence Library"
    assert library.library_for_file("pET26b-fimH annotated.tiff") == "Annotation Library"
    folder = construct_item.rel_path.rsplit("/", 1)[0]
    assert library.folder_for_file(folder, "x.gb") == folder
    assert library.folder_for_file(folder, "x.tiff") == (
        "Annotation Library/Cloning run/Constructs"
    )


def test_a_protein_record_is_refused_by_name(qtbot, library):
    project = library.create_project("Proteins")
    record = library.new_sequence(project, "FimH protein", "MSHIQRETSCSRPRLNSNMDADLYG")
    widget = ConstructAnnotationScreen(library, item_id=record.item_id)
    qtbot.addWidget(widget)
    assert not widget.run_bar.button.isEnabled()
    assert "DNA or RNA" in widget.notice.text()
