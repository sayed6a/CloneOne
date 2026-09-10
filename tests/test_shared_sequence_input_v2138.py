from cloneone.core.contracts import FindingSeverity, MoleculeType
from cloneone.services import export_branding
from cloneone.services.project_results import save_iupac_fasta
from cloneone.services.sequence_io import (
    detect_molecule_type,
    parse_pasted_sequences,
    parse_project_sequence,
    parse_uploaded_sequences,
)


class Upload:
    def __init__(self, name, data):
        self.name = name
        self._data = data if isinstance(data, bytes) else data.encode("utf-8")

    def getvalue(self):
        return self._data


def test_molecule_detection_distinguishes_dna_rna_protein_and_mixed_content():
    assert detect_molecule_type("ATGCRYN") is MoleculeType.DNA
    assert detect_molecule_type("AUGCRYN") is MoleculeType.RNA
    assert detect_molecule_type("MKWVTFISLLFLFSSAYSR") is MoleculeType.PROTEIN
    assert detect_molecule_type("ATUGC") is MoleculeType.UNKNOWN


def test_pasted_sequence_preserves_original_content_and_reports_invalid_symbols():
    original = "acgt rysw\n123 kmbdhvn"
    document = parse_pasted_sequences(original, name="paste_demo")[0]
    assert document.sequence == "ACGTRYSWKMBDHVN"
    assert document.original_content == original.encode("utf-8")
    assert document.source.method == "pasted_sequence"
    assert document.source.sha256
    assert document.ambiguous_symbols == tuple("BDHKMRSVWY")
    assert document.is_valid

    invalid = parse_pasted_sequences("ATGC-?")[0]
    assert invalid.molecule_type is MoleculeType.UNKNOWN
    assert invalid.findings[0].severity is FindingSeverity.ERROR


def test_multirecord_fasta_paste_keeps_records_separate():
    documents = parse_pasted_sequences(
        ">first\nATGCRY\n>second\nGGGNNN\n",
        name="multi",
    )
    assert [(document.name, document.sequence) for document in documents] == [
        ("first", "ATGCRY"),
        ("second", "GGGNNN"),
    ]
    assert all(document.source.method == "pasted_sequence" for document in documents)


def test_pasted_fasta_ignores_metadata_and_gap_symbols():
    documents = parse_pasted_sequences(
        ">demo sequence 1\nATG C---R\n123Y\n",
        name="demo",
    )
    assert [(document.name, document.sequence) for document in documents] == [
        ("demo", "ATGCRY"),
    ]


def test_fasta_export_strips_cloneone_branding_from_headers():
    branded = export_branding.brand_text_export(
        ">CloneOne v1.3.0 sample\nATGCRY\n",
        file_name="sample.fasta",
        mime="text/plain",
    )
    assert branded.startswith(">sample\n")
    assert "CloneOne" not in branded.splitlines()[0]


def test_plain_text_upload_detects_rna_and_protein_without_treating_them_as_dna():
    rna = parse_uploaded_sequences(Upload("sample.seq", "AUGCUUCG"))[0]
    protein = parse_uploaded_sequences(Upload("sample.txt", "MKWVTFISLLFLFSSAYSR"))[0]
    assert rna.molecule_type is MoleculeType.RNA
    assert protein.molecule_type is MoleculeType.PROTEIN
    assert rna.source.filename == "sample.seq"
    assert protein.source.filename == "sample.txt"


def test_paste_upload_and_project_inputs_have_sequence_parity(tmp_path):
    sequence = "ATGCRYSWKMBDHVNTAA"
    pasted = parse_pasted_sequences(sequence)[0]
    uploaded = parse_uploaded_sequences(Upload("same.fasta", f">same\n{sequence}\n"))[0]
    project_path = tmp_path / "same.fasta"
    project_path.write_text(f">same\n{sequence}\n", encoding="utf-8")
    project = parse_project_sequence(project_path, project_name="demo")[0]
    assert pasted.sequence == uploaded.sequence == project.sequence
    assert uploaded.source.method == "upload"
    assert project.source.method == "project_file"
    assert project.source.project_name == "demo"


def test_project_result_save_is_explicit_and_preserves_ambiguous_iupac(tmp_path):
    assert not (tmp_path / "Untitled").exists()
    saved = save_iupac_fasta(
        tmp_path,
        "Untitled",
        "result",
        "ACGTRYSWKMBDHVN",
        record_name="demo",
        operation="Reverse complement",
    )
    assert saved.exists()
    assert "ACGTRYSWKMBDHVN" in saved.read_text(encoding="utf-8")
    copy = save_iupac_fasta(
        tmp_path,
        "Untitled",
        "result",
        "ACGTRYSWKMBDHVN",
        record_name="demo",
        operation="Reverse complement",
    )
    assert copy.name == "result_1.fasta"
