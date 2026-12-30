import hashlib

from cloneone.core.contracts import FindingSeverity, MoleculeType
from cloneone.legacy.sequence_utils import make_genbank
from cloneone.services.sequence_io import parse_project_sequence, parse_uploaded_sequences


class Upload:
    def __init__(self, name, data):
        self.name = name
        self._data = data if isinstance(data, bytes) else data.encode("utf-8")

    def getvalue(self):
        return self._data


def test_fasta_adapter_preserves_original_content_and_provenance():
    raw = b">gene_a\nATGNNNRYTAA\n"
    documents = parse_uploaded_sequences(Upload("gene.fasta", raw), project_name="demo")
    document = documents[0]

    assert document.name == "gene_a"
    assert document.sequence == "ATGNNNRYTAA"
    assert document.molecule_type is MoleculeType.DNA
    assert document.original_content == raw
    assert document.source.filename == "gene.fasta"
    assert document.source.format == "FASTA"
    assert document.source.project_name == "demo"
    assert document.source.sha256 == hashlib.sha256(raw).hexdigest()
    assert document.ambiguous_symbols == ("R", "Y")
    assert document.findings[-1].severity is FindingSeverity.INFO


def test_genbank_adapter_preserves_topology_features_and_metadata():
    genbank = make_genbank(
        "ATGGCCAAATAA",
        "demo",
        topology="circular",
        features=[{"type": "CDS", "start": 0, "end": 12, "strand": 1, "label": "demo"}],
    )
    document = parse_uploaded_sequences(Upload("demo.gb", genbank))[0]

    assert document.sequence == "ATGGCCAAATAA"
    assert document.topology == "circular"
    assert document.features[0]["type"] == "CDS"
    assert document.features[0]["start"] == 0
    assert document.features[0]["end"] == 12
    assert document.annotations["molecule_type"] == "DNA"


def test_project_file_uses_the_same_parser_adapter(tmp_path):
    path = tmp_path / "construct.fasta"
    path.write_text(">construct\nATGAAATAA\n", encoding="utf-8")
    document = parse_project_sequence(path, project_name="project-7")[0]

    assert document.sequence == "ATGAAATAA"
    assert document.source.method == "project_file"
    assert document.source.project_name == "project-7"
