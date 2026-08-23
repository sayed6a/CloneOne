from sequence_utils import parse_sequence_upload, extract_feature_sequence, make_genbank


class Upload:
    def __init__(self, name, data):
        self.name = name
        self._data = data if isinstance(data, bytes) else data.encode("utf-8")

    def getvalue(self):
        return self._data


def test_plain_text_upload():
    records = parse_sequence_upload(Upload("gene.txt", "ATG GCC TAA"))
    assert len(records) == 1
    assert records[0]["sequence"] == "ATGGCCTAA"
    assert records[0]["format"] == "Plain text"

def test_multirecord_fasta_upload():
    data = ">geneA\nATGGCC\n>geneB\nATGAAATAA\n"
    records = parse_sequence_upload(Upload("genes.fasta", data))
    assert [r["name"] for r in records] == ["geneA", "geneB"]
    assert records[1]["sequence"] == "ATGAAATAA"

def test_genbank_upload_preserves_annotations_and_topology():
    gb = make_genbank(
        "ATGGCCAAATAA",
        "demo",
        topology="circular",
        features=[{"type":"CDS","start":0,"end":12,"strand":1,"label":"demo_cds"}],
    )
    records = parse_sequence_upload(Upload("demo.gb", gb))
    assert len(records) == 1
    rec = records[0]
    assert rec["sequence"] == "ATGGCCAAATAA"
    assert rec["topology"] == "circular"
    cds = next(f for f in rec["features"] if f["type"] == "CDS")
    assert extract_feature_sequence(rec, cds) == "ATGGCCAAATAA"

def test_reverse_strand_feature_extraction():
    record = {"sequence":"AAACCCGGGTTT"}
    feature = {"start":3,"end":9,"strand":-1}
    assert extract_feature_sequence(record, feature) == "CCCGGG"


def _snapgene_packet(packet_type, payload):
    import struct
    return struct.pack(">BI", packet_type, len(payload)) + payload


def _minimal_snapgene(sequence, feature_xml=""):
    import struct
    cookie=struct.pack(">8sHHH", b"SnapGene", 1, 1, 1)
    dna=bytes([1]) + sequence.encode("ascii")  # circular flag
    notes=(
        "<Notes><Type>Synthetic</Type><Comments>pDemo annotated plasmid</Comments></Notes>"
    ).encode("utf-8")
    payload=_snapgene_packet(0x09,cookie)+_snapgene_packet(0x00,dna)+_snapgene_packet(0x06,notes)
    if feature_xml:
        payload += _snapgene_packet(0x0A,feature_xml.encode("utf-8"))
    return payload


def test_snapgene_binary_upload_preserves_feature_name_and_circular_parts():
    xml=(
        '<Features>'
        '<Feature name="wrap_gene" type="CDS" directionality="1">'
        '<Segment range="10-3" type="standard"/>'
        '<Q name="product"><V text="demo protein"/></Q>'
        '</Feature>'
        '</Features>'
    )
    raw=_minimal_snapgene("AAACCCGGGTTT",xml)
    records=parse_sequence_upload(Upload("pDemo.dna",raw))
    assert len(records)==1
    rec=records[0]
    assert rec["format"]=="SnapGene DNA"
    assert rec["topology"]=="circular"
    assert rec["name"]=="pDemo"
    feature=rec["features"][0]
    assert feature["label"]=="wrap_gene"
    assert len(feature["parts"])==2
    # Feature crosses the plasmid origin: positions 10-12 then 1-3.
    assert extract_feature_sequence(rec,feature)=="TTTAAA"


def test_coding_boundary_summary_is_advisory_data():
    from sequence_utils import coding_boundary_summary
    with_stop=coding_boundary_summary("ATGAAATAA")
    assert with_stop["canonical_start"] is True
    assert with_stop["terminal_stop"]=="TAA"
    no_stop=coding_boundary_summary("ATGAAA")
    assert no_stop["has_terminal_stop"] is False
    odd=coding_boundary_summary("ATGAAAA")
    assert odd["in_frame"] is False
