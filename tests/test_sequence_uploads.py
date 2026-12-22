from cloneone.legacy.sequence_utils import (
    extract_feature_sequence,
    make_genbank,
    parse_sequence_upload,
)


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


def test_snapgene_prose_comment_does_not_become_the_molecule_name():
    # SnapGene files carry no name field: Biopython takes the first word of the
    # file comment, so pUC19.dna was called "See" ("See also GenBank accession...").
    import struct

    cookie = struct.pack(">8sHHH", b"SnapGene", 1, 1, 1)
    dna = bytes([1]) + b"ATGCGTACCTAA"
    notes = (
        "<Notes><Type>Synthetic</Type>"
        "<Comments>See also GenBank accession L09137.</Comments></Notes>"
    ).encode("utf-8")
    raw = _snapgene_packet(0x09, cookie) + _snapgene_packet(0x00, dna) + _snapgene_packet(0x06, notes)
    rec = parse_sequence_upload(Upload("pUC19.dna", raw))[0]
    assert rec["name"] == "pUC19"
    assert rec["description"] == "See also GenBank accession L09137."
    assert rec["record_name"] == "See"


def test_coding_boundary_summary_is_advisory_data():
    from cloneone.legacy.sequence_utils import coding_boundary_summary
    with_stop=coding_boundary_summary("ATGAAATAA")
    assert with_stop["canonical_start"] is True
    assert with_stop["terminal_stop"]=="TAA"
    no_stop=coding_boundary_summary("ATGAAA")
    assert no_stop["has_terminal_stop"] is False
    odd=coding_boundary_summary("ATGAAAA")
    assert odd["in_frame"] is False


def test_snapgene_sequence_comes_only_from_native_dna_packet_not_metadata_text():
    # Metadata intentionally contains long DNA-looking strings and commas. None
    # of it may leak into the plasmid sequence.
    import struct
    sequence="ATGCGTACCTAA"
    cookie=struct.pack(">8sHHH", b"SnapGene", 1, 1, 1)
    dna=bytes([1]) + sequence.encode("ascii")
    notes=(
        "<Notes><Type>Synthetic</Type><Comments>pStrict plasmid "
        "AAAAACCCCCGGGGGTTTTT,ATGATGATG metadata after DNA</Comments></Notes>"
    ).encode("utf-8")
    raw=_snapgene_packet(0x09,cookie)+_snapgene_packet(0x00,dna)+_snapgene_packet(0x06,notes)
    rec=parse_sequence_upload(Upload("strict.dna",raw))[0]
    assert rec["sequence"]==sequence
    assert rec["snapgene"]["dna_packet_length"]==len(sequence)
    assert rec["snapgene"]["packet_count"]==3


def test_snapgene_valid_dna_survives_unreadable_annotation_packet():
    import struct
    sequence="ATGAAACCCGGGTAA"
    cookie=struct.pack(">8sHHH", b"SnapGene", 1, 1, 1)
    dna=bytes([0]) + sequence.encode("ascii")
    # Packet 0x0A is a feature XML packet, deliberately malformed here. The
    # authoritative DNA packet should still load even if annotation parsing fails.
    bad_features=b"<Features><Feature name='broken'"
    raw=_snapgene_packet(0x09,cookie)+_snapgene_packet(0x00,dna)+_snapgene_packet(0x0A,bad_features)
    rec=parse_sequence_upload(Upload("recoverable.dna",raw))[0]
    assert rec["sequence"]==sequence
    assert rec["topology"]=="linear"
    assert rec["features"]==[]
    assert "Biopython annotation parser warning" in rec["snapgene"]["annotation_warning"]


def test_text_named_dna_is_not_mistaken_for_native_snapgene():
    fake=b"SnapGene ATGCGTACCTAA, extra metadata ACGTACGT"
    try:
        parse_sequence_upload(Upload("fake.dna",fake))
    except ValueError as exc:
        assert "binary cookie packet is missing" in str(exc)
    else:
        raise AssertionError("A text file renamed .dna must not be accepted as native SnapGene")



def test_snapgene_compressed_block_uses_modern_parser(monkeypatch):
    import struct
    import sys
    import types

    sequence="ATGCCCGGGTAA"
    cookie=struct.pack(">8sHHH", b"SnapGene", 1, 15, 19)
    # The compressed payload contents are deliberately opaque to CloneOne; sgffp
    # owns decoding of block type 1. This test verifies routing and metadata safety.
    raw=_snapgene_packet(0x09,cookie)+_snapgene_packet(0x01,b"compressed-dna-payload")+_snapgene_packet(0x06,b"<Notes/>")

    class SequenceModel:
        value=sequence
        topology="circular"

    class Sgff:
        sequence=SequenceModel()
        has_notes=False
        has_features=False
        types=[1,6]
        blocks={1:[object()],6:[object()]}

    class Reader:
        @classmethod
        def from_bytes(cls,data):
            assert data==raw
            return Sgff()

    fake=types.ModuleType("sgffp")
    fake.SgffReader=Reader
    monkeypatch.setitem(sys.modules,"sgffp",fake)

    rec=parse_sequence_upload(Upload("modern.dna",raw))[0]
    assert rec["sequence"]==sequence
    assert rec["topology"]=="circular"
    assert rec["snapgene"]["parser"]=="sgffp"
    assert rec["snapgene"]["packet_types"]==[9,1,6]


def test_cloneone_uses_same_sequence_as_standalone_snapgene_probe():
    import struct

    from cloneone.legacy.snapgene_probe import (
        extract_uncompressed_block0,
        extract_with_sgffp,
        validate_cookie,
    )

    sequence="ATGCGTACCGGTTAA"
    cookie=struct.pack(">8sHHH", b"SnapGene", 1, 1, 1)
    dna=bytes([1]) + sequence.encode("ascii")
    notes=(
        b"<Notes><Comments>SNAP metadata AAAAACCCCGGGGTTTT,"
        b"ATGATGATG after DNA must not leak</Comments></Notes>"
    )
    raw=_snapgene_packet(0x09,cookie)+_snapgene_packet(0x00,dna)+_snapgene_packet(0x06,notes)

    packets=validate_cookie(raw)
    raw_block=extract_uncompressed_block0(packets)
    assert raw_block is not None
    assert raw_block["sequence"]==sequence

    # sgffp is authoritative when available; both the probe and CloneOne must
    # still agree with the exact raw DNA packet boundary.
    try:
        probe=extract_with_sgffp(raw)
    except Exception:
        probe={"sequence":raw_block["sequence"]}

    rec=parse_sequence_upload(Upload("probe_match.dna",raw))[0]
    assert rec["sequence"]==sequence
    assert rec["sequence"]==probe["sequence"]
    assert "SNAP" not in rec["sequence"]
    assert "," not in rec["sequence"]
    assert rec["snapgene"]["extraction_source"]=="snapgene_probe"


def test_genbank_preserves_record_metadata_compound_location_and_reverse_strand():
    import io

    from Bio import SeqIO
    from Bio.Seq import Seq
    from Bio.SeqFeature import CompoundLocation, FeatureLocation, SeqFeature
    from Bio.SeqRecord import SeqRecord

    rec=SeqRecord(Seq("A"*1200),id="PTEST.2",name="pTEST",description="annotated circular plasmid")
    rec.annotations["molecule_type"]="DNA"
    rec.annotations["topology"]="circular"
    rec.annotations["organism"]="synthetic construct"
    rec.annotations["date"]="25-AUG-2026"
    rec.dbxrefs=["Project:CloneOne-test"]
    rec.features=[
        SeqFeature(FeatureLocation(100,350,strand=-1),type="CDS",qualifiers={"gene":["revA"],"product":["reverse protein"]}),
        SeqFeature(
            CompoundLocation([FeatureLocation(1100,1200,strand=1),FeatureLocation(0,75,strand=1)],operator="join"),
            type="misc_feature",qualifiers={"label":["origin_spanning_feature"]},
        ),
    ]
    handle=io.StringIO(); SeqIO.write(rec,handle,"genbank")
    parsed=parse_sequence_upload(Upload("pTEST.gb",handle.getvalue()))[0]

    assert parsed["record_id"]=="PTEST.2"
    assert parsed["record_name"]=="pTEST"
    assert parsed["description"]=="annotated circular plasmid"
    assert parsed["annotations"]["organism"]=="synthetic construct"
    assert parsed["dbxrefs"]==["Project:CloneOne-test"]
    reverse=next(f for f in parsed["features"] if f["label"]=="revA")
    assert reverse["strand"]==-1
    assert "(-)" in reverse["location"]
    wrap=next(f for f in parsed["features"] if f["label"]=="origin_spanning_feature")
    assert wrap["is_compound"] is True
    assert wrap["operator"]=="join"
    assert [(p["start"],p["end"],p["strand"]) for p in wrap["parts"]]==[(1100,1200,1),(0,75,1)]



def test_snapgene_malformed_trailing_packet_does_not_block_sequence_or_recoverable_features():
    import struct

    sequence="ATG" + "A"*120 + "TAA"
    cookie=struct.pack(">8sHHH", b"SnapGene", 1, 15, 19)
    dna=bytes([1]) + sequence.encode("ascii")
    opaque=_snapgene_packet(0x03,b"legacy-binary")
    malformed=bytes([0x07])+struct.pack(">I",99999999)+b"broken"
    features=(
        b'<?xml version="1.0"?><Features nextValidID="2">'
        b'<Feature name="test CDS" type="CDS" directionality="1">'
        b'<Segment range="1-30" type="standard"/></Feature></Features>'
    )
    notes=b"<Notes><Type>Synthetic</Type><Comments>recoverable plasmid</Comments></Notes>"
    raw=(
        _snapgene_packet(0x09,cookie)+_snapgene_packet(0x00,dna)+opaque+malformed+
        _snapgene_packet(0x0A,features)+_snapgene_packet(0x06,notes)
    )
    rec=parse_sequence_upload(Upload("legacy_recoverable.dna",raw))[0]
    assert rec["sequence"]==sequence
    assert rec["topology"]=="circular"
    assert any(f.get("label")=="test CDS" for f in rec["features"])
    assert "full-container parser warning" in rec["snapgene"]["annotation_warning"]


def test_snapgene_uncompressed_sequence_path_does_not_require_sgffp(monkeypatch):
    import struct
    import sys
    sequence="ATGCGTACGTAA"
    cookie=struct.pack(">8sHHH", b"SnapGene", 1, 15, 19)
    dna=bytes([0])+sequence.encode("ascii")
    raw=_snapgene_packet(0x09,cookie)+_snapgene_packet(0x00,dna)
    monkeypatch.setitem(sys.modules,"sgffp",None)
    rec=parse_sequence_upload(Upload("block0.dna",raw))[0]
    assert rec["sequence"]==sequence
    assert rec["snapgene"]["parser"]=="native block 0"
