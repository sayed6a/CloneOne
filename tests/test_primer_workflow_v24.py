from io import BytesIO
from zipfile import ZipFile

from cloneone.legacy.primer_tools import (
    build_primer_excel,
    design_detection_primers,
    design_sanger_primers,
    primer_annealing_guidance,
    primer_rows_for_export,
    suggest_ladder,
    validate_ladder,
)


def test_suggested_six_base_ladder_does_not_create_extra_selected_sites():
    ann="ATGGCTGCTGCTGCTGCTGC"
    ladder=suggest_ladder("CCATGG",["CTCGAG"],"",ann)
    assert len(ladder)==6
    ok,warnings=validate_ladder(ladder,"CCATGG",["CTCGAG"],"",ann)
    assert ok is True
    assert warnings==[]


def test_ladder_validation_rejects_wrong_length():
    ok,warnings=validate_ladder("GCGC","CCATGG",["CTCGAG"],"","ATGGCTGCTGCTGCTGCTGC")
    assert ok is False
    assert any("exactly 6" in x for x in warnings)


def test_polymerase_guidance_uses_matched_region_only_and_superfi_is_60():
    g=primer_annealing_guidance("ATGGCTGCTGCTGCTGCTGC","GCAGCAGCAGCAGCAGCCAT")
    assert g["forward_tm"] > 0
    assert g["platinum_superfi_ii_start_c"] == 60.0
    assert g["taq_start_c"] < min(g["forward_tm"],g["reverse_tm"])


def _construct():
    upstream="GCGTACGATCGATGCTAGCT"*15
    insert="ATG" + ("GCT"*400) + "TAA"
    downstream="CGATGCTAGCATCGTACGCA"*15
    seq=upstream+insert+downstream
    return seq,len(upstream),len(upstream)+len(insert),len(insert)


def test_detection_primer_sets_include_whole_insert_and_short_junction_pcr():
    seq,left,right,_=_construct()
    d=design_detection_primers(seq,left,right,vector_flank=120,internal_amplicon_target=500)
    assert d["set1"]["forward"].name=="D-For"
    assert d["set1"]["reverse"].name=="D-Rev"
    assert d["set1"]["amplicon_bp"] > (right-left)
    assert d["set2"] is not None
    assert d["set2"]["reverse"].name=="D2-Rev"
    assert 400 <= d["set2"]["amplicon_bp"] <= 600


def test_sanger_walk_adds_internal_primers_for_long_insert():
    seq,left,right,insert_len=_construct()
    assert insert_len > 900
    s=design_sanger_primers(seq,left,right,vector_offset=150,walk_spacing=600,long_insert_threshold=900)
    names=[p.name for p in s["primers"]]
    assert names[0]=="S-F01"
    assert names[-1]=="S-R01"
    assert any(name.startswith("S-F02") for name in names)
    assert s["flanking_only"] is False


def test_sanger_short_insert_uses_flanking_pair_only():
    upstream="GCGTACGATCGATGCTAGCT"*12
    insert="ATG"+("GCT"*100)+"TAA"
    downstream="CGATGCTAGCATCGTACGCA"*12
    seq=upstream+insert+downstream
    left=len(upstream);right=left+len(insert)
    s=design_sanger_primers(seq,left,right,long_insert_threshold=900)
    assert [p.name for p in s["primers"]]==["S-F01","S-R01"]
    assert s["flanking_only"] is True


def test_primer_excel_contains_primer_and_construct_sheets():
    seq,left,right,_=_construct()
    d=design_detection_primers(seq,left,right)
    s=design_sanger_primers(seq,left,right)
    rows=primer_rows_for_export([],d,s)
    payload=build_primer_excel(rows,{"Project":"demo","Construct sequence":seq})
    assert payload.startswith(b"PK")
    with ZipFile(BytesIO(payload)) as z:
        names=set(z.namelist())
        assert "xl/workbook.xml" in names
        workbook=z.read("xl/workbook.xml")
        assert b"Primers" in workbook
        assert b"Construct" in workbook


def test_circular_detection_and_sanger_wrap_to_vector_after_insert_at_file_end():
    vector_prefix=("GCGTACGATCGATGCTAGCT"*15)  # 300 bp retained vector
    insert="ATG"+("GCT"*300)+"TAA"
    construct=vector_prefix+insert
    left=len(vector_prefix)
    right=len(construct)  # insert ends at the linearized file boundary
    d=design_detection_primers(
        construct,left,right,vector_flank=120,internal_amplicon_target=500,circular=True
    )
    # Downstream vector is after the circular origin, so D-Rev should bind in the
    # vector prefix near the beginning rather than inside the insert at file end.
    assert d["set1"]["reverse"].start < left
    assert d["set1"]["amplicon_bp"] > len(insert)
    s=design_sanger_primers(
        construct,left,right,vector_offset=150,walk_spacing=600,
        long_insert_threshold=900,circular=True,
    )
    assert s["primers"][-1].name=="S-R01"
    assert s["primers"][-1].start < left
