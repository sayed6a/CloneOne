from pathlib import Path

from cloneone.legacy.cloning_workflow_tools import (
    design_recombination_construct,
    digest_restriction_plan,
    ligate_restriction_plan,
    prepare_insert_with_restriction_sites,
    validate_restriction_plan,
)
from cloneone.legacy.enzyme_data import ENZYMES


def _vector_with_ncoi_xhoi():
    # Unique NcoI and XhoI sites separated by a short replaceable segment.
    return "A"*80 + ENZYMES["NcoI"]["site"] + "GCT"*10 + ENZYMES["XhoI"]["site"] + "T"*90


def _insert():
    return "ATG" + "GAA"*40 + "TAA"


def test_restriction_plan_rejects_missing_vector_site_with_clear_message():
    vector="A"*300
    check=validate_restriction_plan(vector,_insert(),"NdeI",mode="single",circular=True)
    assert not check.valid
    assert any("No selected restriction site found in the vector" in x for x in check.errors)


def test_double_restriction_plan_accepts_unique_vector_sites_and_clean_insert():
    check=validate_restriction_plan(_vector_with_ncoi_xhoi(),_insert(),"NcoI","XhoI","double",False)
    assert check.valid
    assert check.vector_counts=={"NcoI":1,"XhoI":1}
    assert check.insert_counts=={"NcoI":0,"XhoI":0}


def test_restriction_plan_rejects_internal_insert_site():
    insert="ATG"+ENZYMES["NcoI"]["site"]+"GAA"*20+"TAA"
    check=validate_restriction_plan(_vector_with_ncoi_xhoi(),insert,"NcoI","XhoI","double",False)
    assert not check.valid
    assert any("inside the insert" in x for x in check.errors)


def test_prepared_insert_is_a_new_sequence_with_terminal_sites():
    insert=_insert()
    prepared=prepare_insert_with_restriction_sites(insert,"NcoI","XhoI","double")
    assert prepared.startswith(ENZYMES["NcoI"]["site"])
    assert prepared.endswith(ENZYMES["XhoI"]["site"])
    assert insert in prepared
    assert len(prepared)==len(insert)+len(ENZYMES["NcoI"]["site"])+len(ENZYMES["XhoI"]["site"])


def test_digest_preview_exposes_retained_vector_and_digested_insert():
    vector=_vector_with_ncoi_xhoi()
    insert=_insert()
    prepared=prepare_insert_with_restriction_sites(insert,"NcoI","XhoI","double")
    digest=digest_restriction_plan(vector,prepared,"NcoI","XhoI","double",False)
    assert digest.success
    assert digest.retained_vector
    assert digest.digested_insert
    assert len(digest.vector_cut_positions)==2
    assert len(digest.insert_cut_positions)==2


def test_ligation_after_preparation_generates_construct():
    vector=_vector_with_ncoi_xhoi()
    prepared=prepare_insert_with_restriction_sites(_insert(),"NcoI","XhoI","double")
    result=ligate_restriction_plan(vector,prepared,"NcoI","XhoI","double",False,[])
    assert result.success
    assert result.insert_segment
    assert result.metadata["method"]=="restriction"


def test_recombination_construct_joins_fragments_and_designs_adjacent_overlap_primers():
    left="ACGT"*25
    payload="ATG"+"GAA"*20+"TAA"
    marker="GCT"*30
    right="TGCA"*25
    design=design_recombination_construct(left,right,payload,marker,"Kanamycin resistance",18)
    assert design.success
    assert design.construct==left+payload+marker+right
    assert [f["name"] for f in design.fragments]==["Left-arm","Payload","Kanamycin-resistance","Right-arm"]
    assert len(design.primers)==8
    internal=[p for p in design.primers if p["Junction tail"]]
    assert internal
    assert all(len(p["Junction tail"])==18 for p in internal)


def test_recombination_markerless_construct_does_not_require_vector_or_marker():
    left="ACGT"*25
    right="TGCA"*25
    design=design_recombination_construct(left,right,overlap_len=18)
    assert design.success
    assert design.construct==left+right
    assert len(design.fragments)==2


def test_v27_ui_has_method_first_and_stepwise_restriction_workflow():
    root=Path(__file__).resolve().parents[1]
    source=(root/"cloneone"/"ui"/"workbench.py").read_text(encoding="utf-8")
    method_pos=source.index('"## Choose Cloning Method to Proceed"')
    vector_pos=source.index('"### Plasmid / Vector"')
    assert method_pos < vector_pos
    assert '"1 · Strategy & sites","2 · Prepared insert","3 · Digested sequences","4 · Ligation & clone"' in source
    assert '"Add selected restriction site(s) to insert"' in source
    assert '"Digest vector and prepared insert"' in source
    assert '"Ligate and create cloned vector"' in source
    assert 'Gibson Assembly is overlap-based and does not intrinsically require restriction sites' in source
    assert '("construct","Targeting construct")' in source
    assert '("soe","SOE-PCR primer plan")' in source
