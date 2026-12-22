from pathlib import Path

import pytest

from cloneone.core.contracts import MoleculeType, SequenceDocument, SourceProvenance
from cloneone.public_tools import basic_tool_domains, public_tools
from cloneone.services.rna_analysis import (
    EUKARYOTIC_DOMAIN,
    PROKARYOTIC_DOMAIN,
    classify_rna_sequence,
    lightweight_rna_detection,
)
from cloneone.services.rna_expression import (
    RNA_INPUT_ORIENTATIONS,
    RNAExpressionRequest,
    assemble_rna_expression_cassette,
    plan_rna_expression,
    resolve_rna_expression_sequence,
)

ROOT = Path(__file__).resolve().parents[1]


def _document(sequence: str, *, molecule=MoleculeType.DNA, features=None, name="fixture"):
    return SequenceDocument(
        name=name,
        sequence=sequence,
        molecule_type=molecule,
        source=SourceProvenance(method="test fixture"),
        features=features or [],
    )


def _rna_feature(feature_type: str, label: str, length: int):
    return {
        "feature_id": "rna-test",
        "type": feature_type,
        "label": label,
        "start": 0,
        "end": length,
        "strand": 1,
        "qualifiers": {"product": [label]},
    }


def test_standalone_rna_sequence_analysis_is_removed_from_basic_tools():
    domains = dict(basic_tool_domains())
    for domain in (PROKARYOTIC_DOMAIN, EUKARYOTIC_DOMAIN):
        labels = [tool.display_name for _, tools in domains[domain] for tool in tools]
        assert "RNA Sequence Analysis" not in labels
    assert all(tool.display_name != "RNA Sequence Analysis" for tool in public_tools())
    assert any(tool.display_name == "RNA Expression Cloning" for tool in public_tools())


def test_annotated_prokaryotic_16s_is_rna_not_cds():
    seq = "A" * 1500
    doc = _document(seq, features=[_rna_feature("rRNA", "16S ribosomal RNA", len(seq))])
    result = classify_rna_sequence(doc, domain=PROKARYOTIC_DOMAIN)
    classification = result.results["classification"]
    assert classification["rna_class"] == "rRNA"
    assert classification["subtype"] == "16S / SSU rRNA"
    # Imported annotation has no independent family-model validation.
    assert classification["confidence"] == "Moderate"
    assert "not independently verified" in classification["basis"]
    assert "Do not codon-optimize" in result.results["expression_context"]["sequence_optimization"]


def test_raw_bacterial_16s_signature_is_only_low_screening_evidence():
    head = "AGAGTTTGATCCTGGCTCAG"
    doc = _document(head + "A" * (1500 - len(head)))
    result = classify_rna_sequence(doc, domain=PROKARYOTIC_DOMAIN)
    classification = result.results["classification"]
    assert classification["rna_class"] == "rRNA"
    assert classification["subtype"] == "16S / SSU rRNA candidate"
    assert classification["confidence"] == "Low"
    assert classification["structural_rna_likely"] is False
    assert any("Rfam/Infernal" in warning for warning in result.warnings)


def test_raw_human_like_18s_signature_routes_to_eukaryotic_rna():
    head = "TACCTGGTTGATCCTGCCAG"
    doc = _document(head + "A" * (1869 - len(head)))
    result = classify_rna_sequence(doc, domain=EUKARYOTIC_DOMAIN)
    classification = result.results["classification"]
    assert classification["rna_class"] == "rRNA"
    assert classification["subtype"] == "18S / SSU rRNA candidate"
    assert classification["confidence"] == "Low"
    assert classification["structural_rna_likely"] is False


def test_actual_rna_alphabet_is_detected_even_when_biotype_is_unresolved():
    doc = _document("AUGCUUUGGCAU", molecule=MoleculeType.RNA)
    detection = lightweight_rna_detection(doc, domain=PROKARYOTIC_DOMAIN)
    # Molecule alphabet alone must not route a potentially coding mRNA away from CDS tools.
    assert detection["is_rna_like"] is False
    assert detection["structural_rna_likely"] is False
    assert detection["rna_class"] == "RNA"
    assert "RNA alphabet" in detection["reason"]


def test_eukaryotic_pol_i_pol_iii_and_pol_ii_routes_are_separate():
    pol_i = plan_rna_expression(
        RNAExpressionRequest(
            domain=EUKARYOTIC_DOMAIN,
            rna_class="rRNA",
            subtype="18S / SSU rRNA",
            host="HeLa",
            objective="Ribosome incorporation",
        )
    )
    assert pol_i.results["polymerase"] == "RNA polymerase I"
    assert any(item["role"] == "five_prime_context" and item["required"] for item in pol_i.results["components"])
    assert any(item["role"] == "promoter" for item in pol_i.results["vector_requirements"])
    assert all(item["role"] not in {"promoter", "terminator"} for item in pol_i.results["components"])

    pol_iii = plan_rna_expression(
        RNAExpressionRequest(
            domain=EUKARYOTIC_DOMAIN,
            rna_class="snRNA",
            subtype="U6",
            host="HEK293T",
            objective="Functional RNA expression",
        )
    )
    assert pol_iii.results["polymerase"] == "RNA polymerase III"

    pol_ii = plan_rna_expression(
        RNAExpressionRequest(
            domain=EUKARYOTIC_DOMAIN,
            rna_class="snRNA",
            subtype="U1",
            host="HEK293T",
            objective="Functional RNA expression",
        )
    )
    assert pol_ii.results["polymerase"] == "RNA polymerase II"


def test_prokaryotic_ribosome_incorporation_requires_processing_context():
    plan = plan_rna_expression(
        RNAExpressionRequest(
            domain=PROKARYOTIC_DOMAIN,
            rna_class="rRNA",
            subtype="16S / SSU rRNA",
            host="E. coli K-12 / MG1655",
            objective="Ribosome incorporation",
        )
    )
    required = {item["role"] for item in plan.results["components"] if item["required"]}
    assert {"five_prime_context", "rna_gene", "three_prime_context"} <= required
    vector_roles = {item["role"] for item in plan.results["vector_requirements"]}
    assert {"promoter", "terminator"} <= vector_roles
    assert any("does not by itself" in warning for warning in plan.warnings)


def test_rna_cassette_uses_vector_architecture_and_preserves_rna_primary_sequence():
    plan = plan_rna_expression(
        RNAExpressionRequest(
            domain=EUKARYOTIC_DOMAIN,
            rna_class="rRNA",
            subtype="18S / SSU rRNA",
            host="HeLa",
            objective="Ribosome incorporation",
        )
    )
    with pytest.raises(ValueError, match="required user-supplied"):
        assemble_rna_expression_cassette(
            name="missing",
            rna_sequence="AUGCUU",
            component_sequences={},
            required_components=plan.results["components"],
        )

    cassette = assemble_rna_expression_cassette(
        name="complete",
        rna_sequence="AUGCUU",
        component_sequences={
            "five_prime_context": "CCCC",
            "three_prime_context": "GGGG",
        },
        required_components=plan.results["components"],
    )
    assert cassette.sequence == "CCCCATGCTTGGGG"
    assert "AAAA" not in cassette.sequence
    assert cassette.annotations["component_source_policy"] == "user-supplied-only"
    rna_feature = next(feature for feature in cassette.features if feature["label"] == "RNA gene")
    assert cassette.sequence[rna_feature["start"] : rna_feature["end"]] == "ATGCTT"


def test_rna_orientation_resolution_reverse_complements_negative_strand_dna():
    plus = resolve_rna_expression_sequence(
        "AACCGG", molecule_type=MoleculeType.DNA, orientation=RNA_INPUT_ORIENTATIONS[1]
    )
    minus = resolve_rna_expression_sequence(
        "AACCGG", molecule_type=MoleculeType.DNA, orientation=RNA_INPUT_ORIENTATIONS[2]
    )
    rna = resolve_rna_expression_sequence(
        "AACCGU", molecule_type=MoleculeType.RNA, orientation=RNA_INPUT_ORIENTATIONS[0]
    )
    assert plus["dna_insert"] == "AACCGG"
    assert minus["dna_insert"] == "CCGGTT"
    assert minus["source_strand"] == "−"
    assert rna["dna_insert"] == "AACCGT"
    assert rna["rna_transcript"] == "AACCGU"


def test_cds_tools_contain_rna_guardrail_routing_without_embedding_rna_analysis_logic():
    orf_source = (ROOT / "cloneone" / "ui" / "orf_finder.py").read_text(encoding="utf-8")
    translate_source = (ROOT / "cloneone" / "ui" / "translate.py").read_text(encoding="utf-8")
    workbench = (ROOT / "cloneone" / "ui" / "workbench.py").read_text(encoding="utf-8")
    assert "Open RNA Expression Cloning" in orf_source
    assert "Open RNA Expression Cloning" in translate_source
    assert "RNA Sequence Analysis" not in orf_source
    assert "RNA Sequence Analysis" not in translate_source
    assert "Open RNA Expression Cloning" in workbench
    assert "structural_rna_likely" in workbench
    assert 'TAB_RNA_EXPRESSION="RNA Expression Cloning"' in workbench
    assert '("CDS Expression Cloning"' in workbench
    rna_ui = (ROOT / "cloneone" / "ui" / "rna_tools.py").read_text(encoding="utf-8")
    assert "4. Cloning Strategy" in rna_ui
    assert "gibson_design" in rna_ui
    assert "ligate_selected_restriction_fragment" in rna_ui
    assert "golden_gate_design" in rna_ui
    assert "homology_design" in rna_ui
    assert 'st.session_state["workflow_tabs"] = "RNA Expression Cloning"' not in rna_ui


def test_rna_taxon_choices_are_scoped_and_recipient_catalogue_is_shared():
    from cloneone.services.expression_hosts import host_choices, resolve_host
    from cloneone.services.rna_analysis import rna_category_options, rna_subtype_options
    from cloneone.services.rna_expression import host_options
    assert 'snRNA' not in rna_category_options('Bacteria')
    assert 'snoRNA' in rna_category_options('Archaea')
    assert 'tmRNA' not in rna_subtype_options('Archaea','sRNA / ncRNA')
    assert 'miRNA' in rna_category_options('Viral')
    assert 'U12' in rna_subtype_options('Mammal','snRNA')
    for domain,system in [(PROKARYOTIC_DOMAIN,'prokaryotic'),(EUKARYOTIC_DOMAIN,'eukaryotic')]:
        assert host_options(domain)==tuple(host_choices(system))
    for name in ['Komagataella phaffii','Sf9 / Sf21','HEK293T','Chlamydomonas reinhardtii (nuclear)']:
        assert name in host_options(EUKARYOTIC_DOMAIN)
    assert resolve_host('E. coli K-12 / MG1655')['name']=='E. coli K-12'
    assert resolve_host('Komagataella phaffii (Pichia pastoris)')['name']=='Komagataella phaffii'


@pytest.mark.parametrize('source,domain,host,rna_class,subtype',[
    ('Bacteria',EUKARYOTIC_DOMAIN,'Saccharomyces cerevisiae','rRNA','16S / SSU rRNA'),
    ('Mammal',PROKARYOTIC_DOMAIN,'E. coli BL21(DE3)','snRNA','U6'),
    ('Archaea',PROKARYOTIC_DOMAIN,'Haloferax volcanii','snoRNA','C/D box'),
    ('Plant',EUKARYOTIC_DOMAIN,'Chlamydomonas reinhardtii (chloroplast)','tRNA','tRNA'),
])
def test_cross_host_and_organelle_rna_plans_do_not_assert_functional_compatibility(source,domain,host,rna_class,subtype):
    plan=plan_rna_expression(RNAExpressionRequest(domain,rna_class,subtype,host,'Functional RNA expression',source_taxon=source))
    assert plan.settings['recipient']['name']==host
    assert plan.settings['source_taxon']==source
    assert plan.results['compatibility'].startswith('UNVERIFIED')
    if host=='Haloferax volcanii':assert plan.results['polymerase']=='Archaeal RNA polymerase'
    if 'chloroplast' in host:assert 'III' not in plan.results['polymerase']


def test_rna_cloning_preserves_genbank_metadata_through_reverse_precursor_extraction_and_ligation():
    import io

    from Bio import SeqIO
    from Bio.Seq import Seq

    from cloneone.legacy.cloning_tools import gibson_design
    from cloneone.legacy.final_review_tools import (
        apply_review_sequence,
        final_sequence_exports,
        prepare_review_construct,
    )
    from cloneone.services.construct_validation import finalize_construct
    from cloneone.services.feature_coordinates import extract_feature
    from cloneone.services.rna_expression import annotate_rna_cassette
    rna='ACGTACTAGCTAGGCTACGATCGTAGCTACG'
    feature=dict(type='tRNA',label='test_rna',start=3,end=3+len(rna),strand=-1,
        qualifiers={'gene':['test_rna'],'product':['fixture RNA'],'experiment':['coordinate fixture']})
    source=_document('GGG'+str(Seq(rna).reverse_complement())+'CCC',features=[feature],name='test_rna')
    source.annotations={'organism':'synthetic construct','accessions':['fixture']}
    resolved=resolve_rna_expression_sequence(source.sequence,molecule_type=MoleculeType.DNA,
        orientation=RNA_INPUT_ORIENTATIONS[3],features=source.features,feature_index=0,selection_mode='feature',flank_5=2,flank_3=1)
    cassette=assemble_rna_expression_cassette(name=source.name,rna_sequence=resolved['dna_insert'],component_sequences={'five_prime_context':'TA'},required_components=[])
    cassette=annotate_rna_cassette(cassette,source,resolved)
    transferred=next(f for f in cassette.features if f['type']=='tRNA')
    assert (transferred['start'],transferred['end'],transferred['strand'])==(4,4+len(rna),1)
    assert extract_feature(cassette.sequence,transferred)[0]==rna
    result,_,_=gibson_design('CGTACATGCATAGCTGACTACGATCGACTAGCT',cassette.sequence,10,15,[])
    result=finalize_construct(result,cassette)
    result.metadata.update(review_kind='rna',goi_source_metadata=cassette.annotations)
    transferred=next(f for f in result.features if f['type']=='tRNA')
    assert transferred['start']==14 and transferred['qualifiers']==feature['qualifiers']
    review=prepare_review_construct(result)
    # An unambiguous edit before the insert must shift the mapped annotations.
    edited=apply_review_sequence(review,'A'+review.sequence)
    moved=next(f for f in edited.features if f['type']=='tRNA')
    assert moved['start']==15 and extract_feature(edited.sequence,moved)[0]==rna
    files=final_sequence_exports(edited,'test_rna_construct','circular',translation_sequence=edited.sequence,acknowledge_review=True)
    fasta=SeqIO.read(io.StringIO(files['fasta']),'fasta');gb=SeqIO.read(io.StringIO(files['genbank']),'genbank')
    assert str(fasta.seq)==str(gb.seq)==edited.sequence
    exported=next(f for f in gb.features if f.type=='tRNA')
    assert int(exported.location.start)==15
    assert exported.qualifiers['experiment']==['coordinate fixture']
    assert str(exported.extract(gb.seq))==rna
    assert 'synthetic construct' in gb.annotations['comment']


def test_rna_review_after_insert_edit_compares_current_sequence_and_keeps_other_checks():
    from cloneone.legacy.cloning_tools import ConstructResult
    from cloneone.legacy.final_review_tools import apply_review_sequence, prepare_review_construct
    from cloneone.services.construct_validation import finalize_construct, rna_review_details
    rna='ACGTACTGACCTAGCTAC'
    cassette=assemble_rna_expression_cassette(name='rna',rna_sequence=rna,component_sequences={},required_components=[])
    cassette.annotations['intended_rna_transcript']=rna.replace('T','U')
    result=finalize_construct(ConstructResult(True,'fixture','GGG'+rna+'CCC',rna,3,3+len(rna),features=[],metadata={}),cassette)
    result.metadata.update(review_kind='rna',rna_review_context={'cassette':{'name':cassette.name,'sequence':cassette.sequence,'features':cassette.features,'annotations':cassette.annotations},'enzymes':['EcoRI']})
    before=rna_review_details(result,next(f for f in result.features if f.get('cloneone_payload_feature')))
    assert {r['Check']:r['Result'] for r in before['checks']}['RNA sequence preservation']=='PASS'
    edited=apply_review_sequence(prepare_review_construct(result),result.sequence[:9]+'A'+result.sequence[9:])
    check=rna_review_details(edited,next(f for f in edited.features if f.get('cloneone_payload_feature')))
    statuses={r['Check']:r['Result'] for r in check['checks']}
    assert statuses['RNA sequence preservation']=='FAIL'
    assert statuses['Finalized RNA cassette present']=='FAIL'
    assert 'Promoter orientation' in statuses and 'Annotation mapping' in statuses
    assert check['junctions'][1]['Boundary (0-based)']==result.right_junction+1
    assert check['transcript']!=rna.replace('T','U')
    assert check['sites'][0]['Current recognition sites (1-based)']=='None'


def test_linear_rna_promoter_order_does_not_wrap_across_the_ends():
    from cloneone.legacy.cloning_tools import ConstructResult
    from cloneone.services.construct_validation import finalize_construct, validate_rna_construct
    cassette=assemble_rna_expression_cassette(name='RNA',rna_sequence='ACGTACCGTA',component_sequences={},required_components=[])
    cassette.annotations['intended_rna_transcript']='ACGUACCGUA'
    features=[dict(type='promoter',label='wrong_side',start=14,end=18,strand=1)]
    result=finalize_construct(ConstructResult(True,'linear',cassette.sequence+'GATTCCTAGG',features=features),cassette,circular=False)
    checks={r['Check']:r['Result'] for r in validate_rna_construct(result,cassette)}
    assert checks['Promoter orientation']=='FAIL'


def test_public_rna_final_route_and_workbench_use_the_same_renderer():
    from cloneone.public_tools import public_tool_by_id, resolve_public_tool_handler
    from cloneone.ui.rna_tools import render_rna_final_construct_validation
    tool=public_tool_by_id('rna_final_construct_validation')
    assert tool.slug=='rna-final-construct-validation' and tool.kind=='workflow'
    assert resolve_public_tool_handler(tool.handler_id) is render_rna_final_construct_validation
    workbench=(ROOT/'cloneone/ui/workbench.py').read_text(encoding="utf-8")
    showcase=(ROOT/'cloneone/ui/showcase.py').read_text(encoding="utf-8")
    assert '(TAB_RNA_EXPRESSION,RNA_FINAL_TAB)' in workbench
    assert 'elif active_workflow_tab==RNA_FINAL_TAB:' in workbench
    assert 'args=("cloning","RNA Final Construct Validation")' in showcase


def test_rna_feature_extraction_allows_ambiguous_bases_outside_the_selected_region():
    source='RYNNACGTACCGTANNRY'
    feature=dict(type='tRNA',label='defined_region',start=4,end=14,strand=1)
    resolved=resolve_rna_expression_sequence(source,molecule_type=MoleculeType.DNA,
        orientation=RNA_INPUT_ORIENTATIONS[3],features=[feature],feature_index=0,selection_mode='feature')
    assert resolved['dna_insert']=='ACGTACCGTA'
    assert resolved['source_coordinates_0b']==list(range(4,14))
    with pytest.raises(ValueError,match='components accept'):
        resolve_rna_expression_sequence(source,molecule_type=MoleculeType.DNA,
            orientation=RNA_INPUT_ORIENTATIONS[0],selection_mode='whole_record')


# -- the engineered and coding RNA biotypes ---------------------------------
# These all came back "RNA-like / uncertain" before: every family rule read RNA
# gene features, and an sgRNA, an shRNA or an mRNA is not annotated that way.

SPCAS9_SCAFFOLD = "GUUUUAGAGCUAGAAAUAGCAAGUUAAAAUAAGGCUAGUCCGUUAUCAACUUGAAAAAGUGGCACCGAGUCGGUGC"


def _call(document, domain=EUKARYOTIC_DOMAIN):
    envelope = classify_rna_sequence(document, domain=domain)
    return envelope.results["classification"]


def test_an_mrna_with_a_cds_and_utrs_is_called_an_mrna():
    cds = "AUG" + "AAAGGGUUUCCC" * 6 + "UAA"
    sequence = "GGGAGACCCAAGCUGGCUAGC" + cds + "GCUUUGAAUAAAGUCUGA"
    features = [
        {"type": "5'UTR", "start": 0, "end": 21, "strand": 1, "label": "5' UTR"},
        {"type": "CDS", "start": 21, "end": 21 + len(cds), "strand": 1, "label": "product"},
        {
            "type": "3'UTR",
            "start": 21 + len(cds),
            "end": len(sequence),
            "strand": 1,
            "label": "3' UTR",
        },
    ]
    call = _call(_document(sequence, molecule=MoleculeType.RNA, features=features))
    assert call["rna_class"] == "mRNA"
    assert call["confidence"] == "Moderate"


def test_annotated_genomic_dna_with_a_cds_is_not_called_an_mrna():
    """The mRNA call is for an RNA record; a gene on DNA keeps the genomic path."""

    cds = "ATG" + "AAAGGGTTTCCC" * 6 + "TAA"
    sequence = "GGGAGACCCAAGCTGGCTAGC" + cds + "GCTTTGAATAAAGTCTGA"
    features = [
        {"type": "5'UTR", "start": 0, "end": 21, "strand": 1, "label": "5' UTR"},
        {"type": "CDS", "start": 21, "end": 21 + len(cds), "strand": 1, "label": "product"},
    ]
    call = _call(_document(sequence, features=features))
    assert call["rna_class"] != "mRNA"


def test_the_spcas9_scaffold_is_a_guide_rna_signature():
    """One fixed conserved sequence, so finding it needs no annotation at all."""

    spacer = "GAGUCCGAGCAGAAGAAGAA"
    call = _call(_document(spacer + SPCAS9_SCAFFOLD, molecule=MoleculeType.RNA))
    assert call["rna_class"] == "Guide RNA"
    assert call["subtype"] == "sgRNA"


def test_an_shrna_cassette_is_called_an_rnai_trigger():
    arm = "GCUGACCCUGAAGUUCAUCUG"
    sequence = arm + "UUCAAGAGA" + arm[::-1] + "UUUUUG"
    features = [{"type": "ncRNA", "start": 0, "end": len(sequence), "strand": 1,
                 "label": "shRNA hairpin against EGFP"}]
    call = _call(_document(sequence, molecule=MoleculeType.RNA, features=features))
    assert call["rna_class"] == "RNAi trigger"
    assert call["subtype"] == "shRNA"


def test_a_precursor_and_its_arms_are_one_mirna_call():
    """A generic 'ncRNA' arm names no family, so it cannot outvote the precursor."""

    sequence = "UGUCGGGUAGCUUAUCAGACUGAUGUUGACUGUUGAAUCUCAUGGCAACACCAGUCGAUGGGCUGUCUGACA"
    features = [
        {"type": "precursor_RNA", "start": 0, "end": len(sequence), "strand": 1,
         "label": "pre-miR-21 stem-loop"},
        {"type": "ncRNA", "start": 7, "end": 29, "strand": 1, "label": "mature guide strand"},
        {"type": "ncRNA", "start": 46, "end": 67, "strand": 1, "label": "passenger strand"},
    ]
    call = _call(_document(sequence, molecule=MoleculeType.RNA, features=features))
    assert call["rna_class"] == "miRNA"
    assert "precursor" in call["subtype"]


def test_a_records_own_name_is_read_only_at_low_confidence():
    """An unannotated RNA record: its description is a label, not evidence."""

    document = _document(
        "UCAGAUGAACUUCAGGGUCAG", molecule=MoleculeType.RNA, name="siEGFP_guide"
    )
    document.description = "siRNA guide (antisense) strand, 21 nt"
    call = _call(document)
    assert call["rna_class"] == "RNAi trigger"
    assert call["subtype"] == "siRNA"
    assert call["confidence"] == "Low"
    assert "name or description" in call["basis"]


def test_an_unannotated_unnamed_rna_stays_unresolved():
    call = _call(_document("AUGAAAGGGUUUCCCUAA", molecule=MoleculeType.RNA, name="seq1"))
    assert call["rna_class"] == "RNA-like / uncertain"
