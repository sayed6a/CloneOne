"""Additional independent checks of feature orientation and unsupported success."""
import io
import random
from copy import deepcopy

import pytest
from Bio import SeqIO
from Bio.Seq import Seq

from cloneone.legacy.cloning_tools import ConstructResult
from cloneone.legacy.sanger_tools import align_sanger_read, clone_level_results
from cloneone.services.construct_validation import annotated_genbank, validate_rna_construct
from cloneone.services.feature_coordinates import extract_feature, map_insert_features
from cloneone.services.protein_dna_design import design_dna_from_protein
from cloneone.services.rna_expression import assemble_rna_expression_cassette
from cloneone.services.sequence_io import document_from_legacy_record


@pytest.mark.parametrize('feature_strand', [1, -1])
@pytest.mark.parametrize('insert_strand', [1, -1])
def test_compound_feature_translation_order_survives_mirrored_insertion(feature_strand, insert_strand):
    payload = 'AACCGGTTAACGTCTAGG'
    parts = [{'start': 0, 'end': 5, 'strand': feature_strand},
             {'start': 10, 'end': 17, 'strand': feature_strand}]
    if feature_strand == -1:
        parts.reverse()
    feature = {'type': 'ncRNA', 'parts': parts, 'strand': feature_strand}
    sequence = payload if insert_strand == 1 else str(Seq(payload).reverse_complement())
    final = 'ACG' + sequence + 'TGA'
    mapped = map_insert_features([feature], 3, len(payload), len(final), strand=insert_strand)[0]
    assert extract_feature(final, mapped)[0] == extract_feature(payload, feature)[0]


def test_export_retains_fuzzy_boundaries_and_does_not_embed_bulk_sequence_metadata():
    feature = {'type': 'CDS', 'start': 0, 'end': 9, 'strand': 1,
               'start_fuzzy': 'BeforePosition', 'end_fuzzy': 'AfterPosition'}
    mapped = map_insert_features([feature], 0, 9, 9, strand=-1)[0]
    assert mapped['parts'][0]['start_fuzzy'] == 'BeforePosition'
    assert mapped['parts'][0]['end_fuzzy'] == 'AfterPosition'
    text = annotated_genbank('partial', 'TTATTTCAT', [mapped],
                             provenance={'vector_fragment': 'A' * 2000, 'method': 'gibson'})
    record = SeqIO.read(io.StringIO(text), 'genbank')
    assert type(record.features[0].location.start).__name__ == 'BeforePosition'
    assert type(record.features[0].location.end).__name__ == 'AfterPosition'
    assert 'A' * 2000 not in text


def test_sanger_minimum_support_applies_to_reference_calls_too():
    rng = random.Random(9108)
    ref = ''.join(rng.choices('ACGT', k=300))
    read = align_sanger_read(ref, 'clone_F', ref)
    assert clone_level_results(ref, [read], 50, 250, min_support=2)[0]['Result'] != 'PASS'
    changed = ref[:150] + next(b for b in 'ACGT' if b != ref[150]) + ref[151:]
    altered = align_sanger_read(ref, 'clone_F', changed)
    assert clone_level_results(ref, [altered], 50, 250, min_support=2)[0]['Result'] != 'PASS'


def test_insdc_rna_in_t_notation_is_usable_with_recorded_normalization():
    document = document_from_legacy_record({'name':'transcript','sequence':'ATGAAATAA',
                                          'annotations':{'molecule_type':'mRNA'}})
    assert document.is_valid and document.sequence == 'AUGAAAUAA'
    assert any(f.code=='annotated_rna_t_to_u' for f in document.findings)


def test_legacy_genbank_export_uses_compound_parts_without_mutation():
    from cloneone.legacy.sequence_utils import make_genbank
    feature={'type':'ncRNA','start':0,'end':12,'strand':-1,
             'parts':[{'start':8,'end':12,'strand':-1},{'start':0,'end':4,'strand':-1}]}
    before=deepcopy(feature)
    record=SeqIO.read(io.StringIO(make_genbank('AACCGGTTAAGG','test',features=[feature])),'genbank')
    assert str(record.features[0].extract(record.seq))=='CCTTGGTT'
    assert feature==before


def test_local_gc_constraint_cannot_report_success_from_overall_average():
    # Glycine requires GC-rich codons; lysine requires AT-rich codons.
    result = design_dna_from_protein('M' + 'G' * 25 + 'K' * 25, host='CHO', target_gc=(35, 65))
    assert 35 <= result['gc_percent'] <= 65
    assert result['constraint_status'] == 'UNRESOLVED'
    assert any('local GC' in reason for reason in result['unresolved_constraints'])


def test_transcription_path_is_checked_on_both_strands():
    cassette = assemble_rna_expression_cassette(name='RNA', rna_sequence='AACGTTGAGGCA',
                                               component_sequences={}, required_components=[])
    final = 'A' * 25 + cassette.sequence + 'C' * 45
    features = [{'type': 'promoter', 'start': 2, 'end': 10, 'strand': 1},
                {'type': 'terminator', 'start': 15, 'end': 20, 'strand': 1}]
    forward = ConstructResult(True, 'constructed', final, features=features)
    reverse = ConstructResult(True, 'constructed', str(Seq(final).reverse_complement()),
                              features=map_insert_features(features, 0, len(final), len(final), strand=-1))
    for result in (forward, reverse):
        rows = {r['Check']: r for r in validate_rna_construct(result, cassette)}
        assert rows['Transcription path']['Result'] == 'FAIL'
