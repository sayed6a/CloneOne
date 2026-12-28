from pathlib import Path

from cloneone.legacy.primer_tools import calc_tm, optimize_terminal_annealing_primers
from cloneone.legacy.sequence_utils import remove_terminal_stop_codon


def test_vector_stage_can_remove_terminal_stop_without_blocking_cloning():
    seq="ATG" + "GCT" * 20 + "TAA"
    edited, removed = remove_terminal_stop_codon(seq)
    assert removed == "TAA"
    assert edited == seq[:-3]
    assert len(edited) % 3 == 0


def test_terminal_stop_helper_leaves_stopless_construct_unchanged():
    seq="ATG" + "GCT" * 20
    edited, removed = remove_terminal_stop_codon(seq)
    assert edited == seq
    assert removed == ""


def test_terminal_cloning_annealing_regions_can_move_away_from_20_nt():
    # GC-rich termini should permit the Tm-based optimizer to select the best
    # terminal length rather than forcing a fixed 20-nt region.
    template=("ATG" + "GCGCGCGCGCGCGCGCGCGCGCGCGCGCGC" + "GCT"*20 + "CGCGCGCGCGCGCGCGCGCGCGCGCGCGCG")
    fwd, rev = optimize_terminal_annealing_primers(template, target_tm=60.0, min_len=18, max_len=28)
    assert 18 <= len(fwd) <= 28
    assert 18 <= len(rev) <= 28
    assert fwd == template[:len(fwd)]
    # The selected regions should be in a practical Tm neighborhood rather than
    # being fixed solely by length.
    assert calc_tm(fwd) > 50
    assert calc_tm(rev) > 50


def test_workflow_has_cds_and_rna_cloning_then_post_application_groups_and_separate_primer_page():
    root=Path(__file__).resolve().parents[1]
    source=(root/"cloneone"/"ui"/"workbench.py").read_text(encoding="utf-8")
    assert 'TAB_CONSTRUCT="Final Construct Validation"' in source
    assert 'TAB_PRIMERS="Suggested Cloning Primers"' in source
    assert 'TAB_VERIFICATION="Sequenced Construct Validation"' in source
    assert 'TAB_RNA_EXPRESSION="RNA Expression Cloning"' in source
    assert '("CDS Expression Cloning",' in source
    assert '("RNA Expression Cloning",' in source
    for label in ('TAB_EXPRESSION','TAB_RNA_EXPRESSION','TAB_INPUTS','TAB_CONSTRUCT','TAB_PRIMERS','TAB_AI_REVIEW','TAB_VERIFICATION'):
        assert label in source[source.index('WORKFLOW_TABS='):source.index('# Mouse-first interaction styling')]
    for label in ('TAB_TUTORIAL','TAB_ABOUT'):
        assert label not in source[source.index('WORKFLOW_TABS='):source.index('# Mouse-first interaction styling')]
    assert 'TAB_CLONING=' not in source
    assert 'render_suggested_cloning_primers(' in source
    # The page dispatches through the shared primer service, which CloneOne for
    # Mac's primer stage calls too, so the two produce the same files.
    primers=(root/"cloneone"/"ui"/"suggested_cloning_primers.py").read_text(encoding="utf-8")
    assert 'design_primers_for_purpose' in primers
    assert 'design_detection_primers' in (root/"cloneone"/"services"/"primer_design.py").read_text(encoding="utf-8")
    assert 'C-For optional frame bases' not in source
    assert 'C-Rev optional frame bases' not in source
