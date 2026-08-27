from pathlib import Path

from primer_tools import optimize_terminal_annealing_primers, calc_tm
from sequence_utils import remove_terminal_stop_codon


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


def test_workflow_has_project_directory_plus_four_scientific_workspaces_and_primer_views_live_in_final_review():
    root=Path(__file__).resolve().parents[1]
    source=(root/"cloneone"/"ui"/"workbench.py").read_text()
    assert 'TAB_CONSTRUCT="Construct Annotation Tool"' in source
    for label in ('TAB_PROJECTS','TAB_EXPRESSION','TAB_INPUTS','TAB_CONSTRUCT','TAB_VERIFICATION','TAB_AI_REVIEW'):
        assert label in source[source.index('WORKFLOW_TABS='):source.index('# Mouse-first interaction styling')]
    for label in ('TAB_TUTORIAL','TAB_ABOUT'):
        assert label not in source[source.index('WORKFLOW_TABS='):source.index('# Mouse-first interaction styling')]
    assert 'TAB_CLONING=' not in source
    assert '"Optimized cloning primers","Clone detection primers","Sequencing primers","PCR annealing temperature"' in source
    assert 'C-For optional frame bases' not in source
    assert 'C-Rev optional frame bases' not in source
