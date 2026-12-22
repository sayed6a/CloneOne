"""Regressions for defects found by cross-checking CloneOne against Biopython and primer3.

Each test pins the corrected behaviour of one finding: silent Tm fallbacks, frame-blind
stop-codon removal, missed Golden Gate overhang risks, the operator-precedence bug in
``site_summary``, the PCR simulator's circular and multi-site limits, and cut boundaries
reported at the very ends of a linear sequence.
"""
import random

import primer3
import pytest
from Bio.Restriction import BamHI, BsaI, EcoRI, HindIII, NotI
from Bio.Seq import Seq

from cloneone.legacy import pcr_tools
from cloneone.legacy import restriction_tools as rt
from cloneone.legacy.enzyme_data import ENZYMES
from cloneone.legacy.golden_gate_tools import overhang_report, validate_overhangs
from cloneone.legacy.primer_tools import (
    calc_tm,
    primer_annealing_guidance,
    primer_metrics,
    tm_estimate,
)
from cloneone.legacy.sequence_utils import remove_terminal_stop_codon


def rc(seq):
    return str(Seq(seq).reverse_complement())


# --- Tm calculations report their method -------------------------------------------

def test_clean_primer_uses_primer3_nearest_neighbor():
    primer = "ACGTACGTACGTACGTACGT"
    estimate = tm_estimate(primer)
    assert estimate.method == "primer3"
    assert estimate.is_nearest_neighbor
    assert estimate.note == ""
    assert estimate.tm_c == pytest.approx(primer3.calc_tm(primer, mv_conc=50, dv_conc=1.5,
                                                          dntp_conc=0.6, dna_conc=50))
    assert calc_tm(primer) == estimate.tm_c


@pytest.mark.parametrize("primer", ["ACGTNACGTNACGTNACGTN", "AGCTRYAGCTAGCTAGCTAG"])
def test_ambiguous_primer_tm_is_labelled_as_the_approximate_fallback(primer):
    # primer3 rejects anything but A/C/G/T. The Wallace value may still be returned,
    # but it must never be presented as a nearest-neighbor Tm.
    estimate = tm_estimate(primer)
    assert estimate.method == "wallace"
    assert not estimate.is_nearest_neighbor
    assert "Wallace" in estimate.note
    assert any(base in estimate.note for base in "NRY")
    wallace = 2 * (primer.count("A") + primer.count("T")) + 4 * (primer.count("G") + primer.count("C"))
    assert estimate.tm_c == pytest.approx(wallace)


def test_primer_metrics_records_the_tm_method():
    metrics = primer_metrics("GGGGACGTACGTACGTACGTACGT", "ACGTACGTACGTACGTACGT")
    assert metrics.tm_method == "primer3"
    assert metrics.tm_note == ""
    # Full-oligo thermodynamics rejects ambiguous oligos outright, so primer_metrics
    # never reaches the fallback; the annealing guidance below is the reachable path.
    with pytest.raises(ValueError, match="A/C/G/T only"):
        primer_metrics("GGGGACGTNACGTNACGTNACGTN", "ACGTNACGTNACGTNACGTN")


def test_annealing_guidance_carries_the_tm_method_per_primer():
    guidance = primer_annealing_guidance("ACGTNACGTNACGTNACGTN", "ACGTACGTACGTACGTACGT")
    assert guidance["forward_tm_method"] == "wallace"
    assert guidance["reverse_tm_method"] == "primer3"
    assert len(guidance["tm_notes"]) == 1
    assert not primer_annealing_guidance("ACGTACGTACGTACGTACGT", "ACGTACGTACGTACGTACGT")["tm_notes"]


# --- Stop-codon removal respects the reading frame ---------------------------------

def test_out_of_frame_terminal_stop_is_left_in_place():
    # 10 nt ending in TAA: the triplet is not in frame, so removing it would delete
    # three bases of coding sequence and leave a 7-nt insert.
    seq = "ATGAAACTAA"
    edited, removed = remove_terminal_stop_codon(seq)
    assert (edited, removed) == (seq, "")


def test_in_frame_terminal_stop_is_still_removed():
    seq = "ATG" + "GCT" * 20 + "TAA"
    edited, removed = remove_terminal_stop_codon(seq)
    assert removed == "TAA"
    assert edited == seq[:-3]
    assert len(edited) % 3 == 0


# --- Golden Gate overhang fidelity --------------------------------------------------

def test_one_base_difference_between_overhangs_is_reported():
    report = overhang_report("AATG", "AATC")
    assert not report["blocking"]
    assert any("one base" in note for note in report["advisory"])


def test_at_only_overhangs_are_reported_as_weak_and_cross_ligating():
    report = overhang_report("AAAA", "TTTA")
    assert not report["blocking"]
    advisory = " ".join(report["advisory"])
    assert "cross-ligate" in advisory
    assert advisory.count("no G/C") == 2


def test_standard_moclo_overhang_pair_raises_nothing():
    assert overhang_report("AATG", "GCTT") == {"blocking": [], "advisory": []}


@pytest.mark.parametrize("left,right,fault", [
    ("AATG", "AATG", "identical"),
    ("AATG", "CATT", "reverse complements"),
    ("GCGC", "AATG", "self-ligate"),
    ("NNNN", "GCTT", "A/C/G/T only"),
    ("AAT", "GCTT", "4 nt"),
])
def test_unusable_overhangs_stay_blocking(left, right, fault):
    report = overhang_report(left, right)
    assert any(fault in note for note in report["blocking"])
    # The flat helper keeps every message for existing callers.
    assert set(validate_overhangs(left, right)) >= set(report["blocking"])


# --- site_summary overhang text ------------------------------------------------------

@pytest.mark.parametrize("enzyme,seq", [("EcoRI", "AAAGAATTCAAA"), ("BamHI", "AAAGGATCCAAA"),
                                        ("HindIII", "AAAAAGCTTAAA")])
def test_sticky_end_summary_reports_the_catalogue_overhang(enzyme, seq):
    summary = rt.site_summary(seq, enzyme)
    assert summary["overhang"] == ENZYMES[enzyme]["overhang"]
    assert summary["overhang"] != "sequence-dependent"


def test_blunt_summary_still_reads_blunt_and_undefined_overhangs_stay_sequence_dependent():
    assert rt.site_summary("AAACCCGGGAAA", "SmaI")["overhang"] == "blunt"
    undefined = [name for name, meta in ENZYMES.items()
                 if not meta["overhang"] and meta["end_type"] != "blunt"]
    for name in undefined[:5]:
        site = ENZYMES[name]["site"]
        if set(site) <= set("ACGT"):
            assert rt.site_summary("A" * 30 + site + "A" * 30, name)["overhang"] == "sequence-dependent"


# --- Restriction cut boundaries ------------------------------------------------------

@pytest.mark.parametrize("enzyme", [EcoRI, BamHI, HindIII, NotI, BsaI])
def test_linear_cut_set_matches_biopython_at_the_sequence_ends(enzyme):
    name, site = str(enzyme), str(enzyme.site)
    for seq in (site, site + "A" * 40, "A" * 40 + site, "A" * 40 + site + "A" * 40):
        supported = sorted({cut["top"] for hit in rt.recognition_hits(seq, name, False)
                            for cut in hit["cuts"] if cut["supported"]})
        assert supported == sorted(rt.cut_positions(seq, name, False))


def test_cut_boundary_at_a_molecule_end_is_not_supported():
    # Sau3AI (GATC, blunt-ended geometry at the site edges) cutting a sequence that
    # ends exactly at its bottom-strand boundary cannot release a fragment.
    seq = "AAAAGATC"
    hits = rt.recognition_hits(seq, "Sau3AI", False)
    assert hits and not any(cut["supported"] for hit in hits for cut in hit["cuts"])
    assert rt.cut_positions(seq, "Sau3AI", False) == []


def test_circular_geometry_still_supports_origin_spanning_cuts():
    plasmid = "ACGT" * 50 + "GAATTC" + "TGCA" * 50
    rotated = plasmid[-3:] + plasmid[:-3]
    supported = sorted({cut["top"] for hit in rt.recognition_hits(rotated, "EcoRI", True)
                        for cut in hit["cuts"] if cut["supported"]})
    assert supported == sorted(rt.cut_positions(rotated, "EcoRI", True))
    assert len(supported) == 1


def test_degenerate_both_strand_sites_report_each_orientation():
    # MspJI's CNNR and its complement YNNG can match the same position. Biopython's
    # alternation regex credits one strand only; both cuts are reported here.
    seq = "T" * 200 + "CAAG" + "T" * 200
    hits = rt.recognition_hits(seq, "MspJI", False)
    assert {hit["strand"] for hit in hits} == {1, -1}
    tops = {cut["top"] for hit in hits for cut in hit["cuts"] if cut["supported"]}
    assert tops == {187, 213}
    assert set(rt.cut_positions(seq, "MspJI", False)) < tops


# --- PCR simulation ------------------------------------------------------------------

@pytest.fixture
def template():
    rng = random.Random(20261010)
    return "".join(rng.choice("ACGT") for _ in range(2000))


def test_interior_product_is_the_exact_template_slice(template):
    result = pcr_tools.simulate_pcr(template, template[100:120], rc(template[400:420]))
    assert result.success
    assert result.product == template[100:420]
    assert (result.forward_sites, result.reverse_sites) == (1, 1)


def test_origin_spanning_product_needs_the_circular_flag(template):
    forward, reverse = template[1900:1920], rc(template[80:100])
    assert not pcr_tools.simulate_pcr(template, forward, reverse).success

    plasmid = pcr_tools.simulate_pcr(template, forward, reverse, circular=True)
    assert plasmid.success
    assert plasmid.product == template[1900:] + template[:100]


def test_primers_abutting_around_the_origin_amplify_the_whole_plasmid(template):
    result = pcr_tools.simulate_pcr(template, template[1000:1020], rc(template[980:1000]),
                                    circular=True)
    assert result.success
    assert len(result.product) == len(template)


def test_primers_that_overlap_across_the_origin_give_no_product(template):
    result = pcr_tools.simulate_pcr(template, template[1990:] + template[:10],
                                    rc(template[5:25]), circular=True)
    assert not result.success
    assert not result.products


def test_repeated_primer_site_reports_every_product_instead_of_choosing_one(template):
    forward, reverse = template[100:120], rc(template[400:420])
    duplicated = template[:250] + forward + template[250:]
    result = pcr_tools.simulate_pcr(duplicated, forward, reverse)
    assert not result.success
    assert len(result.products) == 2
    assert sorted(len(p) for p in result.products) == [190, 340]
    assert result.forward_sites == 2
    assert "2 distinct products" in result.message


def test_overlapping_primers_give_no_product_but_abutting_primers_do(template):
    assert pcr_tools.simulate_pcr(template, template[100:120], rc(template[120:140])).success
    assert not pcr_tools.simulate_pcr(template, template[100:120], rc(template[110:130])).success


def test_extensions_are_added_to_the_reported_product(template):
    result = pcr_tools.simulate_pcr(template, template[100:120], rc(template[400:420]),
                                    fwd_ext="GGGG", rev_ext="TTTT")
    assert result.product == "GGGG" + template[100:420] + "AAAA"


@pytest.mark.parametrize("template_seq,forward,reverse,expected", [
    ("", "ACGT", "ACGT", "template and both primers"),
    ("ACGT", "ACGTACGTACGT", "ACGT", "longer than the template"),
])
def test_pcr_guard_conditions_are_explicit(template_seq, forward, reverse, expected):
    result = pcr_tools.simulate_pcr(template_seq, forward, reverse)
    assert not result.success
    assert expected in result.message
