import io
import random
import zipfile

import primer3
import pytest

from cloneone.core.contracts import MoleculeType, SequenceDocument, SourceProvenance
from cloneone.legacy.sequence_utils import reverse_complement
from cloneone.services.primer_design import (
    LONG_READ_PROFILES,
    adaptive_detection_range,
    analyze_local_specificity,
    build_primer_workbook,
    design_cloning_primers,
    design_detection_primers,
    design_qpcr_primers,
    design_sequencing_primers,
    find_binding_sites,
    oligo_metrics,
    primer_rows,
    screen_terminal_restriction_sites,
    validate_target_region,
)


def _sequence(length: int = 1_800) -> str:
    generator = random.Random(271828)
    return "".join(generator.choice("ACGT") for _ in range(length))


def _document(name: str = "stage6_fixture", sequence: str | None = None) -> SequenceDocument:
    return SequenceDocument(
        name=name,
        sequence=sequence or _sequence(),
        molecule_type=MoleculeType.DNA,
        source=SourceProvenance(
            method="test",
            filename=f"{name}.fasta",
            format="fasta",
            sha256="fixture-sha256",
        ),
    )


def _region(document: SequenceDocument):
    return validate_target_region(document, 301, 1300)


def test_adaptive_detection_defaults_and_primer3_coordinates_are_exact():
    assert adaptive_detection_range(46) == (46, 46)
    assert adaptive_detection_range(200) == (180, 200)
    assert adaptive_detection_range(400) == (250, 300)
    assert adaptive_detection_range(1_000) == (400, 500)

    document = _document()
    envelope = design_detection_primers(document, _region(document))
    forward, reverse = envelope.results["primers"]
    amplicon = envelope.results["amplicons"][0]

    assert 400 <= amplicon["size_bp"] <= 500
    assert amplicon["sequence"] == document.sequence[amplicon["start_0b"] : amplicon["end_0b"]]
    assert (
        forward["annealing_sequence"]
        == document.sequence[forward["target_start_0b"] : forward["target_end_0b"]]
    )
    assert reverse["annealing_sequence"] == reverse_complement(
        document.sequence[reverse["target_start_0b"] : reverse["target_end_0b"]]
    )
    assert forward["tm_c"] == round(primer3.calc_tm(forward["annealing_sequence"]), 3)
    assert reverse["tm_c"] == round(primer3.calc_tm(reverse["annealing_sequence"]), 3)


def test_structure_metrics_match_primer3_reference_calls():
    sequence = "ACGTTGCACTGATCGTACGA"
    partner = "TGCAGTACGATCAGTGCAAC"
    metrics = oligo_metrics(sequence, partner=partner)

    assert metrics["hairpin"]["tm_c"] == round(primer3.calc_hairpin(sequence).tm, 3)
    assert metrics["homodimer"]["tm_c"] == round(primer3.calc_homodimer(sequence).tm, 3)
    assert metrics["heterodimer"]["tm_c"] == round(
        primer3.calc_heterodimer(sequence, partner).tm, 3
    )


def test_cloning_primers_keep_tail_anatomy_separate_from_annealing_tm():
    document = _document()
    envelope = design_cloning_primers(
        document,
        _region(document),
        forward_enzyme="EcoRI",
        reverse_enzyme="XhoI",
        forward_addition="ATG",
        reverse_addition="TAA",
        forward_linker="GGT",
        reverse_linker="GGC",
    )

    for primer in envelope.results["primers"]:
        assert primer["full_sequence"] == "".join(primer["components"].values())
        assert primer["tm_c"] == round(primer3.calc_tm(primer["annealing_sequence"]), 3)
        assert primer["complete_length"] > primer["annealing_length"]
    assert envelope.settings["forward_ladder_valid"] is True
    assert envelope.settings["reverse_ladder_valid"] is True
    assert set(envelope.settings["internal_site_screen"]) == {"EcoRI", "XhoI"}
    assert "Tails / added components" in primer_rows(envelope)[0]


def test_cloning_terminal_sites_are_optional_and_internal_sites_require_confirmation():
    sequence = list(_sequence())
    sequence[500:506] = "GAATTC"
    document = _document(sequence="".join(sequence))
    region = _region(document)

    screen = screen_terminal_restriction_sites(
        document,
        region,
        forward_enzyme="EcoRI",
        reverse_enzyme=None,
    )
    assert screen[0]["target_positions_1b"] == [501]
    assert screen[0]["whole_sequence_positions_1b"] == [501]
    assert "confirmation required" in screen[0]["status"]

    with pytest.raises(ValueError, match="explicitly confirm"):
        design_cloning_primers(
            document,
            region,
            forward_enzyme="EcoRI",
            reverse_enzyme=None,
        )

    confirmed = design_cloning_primers(
        document,
        region,
        forward_enzyme="EcoRI",
        reverse_enzyme=None,
        confirm_internal_sites=True,
    )
    assert confirmed.settings["internal_sites_confirmed"] is True
    assert any("explicitly confirmed" in warning for warning in confirmed.warnings)

    no_site_document = _document()
    without_sites = design_cloning_primers(
        no_site_document,
        _region(no_site_document),
        forward_enzyme=None,
        reverse_enzyme=None,
    )
    for primer in without_sites.results["primers"]:
        assert primer["components"]["restriction_site"] == ""
        assert primer["components"]["protective_bases"] == ""


def test_qpcr_taqman_strategy_has_internal_labelled_probe_and_miqe_reference():
    document = _document()
    envelope = design_qpcr_primers(
        document,
        _region(document),
        taqman_strategy=True,
        reporter_dye="FAM",
        quencher="NFQ-MGB",
    )

    amplicon = envelope.results["amplicons"][0]
    probe = envelope.results["probes"][0]
    assert 100 <= amplicon["size_bp"] <= 150
    assert amplicon["start_0b"] <= probe["start_0b"] < probe["end_0b"] <= amplicon["end_0b"]
    assert probe["labelled_sequence"].startswith("5′-FAM-")
    assert probe["labelled_sequence"].endswith("-NFQ-MGB-3′")
    assert probe["tm_c"] == round(primer3.calc_tm(probe["sequence"]), 3)
    assert envelope.settings["taqman_strategy_only"] is True
    assert {reference.source_id for reference in envelope.references} >= {"miqe-2", "taqman"}


def test_sanger_and_platform_aware_long_read_workflows_are_method_labelled():
    document = _document()
    region = _region(document)
    sanger = design_sequencing_primers(
        document,
        region,
        workflow="Sanger sequencing",
    )
    assert sanger.results["primers"]
    assert sanger.settings["preferred_read_coverage_bp"] == [500, 700]
    assert "coverage_gaps_0b" in sanger.settings
    assert all("expected_coverage_1b" in primer for primer in sanger.results["primers"])

    platform = "Oxford Nanopore — amplicon/ligation"
    long_read = design_sequencing_primers(
        document,
        region,
        workflow="Long-read sequencing",
        platform=platform,
    )
    assert long_read.settings["platform_profile"] == LONG_READ_PROFILES[platform]
    assert all(
        primer["components"]["user_verified_5_prime_addition"] == ""
        for primer in long_read.results["primers"]
    )
    assert any("does not guess" in warning for warning in long_read.warnings)


def test_local_specificity_weights_three_prime_mismatches_and_reports_products():
    primer = "ACGTTGCACTGATCGTACGA"
    internal_mismatch = list(primer)
    internal_mismatch[2] = "A" if internal_mismatch[2] != "A" else "C"
    three_prime_mismatch = list(primer)
    three_prime_mismatch[-1] = "A" if three_prime_mismatch[-1] != "A" else "C"
    search = "TTTT" + "".join(internal_mismatch) + "GGGG" + "".join(three_prime_mismatch)
    sites = [
        site
        for site in find_binding_sites(search, primer, record_name="local", primer_name="P")
        if site["strand"] == "+"
    ]
    assert len(sites) == 2
    internal = next(site for site in sites if site["start_0b"] == 4)
    terminal = next(site for site in sites if site["start_0b"] == 28)
    assert internal["identity_percent"] == terminal["identity_percent"] == 95.0
    assert internal["risk_score"] > terminal["risk_score"]
    assert terminal["three_prime_mismatch_positions"] == [20]

    document = _document()
    envelope = design_detection_primers(document, _region(document))
    forward, reverse = envelope.results["primers"]
    background_sequence = (
        "A" * 80
        + forward["annealing_sequence"]
        + "C" * 90
        + reverse_complement(reverse["annealing_sequence"])
        + "T" * 80
    )
    background = _document("background", background_sequence)
    specificity = analyze_local_specificity(envelope, document, [background])
    assert specificity["target_statement"] == (
        "No relevant off-target binding site was found within the provided target sequence."
    )
    assert specificity["background_record_count"] == 1
    assert "genome-wide specificity was not assessed" not in specificity["background_statement"]
    assert specificity["background_sites"]
    assert any(
        product["record"].startswith("background") for product in specificity["unintended_products"]
    )
    assert all("three_prime_mismatch_positions" in site for site in specificity["background_sites"])


def test_no_background_makes_no_genome_claim_and_workbook_has_all_approved_sheets():
    document = _document()
    envelope = design_qpcr_primers(document, _region(document), taqman_strategy=True)
    specificity = analyze_local_specificity(envelope, document)
    assert specificity["target_statement"] == (
        "No relevant off-target binding site was found within the provided target sequence."
    )
    assert specificity["background_statement"] == (
        "No genome/background FASTA was supplied; genome-wide specificity was not assessed."
    )

    workbook = build_primer_workbook(envelope, document)
    assert workbook.startswith(b"PK")
    with zipfile.ZipFile(io.BytesIO(workbook)) as archive:
        workbook_xml = archive.read("xl/workbook.xml").decode("utf-8")
    for sheet in (
        "Input",
        "Target",
        "Primers",
        "Probes",
        "Amplicons",
        "Off-targets",
        "Settings",
        "Warnings",
        "Methods",
    ):
        assert f'name="{sheet}"' in workbook_xml
