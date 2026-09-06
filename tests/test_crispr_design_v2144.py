from io import BytesIO
from zipfile import ZipFile

import pytest
from Bio.Seq import Seq

from cloneone.core.contracts import MoleculeType, SequenceDocument, SourceProvenance
from cloneone.services.crispr_design import (
    MAX_OFFTARGET_GUIDES,
    MAX_TARGET_REGION_BP,
    analyze_crispr_off_targets,
    build_crispr_workbook,
    envelope_json,
    find_guides,
    guide_csv,
    guide_fasta,
    guide_features,
    off_target_csv,
    validate_target_region,
)
from cloneone.services.crispr_rules import (
    RULE_CATALOG_RELEASE,
    RULE_CATALOG_REVIEW_STATUS,
    effector_rules,
    get_effector_rule,
    rule_catalog_manifest,
)


def _dna(name: str, sequence: str, *, features=None, filename: str = "") -> SequenceDocument:
    return SequenceDocument(
        name=name,
        sequence=sequence,
        molecule_type=MoleculeType.DNA,
        source=SourceProvenance(
            method="test",
            filename=filename,
            format="FASTA" if filename else "plain text",
        ),
        features=list(features or []),
    )


def _single_guide(document: SequenceDocument, rule_id: str, **settings):
    result = find_guides(
        document,
        rule_id=rule_id,
        start_1b=1,
        end_1b=document.length,
        **settings,
    )
    assert result.results["candidate_count"] == 1
    return result, result.results["guides"][0]


def test_rule_catalog_is_versioned_source_linked_and_explicitly_pending_review():
    manifest = rule_catalog_manifest()
    assert manifest["release"] == RULE_CATALOG_RELEASE
    assert manifest["review_status"] == RULE_CATALOG_REVIEW_STATUS
    assert "pending independent scientific review" in manifest["review_status"]
    assert {rule.effector for rule in effector_rules()} == {
        "SpCas9",
        "SaCas9",
        "AsCas12a (AsCpf1)",
        "LbCas12a (LbCpf1)",
    }
    assert all(rule.references for rule in effector_rules())
    assert all(reference.doi for rule in effector_rules() for reference in rule.references)
    assert "base editors" in manifest["unsupported"]
    assert get_effector_rule("spcas9-native-ngg").pam_iupac == "NGG"


@pytest.mark.parametrize(
    ("strand", "sequence", "target", "pam", "target_bounds", "pam_bounds", "cuts"),
    [
        (
            "+",
            "AAAAAACGTACGTACGTACGTACGTAGGAAAAA",
            "ACGTACGTACGTACGTACGT",
            "AGG",
            (5, 25),
            (25, 28),
            (22, 22),
        ),
        (
            "-",
            "AAAAA" + str(Seq("ACGTACGTACGTACGTACGTAGG").reverse_complement()) + "AAAAA",
            "ACGTACGTACGTACGTACGT",
            "AGG",
            (8, 28),
            (5, 8),
            (11, 11),
        ),
    ],
)
def test_spcas9_exact_orientation_coordinates_and_cleavage(
    strand, sequence, target, pam, target_bounds, pam_bounds, cuts
):
    result, guide = _single_guide(_dna("spcas9", sequence), "spcas9-native-ngg")
    assert guide["strand"] == strand
    assert guide["target_sequence"] == target
    assert guide["guide_rna"] == target.replace("T", "U")
    assert guide["pam_sequence"] == pam
    assert (guide["target_start_0b"], guide["target_end_0b"]) == target_bounds
    assert (guide["pam_start_0b"], guide["pam_end_0b"]) == pam_bounds
    assert tuple(guide["cleavage_boundaries_0b"]) == cuts
    assert guide["on_target_score"] is None
    assert "Not calculated" in guide["on_target_method"]
    assert result.settings["rule_catalog_release"] == RULE_CATALOG_RELEASE


@pytest.mark.parametrize("guide_length", [21, 22, 23])
def test_sacas9_supported_lengths_keep_cleavage_three_bases_before_pam(guide_length):
    target = ("ACGT" * 6)[:guide_length]
    document = _dna("sacas9", "AAAAA" + target + "AAGGGT" + "AAAAA")
    _, guide = _single_guide(
        document,
        "sacas9-native-nngrrt",
        guide_length=guide_length,
    )
    assert guide["guide_dna"] == target
    assert guide["pam_sequence"] == "AAGGGT"
    assert tuple(guide["cleavage_boundaries_0b"]) == (
        guide["pam_start_0b"] - 3,
        guide["pam_start_0b"] - 3,
    )


def test_sacas9_reverse_orientation_maps_target_pam_and_cut_to_original_sequence():
    target = "ACGTACGTACGTACGTACGTA"
    motif = target + "AAGGGT"
    document = _dna("sacas9_reverse", "AAAAA" + str(Seq(motif).reverse_complement()) + "AAAAA")
    _, guide = _single_guide(document, "sacas9-native-nngrrt")
    assert guide["strand"] == "-"
    assert guide["target_sequence"] == target
    assert guide["pam_sequence"] == "AAGGGT"
    assert (guide["target_start_0b"], guide["target_end_0b"]) == (11, 32)
    assert (guide["pam_start_0b"], guide["pam_end_0b"]) == (5, 11)
    assert tuple(guide["cleavage_boundaries_0b"]) == (14, 14)


@pytest.mark.parametrize(
    "rule_id",
    ("ascas12a-native-tttv", "lbcas12a-native-tttv"),
)
@pytest.mark.parametrize(
    ("strand", "sequence", "target_bounds", "pam_bounds", "cuts"),
    [
        (
            "+",
            "CCCCCTTTAACGTACGTACGTACGTACGTACGCCCCC",
            (9, 32),
            (5, 9),
            (27, 32),
        ),
        (
            "-",
            "CCCCC"
            + str(Seq("TTTAACGTACGTACGTACGTACGTACG").reverse_complement())
            + "CCCCC",
            (5, 28),
            (28, 32),
            (10, 5),
        ),
    ],
)
def test_cas12a_exact_five_prime_pam_orientation_and_staggered_cuts(
    rule_id, strand, sequence, target_bounds, pam_bounds, cuts
):
    _, guide = _single_guide(_dna("cas12a", sequence), rule_id)
    assert guide["strand"] == strand
    assert guide["pam_sequence"] == "TTTA"
    assert (guide["target_start_0b"], guide["target_end_0b"]) == target_bounds
    assert (guide["pam_start_0b"], guide["pam_end_0b"]) == pam_bounds
    assert tuple(guide["cleavage_boundaries_0b"]) == cuts


def test_ambiguous_protospacers_are_not_silently_treated_as_candidates():
    document = _dna("ambiguous", "AAAAAACGTACGTACGTNCGTACGTAGGAAAAA")
    result = find_guides(
        document,
        rule_id="spcas9-native-ngg",
        start_1b=1,
        end_1b=document.length,
    )
    assert result.results["candidate_count"] == 0


def test_target_region_and_molecule_validation_are_explicit():
    document = _dna("target", "A" * (MAX_TARGET_REGION_BP + 1))
    with pytest.raises(ValueError, match="limited"):
        validate_target_region(document, 1, document.length)
    with pytest.raises(ValueError, match="1 ≤ start"):
        validate_target_region(_dna("short", "AAAA"), 0, 4)
    rna = SequenceDocument(name="rna", sequence="AUGC", molecule_type=MoleculeType.RNA)
    with pytest.raises(ValueError, match="DNA input only"):
        validate_target_region(rna, 1, 4)


def test_off_target_screen_excludes_the_exact_on_target_and_ranks_mismatch_context():
    target_sequence = "ACGTACGTACGTACGTACGT"
    target = _dna("target", "AAAAA" + target_sequence + "AGG" + "AAAAA")
    result, guide = _single_guide(target, "spcas9-native-ngg")
    background = _dna(
        "background",
        "CCCCC"
        + target_sequence
        + "AGG"
        + "CCCCC"
        + "TCGTACGTACGTACGTACGT"
        + "TGG"
        + "CCCCC",
        filename="background.fasta",
        features=[
            {
                "type": "CDS",
                "label": "coding_hit",
                "start": 5,
                "end": 28,
                "strand": 1,
                "parts": [{"start": 5, "end": 28, "strand": 1}],
            }
        ],
    )
    analyzed = analyze_crispr_off_targets(
        result,
        target,
        [background],
        guide_ids=[guide["candidate_id"]],
    )
    hits = analyzed.results["off_targets"]
    assert not any(hit["source_scope"] == "target sequence" for hit in hits)
    assert any(hit["risk_rank"] == "critical" for hit in hits)
    assert any(hit["risk_rank"] == "high" and hit["total_mismatches"] == 1 for hit in hits)
    exact = next(hit for hit in hits if hit["risk_rank"] == "critical")
    assert exact["functional_context"] == "coding"
    assert exact["bulges_checked"] is False
    summary = analyzed.results["off_target_summary"][guide["candidate_id"]]
    assert summary["highest_risk"] == "critical"
    assert analyzed.settings["off_target"]["strict_pam_only"] is True


def test_off_target_selection_and_mismatch_limits_are_bounded():
    document = _dna("target", "AAAAAACGTACGTACGTACGTACGTAGGAAAAA")
    result, guide = _single_guide(document, "spcas9-native-ngg")
    with pytest.raises(ValueError, match=f"no more than {MAX_OFFTARGET_GUIDES}"):
        analyze_crispr_off_targets(
            result,
            document,
            [],
            guide_ids=[guide["candidate_id"]] * 0
            + [f"missing-{index}" for index in range(MAX_OFFTARGET_GUIDES + 1)],
        )
    with pytest.raises(ValueError, match="0 ≤ seed ≤ total ≤ 4"):
        analyze_crispr_off_targets(
            result,
            document,
            [],
            guide_ids=[guide["candidate_id"]],
            maximum_total_mismatches=5,
        )


def test_exports_are_auditable_and_do_not_claim_project_storage():
    document = _dna("target", "AAAAAACGTACGTACGTACGTACGTAGGAAAAA")
    result, guide = _single_guide(document, "spcas9-native-ngg")
    assert guide["candidate_id"] in guide_csv(result)
    assert guide["guide_dna"] in guide_fasta(result)
    assert '"rule_catalog_release"' in envelope_json(result)
    assert off_target_csv(result).startswith("guide_id")
    features = guide_features(result, selected_ids=[guide["candidate_id"]])
    assert features[0]["start"] == guide["target_start_0b"]
    assert features[0]["end"] == guide["target_end_0b"]
    assert "computational candidate only" in features[0]["qualifiers"]["note"][0]

    workbook = build_crispr_workbook(result, document)
    assert workbook.startswith(b"PK")
    with ZipFile(BytesIO(workbook)) as archive:
        workbook_xml = archive.read("xl/workbook.xml").decode("utf-8")
    for sheet_name in (
        "Input",
        "Effector Rule",
        "Guides",
        "Off-targets",
        "Methods",
        "References",
        "Warnings",
    ):
        assert f'name="{sheet_name}"' in workbook_xml
