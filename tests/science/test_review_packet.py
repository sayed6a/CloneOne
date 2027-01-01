"""The reviewer packet is held to the catalogues it describes.

`docs/SCIENTIFIC_REVIEW_PACKET.md` states the rules, counts, thresholds and
bounds an outside reviewer is asked to check. A packet that drifts from the
code sends a reviewer to confirm something the program no longer does, so the
numbers in it are asserted here rather than trusted.
"""

from __future__ import annotations

import inspect
import re
from collections import Counter
from pathlib import Path

import pytest

from cloneone.services import crispr_design, crispr_rules, scientific_guides

PACKET = Path(__file__).resolve().parents[2] / "docs" / "SCIENTIFIC_REVIEW_PACKET.md"


@pytest.fixture(scope="module")
def packet() -> str:
    return PACKET.read_text(encoding="utf-8")


def test_the_packet_names_every_effector_rule_and_its_numbers(packet):
    rules = crispr_rules.effector_rules()
    assert len(rules) == 4
    for rule in rules:
        assert f"`{rule.rule_id}`" in packet
        assert rule.pam_iupac in packet
        assert f"| {rule.cleavage_offsets[0]}, {rule.cleavage_offsets[1]} |" in packet
        assert f"{rule.seed_length} nt" in packet
        assert rule.seed_side == "pam-proximal"
        assert not rule.bulges_supported


def test_the_packet_frames_the_review_as_the_catalogue_does(packet):
    status = "source-linked; pending independent scientific review"
    assert crispr_rules.RULE_CATALOG_REVIEW_STATUS == status
    assert scientific_guides.GUIDE_CATALOG_REVIEW_STATUS == status
    assert crispr_rules.RULE_CATALOG_RELEASE in packet
    # No activity score is claimed, which is what makes the review a review of
    # rule fidelity rather than of a model.
    for rule in crispr_rules.effector_rules():
        assert "Not calculated" in rule.on_target_method


def test_the_packet_lists_exactly_the_sources_part_a_rests_on(packet):
    cited = {ref.doi for rule in crispr_rules.effector_rules() for ref in rule.references}
    assert len(cited) == 6
    for doi in cited:
        assert doi in packet


def test_the_packet_counts_the_guide_catalogue_correctly(packet):
    articles = list(scientific_guides.guide_articles())
    assert len(articles) == 29
    counts = Counter(article.guide_type for article in articles)
    assert counts[scientific_guides.CLONING] == 13
    assert counts[scientific_guides.INTEGRATION] == 10
    assert counts[scientific_guides.CRISPR] == 6
    for text in (
        "29 articles",
        "| Cloning Strategy Guide | 13 |",
        "| Genome Integration Guide | 10 |",
        "| CRISPR-Cas System Guide | 6 |",
    ):
        assert text in packet
    assert len({ref.source_id for a in articles for ref in a.references}) == 30
    assert "30 cited sources" in packet


def test_the_packet_quotes_every_stronger_warning(packet):
    standard = (
        "Educational planning information only; verify the design and protocol experimentally."
    )
    counts = Counter(article.warning for article in scientific_guides.guide_articles())
    assert counts[standard] == 23
    assert "23 carry the standing one" in packet
    plain = packet.replace("*", "")
    for warning, number in counts.items():
        if warning != standard:
            assert number == 1 or warning.startswith("Educational only.")
            assert warning.rstrip(".") in plain


def test_the_packet_states_the_off_target_defaults_and_bounds(packet):
    parameters = inspect.signature(crispr_design.analyze_crispr_off_targets).parameters
    assert parameters["maximum_total_mismatches"].default == 4
    assert parameters["maximum_seed_mismatches"].default == 2
    assert "at most 4 total mismatches, at most 2 within the seed" in packet
    assert (
        crispr_design.MAX_TARGET_REGION_BP,
        crispr_design.MAX_GUIDE_CANDIDATES,
        crispr_design.MAX_OFFTARGET_GUIDES,
        crispr_design.MAX_OFFTARGET_HITS_PER_GUIDE,
    ) == (100_000, 10_000, 20, 200)
    assert "100 kb per target region, 10,000 candidate guides, 20 guides and 200" in packet


def test_the_packet_keeps_cas13_out_of_the_finder(packet):
    cas13 = [a for a in scientific_guides.guide_articles() if "cas13" in a.article_id]
    assert len(cas13) == 3
    assert all(article.compatible_tools == () for article in cas13)
    assert "deliberately absent from the guide finder" in packet
    assert all(rule.target_molecule == "DNA" for rule in crispr_rules.effector_rules())


def test_the_packet_asks_its_questions_in_order(packet):
    for part in ("### A.5", "### B.3"):
        questions = packet.split(part)[1].split("---")[0]
        numbers = [int(found) for found in re.findall(r"^(\d+)\. ", questions, re.MULTILINE)]
        assert numbers == list(range(1, len(numbers) + 1)), (part, numbers)
        assert len(numbers) >= 7
