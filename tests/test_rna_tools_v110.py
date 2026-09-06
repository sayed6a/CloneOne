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
    RNAExpressionRequest,
    assemble_rna_expression_cassette,
    plan_rna_expression,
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


def test_same_rna_sequence_analysis_name_exists_in_both_basic_tool_domains():
    domains = dict(basic_tool_domains())
    for domain in (PROKARYOTIC_DOMAIN, EUKARYOTIC_DOMAIN):
        labels = [tool.display_name for _, tools in domains[domain] for tool in tools]
        assert labels.count("RNA Sequence Analysis") == 1
    rna_routes = [tool for tool in public_tools() if tool.display_name == "RNA Sequence Analysis"]
    assert {tool.tool_id for tool in rna_routes} == {
        "prokaryotic_rna_analysis",
        "eukaryotic_rna_analysis",
    }
    assert {tool.slug for tool in rna_routes} == {
        "prokaryotic-rna-analysis",
        "eukaryotic-rna-analysis",
    }


def test_annotated_prokaryotic_16s_is_rna_not_cds():
    seq = "A" * 1500
    doc = _document(seq, features=[_rna_feature("rRNA", "16S ribosomal RNA", len(seq))])
    result = classify_rna_sequence(doc, domain=PROKARYOTIC_DOMAIN)
    classification = result.results["classification"]
    assert classification["rna_class"] == "rRNA"
    assert classification["subtype"] == "16S / SSU rRNA"
    assert classification["confidence"] == "High"
    assert "Do not codon-optimize" in result.results["expression_context"]["sequence_optimization"]


def test_raw_bacterial_16s_signature_is_only_moderate_screening_evidence():
    head = "AGAGTTTGATCCTGGCTCAG"
    doc = _document(head + "A" * (1500 - len(head)))
    result = classify_rna_sequence(doc, domain=PROKARYOTIC_DOMAIN)
    classification = result.results["classification"]
    assert classification["rna_class"] == "rRNA"
    assert classification["subtype"] == "16S / SSU rRNA candidate"
    assert classification["confidence"] == "Moderate"
    assert any("Rfam/Infernal" in warning for warning in result.warnings)


def test_raw_human_like_18s_signature_routes_to_eukaryotic_rna():
    head = "TACCTGGTTGATCCTGCCAG"
    doc = _document(head + "A" * (1869 - len(head)))
    result = classify_rna_sequence(doc, domain=EUKARYOTIC_DOMAIN)
    classification = result.results["classification"]
    assert classification["rna_class"] == "rRNA"
    assert classification["subtype"] == "18S / SSU rRNA candidate"
    assert classification["confidence"] == "Moderate"


def test_actual_rna_alphabet_is_detected_even_when_biotype_is_unresolved():
    doc = _document("AUGCUUUGGCAU", molecule=MoleculeType.RNA)
    detection = lightweight_rna_detection(doc, domain=PROKARYOTIC_DOMAIN)
    assert detection["is_rna_like"] is True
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
    assert {"promoter", "five_prime_context", "rna_gene", "three_prime_context", "terminator"} <= required
    assert any("does not by itself" in warning for warning in plan.warnings)


def test_user_supplied_cassette_preserves_rna_primary_sequence_and_requires_parts():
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
            component_sequences={"promoter": "AAAA"},
            required_components=plan.results["components"],
        )

    cassette = assemble_rna_expression_cassette(
        name="complete",
        rna_sequence="AUGCUU",
        component_sequences={
            "promoter": "AAAA",
            "five_prime_context": "CCCC",
            "three_prime_context": "GGGG",
            "terminator": "TTTT",
        },
        required_components=plan.results["components"],
    )
    assert cassette.sequence == "AAAACCCCATGCTTGGGGTTTT"
    assert cassette.annotations["component_source_policy"] == "user-supplied-only"
    rna_feature = next(feature for feature in cassette.features if feature["label"] == "RNA gene")
    assert cassette.sequence[rna_feature["start"] : rna_feature["end"]] == "ATGCTT"


def test_cds_tools_contain_rna_guardrail_routing_without_embedding_rna_analysis_logic():
    orf_source = (ROOT / "cloneone" / "ui" / "orf_finder.py").read_text(encoding="utf-8")
    translate_source = (ROOT / "cloneone" / "ui" / "translate.py").read_text(encoding="utf-8")
    workbench = (ROOT / "cloneone" / "ui" / "workbench.py").read_text(encoding="utf-8")
    assert "Open RNA Sequence Analysis" in orf_source
    assert "Open RNA Sequence Analysis" in translate_source
    assert "Open RNA Expression Cloning" in workbench
    assert "structural_rna_likely" in workbench
    assert 'TAB_RNA_EXPRESSION="RNA Expression Cloning"' in workbench
    assert '("CDS Expression Cloning"' in workbench
