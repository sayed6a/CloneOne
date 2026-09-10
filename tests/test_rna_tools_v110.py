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
    RNA_INPUT_ORIENTATIONS,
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
    assert "Proceed to Cloning Strategy" in rna_ui
    assert "gibson_design" in rna_ui
    assert "ligate_selected_restriction_fragment" in rna_ui
    assert "golden_gate_design" in rna_ui
    assert "homology_design" in rna_ui
    assert 'st.session_state["workflow_tabs"] = "RNA Expression Cloning"' not in rna_ui
