from Bio.SeqUtils.ProtParam import ProteinAnalysis

from cloneone.core.contracts import MoleculeType, SequenceDocument
from cloneone.services.orf_analysis import (
    OrfSettings,
    SequenceClass,
    StartCodonPolicy,
    analyze_orfs,
)
from cloneone.services.project_results import save_project_fasta_record
from cloneone.services.protein_analysis import calculate_protein_properties
from cloneone.services.translation import run_translation, translation_from_orf_analysis


def _document(sequence="CCCATGAAACCCGGGTTTTAA"):
    return SequenceDocument(name="translation_demo", sequence=sequence, molecule_type=MoleculeType.DNA)


def _settings():
    return OrfSettings(
        sequence_class=SequenceClass.PROKARYOTIC,
        genetic_code=11,
        start_codon_policy=StartCodonPolicy.ATG_ONLY,
        minimum_protein_length=1,
    )


def test_orf_finder_and_translate_use_identical_shared_orf_results():
    document = _document()
    finder = analyze_orfs(document, _settings())
    translation = run_translation(document, _settings())
    assert translation.results["orf_analysis"] == finder.results
    assert translation.results["selected_candidate"] == finder.results["candidates"][0]


def test_manual_candidate_translation_reuses_existing_analysis_without_reranking():
    document = _document("ATGAAATAACCCATGCCCCCCCTAA")
    analysis = analyze_orfs(document, _settings())
    candidate_id = analysis.results["candidates"][1]["candidate_id"]
    translation = translation_from_orf_analysis(
        document,
        analysis,
        candidate_id=candidate_id,
    )
    assert translation.results["orf_analysis"] is analysis.results
    assert translation.settings["selected_candidate_id"] == candidate_id


def test_protein_properties_match_biopython_protparam_reference_calculations():
    protein = "MKWVTFISLLFLFSSAYSR"
    expected = ProteinAnalysis(protein)
    properties = calculate_protein_properties(protein)
    assert properties["molecular_weight_da"] == round(expected.molecular_weight(), 6)
    assert properties["theoretical_pi"] == round(expected.isoelectric_point(), 6)
    assert properties["instability_index"] == round(expected.instability_index(), 6)
    assert properties["gravy"] == round(expected.gravy(), 6)
    reduced, disulfide = expected.molar_extinction_coefficient()
    assert properties["extinction_coefficient_reduced_molar"] == reduced
    assert properties["extinction_coefficient_disulfide_molar"] == disulfide


def test_atomic_composition_uses_residue_formula_plus_terminal_water():
    properties = calculate_protein_properties("AC")
    assert properties["atomic_composition"] == {
        "counts": {"C": 6, "H": 12, "N": 2, "O": 3, "S": 1},
        "formula": "C6H12N2O3S1",
        "total_atoms": 24,
    }


def test_half_life_reports_selected_context_and_all_contexts():
    properties = calculate_protein_properties(
        "MKWV",
        half_life_context="E. coli (in vivo)",
    )
    assert properties["estimated_half_life"] == ">10 hours"
    assert properties["estimated_half_life_all_contexts"] == {
        "Mammalian reticulocytes (in vitro)": "30 hours",
        "Yeast (in vivo)": ">20 hours",
        "E. coli (in vivo)": ">10 hours",
    }
    assert "N-end-rule" in properties["assumptions"]["half_life"]


def test_ambiguous_protein_reports_partial_composition_without_false_precision():
    properties = calculate_protein_properties("MX")
    assert properties["status"].startswith("Partial")
    assert properties["unknown_symbols"] == ["X"]
    assert properties["molecular_weight_da"] is None
    assert properties["theoretical_pi"] is None
    assert properties["instability_index"] is None


def test_protein_fasta_project_save_is_explicit_and_uses_faa_suffix(tmp_path):
    path = save_project_fasta_record(
        tmp_path,
        "Untitled",
        "candidate_protein",
        "MKWVTF",
        record_name="candidate_1",
        molecule_type=MoleculeType.PROTEIN,
        description="CloneOne ORF translation",
    )
    assert path.name == "candidate_protein.faa"
    assert path.read_text(encoding="utf-8") == (
        ">candidate_1 CloneOne ORF translation\nMKWVTF\n"
    )
