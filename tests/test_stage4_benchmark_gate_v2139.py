from cloneone.core.contracts import MoleculeType, SequenceDocument, SourceProvenance
from cloneone.services.orf_analysis import (
    OrfSettings,
    SequenceClass,
    StartCodonPolicy,
    analyze_orfs,
)
from cloneone.services.sequence_operations import reverse_complement_iupac


def _document(sequence):
    return SequenceDocument(
        name="stage4_benchmark",
        sequence=sequence,
        molecule_type=MoleculeType.DNA,
        source=SourceProvenance(method="curated synthetic benchmark"),
    )


def _settings(**overrides):
    values = {
        "sequence_class": SequenceClass.PROKARYOTIC,
        "genetic_code": 11,
        "start_codon_policy": StartCodonPolicy.ATG_ONLY,
        "minimum_protein_length": 1,
        "include_partial_orfs": False,
    }
    values.update(overrides)
    return OrfSettings(**values)


def test_stage4_exact_boundary_benchmark_gate():
    fixtures = [
        (
            "CCCATGAAACCCGGGTAAACC",
            _settings(),
            {"frame": "+1", "start": 3, "end": 18, "protein_sequence": "MKPG"},
        ),
        (
            "GGG" + reverse_complement_iupac("ATGAAACCCTAA") + "CCC",
            _settings(),
            {"frame": "-1", "start": 3, "end": 15, "protein_sequence": "MKP"},
        ),
        (
            "CCCGTGAAACCCTAAGGG",
            _settings(start_codon_policy=StartCodonPolicy.TABLE_STARTS),
            {"frame": "+1", "start": 3, "end": 15, "protein_sequence": "MKP"},
        ),
        (
            "CCCATGAAATGATAGGGG",
            _settings(genetic_code=4),
            {"frame": "+1", "start": 3, "end": 15, "protein_sequence": "MKW"},
        ),
    ]
    exact_calls = 0
    for sequence, settings, truth in fixtures:
        candidates = analyze_orfs(_document(sequence), settings).results["candidates"]
        matches = [
            candidate
            for candidate in candidates
            if all(candidate[key] == value for key, value in truth.items())
        ]
        exact_calls += int(len(matches) == 1)
        assert all(candidate["status"] == "Complete" for candidate in candidates)

    exact_boundary_recall = exact_calls / len(fixtures)
    assert exact_boundary_recall == 1.0
