"""A handler that cannot produce a result must not report a weaker one as fact.

Sweep of every ``except`` handler in the source for the pattern behind three earlier
defects: the failing branch substitutes a different, weaker scientific claim and the
user is never told. The cases pinned here are the ones where the substituted claim
was reachable and user-visible.
"""
import types
from typing import ClassVar

import pytest

from cloneone.core.contracts import MoleculeType, SequenceDocument
from cloneone.legacy.cloning_tools import ConstructResult
from cloneone.services.construct_validation import validate_rna_construct

RNA = "GCGGATTTAGCTCAGTTGGGAGAGCGCCAGACTGAAGATCTGGAGG"
VECTOR = "ACGT" * 30


def gene(start, end):
    return {"feature_id": "rna-cassette-rna_gene", "type": "ncRNA", "label": "RNA",
            "start": start, "end": end, "strand": 1}


def cassette():
    return SequenceDocument(
        "cas", RNA, MoleculeType.DNA,
        features=[gene(0, len(RNA))],
        annotations={"intended_rna_transcript": RNA.replace("T", "U")},
    )


def construct(features, sequence):
    return ConstructResult(True, "", sequence, RNA, 0, len(sequence), [], features,
                           {"topology": "circular"})


def results(checks):
    return {row["Check"]: row["Result"] for row in checks}


# --- An RNA region that could not be read is unknown, not changed -------------------

def test_matching_rna_still_passes_preservation():
    sequence = VECTOR + RNA + VECTOR
    feature = gene(len(VECTOR), len(VECTOR) + len(RNA))
    checks = validate_rna_construct(construct([feature], sequence), cassette())
    assert results(checks)["RNA sequence preservation"] == "PASS"


def test_altered_rna_still_fails_preservation():
    sequence = VECTOR + RNA[:-4] + "AAAA" + VECTOR
    feature = gene(len(VECTOR), len(VECTOR) + len(RNA))
    checks = validate_rna_construct(construct([feature], sequence), cassette(),
                                    location_feature=feature)
    assert results(checks)["RNA sequence preservation"] == "FAIL"


def test_two_annotated_rna_genes_are_unverified_not_failed():
    # Nothing was compared, so asserting FAIL would claim the RNA had changed.
    sequence = VECTOR + RNA + VECTOR + RNA + VECTOR
    first = gene(len(VECTOR), len(VECTOR) + len(RNA))
    second = gene(2 * len(VECTOR) + len(RNA), 2 * len(VECTOR) + 2 * len(RNA))
    checks = validate_rna_construct(construct([first, second], sequence), cassette(),
                                    location_feature=first)
    row = next(r for r in checks if r["Check"] == "RNA sequence preservation")
    assert row["Result"] == "UNVERIFIED"
    assert "no single region could be compared" in row["Details"]


def test_an_unresolvable_rna_location_names_the_checks_it_skipped():
    broken = {"feature_id": "rna-cassette-rna_gene", "type": "ncRNA", "label": "RNA",
              "start": "not-a-number", "end": None, "strand": 1}
    checks = validate_rna_construct(construct([broken], VECTOR + RNA + VECTOR), cassette())
    row = checks[-1]
    assert row["Check"] == "RNA location and orientation"
    assert row["Result"] == "UNVERIFIED"
    assert "could not be resolved" in row["Details"]
    assert "not checked" in row["Details"]


def test_an_ambiguous_cassette_location_is_reported_rather_than_dropped():
    sequence = VECTOR + RNA + VECTOR + RNA + VECTOR
    checks = validate_rna_construct(construct([], sequence), cassette())
    row = checks[-1]
    assert row["Check"] == "RNA location and orientation"
    assert row["Result"] == "UNVERIFIED"
    assert "matches the construct 2 times" in row["Details"]


# --- SnapGene annotation sections report what they lost -----------------------------

class _Sequence:
    value = "ACGT" * 20
    topology = "circular"


class _Reader:
    has_notes = True
    has_features = True
    sequence = _Sequence()
    types: ClassVar[list] = [1]
    blocks: ClassVar[dict] = {}


def parse_with(reader, monkeypatch):
    from cloneone.legacy import sequence_utils

    module = types.ModuleType("sgffp")
    module.SgffReader = types.SimpleNamespace(from_bytes=lambda raw: reader)
    monkeypatch.setitem(__import__("sys").modules, "sgffp", module)
    return sequence_utils._parse_snapgene_with_sgffp(b"payload", "plasmid.dna")


def test_an_unreadable_snapgene_section_is_recorded(monkeypatch):
    class Raising(_Reader):
        @property
        def notes(self):
            raise RuntimeError("notes packet truncated")

        @property
        def features(self):
            raise RuntimeError("feature packet truncated")

    result, error = parse_with(Raising(), monkeypatch)
    assert error == ""
    record, info = result
    assert record.features == []
    notes = info["annotation_warnings"]
    assert any("notes could not be read" in note for note in notes)
    assert any("feature table could not be read" in note for note in notes)


def test_features_dropped_for_unmappable_coordinates_are_counted(monkeypatch):
    class Unmappable(_Reader):
        @property
        def notes(self):
            return types.SimpleNamespace(description="pUC19")

        @property
        def features(self):
            return [types.SimpleNamespace(start="x", end=None, strand="+"),
                    types.SimpleNamespace(start="y", end=None, strand="+")]

    result, _ = parse_with(Unmappable(), monkeypatch)
    record, info = result
    assert record.description == "pUC19"
    assert record.features == []
    assert info["annotation_warnings"] == [
        "2 SnapGene feature(s) had coordinates that could not be mapped and were not imported."
    ]


def test_a_clean_snapgene_record_reports_no_annotation_warning(monkeypatch):
    class Clean(_Reader):
        has_notes = False
        has_features = False

    result, _ = parse_with(Clean(), monkeypatch)
    assert result[1]["annotation_warnings"] == []


# --- AB1 dye order: assumed must never look like measured ---------------------------

CHANNELS = {f"DATA{index}": list(range(10)) for index in (9, 10, 11, 12)}


def parse_ab1(raw, monkeypatch):
    from cloneone.legacy import ab1_tools

    class Record:
        annotations: ClassVar[dict] = {"abif_raw": raw, "machine_model": "M",
                                       "run_start": "", "sample_well": "A1"}
        seq = "ACGTACGTAC"
        letter_annotations: ClassVar[dict] = {"phred_quality": [30] * 10}

    monkeypatch.setattr(ab1_tools, "SeqIO", types.SimpleNamespace(read=lambda *a, **k: Record()))
    return ab1_tools.parse_ab1_bytes(b"payload", "trace.ab1")


def test_a_dye_order_read_from_the_file_is_labelled_as_such(monkeypatch):
    record = parse_ab1({"FWO_1": b"GATC", **CHANNELS}, monkeypatch)
    assert record.channel_order == "GATC"
    assert record.channel_order_source == "file"
    assert record.warnings == []
    assert sorted(base for base, trace in record.traces.items() if trace) == ["A", "C", "G", "T"]


@pytest.mark.parametrize("raw,expected", [
    ({}, "no dye-order tag"),
    ({"FWO_1": b""}, "tag was empty"),
])
def test_an_assumed_dye_order_says_it_was_assumed(raw, expected, monkeypatch):
    record = parse_ab1({**raw, **CHANNELS}, monkeypatch)
    assert record.channel_order == "GATC"
    assert record.channel_order_source == "assumed"
    assert any(expected in note for note in record.warnings)


def test_an_incomplete_dye_order_tag_is_reported(monkeypatch):
    record = parse_ab1({"FWO_1": b"GAT", **CHANNELS}, monkeypatch)
    assert record.channel_order_source == "file (incomplete)"
    assert any("not a permutation" in note for note in record.warnings)


def test_a_non_default_order_maps_channels_in_that_order(monkeypatch):
    record = parse_ab1({"FWO_1": b"ACGT", **CHANNELS}, monkeypatch)
    assert record.channel_order_source == "file"
    assert record.warnings == []
    assert record.traces["A"] == list(range(10))


def test_missing_trace_channels_are_reported_without_touching_base_calls(monkeypatch):
    record = parse_ab1({"FWO_1": b"GATC", "DATA9": list(range(10))}, monkeypatch)
    assert any("trace channels were found" in note for note in record.warnings)
    assert not any(record.traces.values())
    assert record.sequence == "ACGTACGTAC"
    assert record.qualities == [30] * 10
