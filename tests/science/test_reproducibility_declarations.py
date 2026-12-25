"""The declarations in a provenance record must be read out, never guessed.

`test_reproducibility_record.py` covers the assembler. This file covers the
layer that fills in its two hand-written declarations from what the repository
already records -- `EvidenceRecord.limitations`, written in 28 service modules
by whoever wrote the science, and the units carried in the field names
themselves.

The discipline being held here is narrow and worth stating. The derivation is
allowed to *transcribe* (`molecular_weight_kDa` declares kDa because its author
wrote kDa) and is not allowed to *infer* (a field whose name carries no unit
gets none, however obvious the unit may seem). The tests below mostly exist to
make the second half of that sentence fail loudly if it stops being true.

Several tests drive real services rather than hand-built envelopes, so what is
asserted is the shape those tools actually produce.
"""

from __future__ import annotations

from pathlib import Path

import pytest

from cloneone.core.contracts import EvidenceKind, EvidenceRecord, ResultEnvelope
from cloneone.services import compatibility as compat
from cloneone.services import reproducibility as repro
from cloneone.services.sequence_io import parse_pasted_sequences
from cloneone.services.translation import six_frame_translation_result

REPOSITORY_ROOT = Path(__file__).resolve().parents[2]
SERVICES = REPOSITORY_ROOT / "cloneone" / "services"

SEQUENCE = (
    "ATGGCTGGTAAAGAATTCTCTAGAGGATCCAAACGTGACCTGTTCGAAGCTAAAGGTCTGGAA"
    "CTGCTGAACCTGGAAAAAGCTTAA"
)
PROTEIN = "MAGKEFSRGSKRDLFEAKGLELLNLEKA"


@pytest.fixture
def document():
    """A parsed document, so the provenance carries a real checksum."""
    return parse_pasted_sequences(">demo\n" + SEQUENCE)[0]


def _evidence(limitations: str) -> EvidenceRecord:
    return EvidenceRecord(
        kind=EvidenceKind.DIRECT_CALCULATION,
        statement="A statement.",
        limitations=limitations,
    )


def _envelope(results: dict, *evidence: EvidenceRecord) -> ResultEnvelope:
    return ResultEnvelope(
        tool_id="test_tool",
        method_version="0.0.0",
        input_ids=["demo"],
        results=results,
        evidence=list(evidence),
    )


class TestFindingTheNumbers:
    def test_numbers_are_found_through_nesting_and_lists(self):
        found = repro.numeric_fields(
            {"a": 1, "b": {"c": 2.5}, "d": [{"e": 3}, {"e": 4}], "f": "text"}
        )
        assert found == {"a": 1, "b.c": 2.5, "d[].e": 3}

    def test_a_list_contributes_one_path_not_one_per_element(self):
        """Declaring a unit per index would be unreadable and would also
        change length with the data, so the path ends in `[]`."""
        found = repro.numeric_fields({"sites": [{"count": 1}, {"count": 9}]})
        assert list(found) == ["sites[].count"]

    def test_booleans_are_not_numbers(self):
        """`True` is an `int` in Python. A flag has no unit, and declaring one
        for it would put a meaningless entry in every record."""
        assert repro.numeric_fields({"circular": True, "length_bp": 10}) == {"length_bp": 10}

    def test_an_empty_list_contributes_nothing(self):
        assert repro.numeric_fields({"sites": []}) == {}


class TestUnitsComeFromTheFieldNames:
    def test_a_name_that_carries_a_unit_declares_it(self):
        units = repro.units_from_field_names({"length_aa": 28, "molecular_weight_kDa": 3.1})
        assert units == {"length_aa": "aa", "molecular_weight_kDa": "kDa"}

    def test_a_name_that_carries_no_unit_is_left_undeclared(self):
        """The whole point: a name that says nothing gets nothing. `score` is
        not an index this project documents, so it stays undeclared however
        confidently a reader might supply a unit for it."""
        units = repro.units_from_field_names({"length_aa": 1, "score": 8.19})
        assert units == {"length_aa": "aa"}
        assert "score" not in units

    def test_a_documented_index_is_declared_by_name(self):
        """`theoretical_pI` carries no unit suffix, but this project documents
        what it is, so the record says so rather than reporting a gap. The
        earlier version of this test asserted the opposite, and was right at
        the time: nothing had read the documentation yet."""
        units = repro.units_from_field_names({"theoretical_pI": 8.19})
        assert units == {"theoretical_pI": "pH"}

    def test_the_documented_indices_say_they_are_dimensionless(self):
        """Not the same as being undeclared. `null` says nobody knows;
        "dimensionless" says somebody checked."""
        units = repro.units_from_field_names(
            {"gravy": -0.5, "instability_index": 23.4, "aromaticity": 0.07}
        )
        assert set(units) == {"gravy", "instability_index", "aromaticity"}
        assert all(value.startswith("dimensionless") for value in units.values())

    def test_no_numbers_at_all_declares_no_units(self):
        """`{}` is the right answer here: a result of two SVG strings has
        nothing to give units to."""
        assert repro.units_from_field_names({"circular_svg": "<svg/>", "linear_svg": "<svg/>"}) == {}

    def test_numbers_with_no_units_anywhere_is_not_recorded_rather_than_none(self):
        """The distinction this schema exists for. Returning `{}` here would
        assert that a set of undeclared numbers is dimensionless."""
        assert repro.units_from_field_names({"strand": 1, "frame_offset": 0}) is None

    def test_a_field_named_only_for_its_unit_is_not_treated_as_one(self):
        """A field whose whole name is the suffix has no stem to qualify, so
        reading it as a declaration would produce the empty claim `_nt: nt`.

        The fixture is `_nt` rather than `nt` on purpose. An earlier version of
        this test used `nt`, which never reaches the guard at all --
        `"nt".endswith("_nt")` is already false -- so it passed whether the
        guard was there or not. A mutation sweep found it."""
        assert repro.units_from_field_names({"_nt": 5}) is None

    def test_every_suffix_in_the_table_begins_with_an_underscore(self):
        """What makes the guard above narrow enough to be safe. A suffix
        written without its underscore would match any field name ending in
        those letters -- `nt` would catch `codon_count` is not true, but `aa`
        would catch a field named `trinucleotide_aa`-style stems far more
        loosely than intended."""
        for suffix, _unit in repro.UNIT_SUFFIXES:
            assert suffix.startswith("_"), f"{suffix} would match too loosely"

    def test_every_unit_offered_is_written_somewhere_in_the_services(self):
        """The anti-fabrication guard: a unit in the table must be one this
        codebase already uses, so the table stays a transcription of the
        project's own vocabulary rather than a list someone thought up."""
        sources = "\n".join(path.read_text(encoding="utf-8") for path in SERVICES.glob("*.py"))
        for _suffix, unit in repro.UNIT_SUFFIXES:
            assert unit in sources, f"{unit} is declared by this module but written nowhere"


class TestLimitationsComeFromTheEvidence:
    def test_a_specific_limitation_is_carried_through(self):
        envelope = _envelope({}, _evidence("A translated frame is not an expressed protein."))
        assert repro.limitations_from_evidence(envelope) == [
            "A translated frame is not an expressed protein."
        ]

    def test_the_same_limitation_on_two_evidence_items_is_reported_once(self):
        envelope = _envelope({}, _evidence("One limit."), _evidence("One limit."))
        assert repro.limitations_from_evidence(envelope) == ["One limit."]

    def test_boilerplate_alone_is_not_recorded_rather_than_none(self):
        """The failure this catches: dropping the boilerplate and reporting
        `[]` would state that a tool with known uncovered outputs has no
        limitations at all."""
        boilerplate = next(iter(repro.BOILERPLATE_LIMITATIONS))
        envelope = _envelope({}, _evidence(boilerplate))
        assert repro.limitations_from_evidence(envelope) is None

    def test_boilerplate_beside_a_real_limitation_leaves_the_real_one(self):
        boilerplate = next(iter(repro.BOILERPLATE_LIMITATIONS))
        envelope = _envelope({}, _evidence(boilerplate), _evidence("A real limit."))
        assert repro.limitations_from_evidence(envelope) == ["A real limit."]

    def test_no_evidence_at_all_is_not_recorded(self):
        assert repro.limitations_from_evidence(_envelope({})) is None

    def test_the_boilerplate_is_no_longer_written_anywhere(self):
        """This test previously asserted the opposite -- that the string was
        still in `compatibility.py` -- so that a reword there could not
        silently start being exported as a real limitation. The five wrappers
        now carry real limitations and the string is gone, so what is worth
        holding is that it stays gone.

        The constant remains, and so does the code recognising it. That is
        deliberate: recognising the string is what stops it being exported as
        a declaration if it ever returns."""
        for path in SERVICES.glob("*.py"):
            if path.name == "reproducibility.py":
                continue  # where the constant itself lives
            source = path.read_text(encoding="utf-8")
            for text in repro.BOILERPLATE_LIMITATIONS:
                assert text not in source, f"the boilerplate returned in {path.name}"


class TestTheGapIsReported:
    def test_undeclared_units_names_the_numbers_no_unit_covers(self):
        built = repro.record(
            _envelope({"length_aa": 1, "theoretical_pI": 8.19}),
            units={"length_aa": "aa"},
            coordinates=repro.UI_COORDINATES,
            limitations=[],
        )
        assert repro.undeclared_units(built) == ["theoretical_pI"]

    def test_a_complete_units_mapping_leaves_no_gap(self):
        built = repro.record(
            _envelope({"length_aa": 1}),
            units={"length_aa": "aa"},
            coordinates=repro.UI_COORDINATES,
            limitations=[],
        )
        assert repro.undeclared_units(built) == []

    def test_a_record_with_no_units_at_all_reports_every_number(self):
        """`missing_declarations` catches the absent mapping; this catches
        which numbers it would have had to cover."""
        built = repro.record(_envelope({"a": 1, "b": {"c": 2}}))
        assert repro.missing_declarations(built) == ["coordinates", "units", "limitations"]
        assert set(repro.undeclared_units(built)) == {"a", "b.c"}


class TestAgainstRealTools:
    def test_six_frame_translation_carries_its_own_limitation(self, document):
        """Driven through the real service: the limitation in the record is
        the one `translation.py` wrote, not one this test supplied."""
        built = repro.declared_record(
            six_frame_translation_result(document), documents=[document]
        )
        assert built["limitations"] == [
            (
                "A translated frame is not evidence of an expressed protein or a "
                "biologically validated CDS."
            )
        ]
        assert "limitations" not in repro.missing_declarations(built)

    def test_six_frame_translation_declares_no_units_for_five_real_numbers(self, document):
        """Pins the gap rather than hiding it. `translation.py`'s own export
        header calls one of these "Frame offset (nt)", so the unit is recorded
        in the repository and not in the field name -- which is why the
        derivation cannot see it."""
        built = repro.declared_record(
            six_frame_translation_result(document), documents=[document]
        )
        assert built["units"] is None
        assert "six_frames[].frame_offset" in repro.undeclared_units(built)
        assert "Frame offset (nt)" in (SERVICES / "translation.py").read_text(encoding="utf-8")

    def test_protein_properties_now_exports_real_limitations(self):
        """The defect M-09 was raised about, now fixed rather than measured.

        The earlier version of this test asserted the opposite and said so:
        "this fails when somebody gives `protein_properties` a real
        limitation, which is the point at which the test should be rewritten
        rather than kept passing." That happened, and this is the rewrite. The
        limitations now come from `calculate_protein_properties`, which
        returned them all along while `expression_tools.protein_properties`
        dropped them."""
        built = repro.declared_record(compat.protein_properties_result(PROTEIN))
        assert built["limitations"]
        assert "limitations" not in repro.missing_declarations(built)
        assert any(
            "Post-translational modifications" in text for text in built["limitations"]
        )

    def test_protein_properties_now_declares_every_one_of_its_numbers(self):
        """This test previously asserted the opposite -- that mass and length
        were declared and the indices were not. The indices were documented in
        `protein_analysis.py` the whole time and nothing had read it."""
        built = repro.declared_record(compat.protein_properties_result(PROTEIN))
        assert repro.undeclared_units(built) == []
        units = built["units"]
        assert units["properties.length_aa"] == "aa"
        assert units["properties.molecular_weight_kDa"] == "kDa"
        assert units["properties.theoretical_pI"] == "pH"
        assert units["properties.instability_index"].startswith("dimensionless")

    def test_every_named_unit_is_justified_in_the_repository(self):
        """The anti-fabrication guard for the named table, as
        `test_every_unit_offered_is_written_somewhere_in_the_services` is for
        the suffix table. Each entry claims the project documents the field, so
        each field name must appear in the source it is credited to."""
        sources = "\n".join(path.read_text(encoding="utf-8") for path in SERVICES.glob("*.py"))
        sources += (REPOSITORY_ROOT / "cloneone" / "legacy" / "expression_tools.py").read_text(encoding="utf-8")
        for field in repro.NAMED_FIELD_UNITS:
            assert field in sources.lower(), f"{field} is declared but written nowhere"

    def test_a_result_of_pictures_declares_no_units_and_means_it(self, document):
        """`{}` rather than `null`, because a map returning SVG has genuinely
        no numbers to give units to."""
        built = repro.declared_record(compat.sequence_map_result(document), documents=[document])
        assert built["units"] == {}
        assert repro.undeclared_units(built) == []

    def test_strict_record_still_refuses_an_undeclared_limitation(self, document):
        """`declared_record` fills in what it can and does not pretend. The
        refusal is what matters, so it is now driven directly: every wrapper
        has a real limitation, so no tool reaches this state by accident."""
        envelope = compat.restriction_scan_result(document)
        with pytest.raises(ValueError, match="must declare"):
            repro.strict_record(
                envelope,
                documents=[document],
                coordinates=repro.UI_COORDINATES,
                units=repro.units_from_field_names(envelope.results),
                limitations=None,
            )

    def test_the_derived_record_serialises_and_identifies_its_input(self, document):
        built = repro.declared_record(
            six_frame_translation_result(document), documents=[document]
        )
        text = repro.to_json(built)
        assert text.endswith("\n")
        assert document.source.sha256 in text
        assert built["inputs"][0]["sha256"] == document.source.sha256


class TestCoordinateConventions:
    """The convention is per field, because at least one tool reports two.

    This is the half of the schema that an earlier version of
    `declared_record` got wrong: it defaulted the record's single `coordinates`
    value to the UI convention, which is false for every `_0b` field a tool
    emits.
    """

    def test_a_field_naming_its_convention_declares_it(self):
        units = repro.units_from_field_names({"recognition_start_0b": 10, "start_1b": 11})
        assert units == {
            "recognition_start_0b": repro.INTERNAL_COORDINATES,
            "start_1b": repro.UI_COORDINATES,
        }

    def test_one_convention_throughout_is_summarised_at_the_top(self):
        assert (
            repro.coordinates_from_field_names({"start_1b": 1, "end_1b": 9})
            == repro.UI_COORDINATES
        )

    def test_two_conventions_in_one_result_are_not_summarised(self):
        """`None` rather than a guess. Picking either would misdescribe the
        other half of the coordinates."""
        assert repro.coordinates_from_field_names({"start_0b": 0, "start_1b": 1}) is None

    def test_no_coordinates_at_all_is_not_summarised(self):
        assert repro.coordinates_from_field_names({"length_aa": 28}) is None

    def test_an_explicit_convention_still_wins(self):
        """A caller who knows the tool's convention from outside its field
        names can still say so."""
        built = repro.declared_record(
            _envelope({"position": 4}), coordinates=repro.UI_COORDINATES
        )
        assert built["coordinates"] == repro.UI_COORDINATES

    def test_the_restriction_mapper_reports_both_conventions(self):
        """Driven through the real service. This is the tool that made the
        per-field declaration necessary: it reports `recognition_starts_0b`
        and `recognition_positions_1b` side by side."""
        from cloneone.services.restriction_mapping import scan_restriction_sites

        document = parse_pasted_sequences(">demo\n" + SEQUENCE)[0]
        built = repro.declared_record(
            scan_restriction_sites(document, ["EcoRI", "BamHI"]), documents=[document]
        )
        declared = set(built["units"].values())
        assert repro.INTERNAL_COORDINATES in declared
        assert repro.UI_COORDINATES in declared
        assert built["coordinates"] is None
