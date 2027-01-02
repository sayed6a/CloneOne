"""Reading an AlphaFold model, and asking AlphaFold DB which model to read.

The network is blocked in this directory, which is the point: every test here
runs against a fixture or a stub, and the module is built so that it can.

Two properties carry the weight.

The first is that per-residue confidence is read out of the model *file*, so
the number that reaches the science does not depend on the shape of an endpoint
EBI has already announced breaking changes to. The second is that the lookup
sends an accession and nothing else -- no sequence, no file name, nothing of
the person's -- which is what PRIVACY.md promises and what
``test_the_lookup_sends_the_accession_and_nothing_else`` holds.
"""

from __future__ import annotations

import json

import pytest

from cloneone.services import alphafold_db
from cloneone.services.alphafold_db import (
    ModelRecord,
    confidence_from_pdb,
    lookup,
    normalise_accession,
    parse_prediction,
    prediction_url,
)
from cloneone.services.structure_confidence import profile_confidence


def atom_line(serial, name, resname, chain, resseq, bfactor, *, altloc=" "):
    """One PDB ATOM record, in the column positions the format fixes.

    Written out rather than taken from a library so that the columns this
    parser depends on are visible in the test that depends on them.
    """

    return (
        f"ATOM  {serial:>5} {name:^4}{altloc}{resname:>3} {chain}{resseq:>4}    "
        f"{0.0:>8.3f}{0.0:>8.3f}{0.0:>8.3f}{1.0:>6.2f}{bfactor:>6.2f}           C"
    )


def model_text(confidences, *, chain="A", start=1, resname="ALA"):
    """An AlphaFold-shaped PDB file carrying one pLDDT per residue."""

    lines = ["HEADER    PREDICTED STRUCTURE"]
    serial = 1
    for offset, value in enumerate(confidences):
        position = start + offset
        # A nitrogen before each alpha carbon: only the CA should be read.
        lines.append(atom_line(serial, "N", resname, chain, position, value))
        lines.append(atom_line(serial + 1, "CA", resname, chain, position, value))
        serial += 2
    lines.append("END")
    return "\n".join(lines)


class TestAccessions:
    """An accession is checked before anything is sent anywhere."""

    @pytest.mark.parametrize("accession", ["P0A7B8", "p0a7b8", " P0A7B8 ", "A0A023GPI8", "Q9Y6K9"])
    def test_a_uniprot_accession_is_accepted_and_normalised(self, accession):
        assert normalise_accession(accession) == accession.strip().upper()

    @pytest.mark.parametrize("value", ["", "   ", "lacZ", "1ABC", "GFP", "P0A7B8X", "sp|P0A7B8|"])
    def test_something_that_is_not_an_accession_is_refused(self, value):
        with pytest.raises(ValueError):
            normalise_accession(value)

    def test_an_isoform_is_refused_by_name_rather_than_quietly_trimmed(self):
        # Answering about the canonical sequence when an isoform was asked for
        # would describe a different molecule than the one requested.
        with pytest.raises(ValueError, match="isoform"):
            normalise_accession("P0A7B8-2")

    def test_the_url_is_built_from_the_normalised_accession(self):
        assert prediction_url("p0a7b8") == (
            "https://alphafold.ebi.ac.uk/api/prediction/P0A7B8"
        )


class TestReadingAModelFile:
    """The offline path: a file in, one confidence per residue out."""

    def test_one_value_per_residue_is_read_from_the_alpha_carbons(self):
        residues = confidence_from_pdb(model_text([95.0, 80.0, 40.0]))
        assert [item.confidence for item in residues] == [95.0, 80.0, 40.0]
        assert [item.position for item in residues] == [1, 2, 3]
        assert [item.residue for item in residues] == ["A", "A", "A"]

    def test_the_models_own_residue_numbering_is_kept(self):
        residues = confidence_from_pdb(model_text([95.0] * 3, start=57))
        assert [item.position for item in residues] == [57, 58, 59]

    def test_a_duplicated_alpha_carbon_is_counted_once(self):
        # An altloc would otherwise report a residue twice and shift every
        # segment boundary after it.
        text = model_text([95.0, 80.0])
        text += "\n" + atom_line(99, "CA", "ALA", "A", 1, 70.0, altloc="B")
        residues = confidence_from_pdb(text)
        assert len(residues) == 2
        assert residues[0].confidence == 95.0

    def test_a_second_chain_keeps_its_own_residue_one(self):
        text = model_text([95.0, 90.0]) + "\n" + model_text([40.0], chain="B")
        residues = confidence_from_pdb(text)
        assert len(residues) == 3
        assert residues[-1].confidence == 40.0

    def test_the_profile_reads_straight_off_a_model_file(self):
        text = model_text([20.0] * 10 + [95.0] * 40 + [20.0] * 5)
        profile = profile_confidence(confidence_from_pdb(text))
        assert profile.length == 55
        assert profile.ordered_span == (11, 50)
        assert profile.leading_low == 10
        assert profile.trailing_low == 5

    def test_a_file_with_no_alpha_carbons_is_refused(self):
        with pytest.raises(ValueError, match="alpha carbons"):
            confidence_from_pdb("HEADER    NOTHING HERE\nEND\n")

    def test_an_empty_file_is_refused(self):
        with pytest.raises(ValueError, match="alpha carbons"):
            confidence_from_pdb("")

    def test_real_b_factors_are_refused_rather_than_read_as_confidence(self):
        # A crystal structure's B-factors measure atomic displacement. Read as
        # pLDDT they would produce a confident-looking disorder map of nothing.
        text = model_text([12.5, 140.0, 33.0])
        with pytest.raises(ValueError, match="not on the 0-100 pLDDT scale"):
            confidence_from_pdb(text)

    def test_bytes_are_accepted_as_well_as_text(self):
        residues = confidence_from_pdb(model_text([95.0]).encode("utf-8"))
        assert residues[0].confidence == 95.0

    def test_an_absurdly_large_file_is_not_read_into_memory(self):
        with pytest.raises(ValueError, match="far larger"):
            confidence_from_pdb("A" * (alphafold_db.MAX_MODEL_BYTES + 1))


class TestParsingTheLookupResponse:
    """Tolerant by design: a lost label beats a refusal to read the model."""

    def payload(self, **overrides):
        entry = {
            "entryId": "AF-P0A7B8-F1",
            "uniprotAccession": "P0A7B8",
            "uniprotDescription": "Thing-binding protein",
            "gene": "thiB",
            "organismScientificName": "Escherichia coli",
            "uniprotSequence": "MKTAYIAK",
            "latestVersion": "4",
            "modelCreatedDate": "2022-06-01",
            "pdbUrl": "https://alphafold.ebi.ac.uk/files/AF-P0A7B8-F1-model_v4.pdb",
            "cifUrl": "https://alphafold.ebi.ac.uk/files/AF-P0A7B8-F1-model_v4.cif",
        }
        entry.update(overrides)
        return json.dumps([entry])

    def test_the_fields_cloneone_uses_are_read(self):
        record = parse_prediction(self.payload(), "P0A7B8")
        assert record == ModelRecord(
            accession="P0A7B8",
            entry_id="AF-P0A7B8-F1",
            description="Thing-binding protein",
            gene="thiB",
            organism="Escherichia coli",
            sequence="MKTAYIAK",
            version="4",
            created_on="2022-06-01",
            pdb_url="https://alphafold.ebi.ac.uk/files/AF-P0A7B8-F1-model_v4.pdb",
            cif_url="https://alphafold.ebi.ac.uk/files/AF-P0A7B8-F1-model_v4.cif",
        )

    def test_an_unknown_field_is_ignored_rather_than_breaking_the_read(self):
        record = parse_prediction(self.payload(somethingNew={"a": 1}), "P0A7B8")
        assert record is not None
        assert record.entry_id == "AF-P0A7B8-F1"

    def test_a_missing_field_is_left_empty_rather_than_guessed_at(self):
        record = parse_prediction(json.dumps([{"entryId": "AF-P0A7B8-F1"}]), "P0A7B8")
        assert record.accession == "P0A7B8"
        assert record.description == ""
        assert record.sequence == ""

    def test_a_bare_object_is_read_as_one_entry(self):
        record = parse_prediction({"entryId": "AF-P0A7B8-F1"}, "P0A7B8")
        assert record.entry_id == "AF-P0A7B8-F1"

    @pytest.mark.parametrize("payload", ["", "not json", "[]", "null", '["a string"]'])
    def test_an_answer_that_is_not_a_prediction_record_reads_as_none(self, payload):
        assert parse_prediction(payload, "P0A7B8") is None

    def test_the_data_licence_is_recorded_on_every_record(self):
        record = parse_prediction(self.payload(), "P0A7B8")
        assert record.licence == "CC BY 4.0"


class TestTheLookup:
    """Every outcome is a status and a reason, and nothing raises."""

    def stub(self, status_code=200, body="[]", *, seen=None):
        def fetch(url, *, timeout_s):
            if seen is not None:
                seen.append((url, timeout_s))
            return status_code, body

        return fetch

    def test_a_found_model_comes_back_completed(self):
        body = json.dumps([{"entryId": "AF-P0A7B8-F1", "uniprotAccession": "P0A7B8"}])
        result = lookup("P0A7B8", fetch=self.stub(200, body))
        assert result.completed
        assert result.record.entry_id == "AF-P0A7B8-F1"

    def test_the_lookup_sends_the_accession_and_nothing_else(self):
        # PRIVACY.md's promise, held by a test rather than by prose.
        seen: list[tuple[str, float]] = []
        result = lookup("P0A7B8", fetch=self.stub(404, seen=seen))
        assert seen == [("https://alphafold.ebi.ac.uk/api/prediction/P0A7B8", 15.0)]
        assert result.sent == ("UniProt accession P0A7B8",)

    def test_a_missing_entry_says_which_sequences_are_covered(self):
        result = lookup("P0A7B8", fetch=self.stub(404))
        assert result.status == "not_found"
        assert "engineered, novel or tagged" in result.reason

    @pytest.mark.parametrize("code", [301, 302, 307, 308])
    def test_a_redirect_is_not_followed(self, code):
        result = lookup("P0A7B8", fetch=self.stub(code))
        assert result.status == "failed"
        assert "does not follow redirects" in result.reason

    def test_a_server_error_reports_the_status_and_the_offline_way_round(self):
        result = lookup("P0A7B8", fetch=self.stub(503))
        assert result.status == "failed"
        assert "503" in result.reason
        assert "download the model" in result.reason

    def test_no_network_is_reported_rather_than_raised(self):
        def fetch(url, *, timeout_s):
            raise OSError("Name or service not known")

        result = lookup("P0A7B8", fetch=fetch)
        assert result.status == "unavailable"
        assert "could not be reached" in result.reason

    def test_a_missing_requests_package_is_reported_rather_than_raised(self):
        def fetch(url, *, timeout_s):
            raise ImportError("No module named 'requests'")

        result = lookup("P0A7B8", fetch=fetch)
        assert result.status == "unavailable"
        assert "requests" in result.reason

    def test_an_unreadable_answer_is_reported_rather_than_raised(self):
        result = lookup("P0A7B8", fetch=self.stub(200, "not json"))
        assert result.status == "failed"
        assert "could not be read" in result.reason

    def test_a_bad_accession_never_reaches_the_network(self):
        def fetch(url, *, timeout_s):  # pragma: no cover - reaching this is the failure
            raise AssertionError("A refused accession must not be sent anywhere.")

        result = lookup("not-an-accession", fetch=fetch)
        assert result.status == "refused"

    def test_the_default_transport_is_only_used_when_no_other_is_given(self):
        # The guard in this directory would turn a real request into an error;
        # this holds that the module asks for a transport rather than assuming.
        result = lookup("P0A7B8", fetch=self.stub(200, "[]"))
        assert result.status == "failed"


class TestFetchingTheModelFile:
    """The second request goes to AlphaFold DB or it does not go at all."""

    @pytest.mark.parametrize(
        "url",
        [
            "https://alphafold.ebi.ac.uk/files/AF-P0A7B8-F1-model_v4.pdb",
            "https://ALPHAFOLD.EBI.AC.UK/files/AF-P0A7B8-F1-model_v4.pdb",
        ],
    )
    def test_alphafolds_own_files_are_recognised(self, url):
        assert alphafold_db.is_alphafold_url(url)

    @pytest.mark.parametrize(
        "url",
        [
            "",
            "http://alphafold.ebi.ac.uk/files/model.pdb",
            "https://example.invalid/files/model.pdb",
            "https://alphafold.ebi.ac.uk.example.invalid/model.pdb",
            "https://alphafold.ebi.ac.uk@example.invalid/model.pdb",
            "ftp://alphafold.ebi.ac.uk/model.pdb",
        ],
    )
    def test_anywhere_else_is_not(self, url):
        assert not alphafold_db.is_alphafold_url(url)

    def test_a_url_from_somewhere_else_is_refused_without_being_requested(self):
        def never(url, *, timeout_s):  # pragma: no cover - reaching this is the failure
            raise AssertionError("A URL outside AlphaFold DB must not be requested.")

        result = alphafold_db.fetch_model("https://example.invalid/model.pdb", fetch=never)
        assert result["status"] == "refused"
        assert "not on alphafold.ebi.ac.uk" in result["reason"]

    def test_a_downloaded_model_comes_back_as_text(self):
        text = model_text([95.0, 90.0])

        def fetch(url, *, timeout_s):
            return 200, text

        result = alphafold_db.fetch_model(
            "https://alphafold.ebi.ac.uk/files/AF-P0A7B8-F1-model_v4.pdb", fetch=fetch
        )
        assert result["status"] == "completed"
        assert confidence_from_pdb(result["text"])[0].confidence == 95.0

    def test_a_failed_download_reports_the_status(self):
        result = alphafold_db.fetch_model(
            "https://alphafold.ebi.ac.uk/files/missing.pdb",
            fetch=lambda url, *, timeout_s: (404, ""),
        )
        assert result["status"] == "failed"
        assert "404" in result["reason"]

    def test_no_network_is_reported_rather_than_raised(self):
        def fetch(url, *, timeout_s):
            raise OSError("Network is unreachable")

        result = alphafold_db.fetch_model(
            "https://alphafold.ebi.ac.uk/files/AF-P0A7B8-F1-model_v4.pdb", fetch=fetch
        )
        assert result["status"] == "unavailable"

    def test_an_oversized_download_is_refused_rather_than_parsed(self):
        def fetch(url, *, timeout_s):
            return 200, "A" * (alphafold_db.MAX_MODEL_BYTES + 1)

        result = alphafold_db.fetch_model(
            "https://alphafold.ebi.ac.uk/files/AF-P0A7B8-F1-model_v4.pdb", fetch=fetch
        )
        assert result["status"] == "failed"
        assert "far larger" in result["reason"]


class TestWhatIsClaimed:
    """CloneOne reads someone else's prediction and says so."""

    def test_the_limitations_disclaim_running_any_prediction(self):
        assert any(
            "runs no structure prediction" in item for item in alphafold_db.LIMITATIONS
        )

    def test_the_limitations_say_a_tagged_construct_has_no_entry(self):
        assert any("plus tag" in item for item in alphafold_db.LIMITATIONS)

    def test_the_user_agent_carries_nothing_about_the_person(self):
        assert "CloneOne" in alphafold_db.USER_AGENT
        assert "@" not in alphafold_db.USER_AGENT
