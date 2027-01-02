"""The Foldseek command CloneOne builds, and the table it reads back.

Foldseek itself is not installed in CI and is not run here. What these tests
hold is the part CloneOne is responsible for: that the command names the flags
Foldseek documents, that a misaligned row is dropped rather than guessed at,
and that the two measures Foldseek cannot produce from a ProstT5 query are
refused at the point of asking.

That last refusal is the one worth having. Foldseek's documentation states that
a database built from a FASTA through ProstT5 has no alpha carbons, so TM-score
and LDDT are unavailable. Requesting them anyway would produce a table of
structural similarity measures with two columns quietly empty, which a reader
would fill in with an assumption rather than read as absent.
"""

from __future__ import annotations

import subprocess

import pytest

from cloneone.services import structure_homology
from cloneone.services.structure_homology import (
    CA_DEPENDENT_FIELDS,
    SEQUENCE_FIELDS,
    STRUCTURE_FIELDS,
    easy_search_command,
    parse_hits,
    resolve_fields,
    search,
    write_query_fasta,
)


class TestTheCommand:
    """The flags are Foldseek's to define; this is where CloneOne spells them."""

    def test_a_structure_query_is_an_easy_search_with_four_positional_arguments(self):
        command = easy_search_command("query.pdb", "pdb", "out.tsv", "tmp")
        assert command[:6] == ["foldseek", "easy-search", "query.pdb", "pdb", "out.tsv", "tmp"]
        assert "--format-output" in command

    def test_a_sequence_query_adds_the_prostt5_model_flag(self):
        command = easy_search_command(
            "query.fasta", "pdb", "out.tsv", "tmp", prostt5_model="weights"
        )
        assert "--prostt5-model" in command
        assert command[command.index("--prostt5-model") + 1] == "weights"

    def test_the_requested_columns_are_one_comma_separated_argument(self):
        command = easy_search_command(
            "query.pdb", "pdb", "out.tsv", "tmp", fields=("query", "target", "lddt")
        )
        assert command[command.index("--format-output") + 1] == "query,target,lddt"

    def test_the_executable_can_be_an_absolute_path(self):
        command = easy_search_command(
            "q.pdb", "pdb", "o.tsv", "tmp", executable="/opt/homebrew/bin/foldseek"
        )
        assert command[0] == "/opt/homebrew/bin/foldseek"


class TestWhichColumnsAreAskedFor:
    """What Foldseek can fill depends on whether the query carried coordinates."""

    def test_a_structure_query_asks_for_the_measures_that_need_alpha_carbons(self):
        fields = resolve_fields(None, prostt5=False)
        assert fields == STRUCTURE_FIELDS
        assert "alntmscore" in fields
        assert "lddt" in fields

    def test_a_sequence_query_asks_for_neither_of_them(self):
        fields = resolve_fields(None, prostt5=True)
        assert fields == SEQUENCE_FIELDS
        assert not set(fields) & CA_DEPENDENT_FIELDS

    @pytest.mark.parametrize("field", sorted(CA_DEPENDENT_FIELDS))
    def test_asking_a_sequence_query_for_one_of_them_is_refused_by_name(self, field):
        with pytest.raises(ValueError, match="alpha-carbon coordinates"):
            resolve_fields(("query", "target", field), prostt5=True)

    def test_the_refusal_says_how_to_get_the_measure_instead(self):
        with pytest.raises(ValueError, match="Search from a structure file"):
            resolve_fields(("query", "target", "lddt"), prostt5=True)

    def test_the_same_field_is_allowed_from_a_structure_query(self):
        assert "lddt" in resolve_fields(("query", "target", "lddt"), prostt5=False)

    def test_a_search_with_no_columns_is_refused(self):
        with pytest.raises(ValueError, match="at least one column"):
            resolve_fields((), prostt5=False)

    def test_the_command_builder_applies_the_same_refusal(self):
        with pytest.raises(ValueError, match="alpha-carbon coordinates"):
            easy_search_command(
                "q.fasta",
                "pdb",
                "o.tsv",
                "tmp",
                prostt5_model="weights",
                fields=("query", "target", "alntmscore"),
            )


class TestReadingTheTable:
    """Foldseek's output, typed without being reinterpreted."""

    def row(self, *values):
        return "\t".join(str(value) for value in values)

    def test_a_structure_search_row_is_typed_field_by_field(self):
        text = self.row(
            "query", "1abc_A", "0.312", "245", "1", "245", "3", "247", "2.1e-30", "412", "0.98",
            "0.845", "0.762",
        )
        (hit,) = parse_hits(text, STRUCTURE_FIELDS)
        assert hit.target == "1abc_A"
        assert hit.identity == pytest.approx(0.312)
        assert hit.evalue == pytest.approx(2.1e-30)
        assert hit.tm_score == pytest.approx(0.845)
        assert hit.lddt == pytest.approx(0.762)
        assert hit.probability == pytest.approx(0.98)
        assert hit.values["alnlen"] == 245
        assert isinstance(hit.values["alnlen"], int)

    def test_a_sequence_search_row_reports_no_tm_score_and_no_lddt(self):
        text = self.row(
            "query", "1abc_A", "0.312", "245", "1", "245", "3", "247", "2.1e-30", "412", "0.98"
        )
        (hit,) = parse_hits(text, SEQUENCE_FIELDS)
        assert hit.tm_score is None
        assert hit.lddt is None
        assert hit.probability == pytest.approx(0.98)

    def test_foldseeks_default_columns_are_assumed_when_none_are_named(self):
        text = self.row(
            "q", "1abc_A", "0.5", "100", "2", "1", "1", "100", "1", "100", "1e-20", "300"
        )
        (hit,) = parse_hits(text)
        assert hit.query == "q"
        assert hit.bits == pytest.approx(300.0)

    def test_a_row_with_the_wrong_number_of_columns_is_dropped(self):
        # A misaligned row would put one protein's score against another's name.
        good = self.row("q", "1abc_A", "0.5", "10")
        short = self.row("q", "2xyz_B", "0.5")
        hits = parse_hits(f"{good}\n{short}\n", ("query", "target", "fident", "alnlen"))
        assert [hit.target for hit in hits] == ["1abc_A"]

    def test_blank_lines_and_comments_are_skipped(self):
        text = "# a comment\n\n" + self.row("q", "1abc_A", "0.5", "10") + "\n\n"
        hits = parse_hits(text, ("query", "target", "fident", "alnlen"))
        assert len(hits) == 1

    def test_an_unparseable_number_is_kept_as_the_text_foldseek_gave(self):
        text = self.row("q", "1abc_A", "n/a", "10")
        (hit,) = parse_hits(text, ("query", "target", "fident", "alnlen"))
        assert hit.values["fident"] == "n/a"
        assert hit.identity is None

    def test_empty_output_is_no_hits_rather_than_an_error(self):
        assert parse_hits("") == ()
        assert parse_hits(None) == ()


class TestWhatAHitIs:
    """An experimental structure is evidence of a different kind from a prediction."""

    def hit(self, target):
        (record,) = parse_hits(f"q\t{target}", ("query", "target"))
        return record

    def test_a_pdb_hit_is_recognised_as_experimental(self):
        hit = self.hit("1abc_A")
        assert hit.target_source == ("pdb", "1abc")
        assert hit.is_experimental

    def test_an_alphafold_hit_is_recognised_as_another_prediction(self):
        hit = self.hit("AF-P0A7B8-F1-model_v4.cif.gz")
        assert hit.target_source == ("alphafold", "P0A7B8")
        assert not hit.is_experimental

    def test_an_unrecognised_target_is_labelled_unknown_rather_than_assumed(self):
        hit = self.hit("my_own_structure")
        assert hit.target_source == ("unknown", "my_own_structure")
        assert not hit.is_experimental

    def test_the_row_labels_which_kind_of_structure_the_hit_is(self):
        assert self.hit("1abc_A").as_row()["Kind"] == "experimental (PDB)"
        assert self.hit("AF-P0A7B8-F1-model_v4.cif").as_row()["Kind"] == "predicted (AlphaFold)"

    def test_a_row_omits_a_measure_that_was_not_reported(self):
        row = self.hit("1abc_A").as_row()
        assert "TM-score" not in row
        assert "LDDT" not in row


class TestTheQueryFile:
    """Foldseek reads a file; the caller chooses where it goes."""

    def test_a_sequence_is_written_as_fasta_where_the_caller_said(self, tmp_path):
        path = write_query_fasta("MKTA YIAK\n", tmp_path, name="insert")
        assert path == tmp_path / "insert.fasta"
        assert path.read_text(encoding="utf-8") == ">insert\nMKTAYIAK\n"

    def test_a_trailing_stop_codon_is_dropped(self, tmp_path):
        path = write_query_fasta("MKTAYIAK*", tmp_path)
        assert path.read_text(encoding="utf-8").endswith("MKTAYIAK\n")

    def test_a_name_that_would_escape_the_directory_is_made_safe(self, tmp_path):
        path = write_query_fasta("MKTA", tmp_path, name="../../etc/passwd")
        assert path.parent == tmp_path
        assert ".." not in path.name

    def test_an_empty_sequence_is_refused(self, tmp_path):
        with pytest.raises(ValueError, match="Enter a protein sequence"):
            write_query_fasta("   ", tmp_path)

    def test_a_nucleotide_looking_input_with_digits_is_refused(self, tmp_path):
        with pytest.raises(ValueError, match="protein sequence is expected"):
            write_query_fasta("MKT4YIAK", tmp_path)


class TestRunningASearch:
    """Foldseek is not installed here, so the statuses are what is tested."""

    def test_a_missing_foldseek_is_reported_rather_than_raised(self, tmp_path, monkeypatch):
        monkeypatch.setattr(structure_homology, "require_foldseek", self._absent)
        result = search("q.pdb", "pdb", workdir=tmp_path)
        assert result["status"] == "unavailable"
        assert "not installed" in result["reason"]
        assert result["hits"] == ()

    @staticmethod
    def _absent():
        raise RuntimeError(
            "Foldseek is not installed. CloneOne does not carry it -- install it with conda."
        )

    def test_missing_prostt5_weights_are_reported_before_anything_is_run(
        self, tmp_path, monkeypatch
    ):
        monkeypatch.setattr(structure_homology, "require_foldseek", lambda: "foldseek")

        def never(*args, **kwargs):  # pragma: no cover - reaching this is the failure
            raise AssertionError("A search must not start without the weights it needs.")

        result = search(
            "q.fasta",
            "pdb",
            workdir=tmp_path,
            prostt5_model=tmp_path / "nothing-here",
            run=never,
        )
        assert result["status"] == "unavailable"
        assert "ProstT5 weights" in result["reason"]

    def test_a_completed_search_reads_the_table_foldseek_wrote(self, tmp_path, monkeypatch):
        monkeypatch.setattr(structure_homology, "require_foldseek", lambda: "foldseek")
        monkeypatch.setattr(structure_homology, "foldseek_version", lambda *, run: "foldseek 10")

        def fake_run(command, **kwargs):
            output = command[command.index("easy-search") + 3]
            row = (
                "q\t1abc_A\t0.4\t200\t1\t200\t1\t200\t1e-40\t500\t0.99\t0.91\t0.80"
            )
            with open(output, "w", encoding="utf-8") as handle:
                handle.write(row + "\n")
            return subprocess.CompletedProcess(command, 0, "", "")

        result = search("q.pdb", "pdb", workdir=tmp_path, run=fake_run)
        assert result["status"] == "completed"
        assert result["mode"] == "structure"
        assert result["version"] == "foldseek 10"
        assert len(result["hits"]) == 1
        assert result["hits"][0].tm_score == pytest.approx(0.91)
        assert len(result["experimental_hits"]) == 1

    def test_a_sequence_search_records_that_it_used_prostt5(self, tmp_path, monkeypatch):
        monkeypatch.setattr(structure_homology, "require_foldseek", lambda: "foldseek")
        monkeypatch.setattr(structure_homology, "foldseek_version", lambda *, run: "foldseek 10")
        weights = tmp_path / "weights"
        weights.mkdir()

        def fake_run(command, **kwargs):
            output = command[command.index("easy-search") + 3]
            with open(output, "w", encoding="utf-8") as handle:
                handle.write("")
            return subprocess.CompletedProcess(command, 0, "", "")

        result = search(
            "q.fasta", "pdb", workdir=tmp_path, prostt5_model=weights, run=fake_run
        )
        assert result["status"] == "completed"
        assert result["mode"] == "sequence (ProstT5)"
        assert "--prostt5-model" in result["command"]
        assert not set(result["fields"]) & CA_DEPENDENT_FIELDS

    def test_a_failed_search_reports_foldseeks_own_last_word(self, tmp_path, monkeypatch):
        monkeypatch.setattr(structure_homology, "require_foldseek", lambda: "foldseek")
        monkeypatch.setattr(structure_homology, "foldseek_version", lambda *, run: "")

        def fake_run(command, **kwargs):
            return subprocess.CompletedProcess(command, 1, "", "Error: Database pdb not found\n")

        result = search("q.pdb", "pdb", workdir=tmp_path, run=fake_run)
        assert result["status"] == "failed"
        assert "Database pdb not found" in result["reason"]

    def test_a_search_that_runs_too_long_is_reported_as_timed_out(self, tmp_path, monkeypatch):
        monkeypatch.setattr(structure_homology, "require_foldseek", lambda: "foldseek")
        monkeypatch.setattr(structure_homology, "foldseek_version", lambda *, run: "")

        def fake_run(command, **kwargs):
            raise subprocess.TimeoutExpired(command, 900)

        result = search("q.pdb", "pdb", workdir=tmp_path, run=fake_run, timeout_s=900)
        assert result["status"] == "timed_out"
        assert "900" in result["reason"]

    def test_every_result_carries_the_limitations_and_the_database_searched(
        self, tmp_path, monkeypatch
    ):
        monkeypatch.setattr(structure_homology, "require_foldseek", self._absent)
        result = search("q.pdb", "my-own-db", workdir=tmp_path)
        assert result["target_database"] == "my-own-db"
        assert result["limitations"] == structure_homology.LIMITATIONS


class TestWhatIsClaimed:
    """The prose is the part a reader trusts, so it is held by tests too."""

    def test_the_limitations_say_a_hit_is_evidence_about_another_protein(self):
        assert any(
            "evidence about another protein" in item for item in structure_homology.LIMITATIONS
        )

    def test_the_limitations_say_prostt5_predicts_no_coordinates(self):
        assert any("predicts no coordinates" in item for item in structure_homology.LIMITATIONS)

    def test_the_offered_databases_are_spelled_as_foldseek_names_them(self):
        names = [name for name, _ in structure_homology.TARGET_DATABASES]
        assert "PDB" in names
        assert "Alphafold/Swiss-Prot" in names
