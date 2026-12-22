"""The provenance download, and the caption that keeps it honest (M-09).

The record itself is covered in `tests/science/`. What is covered here is the
interface layer: that the button is wired into the pages that claim it, that it
hands the record real provenance rather than an empty one, and that the caption
tells the user which declarations the file they are about to download leaves
unrecorded.

That last one is the point of the file. A `null` in an exported record means
*not recorded*, and the schema goes to some trouble to keep that distinct from
*declared, and there are none*. An interface that ships the null silently
throws the distinction away.
"""

from __future__ import annotations

import ast
from pathlib import Path

import pytest

from cloneone.core.contracts import EvidenceKind, EvidenceRecord, ResultEnvelope
from cloneone.services import reproducibility as repro
from cloneone.services.sequence_io import parse_pasted_sequences
from cloneone.services.translation import six_frame_translation_result
from cloneone.ui import provenance_export

REPOSITORY_ROOT = Path(__file__).resolve().parents[1]
UI = REPOSITORY_ROOT / "cloneone" / "ui"

SEQUENCE = (
    "ATGGCTGGTAAAGAATTCTCTAGAGGATCCAAACGTGACCTGTTCGAAGCTAAAGGTCTGGAA"
    "CTGCTGAACCTGGAAAAAGCTTAA"
)

#: Every page that offers the download, and the tool name it passes. Holding
#: the list here means a page cannot quietly lose the button.
WIRED_PAGES = {
    "plasmid_mapper.py",
    "design_plasmid.py",
    "translate.py",
    "orf_finder.py",
    "complement_reverse.py",
    "design_primers.py",
    "restriction_mapper.py",
    "crispr_guide_finder.py",
    "suggested_cloning_primers.py",
    "eukaryotic_tools.py",
}


class _Recorder:
    """A stand-in for a Streamlit container that keeps what it was given."""

    def __init__(self) -> None:
        self.downloads: list[dict] = []
        self.captions: list[str] = []

    def download_button(self, **kwargs) -> bool:
        self.downloads.append(kwargs)
        return False

    def caption(self, text: str) -> None:
        self.captions.append(text)


@pytest.fixture
def document():
    return parse_pasted_sequences(">demo\n" + SEQUENCE)[0]


class TestTheButton:
    def test_it_offers_a_json_file_named_for_the_result(self, document):
        container = _Recorder()
        provenance_export.provenance_download_button(
            container,
            six_frame_translation_result(document),
            documents=[document],
            tool="Translate",
            stem="demo",
            key="test_key",
        )
        assert len(container.downloads) == 1
        offered = container.downloads[0]
        assert offered["file_name"] == "demo_provenance.json"
        assert offered["mime"] == "application/json"
        assert offered["label"] == provenance_export.LABEL

    def test_the_file_carries_the_input_checksum(self, document):
        """The reason the record exists. A filename says nothing about whether
        the file still holds what it held; the checksum does."""
        container = _Recorder()
        provenance_export.provenance_download_button(
            container,
            six_frame_translation_result(document),
            documents=[document],
            key="test_key",
        )
        assert document.source.sha256
        assert document.source.sha256 in container.downloads[0]["data"]

    def test_the_file_is_json_and_carries_the_schema(self, document):
        import json

        container = _Recorder()
        provenance_export.provenance_download_button(
            container,
            six_frame_translation_result(document),
            documents=[document],
            key="test_key",
        )
        parsed = json.loads(container.downloads[0]["data"])
        assert parsed["schema"] == repro.SCHEMA
        assert parsed["software"]["name"] == "CloneOne"

    def test_a_result_with_no_document_still_exports(self):
        """Not every tool has a `SequenceDocument` to hand. The record then
        carries no inputs rather than refusing."""
        container = _Recorder()
        envelope = ResultEnvelope(
            tool_id="t", method_version="0", input_ids=[], results={"a": 1}
        )
        provenance_export.provenance_download_button(container, envelope, key="k")
        assert container.downloads


class TestTheCaption:
    def test_it_names_a_missing_declaration_as_not_recorded(self):
        built = repro.record(
            ResultEnvelope(tool_id="t", method_version="0", input_ids=[], results={})
        )
        summary = provenance_export.undeclared_summary(built)
        assert "coordinates" in summary
        assert "not recorded" in summary

    def test_it_names_the_fields_that_carry_no_unit(self):
        built = repro.record(
            ResultEnvelope(
                tool_id="t", method_version="0", input_ids=[], results={"score": 4}
            ),
            coordinates=repro.UI_COORDINATES,
            units={},
            limitations=[],
        )
        summary = provenance_export.undeclared_summary(built)
        assert "score" in summary

    def test_a_long_list_of_unitless_fields_is_truncated(self):
        built = repro.record(
            ResultEnvelope(
                tool_id="t",
                method_version="0",
                input_ids=[],
                results={f"f{n}": n for n in range(9)},
            ),
            coordinates=repro.UI_COORDINATES,
            units={},
            limitations=[],
        )
        summary = provenance_export.undeclared_summary(built)
        assert "and 5 more" in summary
        # The count alone proved nothing: it is appended by a separate branch,
        # so it still read "and 5 more" when the list was not truncated at all.
        # A mutation sweep found that. Assert the tail is genuinely absent.
        assert "f0" in summary
        assert "f8" not in summary

    def test_a_complete_record_gets_no_caption(self):
        built = repro.record(
            ResultEnvelope(
                tool_id="t", method_version="0", input_ids=[], results={"length_bp": 10}
            ),
            coordinates=repro.UI_COORDINATES,
            units={"length_bp": "bp"},
            limitations=["A limit."],
        )
        assert provenance_export.undeclared_summary(built) == ""

    def test_the_caption_is_rendered_beside_an_incomplete_record(self, document):
        """End to end: a real tool whose record is incomplete produces both the
        download and the sentence saying what it leaves out."""
        container = _Recorder()
        provenance_export.provenance_download_button(
            container,
            six_frame_translation_result(document),
            documents=[document],
            key="k",
        )
        assert container.captions, "an incomplete record was offered with no caption"
        assert "units" in container.captions[0]
        assert "not recorded" in container.captions[0]

    def test_the_caption_can_be_sent_to_another_container(self, document):
        button_column = _Recorder()
        page = _Recorder()
        provenance_export.provenance_download_button(
            button_column,
            six_frame_translation_result(document),
            documents=[document],
            key="k",
            caption_container=page,
        )
        assert button_column.downloads
        assert not button_column.captions
        assert page.captions


class TestDocumentsAreFiltered:
    def test_a_real_document_is_kept(self, document):
        assert provenance_export.as_documents(document) == [document]

    def test_none_is_dropped(self):
        assert provenance_export.as_documents(None) == []

    def test_a_mixture_keeps_only_the_documents(self, document):
        assert provenance_export.as_documents(None, document, "text") == [document]


class TestTheWiring:
    """A page that stops offering the download should fail a test, not go
    unnoticed. These read the source rather than render the pages, because
    rendering each tool needs its whole input path."""

    def test_every_wired_page_calls_the_button(self):
        for name in sorted(WIRED_PAGES):
            source = (UI / name).read_text()
            assert "provenance_download_button(" in source, f"{name} lost the button"

    def test_every_wired_page_imports_it_properly(self):
        """An import inside a parenthesised block parses as part of that block
        and breaks the module. This caught exactly that while wiring."""
        for name in sorted(WIRED_PAGES):
            tree = ast.parse((UI / name).read_text())
            imported = {
                alias.name
                for node in tree.body
                if isinstance(node, ast.ImportFrom)
                and node.module == "cloneone.ui.provenance_export"
                for alias in node.names
            }
            assert "provenance_download_button" in imported, f"{name} import is misplaced"

    def test_no_page_passes_a_bare_document_that_might_be_none(self):
        """Every call site routes its input through `as_documents`, so a page
        holding `None` before a result exists cannot put a phantom input into
        the record."""
        for name in sorted(WIRED_PAGES):
            source = (UI / name).read_text()
            for line in source.splitlines():
                stripped = line.strip()
                if stripped.startswith("documents=") and "as_documents(" not in stripped:
                    raise AssertionError(f"{name}: {stripped}")

    def test_the_keys_are_unique_across_the_pages(self):
        """Streamlit raises on a duplicate widget key, and two pages can be
        reached in one session."""
        keys: list[str] = []
        for name in sorted(WIRED_PAGES):
            source = (UI / name).read_text()
            keys += [
                line.strip()
                for line in source.splitlines()
                if "_provenance_json_v" in line
            ]
        assert len(keys) == len(set(keys))
        assert len(keys) >= len(WIRED_PAGES)


def test_the_evidence_limitation_reaches_the_record(document):
    """The whole derivation, on a real tool: what `translation.py` wrote onto
    its evidence is what the downloaded file declares."""
    envelope = six_frame_translation_result(document)
    written = [item.limitations for item in envelope.evidence if item.limitations]
    built = repro.declared_record(envelope, documents=[document])
    assert written
    assert built["limitations"] == written


def test_a_boilerplate_only_tool_is_not_wired_into_a_page():
    """`compatibility.py`'s wrappers carry a limitations string that says
    nothing about any tool. None of them backs a wired page, which is why no
    page here exports a null for limitations -- stated as a test so the claim
    in the module docstring cannot quietly stop being true."""
    envelope = ResultEnvelope(
        tool_id="t",
        method_version="0",
        input_ids=[],
        results={},
        evidence=[
            EvidenceRecord(
                kind=EvidenceKind.DIRECT_CALCULATION,
                statement="s",
                limitations=next(iter(repro.BOILERPLATE_LIMITATIONS)),
            )
        ],
    )
    assert repro.limitations_from_evidence(envelope) is None


class TestTheLabelIsTranslated:
    """A new string in a translated interface is untranslated until someone
    puts it in the catalogue, and nothing fails when they do not -- `translate`
    returns the source unchanged. That silent fallback is why this is a test.

    **The German and Chinese wordings were written by me and have not been
    checked by a native speaker.** They are held here so they cannot vanish,
    not vouched for.
    """

    def test_the_label_is_in_both_catalogues(self):
        from cloneone.ui.i18n import translate

        for language in ("de", "zh"):
            rendered = translate(provenance_export.LABEL, language)
            assert rendered != provenance_export.LABEL, f"{language} falls back to English"
            assert "JSON" in rendered

    def test_the_help_text_is_in_both_catalogues(self):
        from cloneone.ui.i18n import translate

        for language in ("de", "zh"):
            rendered = translate(provenance_export.HELP, language)
            assert rendered != provenance_export.HELP, f"{language} falls back to English"
            assert "CloneOne" in rendered

    def test_english_is_left_alone(self):
        from cloneone.ui.i18n import translate

        assert translate(provenance_export.LABEL, "en") == provenance_export.LABEL

    def test_both_caption_sentences_are_in_both_catalogues(self):
        """The caption used to be English in every language. It is now built
        from two whole sentences with one `{p0}` each, which is the shape
        `i18n.py` already knew how to translate -- `_templates` turns such a
        key into a pattern and substitutes the match back into the target.

        Each sentence is rendered as its own caption, because `translate`
        matches a whole string: two sentences joined would match nothing."""
        from cloneone.ui.i18n import translate

        for sentence in (
            provenance_export.MISSING_SENTENCE,
            provenance_export.UNITLESS_SENTENCE,
        ):
            rendered = sentence.replace("{p0}", "units")
            for language in ("de", "zh"):
                translated = translate(rendered, language)
                assert translated != rendered, f"{language} falls back to English"

    def test_the_json_keys_inside_the_caption_stay_english(self):
        """`coordinates`, `units` and `limitations` are the literal keys the
        user reads in the downloaded file, and a field path is a path into it.
        Translating either would describe a file that does not exist."""
        from cloneone.ui.i18n import translate

        built = repro.record(
            ResultEnvelope(
                tool_id="t", method_version="0", input_ids=[], results={"frame_offset": 0}
            )
        )
        notes = provenance_export.undeclared_notes(built)
        assert notes
        for note in notes:
            for language in ("de", "zh"):
                translated = translate(note, language)
                assert translated != note
                for key in ("coordinates", "units", "limitations", "frame_offset"):
                    if key in note:
                        assert key in translated, f"{language} translated the key {key}"

    def test_each_sentence_is_rendered_as_its_own_caption(self, document):
        """Not cosmetic: a single joined string matches no catalogue template
        and would silently fall back to English."""
        container = _Recorder()
        envelope = ResultEnvelope(
            tool_id="t", method_version="0", input_ids=[], results={"frame_offset": 0}
        )
        provenance_export.provenance_download_button(container, envelope, key="k")
        assert len(container.captions) == 2
        assert all(text.count(".") >= 1 for text in container.captions)


#: The public tools whose interface offers the provenance download, and the
#: six whose does not. Recorded as data because this register has miscounted
#: tools three times: 38 screens that were 26, 13 shared that were 14, and the
#: registry ids that are not the envelope ids.
TOOLS_WITH_THE_DOWNLOAD = {
    "plasmid_map",
    "plasmid_design",
    "dna_translation",
    "orf_finder",
    "reverse_complement",
    "primer_design",
    "restriction_sites",
    "crispr_guide_finder",
    "eukaryotic_sequence_analysis",
    "protein_targeting",
    "eukaryotic_cassette_validator",
}

#: The three without one, each for a stated reason rather than for want of
#: effort. `test_the_reasons_still_hold` checks each reason against the source.
TOOLS_WITHOUT_IT = {
    # Routes through workbench.py via runpy.run_path, which builds no
    # envelope. Blocked by M-06, not by this work.
    "codon_optimization",
    # The page computes expression-host, aggregation, solubility and coding-DNA
    # analyses that no single envelope describes. A record built from
    # protein_properties_result would look authoritative while covering a
    # fraction of what the user sees, which is worse than offering none.
    "protein_analysis",
    # final_construct_validation.py works from a construct record, not an
    # envelope, and its downloads do not pass through branded_download_button
    # either.
    "rna_final_construct_validation",
    # The only envelope on this page is the expression *plan*, an intermediate
    # the page reaches before the construct exists -- and two tests assert that
    # no download is offered at that stage. Exporting a plan's provenance as
    # the tool's result is the same misrepresentation as protein_analysis
    # above, so it was wired, measured, and reverted.
    "rna_expression_cloning",
}


class TestHowManyToolsOfferIt:
    def test_the_two_lists_are_the_whole_registry(self):
        """Neither list may drift from `public_tools.json`: a tool added to the
        registry must be placed in one of them, which is the moment to ask
        whether it should carry the download."""
        import json

        registry = {
            tool["id"]
            for tool in json.loads(
                (REPOSITORY_ROOT / "cloneone" / "data" / "public_tools.json").read_text()
            )
        }
        assert TOOLS_WITH_THE_DOWNLOAD | TOOLS_WITHOUT_IT == registry
        assert not (TOOLS_WITH_THE_DOWNLOAD & TOOLS_WITHOUT_IT)

    def test_eleven_of_the_fifteen_offer_it(self):
        """The figure quoted in the register, held so it cannot quietly rot."""
        assert len(TOOLS_WITH_THE_DOWNLOAD) == 11
        assert len(TOOLS_WITHOUT_IT) == 4

    def test_the_reasons_still_hold(self):
        """Each exclusion is a claim about the code, so each is checked.
        If one stops being true, the tool should be wired, not excused."""
        assert "runpy.run_path" in (UI / "goi_optimization.py").read_text()
        protein = (UI / "protein_analysis.py").read_text()
        assert "analyze_expression_hosts" in protein
        assert "ResultEnvelope" not in protein
        assert "ResultEnvelope" not in (UI / "final_construct_validation.py").read_text()
        # The RNA page does hold an envelope; what it lacks is one that
        # describes a finished result at a stage that offers downloads.
        assert "ResultEnvelope" in (UI / "rna_tools.py").read_text()
        assert "provenance_download_button" not in (UI / "rna_tools.py").read_text()

    def test_the_wired_pages_account_for_ten_buttons(self):
        """Eleven public tools plus the suggested-cloning-primers page, which
        is not in the registry."""
        total = sum(
            (UI / name).read_text().count("provenance_download_button(")
            for name in WIRED_PAGES
        )
        assert total == 12
