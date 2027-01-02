"""Does the science work with the network taken away?

The claim under test is that CloneOne's scientific results are computed in the
process the person launched, from software on their own machine, and that
nothing is sent anywhere to produce them. ``docs/audit/MASTER_AUDIT_REGISTER.md``
records the whole of CloneOne's outbound traffic as four paths, **none of them
a scientific one**: an organism name sent to NCBI Taxonomy on an explicit
action, support comments and route analytics which are both off unless
deliberately configured, and AI review, which makes no network call at all.
This file holds the other side of that claim -- the scientific paths
themselves, run with every outbound socket operation and every name lookup
raising.

A passing test here says something narrow and worth having. It does not say
the science is *correct* -- that is what ``tests/science/`` and
``VALIDATION_STATUS.md`` are for. It says the science does not phone anywhere,
and that nothing it depends on does either, including at depths nobody reads.

The companion to this file is ``tests/science/conftest.py``, which puts the
same block around the whole science suite so the guarantee covers tests not
yet written, rather than only the handful listed here.
"""

from __future__ import annotations

import socket

import pytest

from tests.network.guard import NetworkReached, no_network, recorded_socket_operations


class TestTheGuardItself:
    """A guard that cannot fail proves nothing about what it guards."""

    def test_an_outbound_connection_is_refused(self):
        with no_network(), pytest.raises(NetworkReached):
            socket.socket(socket.AF_INET, socket.SOCK_STREAM).connect(("example.invalid", 80))

    def test_a_name_lookup_is_refused(self):
        with no_network(), pytest.raises(NetworkReached):
            socket.getaddrinfo("example.invalid", 80)

    def test_requests_cannot_get_out(self):
        # requests lets this through unwrapped rather than turning it into a
        # ConnectionError, because NetworkReached is an AssertionError and not
        # one of the socket errors requests translates. That is useful: the
        # failure names the guard rather than looking like a flaky network.
        import requests

        with no_network(), pytest.raises(NetworkReached):
            requests.get("https://example.invalid/", timeout=1)

    def test_urllib_cannot_get_out(self):
        import urllib.error
        import urllib.request

        with no_network(), pytest.raises((NetworkReached, urllib.error.URLError)):
            urllib.request.urlopen("https://example.invalid/", timeout=1)

    def test_the_block_is_lifted_afterwards(self):
        # A guard that leaked would silently disable the network for every
        # test that ran after it, including ones whose point is the opposite.
        before = (socket.getaddrinfo, socket.socket.connect)
        with no_network():
            assert socket.getaddrinfo is not before[0]
        assert socket.getaddrinfo is before[0]
        assert socket.socket.connect is before[1]

    def test_the_block_is_lifted_even_when_the_body_raises(self):
        before = socket.getaddrinfo
        with pytest.raises(ZeroDivisionError), no_network():
            1 / 0  # noqa: B018
        assert socket.getaddrinfo is before

    def test_local_host_naming_still_works(self):
        # The library lock needs this; it is a local question, not a lookup.
        with no_network():
            assert isinstance(socket.gethostname(), str)


class TestScienceRunsWithNoNetwork:
    """One representative call into each major scientific path."""

    @staticmethod
    def _document(sequence: str = "ATGAAAGGGTGTTAACCCGGGATGCCCTTAACCTAAGAATTCAAA"):
        from cloneone.services import document_from_sequence

        return document_from_sequence(sequence, name="offline-test")

    def test_six_frame_translation(self):
        from cloneone.services import six_frame_translation_result

        with no_network():
            result = six_frame_translation_result(self._document())
        assert result.results

    def test_orf_analysis(self):
        from cloneone.services import OrfSettings, analyze_orfs

        with no_network():
            result = analyze_orfs(self._document(), OrfSettings())
        assert result is not None

    def test_restriction_scanning(self):
        from cloneone.services import restriction_scan_result

        with no_network():
            result = restriction_scan_result(self._document())
        assert result.results

    def test_protein_properties(self):
        from cloneone.services import protein_properties_result

        with no_network():
            result = protein_properties_result("MKWVTFISLLFLFSSAYSRGVFRR")
        assert result.results

    def test_primer_metrics(self):
        from cloneone.services import primer_metrics_result

        with no_network():
            result = primer_metrics_result(
                "ATGAAAGGGTGTTAACCCGGGATGCCCTTAACCTAAGAATTCAAA",
                "ATGAAAGGGTGTTAACC",
            )
        assert result.results

    def test_sequence_mapping(self):
        from cloneone.services import sequence_map_result

        with no_network():
            result = sequence_map_result(self._document())
        assert result.results

    def test_variant_consequence_classification(self):
        from cloneone.legacy.alignment_tools import Variant
        from cloneone.legacy.mutation_tools import consequences_from_comparison

        reference = "CCCC" + "ATGAAAGGGTGTTAA" + "GGGG"
        observed = reference[:14] + "A" + reference[15:]
        with no_network():
            results = consequences_from_comparison(
                reference, observed, [Variant("substitution", 15, "G", "A")], 4, 19
            )
        assert [r.consequence for r in results] == ["missense"]

    def test_sequence_comparison(self):
        from cloneone.legacy.alignment_tools import compare_sequences

        with no_network():
            result = compare_sequences("ATGAAAGGGTGTTAA", "ATGAAAGGCTGTTAA")
        assert result.substitutions >= 1

    def test_sequence_operations(self):
        from cloneone.services import reverse_complement_iupac

        with no_network():
            assert reverse_complement_iupac("ATGCRYKMBVDHN") == "NDHBVKMRYGCAT"

    def test_nothing_in_the_science_path_even_tried(self):
        """Belt and braces: watch instead of block, and find nothing watched.

        ``no_network`` proves the science survives without a network. This
        proves it never reached for one -- a path that caught the refusal and
        silently fell back to a cached answer would pass every test above and
        fail this one.
        """
        from cloneone.services import (
            protein_properties_result,
            restriction_scan_result,
            six_frame_translation_result,
        )

        document = self._document()
        with recorded_socket_operations() as record:
            six_frame_translation_result(document)
            restriction_scan_result(document)
            protein_properties_result("MKWVTFISLLFLFSSAYSRGVFRR")

        assert record.calls == [], f"The science path used a socket: {record.calls}"


class TestTheStructurePathIsOfflineExceptWhereItSaysItIsNot:
    """The structure section is the one place a scientific path can reach out.

    That makes the claim narrower and worth stating exactly: reading an
    AlphaFold model and searching for structural homologs are offline, and the
    accession lookup is the single exception, which PRIVACY.md names and which
    nothing else depends on.
    """

    @staticmethod
    def _model_text(values):
        lines = []
        for offset, value in enumerate(values):
            position = offset + 1
            lines.append(
                f"ATOM  {position:>5}  CA  ALA A{position:>4}    "
                f"{0.0:>8.3f}{0.0:>8.3f}{0.0:>8.3f}{1.0:>6.2f}{value:>6.2f}           C"
            )
        return "\n".join(lines)

    def test_reading_a_model_file_needs_no_network(self):
        from cloneone.services.alphafold_db import confidence_from_pdb
        from cloneone.services.structure_confidence import profile_confidence

        text = self._model_text([20.0] * 10 + [95.0] * 40)
        with no_network():
            profile = profile_confidence(confidence_from_pdb(text))
        assert profile.ordered_span == (11, 50)

    def test_building_a_foldseek_command_needs_no_network(self):
        from cloneone.services.structure_homology import easy_search_command

        with no_network():
            command = easy_search_command("q.fasta", "pdb", "o.tsv", "tmp", prostt5_model="w")
        assert "--prostt5-model" in command

    def test_reading_foldseeks_output_needs_no_network(self):
        from cloneone.services.structure_homology import parse_hits

        with no_network():
            hits = parse_hits("q\t1abc_A\t0.5\t10", ("query", "target", "fident", "alnlen"))
        assert hits[0].is_experimental

    def test_looking_for_foldseek_on_this_machine_needs_no_network(self):
        from cloneone.services.foldseek_runtime import runtime_report

        with no_network():
            report = runtime_report()
        assert report["program"] == "Foldseek"
        assert report["carried_by_cloneone"] is False

    def test_nothing_in_the_offline_structure_path_even_tried(self):
        from cloneone.services.alphafold_db import confidence_from_pdb
        from cloneone.services.foldseek_runtime import runtime_report
        from cloneone.services.structure_confidence import profile_confidence
        from cloneone.services.structure_homology import easy_search_command, parse_hits

        text = self._model_text([95.0] * 30)
        with recorded_socket_operations() as record:
            profile_confidence(confidence_from_pdb(text))
            easy_search_command("q.pdb", "pdb", "o.tsv", "tmp")
            parse_hits("q\t1abc_A", ("query", "target"))
            runtime_report()

        assert record.calls == [], f"The structure path used a socket: {record.calls}"

    def test_the_one_outbound_path_can_only_go_where_privacy_md_says_it_goes(self):
        """Where the lookup would go, established without going there.

        Neither guard is used. ``recorded_socket_operations`` watches without
        blocking and does not cover name resolution, so running the real lookup
        under it would make a real request from the test suite -- which is the
        opposite of what this file is for. ``no_network`` cannot be used either:
        its refusal is an ``AssertionError``, which ``requests`` does not
        translate into a socket error, so it escapes the module's own
        ``except OSError`` by design, as ``guard.py`` explains. A genuinely
        absent network raises ``requests.exceptions.RequestException``, which
        subclasses ``OSError`` and is reported as ``unavailable``; the stubbed
        tests in ``tests/science/test_alphafold_db.py`` hold that.

        So the destination is held at the only place it is decided, which needs
        no request: the URL the module builds, and the host it will accept a
        model file from.
        """

        from cloneone.services.alphafold_db import (
            BASE_URL,
            is_alphafold_url,
            prediction_url,
        )

        assert BASE_URL == "https://alphafold.ebi.ac.uk"
        assert prediction_url("P0A7B8").startswith(BASE_URL + "/")
        # The model URL arrives inside someone else's JSON, so the host it is
        # allowed to name is fixed here rather than trusted from the response.
        assert is_alphafold_url(BASE_URL + "/files/AF-P0A7B8-F1-model_v4.pdb")
        assert not is_alphafold_url("https://example.invalid/files/model.pdb")

    def test_a_refused_accession_reaches_no_socket_at_all(self):
        from cloneone.services.alphafold_db import lookup

        with recorded_socket_operations() as record:
            result = lookup("not-an-accession")

        assert result.status == "refused"
        assert record.calls == [], f"A refused accession used a socket: {record.calls}"
