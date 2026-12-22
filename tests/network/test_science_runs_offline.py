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
