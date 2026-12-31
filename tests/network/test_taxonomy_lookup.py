"""The one scientific function that reaches out, tested without reaching out.

``lookup_host_taxonomy`` is the only function in ``cloneone/services/`` that
contacts anything: an explicit user action in the host selector sends an
organism *name* to NCBI's E-utilities and reads back a taxonomy record. The
coverage measurement in ``docs/audit/COVERAGE_REPORT.md`` found it at 0% and
recorded the decision "test with a stubbed transport" -- which is possible
because the function takes its HTTP getter as a keyword argument
(``get=requests.get``) rather than reaching for ``requests`` internally.

Two things are worth holding to a test here, and the second is the reason this
file lives beside the network tests rather than in ``tests/science/``.

First, that the function defends itself: it validates the name before sending
it, refuses redirects, bounds the response size, and checks that the record it
got back is the one it asked for. A taxonomy lookup that followed a redirect
or trusted an unvalidated identity would be an SSRF-shaped hole in an
otherwise offline program.

Second, that **the only thing sent is the name**. The privacy claim is not
that this call is harmless in general; it is that no sequence ever leaves. The
stub records exactly what it was asked for, and the test asserts the request
carries a name and nothing else.
"""

from __future__ import annotations

import pytest

from cloneone.services.expression_hosts import (
    MAX_TAXONOMY_RESPONSE_BYTES,
    TAXONOMY_CHUNK_BYTES,
    lookup_host_taxonomy,
)
from tests.network.guard import no_network

ESEARCH_ONE_HIT = b'{"esearchresult": {"count": "1", "idlist": ["562"]}}'
EFETCH_ECOLI = b"""<?xml version="1.0"?>
<TaxaSet><Taxon>
  <TaxId>562</TaxId>
  <ScientificName>Escherichia coli</ScientificName>
  <GeneticCode><GCId>11</GCId></GeneticCode>
  <LineageEx>
    <Taxon><ScientificName>Bacteria</ScientificName></Taxon>
    <Taxon><ScientificName>Proteobacteria</ScientificName></Taxon>
    <Taxon><ScientificName>Escherichia</ScientificName></Taxon>
  </LineageEx>
</Taxon></TaxaSet>"""


class StubResponse:
    """A streamed response, which is what the lookup now asks for.

    ``bytes_served`` records how much of the body the caller actually read, so
    a test can hold the difference between a ceiling applied while reading and
    one applied to an already-buffered ``response.content``.
    """

    def __init__(self, content: bytes, status_code: int = 200, *, headers=None):
        self.content = content
        self.status_code = status_code
        self.headers = dict(headers or {})
        self.bytes_served = 0
        self.closed = False

    def raise_for_status(self) -> None:
        if self.status_code >= 400:
            raise RuntimeError(f"HTTP {self.status_code}")

    def iter_content(self, chunk_size: int = 8192):
        for start in range(0, len(self.content), chunk_size):
            chunk = self.content[start : start + chunk_size]
            self.bytes_served += len(chunk)
            yield chunk

    def close(self) -> None:
        self.closed = True

    def json(self):
        import json

        return json.loads(self.content)


class StubTransport:
    """Answers the two E-utilities calls and records how it was asked."""

    def __init__(self, *, search=ESEARCH_ONE_HIT, fetch=EFETCH_ECOLI, status=200, headers=None):
        self.search = search
        self.fetch = fetch
        self.status = status
        self.headers = headers
        self.requests: list[tuple[str, dict, dict]] = []
        self.responses: list[StubResponse] = []

    def __call__(self, url, **kwargs):
        self.requests.append((url, dict(kwargs.get("params") or {}), kwargs))
        body = self.search if "esearch" in url else self.fetch
        response = StubResponse(body, self.status, headers=self.headers)
        self.responses.append(response)
        return response


class TestAGoodLookup:
    def test_a_single_match_is_returned_with_its_genetic_code(self):
        transport = StubTransport()
        result = lookup_host_taxonomy("Escherichia coli", get=transport)

        assert result["taxid"] == "562"
        assert result["scientific_name"] == "Escherichia coli"
        assert result["genetic_code"] == 11
        assert result["lineage"] == ["Bacteria", "Proteobacteria", "Escherichia"]
        assert result["query"] == "Escherichia coli"
        assert result["source"].endswith("id=562")

    def test_the_record_carries_when_it_was_retrieved(self):
        result = lookup_host_taxonomy("Escherichia coli", get=StubTransport())
        # Provenance, not decoration: a cached taxonomy answer has to be
        # datable for the result that cites it to mean anything.
        assert result["retrieved_at"].endswith("+00:00")

    def test_only_the_name_is_sent(self):
        transport = StubTransport()
        lookup_host_taxonomy("Escherichia coli", get=transport)

        assert len(transport.requests) == 2
        for url, params, _kwargs in transport.requests:
            assert url.startswith("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/")
            sent = " ".join(str(value) for value in params.values())
            assert "ATG" not in sent.upper().replace("TAXONOMY", "")
        search_params = transport.requests[0][1]
        assert search_params["db"] == "taxonomy"
        assert search_params["term"] == '"Escherichia coli"[All Names]'

    def test_requests_are_bounded_and_refuse_redirects(self):
        transport = StubTransport()
        lookup_host_taxonomy("Escherichia coli", get=transport)

        for _url, _params, kwargs in transport.requests:
            assert kwargs["allow_redirects"] is False
            assert kwargs["timeout"] == (5, 15)
            assert kwargs["stream"] is True

    def test_every_response_is_released(self):
        """A streamed response holds its connection until it is closed."""
        transport = StubTransport()
        lookup_host_taxonomy("Escherichia coli", get=transport)
        assert transport.responses
        assert all(response.closed for response in transport.responses)


class TestWhatPrivacyMdPromisesWhenTheLookupCannotRun:
    """``PRIVACY.md``: "the tool works offline without it -- it simply reports
    that the lookup needs the network."

    Two separate promises hide in that sentence, and both are testable. The
    host chooser has to keep working for hosts it knows locally, and a lookup
    that cannot run has to fail in a way the caller can report rather than
    turning into a wrong answer.
    """

    def test_a_known_host_still_resolves_with_the_network_gone(self):
        # The fallback the error message itself recommends: "Enter a known
        # host alias". It would be a poor recommendation if it needed NCBI.
        from cloneone.services.expression_hosts import resolve_host

        with no_network():
            result = resolve_host("BL21(DE3)", "prokaryotic")

        assert result["status"] == "resolved"
        assert result["name"] == "E. coli BL21(DE3)"
        assert result["genetic_code"] == 11

    def test_a_transport_failure_is_raised_rather_than_turned_into_an_answer(self):
        # Simulated the way it fails in production -- a requests exception --
        # rather than relying on the guard's own error type, because what is
        # being tested is that the function does not substitute a guess.
        import requests

        def unreachable(*_args, **_kwargs):
            raise requests.exceptions.ConnectionError("name resolution failed")

        with pytest.raises(requests.exceptions.ConnectionError):
            lookup_host_taxonomy("Escherichia coli", get=unreachable)

    def test_the_failure_is_the_kind_both_callers_report(self):
        """Both call sites catch broadly and say the lookup is unavailable.

        ``cloneone/desktop/tools/host_selector.py:147-159`` and
        ``cloneone/ui/host_selection.py:41-46`` each catch a narrow tuple of
        value-shaped errors to show the message verbatim, then catch
        ``Exception`` to say "Taxonomy validation is unavailable". A transport
        failure has to land in the second, not escape both.
        """
        import requests

        def unreachable(*_args, **_kwargs):
            raise requests.exceptions.ConnectionError("name resolution failed")

        with pytest.raises(Exception) as caught:
            lookup_host_taxonomy("Escherichia coli", get=unreachable)

        # Outside the narrow tuple, so it is not shown as if the user had
        # typed a bad organism name...
        assert not isinstance(caught.value, (ValueError, KeyError, TypeError, RuntimeError))
        # ...and inside Exception, so the second handler reports it rather
        # than letting it escape to a traceback.
        assert isinstance(caught.value, Exception)

    def test_a_rejected_name_is_the_kind_both_callers_show_verbatim(self):
        # The other half of that branch: a name the user can fix produces a
        # ValueError, which the callers show as written rather than replacing
        # with "unavailable".
        with pytest.raises(ValueError) as refused:
            lookup_host_taxonomy("ab", get=StubTransport())
        assert "scientific organism name" in str(refused.value)


class TestTheNameIsValidatedBeforeAnythingIsSent:
    @pytest.mark.parametrize(
        "name",
        ["", "ab", "   ", "x" * 161, 'coli"[All', "coli]", "a<b", "a\x00b"],
    )
    def test_an_unacceptable_name_is_refused_without_a_request(self, name):
        transport = StubTransport()
        with pytest.raises(ValueError):
            lookup_host_taxonomy(name, get=transport)
        assert transport.requests == [], "a rejected name must not be sent anywhere"

    def test_surrounding_whitespace_is_collapsed_rather_than_sent(self):
        transport = StubTransport()
        lookup_host_taxonomy("  Escherichia   coli \n", get=transport)
        assert transport.requests[0][1]["term"] == '"Escherichia coli"[All Names]'


class TestAnswersThatCannotBeTrusted:
    def test_an_ambiguous_name_is_refused_rather_than_guessed(self):
        transport = StubTransport(search=b'{"esearchresult": {"count": "7", "idlist": ["1","2"]}}')
        with pytest.raises(ValueError) as refused:
            lookup_host_taxonomy("Escherichia", get=transport)
        assert "ambiguous" in str(refused.value)
        # The point of the message: no nearest-host substitution happened.
        assert "no nearest-host guess" in str(refused.value)

    def test_a_name_with_no_match_is_refused(self):
        transport = StubTransport(search=b'{"esearchresult": {"count": "0", "idlist": []}}')
        with pytest.raises(ValueError):
            lookup_host_taxonomy("Nonexistent organism", get=transport)

    def test_a_record_for_a_different_organism_is_refused(self):
        # The identity check that makes the second call trustworthy: the
        # record returned must be the taxid that was asked for.
        wrong = EFETCH_ECOLI.replace(b"<TaxId>562</TaxId>", b"<TaxId>9606</TaxId>")
        transport = StubTransport(fetch=wrong)
        with pytest.raises(ValueError) as refused:
            lookup_host_taxonomy("Escherichia coli", get=transport)
        assert "identity could not be validated" in str(refused.value)

    def test_a_response_with_no_taxon_at_all_is_refused(self):
        transport = StubTransport(fetch=b"<TaxaSet></TaxaSet>")
        with pytest.raises(ValueError):
            lookup_host_taxonomy("Escherichia coli", get=transport)

    def test_an_oversized_response_is_refused(self):
        transport = StubTransport(search=b'{"esearchresult": {"count": "1"}}' + b" " * 1_000_001)
        with pytest.raises(ValueError) as refused:
            lookup_host_taxonomy("Escherichia coli", get=transport)
        assert "oversized" in str(refused.value)

    def test_the_ceiling_stops_the_read_rather_than_judging_it_afterwards(self):
        """The finding this replaced: the cap was checked against
        ``response.content``, which on a non-streaming request has already
        downloaded and buffered the whole body -- so an oversized answer was
        rejected only after it had been paid for in full.
        """
        oversized = b'{"esearchresult": {"count": "1"}}' + b" " * (40 * 1_000_000)
        transport = StubTransport(search=oversized)
        with pytest.raises(ValueError):
            lookup_host_taxonomy("Escherichia coli", get=transport)

        served = transport.responses[0].bytes_served
        assert served < len(oversized), "the whole body was read before being refused"
        # One chunk past the ceiling is enough to know; forty megabytes is not.
        assert served <= MAX_TAXONOMY_RESPONSE_BYTES + TAXONOMY_CHUNK_BYTES

    def test_a_body_announcing_itself_as_too_large_is_refused_unread(self):
        transport = StubTransport(headers={"Content-Length": str(MAX_TAXONOMY_RESPONSE_BYTES + 1)})
        with pytest.raises(ValueError) as refused:
            lookup_host_taxonomy("Escherichia coli", get=transport)
        assert "oversized" in str(refused.value)
        assert transport.responses[0].bytes_served == 0

    def test_a_lying_content_length_does_not_get_past_the_ceiling(self):
        """The header is a shortcut, not the control."""
        oversized = b"x" * (MAX_TAXONOMY_RESPONSE_BYTES + 10_000)
        transport = StubTransport(search=oversized, headers={"Content-Length": "12"})
        with pytest.raises(ValueError):
            lookup_host_taxonomy("Escherichia coli", get=transport)

    def test_an_http_error_is_not_swallowed(self):
        transport = StubTransport(status=500)
        with pytest.raises(RuntimeError):
            lookup_host_taxonomy("Escherichia coli", get=transport)

    def test_a_missing_genetic_code_falls_back_to_the_standard_table(self):
        without = EFETCH_ECOLI.replace(b"<GeneticCode><GCId>11</GCId></GeneticCode>", b"")
        result = lookup_host_taxonomy("Escherichia coli", get=StubTransport(fetch=without))
        assert result["genetic_code"] == 1
