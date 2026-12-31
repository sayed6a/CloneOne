"""One codon to one amino acid, worked out once per distinct codon.

Translation and ORF analysis each used to ask Biopython to translate every
codon of every frame individually. There are 64 codons in unambiguous DNA and
at most 3,375 across the full 15-symbol IUPAC alphabet, so nearly every one of
those calls re-derived an answer the process already had. Six-frame
translation of 6,000 bases made 11,996 calls; ORF analysis of the same bases
made 39,744, because overlapping candidates each re-translated the bases they
share.

Measured on 200 kb: six-frame translation went from 17.82 s to 1.13 s and ORF
analysis from 77.20 s to 6.66 s. ``docs/benchmarks/PERFORMANCE_REPORT.md``
carries the method and the rest of the figures.

**Biopython still does the translating.** This module only remembers what it
said. That matters for the project's evidence claims: the genetic-code tables
are NCBI's, reached through Biopython, and the ground-truth tests anchor
against the ``/translation`` qualifiers NCBI curators deposited. Writing a
codon table here to go faster would have replaced a tested transcription with
an untested one, which is a scientific change wearing a performance change's
clothes.

The cache is bounded rather than unbounded. A codon reaches this module from
sequence data, and a ``SequenceDocument`` can be built without its alphabet
having been checked, so an unbounded cache keyed on one is a way for a process
to grow without limit. The bound costs about 2% against ``maxsize=None`` and
removes that. 4,096 holds the entire IUPAC codon space for a genetic code with
room to spare; real DNA settles at 64 entries.
"""

from __future__ import annotations

from functools import lru_cache

from Bio.Seq import Seq

__all__ = ["CODON_CACHE_SIZE", "cache_statistics", "translate_codon"]

#: Entries kept. 15 IUPAC DNA symbols give at most 15**3 = 3,375 distinct
#: codons for one genetic code; unambiguous DNA uses 64.
CODON_CACHE_SIZE = 4096


@lru_cache(maxsize=CODON_CACHE_SIZE)
def translate_codon(codon: str, genetic_code: int) -> str:
    """The amino acid ``codon`` encodes under NCBI table ``genetic_code``.

    Returns exactly what ``Bio.Seq.Seq.translate`` returns, with one
    substitution: a codon Biopython refuses outright becomes ``"X"``, the
    unknown-residue symbol, rather than raising. That is the behaviour both
    call sites have always had, and it is what lets an unresolved IUPAC codon
    pass through an analysis instead of ending it.

    Note what Biopython does at the edges, because callers depend on it:
    a codon shorter than three bases translates to the empty string, not to
    ``"X"``; ``"NNN"`` and other ambiguous but legal codons translate to
    ``"X"``; and a codon longer than three bases translates its first three.
    Callers needing a stricter rule apply it before calling, as
    ``orf_analysis`` does.
    """

    try:
        return str(Seq(codon).translate(table=genetic_code))
    except Exception:  # noqa: BLE001 - an unresolvable codon becomes unknown.
        return "X"


def cache_statistics() -> dict[str, int | None]:
    """Hits, misses and occupancy, for tests and for diagnosing a slow run."""

    info = translate_codon.cache_info()
    return {
        "hits": info.hits,
        "misses": info.misses,
        "maxsize": info.maxsize,
        "currsize": info.currsize,
    }
