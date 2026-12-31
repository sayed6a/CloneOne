"""Does the memoised codon translator still say what Biopython says?

``cloneone/services/codon_translation.py`` exists for speed: it remembers what
Biopython answered for a codon instead of asking again. A cache is only ever
as good as its agreement with the thing it is caching, and this one sits
directly under every protein sequence the program reports, so the agreement is
worth holding to a test rather than assuming from the shape of the code.

These are science tests rather than performance tests because what they check
is the residue, not the clock. The cost side is held by
``tests/performance/test_algorithmic_cost.py``.

The reference here is Biopython called directly, which is the implementation
the memoised path is meant to be indistinguishable from -- not an outside
authority. Whether Biopython's tables are right is a separate question,
anchored elsewhere against the ``/translation`` qualifiers NCBI curators
deposited (``tests/science/test_translation_ground_truth.py``). A cache that
faithfully reproduced a wrong table would pass everything here and fail there,
which is the right division of labour.
"""

from __future__ import annotations

import itertools

import pytest
from Bio.Seq import Seq

from cloneone.services.codon_translation import (
    CODON_CACHE_SIZE,
    translate_codon,
)

#: The 15 IUPAC DNA symbols CloneOne accepts, per ``sequence_io.IUPAC_DNA``.
IUPAC_DNA = "ACGTRYSWKMBDHVN"

#: NCBI tables spanning the standard code, the mitochondrial codes that
#: reassign stops, and the two that reassign TGA and TAG.
GENETIC_CODES = (1, 2, 3, 4, 5, 11, 12, 16, 21, 24, 25)


def _biopython_directly(codon: str, genetic_code: int) -> str:
    """What the call sites did before the cache existed."""

    try:
        return str(Seq(codon).translate(table=genetic_code))
    except Exception:  # noqa: BLE001 - matches the behaviour under test.
        return "X"


@pytest.mark.parametrize("genetic_code", GENETIC_CODES)
def test_every_iupac_codon_agrees_with_biopython(genetic_code):
    """All 3,375 IUPAC codons, per genetic code, with no exceptions allowed.

    This is exhaustive rather than sampled because the input space is small
    enough to be: 15 symbols in three positions. A sampled version of this
    test would be slower to trust and no faster to run.
    """

    disagreements = []
    for first, second, third in itertools.product(IUPAC_DNA, repeat=3):
        codon = first + second + third
        cached = translate_codon(codon, genetic_code)
        direct = _biopython_directly(codon, genetic_code)
        if cached != direct:
            disagreements.append((codon, direct, cached))

    assert not disagreements, (
        f"table {genetic_code}: {len(disagreements)} codons disagree, "
        f"first being {disagreements[0]}"
    )


# Biopython warns on a partial codon. Three cases below pass one deliberately,
# to pin what comes back; the warning is the expected behaviour, not a problem
# to be fixed, so it is silenced here rather than left to clutter every run.
@pytest.mark.filterwarnings("ignore:Partial codon:")
@pytest.mark.parametrize(
    ("codon", "expected"),
    [
        ("ATG", "M"),
        ("TAA", "*"),
        ("NNN", "X"),
        ("ATN", "X"),
        ("ATGA", "M"),
        ("AT", ""),
        ("A", ""),
        ("", ""),
        ("XYZ", "X"),
        ("atg", "M"),
    ],
)
def test_the_edges_keep_their_established_answers(codon, expected):
    """The cases where "what should this return" is a judgement, not a lookup.

    Each of these is load-bearing somewhere. An under-length codon gives the
    empty string rather than ``"X"``, so a partial trailing codon adds no
    residue to a frame. An ambiguous but legal codon gives ``"X"``, so the
    analysis continues. A codon of illegal characters also gives ``"X"``,
    which is the one place this deliberately differs from Biopython, which
    raises. And an over-length codon translates its first three bases -- which
    is why ``orf_analysis`` keeps a length guard of its own in front of this.
    """

    assert translate_codon(codon, 11) == expected
    assert translate_codon(codon, 11) == _biopython_directly(codon, 11)


def test_a_repeated_codon_is_not_recomputed():
    """The point of the module: the second ask does not reach Biopython.

    Without this, a refactor that quietly dropped the cache would leave every
    other test here passing -- they only check the answer, and the answer would
    still be right, just slowly.
    """

    translate_codon.cache_clear()
    before = translate_codon.cache_info()
    assert before.hits == 0 and before.currsize == 0

    for _ in range(50):
        translate_codon("ATG", 11)

    after = translate_codon.cache_info()
    assert after.misses == 1, "the codon was translated more than once"
    assert after.hits == 49
    assert after.currsize == 1


def test_the_cache_is_bounded():
    """An unbounded cache keyed on sequence data is a way to exhaust memory.

    A ``SequenceDocument`` can be built without its alphabet having been
    checked, so the codons reaching this module are not guaranteed to come
    from a 15-symbol alphabet. The bound is what stops a long run from growing
    without limit, and it is cheap: about 2% against ``maxsize=None``.
    """

    assert translate_codon.cache_info().maxsize == CODON_CACHE_SIZE
    assert CODON_CACHE_SIZE >= len(IUPAC_DNA) ** 3, (
        "the bound should hold a whole genetic code's IUPAC codon space, "
        "or real sequences will evict each other"
    )
