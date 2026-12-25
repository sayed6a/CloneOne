"""Fixed synthetic workloads, and instruments that do not depend on the clock.

A performance test that asserts a wall-clock number is a test that fails on a
busy CI runner and tells you nothing about your code. Everything here is built
so that the assertions in this package are about *work done*, not about how
fast the machine doing it happens to be:

* :func:`dna` is seeded, so the same length always gives the same bases and a
  measurement taken today can be compared with one taken in six months.
* :func:`count_translate_calls` counts calls into Biopython instead of timing
  them. A call count is identical on every machine.
* :func:`peak_bytes` uses ``tracemalloc``, which counts Python allocations
  rather than process RSS, and so does not move with the allocator, the
  machine's memory pressure or what else is running.
* :func:`best_seconds` is the one clock-based helper. Where it is used, the
  assertion is always a *ratio* between two measurements taken in the same
  process moments apart, never an absolute duration, so the machine's speed
  cancels out.

The measured values these tests were written against are recorded in
``docs/benchmarks/PERFORMANCE_REPORT.md``, with the hardware they came from.
"""

from __future__ import annotations

import random
import time
import tracemalloc
from collections.abc import Callable, Iterator
from contextlib import contextmanager
from typing import Any

from Bio.Seq import Seq as _RealSeq

from cloneone.core.contracts import MoleculeType, SequenceDocument
from cloneone.services.codon_translation import translate_codon

#: The seed every workload in this package is built from. Changing it
#: invalidates the recorded baseline.
SEED = 7

#: Ten enzymes with sites common enough to be found in random DNA, so the
#: restriction workload does real work rather than returning nothing.
ENZYMES = (
    "EcoRI",
    "BamHI",
    "HindIII",
    "NotI",
    "XhoI",
    "SalI",
    "PstI",
    "KpnI",
    "SacI",
    "SpeI",
)


def dna(length: int, *, seed: int = SEED) -> str:
    """``length`` bases of reproducible pseudo-random unambiguous DNA."""

    rng = random.Random(seed)
    return "".join(rng.choice("ACGT") for _ in range(length))


def document(length: int, *, topology: str = "linear", seed: int = SEED) -> SequenceDocument:
    """A :class:`SequenceDocument` over :func:`dna` of ``length`` bases."""

    return SequenceDocument(
        name=f"performance_{length}",
        sequence=dna(length, seed=seed),
        molecule_type=MoleculeType.DNA,
        topology=topology,
    )


@contextmanager
def count_translate_calls() -> Iterator[list[int]]:
    """Count every call to ``Bio.Seq.Seq.translate`` in the process.

    The method is replaced on Biopython's own class rather than on the name a
    particular module imported. That choice is deliberate: patching
    ``some_module.Seq`` only sees calls made through that module, so a module
    that went back to translating codon by codon through a *different* import
    would be counted as making no calls at all, and the test guarding against
    exactly that would pass while the defect was present. Patching the class
    catches the call wherever it is made from.

    Yields a one-element list; after the block it holds the count. It is a
    list because the number is not known until the block ends. The original
    method is always put back, including when the body raises.

    Note for callers: :func:`cloneone.services.codon_translation.translate_codon`
    is memoised, so a warm cache makes calls here without reaching Biopython.
    Clear it with :func:`clear_codon_cache` first or the count measures how
    warm the cache was, not how much work the code does.
    """

    calls = [0]
    original = _RealSeq.translate

    def counting(self: Any, *args: Any, **kwargs: Any) -> Any:
        calls[0] += 1
        return original(self, *args, **kwargs)

    _RealSeq.translate = counting
    try:
        yield calls
    finally:
        _RealSeq.translate = original


def clear_codon_cache() -> None:
    """Empty the shared codon cache so a count starts from cold."""

    translate_codon.cache_clear()


def peak_bytes(work: Callable[[], Any]) -> int:
    """Peak traced Python allocation, in bytes, while ``work`` runs."""

    tracemalloc.start()
    try:
        work()
        return tracemalloc.get_traced_memory()[1]
    finally:
        tracemalloc.stop()


def best_seconds(work: Callable[[], Any], *, repeats: int = 3) -> float:
    """The fastest of ``repeats`` runs of ``work``.

    The fastest run is used rather than the mean because a slow run only ever
    means the machine was interrupted; it carries no information about the
    code. This is the usual reason timing comparisons are taken as a minimum.
    """

    best = float("inf")
    for _ in range(repeats):
        start = time.perf_counter()
        work()
        best = min(best, time.perf_counter() - start)
    return best
