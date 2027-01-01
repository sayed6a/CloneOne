"""Bounded exact-block exploration for the existing transcript/genome view.

Given a genomic stretch and a transcript, this reports the runs of exact
sequence they share, on each strand, with the share of the transcript
those runs cover. Its consumer turns the runs into candidate exons, and
the gaps between them into candidate introns.

**It is not an aligner.** There is no gap penalty, no splice-site model
and no mismatch tolerance: a single substitution inside an exon splits
one block into two, and two blocks become two exons with an intron
invented between them. The method suits high-identity evidence -- a
transcript from the same organism and assembly -- and the refusals say
so. Anything less wants a splice-aware alignment imported as evidence.

The matching runs in a subprocess under an address-space and CPU limit,
because the cost of comparing two long sequences this way is not
something a caller can predict from their lengths.

**Reverse complement and case.** Both are the reason this module needed
covering. The minus strand used to be built with a four-base translation
table applied to the raw string, which left every IUPAC ambiguity code
uncomplemented -- R stayed R where it should become Y -- and reversed
lowercase without complementing it at all. A genome carrying ``RY``
inside an exon matched as two blocks with a two-base gap, so the
transcript model gained a fabricated splice junction; a soft-masked
genome, which is how most assemblies are distributed, matched nothing on
either strand. The strands are now built with the project's own reverse
complement, and both sequences are compared in one case, because whether
a base was repeat-masked says nothing about whether it matches.
"""

from __future__ import annotations

import json
import subprocess
import sys

from cloneone.core.contracts import EvidenceKind, EvidenceRecord
from cloneone.services.method_sources import MethodProvenance
from cloneone.services.sequence_model import reverse_complement

#: The worker receives both strands already built and compares each to the
#: transcript. It imports nothing from CloneOne on purpose: it runs under
#: resource limits, and the less it does before setting them the better.
WORKER = r"""
import json,sys
from difflib import SequenceMatcher
try:
 import resource
 resource.setrlimit(resource.RLIMIT_AS,(768*1024*1024,768*1024*1024))
 resource.setrlimit(resource.RLIMIT_CPU,(10,10))
except (ImportError,ValueError,OSError): pass
d=json.load(sys.stdin);t=d['transcript'];floor=d['minimum_block_nt']
out=[]
for strand,seq in d['strands']:
 matcher=SequenceMatcher(None,seq,t,autojunk=False)
 blocks=[(b.a,b.b,b.size) for b in matcher.get_matching_blocks() if b.size>=floor]
 out.append((sum(b[2] for b in blocks)/len(t),strand,blocks))
print(json.dumps(out))
"""

MINIMUM_BLOCK_FLOOR = 3
TIMEOUT_CEILING_S = 20


def exact_blocks(
    genome: str,
    transcript: str,
    minimum_block_nt: int = 12,
    timeout_s: int = 8,
) -> list:
    """Runs of exact sequence shared by the transcript and each strand.

    Returns one entry per strand -- ``(covered_share, strand, blocks)`` --
    where each block is ``(genomic_start, transcript_start, size)``. On the
    minus strand the genomic start is an offset into the reverse
    complement, which is the coordinate system the caller converts from.

    Both sequences are compared in upper case with whitespace removed, so
    a soft-masked genome and a wrapped FASTA body both match. The minus
    strand is the full IUPAC reverse complement, so an ambiguity code does
    not break a block in half.
    """

    if minimum_block_nt < MINIMUM_BLOCK_FLOOR:
        raise ValueError(
            f"Minimum exact block must be at least {MINIMUM_BLOCK_FLOOR} nt."
        )
    # Whitespace out: a sequence pasted from a FASTA file arrives wrapped,
    # and a newline left in the middle of it would simply fail to match.
    plus = "".join(str(genome or "").split()).upper()
    wanted = "".join(str(transcript or "").split()).upper()
    if not wanted:
        raise ValueError("Transcript matching needs a transcript sequence.")
    if not plus:
        raise ValueError("Transcript matching needs a genomic sequence.")
    payload = {
        "strands": [(1, plus), (-1, reverse_complement(plus))],
        "transcript": wanted,
        "minimum_block_nt": int(minimum_block_nt),
    }
    try:
        result = subprocess.run(
            [sys.executable, "-X", "utf8", "-c", WORKER],
            input=json.dumps(payload),
            text=True,
            encoding="utf-8",
            capture_output=True,
            timeout=min(TIMEOUT_CEILING_S, max(1, timeout_s)),
            check=False,
        )
    except subprocess.TimeoutExpired as exc:
        raise ValueError(
            "Transcript matching timed out. Narrow the genomic locus or "
            "import a splice-aware alignment."
        ) from exc
    if result.returncode:
        raise ValueError(
            "Transcript matching worker failed or exceeded its resource "
            "limit. Import splice-aware alignment/annotation evidence."
        )
    return json.loads(result.stdout)


# -- what this module can say about its own method --------------------------
PROVENANCE = MethodProvenance(
    evidence=(
        EvidenceRecord(
            kind=EvidenceKind.DIRECT_CALCULATION,
            statement=(
                "Runs of exact sequence shared by the transcript and the "
                "genomic stretch were found on both strands, and the share of "
                "the transcript they cover reported."
            ),
            method=(
                "Longest-matching-block decomposition of the two sequences, "
                "compared case-insensitively against both strands, keeping "
                "blocks at or above the stated minimum length"
            ),
            limitations=(
                "This is exact matching, not alignment: there is no gap "
                "penalty, no splice-site model and no mismatch tolerance. One "
                "substitution inside an exon splits a block in two, and the "
                "caller reads two blocks as two exons with an intron between "
                "them. A covered share below 1.0 may mean a real intron or "
                "merely a mismatch, and the two cannot be told apart here. "
                "Use it for high-identity evidence from the same assembly, and "
                "import a splice-aware alignment for anything else."
            ),
        ),
    ),
)
