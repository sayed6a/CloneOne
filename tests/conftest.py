from dataclasses import dataclass, field

import pytest


def pytest_configure():
    """The public deployment needs no authentication test bypass."""


# A vector shaped like pET-26b(+) around its pelB leader, which is where the
# reading frame of a cloned gene is decided. The expression cassette runs
# against the plasmid's own numbering, as every pET vector's does, and offers
# two sites on either side of the leader: NdeI holds the leader's own start
# codon, so cloning there removes it, and NcoI lies downstream of it in the
# same frame, so cloning there fuses the gene to the leader.
PELB_DNA = "ATGAAATACCTGCTGCCGACCGCTGCTGCTGGTCTGCTGCTCCTCGCTGCCCAGCCGGCGATGGCC"
PELB_PROTEIN = "MKYLLPTAAAGLLLLAAQPAMA"
# The vector's C-terminal tag, named the way pET-26b(+) itself names it: "6xHis",
# which is not the word "tag" and so has to be recognised on its own.
PET_C_TAG = "CACCACCACCACCACCAC"
# Backbone filler, free of the three recognition sites and of every
# Shine-Dalgarno core, so the only sites and the only ribosome binding site in
# this vector are the ones the cassette puts there.
PET_BACKBONE = (
    "GACTTCAGCCAATAGACCTGCATACCGGCTCATTCTTCATGTGCAACCTAGGGAGAATGTGTACAT"
    "ACGCTCTTACTGCGGTCGCGTCTAATAATATACATTTGCTTCGTTGACTAGCAACCCAGGGCTATA"
    "GCTATTCCCCCCGCGGCCCACCCAGTATTCCTAACGGAGCATAAATCCCACCCGAACTAAGTTTGT"
    "CGAACCTTGGTCCAAGATCGGGACTCGGTCTCCAGGTAAGACGGGCTCATTCATAAACGTTACTAA"
)
# The cassette as a ribosome reads it: T7 promoter and RBS, the NdeI site
# holding pelB's start codon, the leader, the NcoI site in the leader's frame,
# the MCS, XhoI, and the vector's C-terminal tag.
PET_READING = (
    "TTAATACGACTCACTATAGGGGAATTGTGAGCGGATAACAATTCCCCTCTAGAAATAATTTTGTTT"
    "AACTTTAAGAAGGAGATATA"
    + "CAT"
    + PELB_DNA
    + "GCC"
    + "ATGGCTGATATCGGATCC"
    + "CTCGAG"
    + PET_C_TAG
    + "TGATAACAAAGCCCGAAAGGAAGCTGAGTTGGCTGCTGCC"
)


@dataclass(frozen=True)
class PetLikeVector:
    """A pET-shaped vector, its annotations, and a gene to clone into it."""

    sequence: str
    features: list = field(default_factory=list)
    reading: str = PET_READING
    pelb_protein: str = PELB_PROTEIN
    gene: str = "ATG" + "GCTAAAGAAACC" * 8 + "TAA"
    gene_protein: str = "M" + "AKET" * 8

    def minus_span(self, reading_index: int, length: int) -> tuple[int, int]:
        """Where a span of the reading strand lies in the plasmid's numbering.

        The cassette is the vector's lower strand written 5' to 3', so it is
        the reverse complement of the plasmid's first ``len(reading)`` bases.
        """

        return len(self.reading) - (reading_index + length), len(self.reading) - reading_index


def build_pet_like_vector() -> PetLikeVector:
    from cloneone.legacy.sequence_utils import reverse_complement

    vector = PetLikeVector(sequence=reverse_complement(PET_READING) + PET_BACKBONE)
    rbs_at = PET_READING.index("AAGGAGATATA")
    pelb_at = PET_READING.index("CAT" + PELB_DNA) + 3
    rbs_start, rbs_end = vector.minus_span(rbs_at, 11)
    pelb_start, pelb_end = vector.minus_span(pelb_at, len(PELB_DNA))
    tag_start, tag_end = vector.minus_span(PET_READING.index(PET_C_TAG), len(PET_C_TAG))
    vector.features.extend(
        [
            {"type": "RBS", "label": "RBS", "strand": -1, "start": rbs_start, "end": rbs_end},
            {
                "type": "CDS",
                "label": "6xHis",
                "strand": -1,
                "start": tag_start,
                "end": tag_end,
            },
            {
                "type": "sig_peptide",
                "label": "pelB signal sequence",
                "strand": -1,
                "start": pelb_start,
                "end": pelb_end,
            },
        ]
    )
    return vector


@pytest.fixture
def pet_like():
    return build_pet_like_vector()
