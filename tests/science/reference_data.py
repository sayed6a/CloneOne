"""Reference molecules and published constants the science tests check against.

Every number in this package comes from outside CloneOne. The point of
these tests is not that the code agrees with itself -- the rest of the
suite already covers that -- but that it agrees with the literature and
with the sequence databases.

**The molecules.** Two GenBank records are vendored under ``data/``,
fetched once from NCBI and kept so the tests run offline:

* ``pBR322_J01749.1.gb`` -- pBR322, 4361 bp, circular. Bolivar *et al.*,
  *Gene* 2:95-113 (1977).
* ``pUC19_L09137.2.gb`` -- pUC19, 2686 bp, circular. Yanisch-Perron,
  Vieira & Messing, *Gene* 33:103-119 (1985).

The records carry the expected answers as well as the input. Each CDS
feature holds NCBI's own ``/translation``, so a protein check compares
CloneOne's output against a string a curator deposited, not against
another algorithm's opinion. Biopython only reads the flatfile here; it
computes nothing that is being tested.

**The coordinates.** Biopython's ``SimpleLocation`` is zero-based and
end-exclusive, which is CloneOne's convention too, so feature intervals
transfer across without arithmetic. Where a test needs 1-based GenBank
numbering it converts explicitly and says so.
"""

from __future__ import annotations

import functools
import json
from pathlib import Path

from Bio import SeqIO
from Bio.SeqRecord import SeqRecord

from cloneone.core.contracts import MoleculeType, SequenceDocument

DATA = Path(__file__).parent / "data"

PBR322 = "pBR322_J01749.1.gb"
PUC19 = "pUC19_L09137.2.gb"

#: Published lengths, independent of what the vendored files happen to hold.
#: A truncated or replaced fixture has to fail rather than redefine the
#: molecule.
PUBLISHED_LENGTH = {PBR322: 4361, PUC19: 2686}


# -- reference proteins ----------------------------------------------------

#: UniProtKB entries vendored under ``data/`` as the API returned them. Each
#: carries the sequence and UniProt's own ``molWeight``, so a mass check
#: compares CloneOne against a curated database value rather than against a
#: second implementation of the same formula.
#:
#: UniProt rounds ``molWeight`` to whole daltons, which is why the mass test
#: allows 1 Da rather than demanding equality. The entries are precursors, as
#: deposited: the signal peptide is part of the sequence and part of the mass,
#: so both sides describe the same molecule.
PROTEIN_ACCESSIONS = ("P00698", "P69905", "P02769", "P00760")

#: What each accession is, for a failure message that names the molecule.
PROTEIN_NAMES = {
    "P00698": "Lysozyme C, Gallus gallus",
    "P69905": "Haemoglobin subunit alpha, Homo sapiens",
    "P02769": "Serum albumin, Bos taurus",
    "P00760": "Cationic trypsin, Bos taurus",
}


@functools.cache
def uniprot(accession: str) -> dict:
    """The vendored UniProtKB record, parsed."""

    path = DATA / f"uniprot_{accession}.json"
    return json.loads(path.read_text(encoding="utf-8"))


def protein_sequence(accession: str) -> str:
    """The deposited amino-acid sequence."""

    return uniprot(accession)["sequence"]["value"]


def protein_mass_da(accession: str) -> int:
    """UniProt's own average mass, in daltons, rounded as they publish it."""

    return uniprot(accession)["sequence"]["molWeight"]


def protein_length(accession: str) -> int:
    """UniProt's own residue count."""

    return uniprot(accession)["sequence"]["length"]


@functools.cache
def record(name: str) -> SeqRecord:
    """The vendored GenBank record, parsed."""

    return SeqIO.read(DATA / name, "genbank")


def document(name: str) -> SequenceDocument:
    """The reference molecule as CloneOne would hold it."""

    parsed = record(name)
    return SequenceDocument(
        name=parsed.name,
        sequence=str(parsed.seq),
        molecule_type=MoleculeType.DNA,
        topology=str(parsed.annotations.get("topology", "circular")),
        description=parsed.description,
    )


def coding_features(name: str) -> dict[str, dict]:
    """Every CDS that NCBI deposited a translation for, keyed by gene.

    Returns the interval in CloneOne's own terms -- zero-based, end
    exclusive, on the plus strand -- together with the curator's protein.
    """

    found: dict[str, dict] = {}
    for feature in record(name).features:
        if feature.type != "CDS":
            continue
        protein = feature.qualifiers.get("translation", [None])[0]
        if protein is None:
            continue
        label = feature.qualifiers.get("gene", feature.qualifiers.get("product", ["?"]))[0]
        found[label] = {
            "start_0b": int(feature.location.start),
            "end_0b": int(feature.location.end),
            "strand": int(feature.location.strand or 1),
            "protein": protein,
            "codon_start": int(feature.qualifiers.get("codon_start", [1])[0]),
            "table": int(feature.qualifiers.get("transl_table", [11])[0]),
        }
    return found


# -- nearest-neighbour thermodynamics ---------------------------------------
#
# SantaLucia & Hicks, "The thermodynamics of DNA structural motifs",
# *Annu Rev Biophys Biomol Struct* 33:415-440 (2004), Table 1: the unified
# DNA nearest-neighbour set, transcribed from the paper.
#
#   stack -> (delta-H kcal/mol, delta-S cal/(mol K))
#
# A stack is written 5'-XY-3' over 3'-WZ-5'. Only ten of the sixteen are
# independent; the rest follow by reading the duplex from its other end.
SANTALUCIA_2004_STACKS = {
    "AA/TT": (-7.6, -21.3),
    "AT/TA": (-7.2, -20.4),
    "TA/AT": (-7.2, -21.3),
    "CA/GT": (-8.5, -22.7),
    "GT/CA": (-8.4, -22.4),
    "CT/GA": (-7.8, -21.0),
    "GA/CT": (-8.2, -22.2),
    "CG/GC": (-10.6, -27.2),
    "GC/CG": (-9.8, -24.4),
    "GG/CC": (-8.0, -19.9),
}

#: Table 1 again: what it costs to start a helix, per end, by the identity
#: of the terminal pair. Plus the entropy a self-complementary duplex pays
#: for its own symmetry.
SANTALUCIA_2004_INITIATION = {"gc": (0.1, -2.8), "at": (2.3, 4.1)}
SANTALUCIA_2004_SYMMETRY_ENTROPY = -1.4

#: Oligos spanning the cases that break a nearest-neighbour implementation:
#: self-complementary and not, all-AT and all-GC, a homopolymer with no GC
#: end at all, and a palindromic restriction site.
TM_PANEL = (
    "GCGTACGTACGTACGC",
    "ATATATATATATATAT",
    "GGGGCCCCGGGGCCCC",
    "ACGTTGCATTACGGCAATCG",
    "TTTTTTTTTTTTTTTTTTTT",
    "CGCGAATTCGCG",
    "AGTCTGGACCTGGCCTTTGCA",
)

#: Conditions the panel is evaluated at: 50 mM Na+, 250 nM total strand.
TM_SODIUM_MM = 50.0
TM_STRAND_NM = 250.0

#: How far CloneOne may sit from Biopython's implementation of the same
#: paper. The two differ only in how they spell the helix-initiation term:
#: CloneOne uses the paper's per-end values, Biopython the equivalent
#: decomposed ``init`` + ``init_A/T`` form. Those agree to the precision
#: Table 1 is printed at, and the 0.1 cal/(mol K) of rounding left over
#: moves Tm by about a tenth of a degree. Anything larger is a real
#: disagreement, not a transcription artefact.
TM_TOLERANCE_C = 0.15


# -- restriction maps -------------------------------------------------------
#
# Recognition-site starts in the 1-based numbering the published maps use.
# These are map landmarks, not CloneOne output: pBR322's own coordinate
# system is defined to start inside its single EcoRI site, which is why
# that site runs off the end of the molecule and back round to base 1.
#
#   pBR322: Bolivar et al., Gene 2:95-113 (1977); Sutcliffe, Cold Spring
#           Harb Symp Quant Biol 43:77-90 (1979).
#   pUC19:  Yanisch-Perron, Vieira & Messing, Gene 33:103-119 (1985).
PBR322_UNIQUE_SITES_1B = {
    "EcoRI": 4359,
    "HindIII": 29,
    "BamHI": 375,
    "SalI": 651,
    "NdeI": 2295,
    "PstI": 3607,
}

#: Enzymes with no site anywhere in pBR322. The absence of SmaI, XbaI and
#: KpnI is why pUC-series vectors were built with them in the polylinker.
PBR322_NON_CUTTERS = (
    "BglII",
    "KpnI",
    "NcoI",
    "NotI",
    "SacI",
    "SmaI",
    "SpeI",
    "XbaI",
    "XhoI",
)

#: pBR322 numbering begins within the EcoRI site, so the recognition
#: sequence crosses the origin: 4359-4364 on a 4361 bp circle.
PBR322_ORIGIN_CROSSING_ENZYME = "EcoRI"

#: The pUC19 polylinker, in the order a cloner reads it off the map,
#: 5' to 3' along the plus strand. Getting this order right means the
#: coordinates are not merely present but correctly ranked.
PUC19_POLYLINKER_ORDER = (
    "EcoRI",
    "SacI",
    "KpnI",
    "SmaI",
    "BamHI",
    "XbaI",
    "SalI",
    "PstI",
    "HindIII",
)

PUC19_UNIQUE_SITES_1B = {
    "EcoRI": 396,
    "SacI": 402,
    "KpnI": 408,
    "SmaI": 412,
    "BamHI": 417,
    "XbaI": 423,
    "SalI": 429,
    "PstI": 435,
    "HindIII": 447,
}


# -- the genetic code -------------------------------------------------------
#
# The NCBI translation tables in the form NCBI itself publishes them at
# https://www.ncbi.nlm.nih.gov/Taxonomy/Utils/wprintgc.cgi : one amino
# acid per codon, the codons running in the fixed order below, with '*'
# for a stop. Transcribed from that page.
#
# CloneOne reads its tables out of Biopython rather than carrying its own
# copy, which is the right choice -- but it means a Biopython upgrade can
# change the genetic code underneath the application without a line of
# CloneOne changing. These literals are the independent check on that.
CODON_BASE_1 = "TTTTTTTTTTTTTTTTCCCCCCCCCCCCCCCCAAAAAAAAAAAAAAAAGGGGGGGGGGGGGGGG"
CODON_BASE_2 = "TTTTCCCCAAAAGGGGTTTTCCCCAAAAGGGGTTTTCCCCAAAAGGGGTTTTCCCCAAAAGGGG"
CODON_BASE_3 = "TCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAG"

#: The 64 codons in the order the strings above are read.
CODON_ORDER = tuple(
    first + second + third
    for first, second, third in zip(CODON_BASE_1, CODON_BASE_2, CODON_BASE_3, strict=True)
)

NCBI_TABLES = {
    # 1: the standard code.
    1: "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
    # 2: vertebrate mitochondrial. AGA and AGG stop instead of coding
    # arginine, ATA codes methionine, and TGA codes tryptophan.
    2: "FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIMMTTTTNNKKSS**VVVVAAAADDEEGGGG",
    # 11: bacterial, archaeal and plant plastid. The codon assignments are
    # the standard ones; what differs is the wider set of start codons,
    # which is why a bacterial CDS may begin GTG or TTG.
    11: "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
}

#: Differences that must exist between the standard code and vertebrate
#: mitochondrial: codon -> (table 1, table 2). A test that only compared
#: whole tables could pass with both tables wrong in the same way.
TABLE_2_DEPARTURES = {
    "AGA": ("R", "*"),
    "AGG": ("R", "*"),
    "ATA": ("I", "M"),
    "TGA": ("*", "W"),
}

#: Bacterial CDSs legitimately start at codons other than ATG, and NCBI
#: renders the first residue of such a CDS as methionine regardless.
#: pBR322's ROP is the worked example in these tests.
TABLE_11_ALTERNATIVE_STARTS = ("ATG", "GTG", "TTG", "CTG", "ATT", "ATC", "ATA")
