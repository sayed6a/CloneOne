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


# -- ExPASy Compute pI/Mw, for the same four proteins -----------------------
#
# Theoretical pI had no outside check at all, for a stated reason: Biopython
# computes it, so Biopython's own pKa table cannot check it, and transcribing
# the Bjellqvist set from memory would invent the ground truth. The way out is
# neither -- it is to ask the implementation that defines the method.
#
# This supports `cross-checked`, not `externally-anchored`. VALIDATION_STATUS.md
# reserves the latter for values this project did not compute and rules out "a
# second implementation of the same formula", which is what ExPASy is.
#
# ExPASy's Compute pI/Mw is that implementation: the tool the Bjellqvist pKa
# set is published with, written by the group that produced it, and not
# Biopython. Each sequence below was submitted to
# https://web.expasy.org/compute_pi/ exactly as the vendored UniProtKB record
# deposits it -- precursor, signal peptide included -- and the answer is
# transcribed here as the tool printed it.
#
# Retrieved 1 January 2027. ExPASy prints pI to two decimals and mass to two,
# which is what PI_TOLERANCE and MONOISOTOPIC_TOLERANCE_DA below allow for.
#
#: accession -> ExPASy's theoretical pI.
EXPASY_PI = {
    "P00698": 9.36,
    "P69905": 8.72,
    "P02769": 5.82,
    "P00760": 8.40,
}

#: accession -> ExPASy's monoisotopic mass in daltons, from the same query
#: run with resolution=monoisotopic. Until now the monoisotopic mass was
#: checked only against CloneOne's own molecular formula, which catches a bad
#: formula but not a shared misreading of the ProtParam convention. This is a
#: second route to the same number from outside the repository; it is still not
#: the *published* mass the gap matrix asks for, because ExPASy computes it too.
EXPASY_MONOISOTOPIC_DA = {
    "P00698": 16228.02,
    "P69905": 15247.93,
    "P02769": 69248.44,
    "P00760": 25768.60,
}

#: How far CloneOne may sit from ExPASy's pI. Both implement Bjellqvist's pKa
#: set over the same sequence, so the only honest allowance is ExPASy's own
#: printing precision: a number shown as 9.36 stands for [9.355, 9.365).
#: Anything outside that is a disagreement about the calculation, not about
#: rounding. Measured at 0.005 or better on all four when this was written.
PI_TOLERANCE = 0.005

#: The same argument for the monoisotopic mass, whose two printed decimals
#: put the half-interval at 0.005 Da. CloneOne matched all four exactly at
#: that resolution; the tolerance exists so a future residue-table edit has
#: somewhere to fail.
MONOISOTOPIC_TOLERANCE_DA = 0.005


# -- ExPASy ProtParam, for the numbers Compute pI/Mw does not report --------
#
# The same move again, against the other tool on the same server. ProtParam
# reports the instability index, which had no outside comparison at all, and
# reprints the aliphatic index and GRAVY, which had only the internal ones.
#
# Submitted 1 January 2027 to https://web.expasy.org/protparam/, the same four
# sequences, each exactly as its UniProtKB record deposits it.
#
# The same limit applies as to the pI, and applies hardest here. Biopython and
# ProtParam both sum Guruprasad's DIWV matrix, so this catches a misapplied
# formula or a mistransposed matrix, not a wrong one. It supports
# `cross-checked`; it is not an anchor.
#
#: accession -> the pI ProtParam prints. Identical to EXPASY_PI by
#: construction: same server, same implementation, asked twice. Kept so the
#: suite can state that, and because it rules out a transcription slip on the
#: way into this file -- the one failure a single fetch is exposed to.
PROTPARAM_PI = {
    "P00698": 9.36,
    "P69905": 8.72,
    "P02769": 5.82,
    "P00760": 8.40,
}

#: accession -> ProtParam's instability index.
PROTPARAM_INSTABILITY_INDEX = {
    "P00698": 19.86,
    "P69905": 6.97,
    "P02769": 40.28,
    "P00760": 21.57,
}

#: accession -> the word ProtParam puts on it, from "This classifies the
#: protein as stable/unstable". Serum albumin is the useful case: at 40.28 it
#: sits a quarter of a unit above the threshold of 40, so the two
#: implementations have to agree on which side of the line a real protein
#: falls, not merely on a number. Until now that threshold was tested with
#: homopolymers chosen by measurement.
PROTPARAM_STABILITY_CLASS = {
    "P00698": "stable",
    "P69905": "stable",
    "P02769": "unstable",
    "P00760": "stable",
}

#: accession -> ProtParam's aliphatic index, printed to two decimals.
PROTPARAM_ALIPHATIC_INDEX = {
    "P00698": 81.70,
    "P69905": 90.77,
    "P02769": 77.46,
    "P00760": 82.03,
}

#: accession -> ProtParam's GRAVY, printed to three decimals.
PROTPARAM_GRAVY = {
    "P00698": -0.150,
    "P69905": 0.048,
    "P02769": -0.429,
    "P00760": 0.016,
}

#: Printing precision again: two decimals for the instability and aliphatic
#: indices, three for GRAVY. Measured at 0.005 or better, and 0.0003 or better
#: for GRAVY, when this was written.
INSTABILITY_TOLERANCE = 0.005
ALIPHATIC_TOLERANCE = 0.005
GRAVY_TOLERANCE = 0.0005


# -- A second pKa set, for the delta the first two cannot show ---------------
#
# Every ExPASy comparison above is the same pKa set twice. It cannot say how
# much of the reported pI is the method's choice of numbers rather than the
# protein, and that is the question a user reading "pI 9.3646" actually has.
#
# EMBOSS answers it. Its `iep` and `pepstats` read pKa values from `Epk.dat`,
# a set independent of Bjellqvist's, and the nine values below are transcribed
# from that file (EMBOSS 6.6.0, as packaged by Debian, read 1 January 2027).
# The file labels them "Original EMBOSS values"; the same distribution ships
# the Bjellqvist set separately as `Epkexpasy.dat`, which is how EMBOSS itself
# distinguishes the two.
#
# Nothing EMBOSS wrote is copied: no file is vendored and no code is adapted.
# What is here is nine numbers and, below, an implementation of the textbook
# Henderson-Hasselbalch bisection written for this test -- deliberately not a
# reproduction of `iep`, which has its own options and terminal handling. So
# the delta this measures is the one that matters here: *the pKa set's*
# contribution to the answer, holding the equation fixed.
#
#: EMBOSS `Epk.dat`: terminal and side-chain pKa values.
EMBOSS_PKA = {
    "amino": 7.5,
    "carboxyl": 3.6,
    "C": 8.5,
    "D": 3.9,
    "E": 4.1,
    "H": 6.5,
    "K": 10.8,
    "R": 12.5,
    "Y": 10.1,
}

#: Which way each titratable side chain goes. Y and C are grouped with the
#: acids, as both pKa sets treat them: they lose a proton above their pKa.
EMBOSS_ACIDIC = ("C", "D", "E", "Y")
EMBOSS_BASIC = ("H", "K", "R")


def emboss_net_charge(sequence: str, ph: float) -> float:
    """Net charge at one pH under the EMBOSS pKa set.

    One protonated amino terminus, one dissociated carboxyl terminus, and
    every titratable side chain at its Henderson-Hasselbalch occupancy. No
    CloneOne code is consulted, by design: this is the second opinion.
    """

    charge = 1.0 / (1.0 + 10 ** (ph - EMBOSS_PKA["amino"]))
    charge -= 1.0 / (1.0 + 10 ** (EMBOSS_PKA["carboxyl"] - ph))
    for residue in EMBOSS_BASIC:
        charge += sequence.count(residue) / (1.0 + 10 ** (ph - EMBOSS_PKA[residue]))
    for residue in EMBOSS_ACIDIC:
        charge -= sequence.count(residue) / (1.0 + 10 ** (EMBOSS_PKA[residue] - ph))
    return charge


def emboss_pi(sequence: str) -> float:
    """The pH at which `emboss_net_charge` is zero, by bisection.

    The charge curve falls monotonically, so the root is unique and bisection
    cannot land on the wrong one. 200 halvings of [0, 14] is far past double
    precision; the cost is microseconds and the alternative is a tolerance
    argument nobody would check.
    """

    low, high = 0.0, 14.0
    for _ in range(200):
        middle = (low + high) / 2
        if emboss_net_charge(sequence, middle) > 0:
            low = middle
        else:
            high = middle
    return (low + high) / 2


#: What the EMBOSS set gives for the panel, and the signed difference from the
#: Bjellqvist pI CloneOne reports. Recorded rather than merely computed,
#: because these four numbers are the answer to "how precise is the reported
#: pI, really" -- and the answer is not the 0.005 the ExPASy checks suggest.
#: Both signs appear, so neither set is uniformly higher.
EMBOSS_SET_PI = {
    "P00698": 9.2077,
    "P69905": 8.9349,
    "P02769": 6.0822,
    "P00760": 8.0571,
}

#: The envelope those deltas fall in, as a statement about the method rather
#: than about these four proteins: the choice of pKa set moves the reported pI
#: by a few tenths of a pH unit, in either direction. A test holds the
#: recorded deltas to what the two sets actually produce, so this number
#: cannot quietly go stale.
PI_METHOD_DELTA_LIMIT = 0.4


def expasy_pi(accession: str) -> float:
    """ExPASy's theoretical pI for one reference protein."""

    return EXPASY_PI[accession]


def expasy_monoisotopic_da(accession: str) -> float:
    """ExPASy's monoisotopic mass, in daltons, for one reference protein."""

    return EXPASY_MONOISOTOPIC_DA[accession]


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
