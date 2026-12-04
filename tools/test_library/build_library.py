"""Build the CloneOne test library: a real CloneOne for Mac library on disk.

Every file is written with Biopython so the app's own parsers read it. The
library is laid out as CloneOne lays out its own: Sequence Library / project /
folder / file, plus the Annotation Library side the app creates itself.
"""

from __future__ import annotations

import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import parts as P
import proteins as PR
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqFeature import CompoundLocation, FeatureLocation, SeqFeature
from Bio.SeqRecord import SeqRecord

DEFAULT_ROOT = HERE.parents[2] / "CloneOne_Test_Library"
ROOT = Path(sys.argv[1]).expanduser() if len(sys.argv) > 1 else DEFAULT_ROOT
SEQ = ROOT / "Sequence Library"

MANIFEST: list[dict] = []


# ----------------------------------------------------------------- writers --
def _record(name, sequence, *, molecule="DNA", topology="linear", description="", features=()):
    record = SeqRecord(Seq(sequence), id=name[:16], name=name[:16].replace(" ", "_"),
                       description=description or name)
    record.annotations["molecule_type"] = molecule
    record.annotations["topology"] = topology
    record.annotations["data_file_division"] = "SYN"
    record.annotations["accession"] = name[:16].replace(" ", "_")
    for feature in features:
        record.features.append(feature)
    return record


def feat(kind, start, end, strand=1, label="", **qualifiers):
    """A feature over 0-based [start, end)."""
    quals = {"label": [label]} if label else {}
    if label:
        quals["note"] = [label]
    for key, value in qualifiers.items():
        quals[key] = [value] if isinstance(value, str) else list(value)
    return SeqFeature(FeatureLocation(start, end, strand=strand), type=kind, qualifiers=quals)


def joined_cds(blocks, strand=1, label="CDS", **qualifiers):
    """A spliced CDS over a list of 0-based (start, end) exon blocks."""
    location = CompoundLocation([FeatureLocation(s, e, strand=strand) for s, e in blocks])
    quals = {"label": [label], "note": [label]}
    for key, value in qualifiers.items():
        quals[key] = [value] if isinstance(value, str) else list(value)
    return SeqFeature(location, type="CDS", qualifiers=quals)


def write(project, folder, file_name, record, *, fmt="genbank", note=""):
    target = SEQ / project / folder / file_name
    target.parent.mkdir(parents=True, exist_ok=True)
    SeqIO.write(record, target, fmt)
    MANIFEST.append({
        "project": project, "folder": folder, "file": file_name,
        "name": record.id, "length": len(record.seq),
        "molecule": record.annotations.get("molecule_type", ""),
        "topology": record.annotations.get("topology", ""),
        "features": len(record.features), "note": note,
        "path": str(target.relative_to(ROOT)),
    })
    return target


def write_fasta(project, folder, file_name, entries, *, molecule="DNA", note=""):
    """entries: list of (name, description, sequence)."""
    records = []
    for name, description, sequence in entries:
        record = SeqRecord(Seq(sequence), id=name, description=description)
        record.annotations["molecule_type"] = molecule
        records.append(record)
    target = SEQ / project / folder / file_name
    target.parent.mkdir(parents=True, exist_ok=True)
    SeqIO.write(records, target, "fasta")
    MANIFEST.append({
        "project": project, "folder": folder, "file": file_name,
        "name": records[0].id, "length": len(records[0].seq),
        "molecule": molecule, "topology": "linear",
        "features": 0, "note": f"{note} ({len(records)} record(s))".strip(),
        "path": str(target.relative_to(ROOT)),
    })
    return target


# ------------------------------------------------------- vector assembly --
class Builder:
    """Lay elements end to end and keep a feature for each one."""

    def __init__(self):
        self.parts: list[tuple[str, str, str, int]] = []  # kind, label, sequence, strand

    def add(self, kind, label, sequence, strand=1):
        self.parts.append((kind, label, sequence.upper(), strand))
        return self

    def pad(self, length, *, label="vector backbone", seed=11, gc=0.5):
        return self.add("misc_feature", label, P.filler(length, gc=gc, seed=seed))

    def gap(self, length, *, seed=3):
        """Unannotated spacer."""
        self.parts.append(("", "", P.filler(length, seed=seed), 1))
        return self

    def build(self):
        sequence = ""
        features = []
        for kind, label, part, strand in self.parts:
            start = len(sequence)
            sequence += part
            if kind:
                features.append(feat(kind, start, start + len(part), strand, label))
        return sequence, features


# =========================================================== 1. E. coli ======
PRO = "01 Prokaryotic expression (E. coli)"


def pet28a_egfp():
    """pET-28a(+)-style T7 vector carrying N-His6-EGFP: the full expression construct."""
    insert = P.HIS6 + P.THROMBIN_SITE + PR_EGFP_NO_START()
    b = Builder()
    b.add("rep_origin", "f1 ori", P.F1_ORI)
    b.gap(60, seed=21)
    b.add("CDS", "KanR", P.KANR_CDS)
    b.gap(80, seed=22)
    b.add("rep_origin", "pBR322 ori (pUC-type)", P.PUC_ORI)
    b.gap(120, seed=23)
    b.add("CDS", "lacI", P.orf(360, seed=24))
    b.gap(90, seed=25)
    b.add("promoter", "T7 promoter", P.T7_PROMOTER)
    b.add("protein_bind", "lac operator", P.LAC_OPERATOR)
    b.add("RBS", "RBS", P.PET_RBS)
    b.add("CDS", "6xHis-thrombin-EGFP", "ATG" + insert + "TAA")
    b.add("misc_feature", "MCS", P.PET28_MCS)
    b.add("terminator", "T7 terminator", P.T7_TERMINATOR)
    b.gap(150, seed=26)
    sequence, features = b.build()
    return _record("pET28a_EGFP", sequence, topology="circular", features=features,
                   description="pET-28a(+)-style T7 expression construct with N-terminal "
                               "His6-thrombin-EGFP, KanR, lacI, pUC ori, f1 ori")


def PR_EGFP_NO_START():
    return P.EGFP_CDS[3:-3]


def minimal_backbone():
    """A bare backbone: one origin, one bacterial marker, nothing else.

    Design and Generate Plasmid/Vector behaves differently on a backbone that
    already carries a promoter, a terminator or extra CDSs, so the library holds
    a minimal one to separate the tool's behaviour from the backbone's content.
    """
    b = Builder()
    b.add("rep_origin", "pUC ori", P.PUC_ORI)
    b.gap(80, seed=501)
    b.add("CDS", "AmpR", P.AMPR_CDS)
    b.gap(120, seed=502)
    sequence, features = b.build()
    return _record("minimal_backbone", sequence, topology="circular", features=features,
                   description="Minimal cloning backbone: one replication origin and one "
                               "bacterial selection marker only")


def ins_cdna():
    """The spliced product of INS_genomic: the transcript evidence for that locus."""
    cds = "ATG" + P.back_translate(PR.PREPROINSULIN, "Human", seed=81)[3:]
    utr5 = P.filler(180, seed=111, gc=0.55)
    utr3 = P.filler(240, seed=115, gc=0.45) + "AATAAA" + P.filler(30, seed=116)
    sequence = utr5 + cds + utr3
    features = [
        feat("5'UTR", 0, len(utr5), 1, "5' UTR"),
        feat("CDS", len(utr5), len(utr5) + len(cds), 1, "INS preproinsulin"),
        feat("3'UTR", len(utr5) + len(cds), len(sequence), 1, "3' UTR"),
    ]
    return _record("INS_cDNA", sequence, features=features,
                   description="Spliced INS cDNA matching INS_genomic: 5' UTR, joined CDS and "
                               "3' UTR with the introns removed")


def pet28a_empty():
    b = Builder()
    b.add("rep_origin", "f1 ori", P.F1_ORI)
    b.gap(60, seed=31)
    b.add("CDS", "KanR", P.KANR_CDS)
    b.gap(80, seed=32)
    b.add("rep_origin", "pBR322 ori (pUC-type)", P.PUC_ORI)
    b.gap(120, seed=33)
    b.add("CDS", "lacI", P.orf(360, seed=34))
    b.gap(90, seed=35)
    b.add("promoter", "T7 promoter", P.T7_PROMOTER)
    b.add("protein_bind", "lac operator", P.LAC_OPERATOR)
    b.add("RBS", "RBS", P.PET_RBS)
    b.add("misc_feature", "6xHis tag and thrombin site", "ATGGGCAGCAGC" + P.HIS6 + P.THROMBIN_SITE)
    b.add("misc_feature", "MCS", P.PET28_MCS)
    b.add("terminator", "T7 terminator", P.T7_TERMINATOR)
    b.gap(150, seed=36)
    sequence, features = b.build()
    return _record("pET28a_empty", sequence, topology="circular", features=features,
                   description="Empty pET-28a(+)-style T7 backbone: His6/thrombin, MCS, KanR")


def pgex4t1():
    gst = P.back_translate(
        "MSPILGYWKIKGLVQPTRLLLEYLEEKYEEHLYERDEGDKWRNKKFELGLEFPNLPYYIDGDVKLTQSMAIIRYIADKHNMLGGCPKER"
        "AEISMLEGAVLDIRYGVSRIAYSKDFETLKVDFLSKLPEMLKMFEDRLCHKTYLNGDHVTHPDFMLYDALDVVLYMDPMCLDAFPKLVC"
        "FKKRIEAIPQIDKYLKSSKYIAWPLQGWQATFGGGDHPPK", "E. coli", seed=41)
    b = Builder()
    b.add("rep_origin", "pBR322 ori (pUC-type)", P.PUC_ORI)
    b.gap(70, seed=42)
    b.add("CDS", "AmpR", P.AMPR_CDS)
    b.gap(100, seed=43)
    b.add("CDS", "lacI", P.orf(360, seed=44))
    b.gap(60, seed=45)
    b.add("promoter", "tac promoter", P.TAC_PROMOTER)
    b.add("protein_bind", "lac operator", P.LAC_OPERATOR)
    b.add("RBS", "RBS", "AGGAAACAGACC")
    b.add("misc_feature", "GST tag", "ATG" + gst[3:-3])
    b.add("misc_feature", "thrombin site", P.THROMBIN_SITE)
    b.add("misc_feature", "MCS", "GGATCCCCGGAATTCCCGGGTCGACTCGAGCGGCCGCATCGTGACTGACTGA")
    b.gap(200, seed=46)
    sequence, features = b.build()
    return _record("pGEX_4T_1", sequence, topology="circular", features=features,
                   description="pGEX-4T-1-style tac/GST fusion vector, AmpR, thrombin site, MCS")


def puc19():
    b = Builder()
    b.add("rep_origin", "pUC ori", P.PUC_ORI)
    b.gap(80, seed=51)
    b.add("CDS", "AmpR", P.AMPR_CDS)
    b.gap(60, seed=52)
    b.add("promoter", "lac promoter", "TTTACACTTTATGCTTCCGGCTCGTATGTTG")
    b.add("protein_bind", "lac operator", P.LAC_OPERATOR)
    b.add("CDS", "lacZ-alpha", "ATGACCATGATTACGCCAAGCTTGCATGCCTGCAGGTCGACTCTAGAGGATCCCCGGGTACCGAGCTCGAATTCACTGGCCGTCGTTTTACAACGTCGTGACTGGGAAAACCCTGGCGTTACCCAACTTAATCGCCTTGCAGCACATCCCCCTTTCGCCAGCTGGCGTAATAGCGAAGAGGCCCGCACCGATCGCCCTTCCCAACAGTTGCGCAGCCTGAATGGCGAATGGCGCTTTGCCTGA")
    b.add("misc_feature", "MCS", P.PUC19_MCS)
    b.gap(120, seed=53)
    sequence, features = b.build()
    return _record("pUC19", sequence, topology="circular", features=features,
                   description="pUC19-style high-copy cloning vector: lac promoter, lacZ-alpha, "
                               "10-enzyme MCS, AmpR, pUC ori")


def pbad():
    b = Builder()
    b.add("rep_origin", "pBR322 ori (pUC-type)", P.PUC_ORI)
    b.gap(70, seed=61)
    b.add("CDS", "AmpR", P.AMPR_CDS)
    b.gap(90, seed=62)
    b.add("CDS", "araC", P.orf(292, seed=63))
    b.add("promoter", "araBAD promoter", P.ARA_BAD_PROMOTER)
    b.add("RBS", "RBS", "AGGAGGAATTAACC")
    b.add("misc_feature", "MCS", "ATGGGTCATCATCATCATCATCACGGTATGGCTAGCCATATGGGATCCGAATTCGAGCTCGGTACCCCGGGTCGACCTGCAGGCATGCAAGCTTTAA")
    b.add("terminator", "rrnB T1 terminator", "CAAATAAAACGAAAGGCTCAGTCGAAAGACTGGGCCTTTCGTTTTATCTGTTGTTTGTCGGTGAACGCTCTC")
    b.gap(150, seed=64)
    sequence, features = b.build()
    return _record("pBAD_HisA", sequence, topology="circular", features=features,
                   description="pBAD/His-style arabinose-inducible vector: araC, araBAD promoter, "
                               "His6, MCS, AmpR")


# ============================================= 2. Mammalian expression =======
MAM = "02 Mammalian expression (HEK293, CHO)"


def pcdna31():
    b = Builder()
    b.add("promoter", "CMV promoter", P.CMV_PROMOTER)
    b.add("misc_feature", "T7 promoter", P.T7_PROMOTER)
    b.add("misc_feature", "MCS", "GGTACCGAGCTCGGATCCACTAGTCCAGTGTGGTGGAATTCTGCAGATATCCAGCACAGTGGCGGCCGCTCGAGTCTAGAGGGCCCTTCGAA")
    b.add("polyA_signal", "BGH poly(A) signal", P.BGH_POLYA)
    b.gap(100, seed=71)
    b.add("rep_origin", "f1 ori", P.F1_ORI)
    b.add("rep_origin", "SV40 ori", P.SV40_ORI)
    b.add("promoter", "SV40 early promoter", "ATTTGTTTATTGCAGCTTATAATGGTTACAAATAAAGCAATAGCATCACAAATTTCACAAAT")
    b.add("CDS", "NeoR/KanR", P.KANR_CDS)
    b.add("polyA_signal", "SV40 poly(A) signal", P.SV40_POLYA)
    b.gap(120, seed=72)
    b.add("rep_origin", "pUC ori", P.PUC_ORI)
    b.gap(80, seed=73)
    b.add("CDS", "AmpR", P.AMPR_CDS)
    b.gap(100, seed=74)
    sequence, features = b.build()
    return _record("pcDNA3_1", sequence, topology="circular", features=features,
                   description="pcDNA3.1(+)-style mammalian expression vector: CMV promoter, MCS, "
                               "BGH poly(A), NeoR, SV40 ori, AmpR, pUC ori")


def pcdna31_insulin():
    cds = "ATG" + P.back_translate(PR.PREPROINSULIN, "Human", seed=81)[3:]
    b = Builder()
    b.add("promoter", "CMV promoter", P.CMV_PROMOTER)
    b.add("misc_feature", "Kozak sequence", P.KOZAK[:6])
    b.add("CDS", "INS preproinsulin", cds)
    b.add("polyA_signal", "BGH poly(A) signal", P.BGH_POLYA)
    b.gap(100, seed=82)
    b.add("rep_origin", "SV40 ori", P.SV40_ORI)
    b.add("CDS", "NeoR/KanR", P.KANR_CDS)
    b.add("polyA_signal", "SV40 poly(A) signal", P.SV40_POLYA)
    b.gap(120, seed=83)
    b.add("rep_origin", "pUC ori", P.PUC_ORI)
    b.add("CDS", "AmpR", P.AMPR_CDS)
    b.gap(90, seed=84)
    sequence, features = b.build()
    return _record("pcDNA3_1_INS", sequence, topology="circular", features=features,
                   description="Finished mammalian construct: CMV-Kozak-human preproinsulin-BGH "
                               "poly(A), NeoR selection")


def plvx_puro():
    b = Builder()
    b.add("LTR", "5' LTR (truncated)", P.filler(234, seed=91, gc=0.52))
    b.add("misc_feature", "psi packaging signal", P.filler(120, seed=92))
    b.add("misc_feature", "RRE", P.filler(234, seed=93))
    b.add("misc_feature", "cPPT/CTS", P.filler(118, seed=94))
    b.add("promoter", "EF-1alpha core promoter", P.EF1A_CORE)
    b.add("misc_feature", "MCS", "GAATTCGCGGCCGCTCTAGAGGATCCACCGGTCGCCACCGTCGACCTCGAG")
    b.add("promoter", "PGK promoter", P.filler(503, seed=95, gc=0.56))
    b.add("CDS", "PuroR", P.back_translate(
        "MTEYKPTVRLATRDDVPRAVRTLAAAFADYPATRHTVDPDRHIERVTELQELFLTRVGLDIGKVWVADDGAAVAVWTTPESVEAGAVFA"
        "EIGPRMAELSGSRLAAQQQMEGLLAPHRPKEPAWFLATVGVSPDHQGKGLGSAVVLPGVEAAERAGVPAFLETSAPRNLPFYERLGFTV"
        "TADVEVPEGPRTWCMTRKPGA", "Human", seed=96))
    b.add("misc_feature", "WPRE", P.filler(592, seed=97))
    b.add("LTR", "3' LTR (Delta-U3)", P.filler(234, seed=98, gc=0.52))
    b.gap(100, seed=99)
    b.add("rep_origin", "pUC ori", P.PUC_ORI)
    b.add("CDS", "AmpR", P.AMPR_CDS)
    b.gap(80, seed=100)
    sequence, features = b.build()
    return _record("pLVX_EF1a_Puro", sequence, topology="circular", features=features,
                   description="Lentiviral transfer vector for stable mammalian lines: LTRs, psi, "
                               "RRE, cPPT, EF-1alpha promoter, MCS, PGK-PuroR, WPRE")


def ins_genomic():
    """Human INS-style genomic locus: 3 exons, 2 GT-AG introns, annotated."""
    cds = "ATG" + P.back_translate(PR.PREPROINSULIN, "Human", seed=81)[3:]
    utr5 = P.filler(180, seed=111, gc=0.55)
    promoter = P.filler(420, seed=112, gc=0.52)
    exon1_cds, exon2_cds, exon3_cds = cds[:60], cds[60:240], cds[240:]
    intron1 = "GT" + P.filler(175, seed=113, gc=0.42) + "AG"
    intron2 = "GT" + P.filler(782, seed=114, gc=0.40) + "AG"
    utr3 = P.filler(240, seed=115, gc=0.45) + "AATAAA" + P.filler(30, seed=116)

    pieces = [promoter, utr5, exon1_cds, intron1, exon2_cds, intron2, exon3_cds, utr3]
    sequence = "".join(pieces)
    offsets, cursor = [], 0
    for piece in pieces:
        offsets.append(cursor)
        cursor += len(piece)
    (o_prom, o_utr5, o_e1, o_i1, o_e2, o_i2, o_e3, o_utr3) = offsets

    e1 = (o_utr5, o_e1 + len(exon1_cds))
    e2 = (o_e2, o_e2 + len(exon2_cds))
    e3 = (o_e3, o_utr3 + len(utr3))
    features = [
        feat("promoter", o_prom, o_prom + len(promoter), 1, "INS promoter"),
        feat("gene", o_utr5, len(sequence), 1, "INS"),
        feat("mRNA", o_utr5, len(sequence), 1, "INS transcript"),
        feat("5'UTR", o_utr5, o_e1, 1, "5' UTR"),
        feat("exon", *e1, 1, "exon 1"),
        feat("intron", o_i1, o_i1 + len(intron1), 1, "intron 1"),
        feat("exon", *e2, 1, "exon 2"),
        feat("intron", o_i2, o_i2 + len(intron2), 1, "intron 2"),
        feat("exon", *e3, 1, "exon 3"),
        feat("3'UTR", o_utr3, len(sequence), 1, "3' UTR"),
        joined_cds([(o_e1, o_e1 + len(exon1_cds)), e2, (o_e3, o_e3 + len(exon3_cds))],
                   label="INS preproinsulin", gene="INS", product="insulin preproprotein"),
        feat("polyA_signal", len(sequence) - 36, len(sequence) - 30, 1, "poly(A) signal"),
    ]
    return _record("INS_genomic", sequence, features=features,
                   description="Human INS-style genomic locus: promoter, 5' UTR, three exons, two "
                               "GT-AG introns, spliced CDS, 3' UTR with poly(A) signal")


def ins_genomic_unannotated():
    record = ins_genomic()
    plain = _record("INS_genomic_raw", str(record.seq),
                    description="The same INS-style locus with every annotation removed: for the "
                                "bounded raw-sequence splice hypothesis path")
    return plain


def actb_mouse():
    protein = PR.SOD1  # a cytosolic protein stands in for the mouse test CDS
    cds = "ATG" + P.back_translate(protein, "Human", seed=121)[3:]
    features = [feat("CDS", 0, len(cds), 1, "Sod1 (mouse codon build)", gene="Sod1")]
    return _record("Mm_Sod1_CDS", cds, features=features,
                   description="Mouse-codon-built Sod1 coding sequence, ATG to stop, no introns")


def gapdh_pair():
    protein = PR.SOD1
    human = "ATG" + P.back_translate(protein, "Human", seed=131)[3:]
    mouse = "ATG" + P.back_translate(protein, "Human", seed=132, second_rate=0.55)[3:]
    return human, mouse


# ===================================================== 3. Insect (Sf9) =======
INSECT = "03 Insect expression (Sf9, Sf21, High Five)"


def pfastbac1():
    b = Builder()
    b.add("misc_recomb", "Tn7R", P.TN7R)
    b.add("promoter", "polyhedrin promoter (PH)", P.POLYHEDRIN_PROMOTER)
    b.add("misc_feature", "MCS", "GGATCCGGTACCCTCGAGGTCGACGGTATCGATAAGCTTGATATCGAATTCCTGCAGCCCGGGGGATCCACTAGTTCTAGAGCGGCCGC")
    b.add("polyA_signal", "SV40 poly(A) signal", P.SV40_POLYA)
    b.add("CDS", "GentR", P.back_translate(
        "MLRSSNDVTQQGSRPKTKLGGSSMGVKQLGCNRFSLDHPSFHSLADQLAQCFPSAQEVHWTGADQLYLSSPLSRFCVLGDFDVRDLHHLA"
        "RAHGLPLLVWQSSHHSSLALQAVTQALGSAQVQLLASGTAAEHLSGSHWQ", "E. coli", seed=141))
    b.add("misc_recomb", "Tn7L", P.TN7L)
    b.gap(120, seed=142)
    b.add("rep_origin", "pUC ori", P.PUC_ORI)
    b.add("CDS", "AmpR", P.AMPR_CDS)
    b.gap(90, seed=143)
    sequence, features = b.build()
    return _record("pFastBac1", sequence, topology="circular", features=features,
                   description="pFastBac1-style baculovirus transfer vector: Tn7R/Tn7L, polyhedrin "
                               "promoter, MCS, SV40 poly(A), GentR, AmpR")


def sf9_insert():
    cds = "ATG" + P.back_translate(PR.LYSOZYME, "S. frugiperda", seed=151)[3:]
    features = [
        feat("CDS", 0, len(cds), 1, "LYZ (Sf9 codon build)"),
        feat("sig_peptide", 0, 54, 1, "secretion signal peptide"),
    ]
    return _record("Sf9_LYZ_CDS", cds, features=features,
                   description="Spodoptera-frugiperda-codon-built secreted lysozyme CDS with its "
                               "signal peptide annotated")


# ========================================================= 4. Yeast ==========
YEAST = "04 Yeast expression (S. cerevisiae, K. phaffii)"


def pyes2():
    b = Builder()
    b.add("promoter", "GAL1 promoter", P.GAL1_PROMOTER)
    b.add("misc_feature", "MCS", "GGGCCCGGATCCACTAGTAACGGCCGCCAGTGTGCTGGAATTCGCCCTTGAGCTCGGTACCAAGCTTGGCGCGCCTCTAGA")
    b.add("terminator", "CYC1 terminator", P.CYC1_TERMINATOR)
    b.gap(100, seed=161)
    b.add("CDS", "URA3", P.back_translate(
        "MSKATYKERAATHPSPVAAKLFNIMHEKQTNLCASLDVRTTKELLELVEALGPKICLLKTHVDILTDFSMEGTVKPLKALSAKYNFLLFE"
        "DRKFADIGNTVKLQYSAGVYRIAEWADITNAHGVVGPGIVSGLKQAAEEVTKEPRGLLMLAELSCKGSLATGEYTKGTVDIAKSDKDFVI"
        "GFIAQRDMGGRDEGYDWLIMTPGVGLDDKGDALGQQYRTVDDVVSTGSDIIIVGRGLFAKGRDAKVEGERYRKAGWEAYLRRCGQQN",
        "S. cerevisiae", seed=162))
    b.gap(80, seed=163)
    b.add("rep_origin", "2 micron ori", P.filler(1191, seed=164, gc=0.36))
    b.gap(60, seed=165)
    b.add("rep_origin", "pUC ori", P.PUC_ORI)
    b.add("CDS", "AmpR", P.AMPR_CDS)
    b.gap(80, seed=166)
    sequence, features = b.build()
    return _record("pYES2", sequence, topology="circular", features=features,
                   description="pYES2-style episomal S. cerevisiae vector: GAL1 promoter, MCS, "
                               "CYC1 terminator, URA3, 2-micron ori, AmpR")


def ppiczalpha():
    b = Builder()
    b.add("promoter", "AOX1 promoter", P.AOX1_PROMOTER)
    b.add("sig_peptide", "alpha-factor secretion signal", P.ALPHA_FACTOR_SIGNAL)
    b.add("misc_feature", "MCS", "GAATTCCCTAGGGCGGCCGCGAATTCACGTGGCCCAGCCGGCCGTCTCGGATCGGTACCTCTAGA")
    b.add("misc_feature", "c-Myc tag", P.MYC_TAG)
    b.add("misc_feature", "6xHis tag", P.HIS6)
    b.add("terminator", "AOX1 transcription terminator", P.filler(254, seed=171, gc=0.38))
    b.gap(60, seed=172)
    b.add("promoter", "TEF1 promoter", P.filler(411, seed=173, gc=0.42))
    b.add("CDS", "BleoR (Zeocin)", P.back_translate(
        "MAKLTSAVPVLTARDVAGAVEFWTDRLGFSRDFVEDDFAGVVRDDVTLFISAVQDQVVPDNTLAWVWVRGLDELYAEWSEVVSTNFRDA"
        "SGPAMTEIGEQPWGREFALRDPAGNCVHFVAEEQD", "K. phaffii", seed=174))
    b.add("terminator", "CYC1 terminator", P.CYC1_TERMINATOR)
    b.gap(100, seed=175)
    b.add("rep_origin", "pUC ori", P.PUC_ORI)
    b.gap(80, seed=176)
    sequence, features = b.build()
    return _record("pPICZalpha", sequence, topology="circular", features=features,
                   description="pPICZ-alpha-style integrating K. phaffii (Pichia) vector: AOX1 "
                               "promoter, alpha-factor signal, MCS, c-Myc/His6, Zeocin BleoR")


def yeast_secreted_cds():
    cds = "ATG" + P.back_translate(PR.YEAST_SECRETED_PROBE, "K. phaffii", seed=181)[3:]
    features = [
        feat("CDS", 0, len(cds), 1, "secreted glycoprotein probe"),
        feat("sig_peptide", 0, 57, 1, "signal peptide"),
    ]
    return _record("Kp_secreted_CDS", cds, features=features,
                   description="K.-phaffii-codon-built secreted glycoprotein probe CDS, many N-X-S/T "
                               "sequons, for the secretion and glycosylation screens")


def adh1_cds():
    cds = "ATG" + P.back_translate(PR.SOD1, "S. cerevisiae", seed=191)[3:]
    features = [feat("CDS", 0, len(cds), 1, "SOD1 (S. cerevisiae codon build)")]
    return _record("Sc_SOD1_CDS", cds, features=features,
                   description="S.-cerevisiae-codon-built cytosolic SOD1 CDS, ATG to stop")


# ========================================================== 5. Plant =========
PLANT = "05 Plant expression (A. thaliana)"


def pcambia():
    b = Builder()
    b.add("misc_recomb", "T-DNA right border", "TGACAGGATATATTGGCGGGTAAAC")
    b.add("promoter", "CaMV 35S promoter", P.CAMV_35S_PROMOTER)
    b.add("misc_feature", "MCS", "AAGCTTGCATGCCTGCAGGTCGACTCTAGAGGATCCCCCGGGCTGCAGGAATTCGATATCAAGCTTATCGAT")
    b.add("terminator", "NOS terminator", P.NOS_TERMINATOR)
    b.gap(80, seed=201)
    b.add("promoter", "CaMV 35S promoter (selection)", P.CAMV_35S_PROMOTER[:400])
    b.add("CDS", "HygR (hpt)", P.back_translate(
        "MKKPELTATSVEKFLIEKFDSVSDLMQLSEGEESRAFSFDVGGRGYVLRVNSCADGFYKDRYVYRHFASAALPIPEVLDIGEFSESLTYC"
        "ISRRAQGVTLQDLPETELPAVLQPVAEAMDAIAAADLSQTSGFGPFGPQGIGQYTTWRDFICAIADPHVYHWQTVMDDTVSASVAQALDE"
        "LMLWAEDCPEVRHLVHADFGSNNVLTDNGRITAVIDWSEAMFGDSQYEVANIFFWRPWLACMEQQTRYFERRHPELAGSPRLRAYMLRIG"
        "LDQLYQSLVDGNFDDAAWAQGRCDAIVRSGAGTVGRTQIARRSAAVWTDGCVEVLADSGNRRPSTRPRAKE", "A. thaliana", seed=202))
    b.add("terminator", "CaMV poly(A) signal", P.filler(206, seed=203, gc=0.36))
    b.add("misc_recomb", "T-DNA left border", "TGGCAGGATATATTGTGGTGTAAAC")
    b.gap(120, seed=204)
    b.add("rep_origin", "pVS1 oriV", P.filler(390, seed=205, gc=0.58))
    b.add("CDS", "KanR", P.KANR_CDS)
    b.gap(100, seed=206)
    sequence, features = b.build()
    return _record("pCAMBIA1300", sequence, topology="circular", features=features,
                   description="pCAMBIA-style Agrobacterium binary vector: T-DNA borders, CaMV 35S "
                               "promoter, MCS, NOS terminator, HygR, pVS1 oriV, KanR")


def at_genomic():
    """An A. thaliana-style gene: 2 exons, 1 intron, annotated, AT-rich intron."""
    cds = "ATG" + P.back_translate(PR.SOD1, "A. thaliana", seed=211)[3:]
    promoter = P.filler(500, seed=212, gc=0.33)
    utr5 = P.filler(96, seed=213, gc=0.35)
    exon1, exon2 = cds[:225], cds[225:]
    intron = "GT" + P.filler(96, seed=214, gc=0.28) + "AG"
    utr3 = P.filler(210, seed=215, gc=0.32)
    pieces = [promoter, utr5, exon1, intron, exon2, utr3]
    sequence = "".join(pieces)
    o, cursor = [], 0
    for piece in pieces:
        o.append(cursor)
        cursor += len(piece)
    features = [
        feat("promoter", o[0], o[0] + len(promoter), 1, "AtSOD1 promoter"),
        feat("gene", o[1], len(sequence), 1, "AtSOD1"),
        feat("5'UTR", o[1], o[2], 1, "5' UTR"),
        feat("exon", o[2], o[2] + len(exon1), 1, "exon 1"),
        feat("intron", o[3], o[3] + len(intron), 1, "intron 1"),
        feat("exon", o[4], o[4] + len(exon2), 1, "exon 2"),
        feat("3'UTR", o[5], len(sequence), 1, "3' UTR"),
        joined_cds([(o[2], o[2] + len(exon1)), (o[4], o[4] + len(exon2))], label="AtSOD1"),
    ]
    return _record("At_SOD1_genomic", sequence, features=features,
                   description="A.-thaliana-style gene: AT-rich promoter, 5' UTR, two exons, one "
                               "GT-AG intron, spliced CDS, 3' UTR")


def minus_strand_gene():
    """An annotated gene on the minus strand, to test strand-aware reporting."""
    cds = "ATG" + P.back_translate(PR.LYSOZYME, "A. thaliana", seed=221)[3:]
    reverse_cds = str(Seq(cds).reverse_complement())
    left = P.filler(300, seed=222, gc=0.34)
    right = P.filler(260, seed=223, gc=0.36)
    sequence = left + reverse_cds + right
    features = [
        feat("gene", len(left), len(left) + len(reverse_cds), -1, "AtLYZ (minus strand)"),
        feat("CDS", len(left), len(left) + len(reverse_cds), -1, "AtLYZ"),
        feat("promoter", len(left) + len(reverse_cds), len(sequence), -1, "promoter (minus strand)"),
    ]
    return _record("At_minus_strand_gene", sequence, features=features,
                   description="Annotated single-exon gene on the minus strand with its promoter "
                               "downstream in plus-strand coordinates")


# =========================================================== 6. RNA ==========
RNA = "06 RNA work"


def mrna_transcript():
    cds = "ATG" + P.back_translate(PR.IL2, "Human", seed=231)[3:]
    utr5 = "GGGAGACCCAAGCUGGCUAGCGUUUAAACUUAAGCUUGGUACCGAGCUCGGAUCC"
    utr3 = ("GCUGGAGCCUCGGUGGCCAUGCUUCUUGCCCCUUGGGCCUCCCCCCAGCCCCUCCUCCCCUUCCUGCACCCGUACCC"
            "CCGUGGUCUUUGAAUAAAGUCUGAGUGGGCGGC")
    sequence = utr5 + cds.replace("T", "U") + utr3
    start = len(utr5)
    poly_a = sequence.find("AAUAAA", start + len(cds))
    features = [
        feat("5'UTR", 0, start, 1, "5' UTR"),
        feat("CDS", start, start + len(cds), 1, "IL2 preprotein"),
        feat("3'UTR", start + len(cds), len(sequence), 1, "3' UTR"),
        feat("polyA_signal", poly_a, poly_a + 6, 1, "poly(A) signal"),
    ]
    return _record("IL2_mRNA", sequence, molecule="RNA", features=features,
                   description="Capped IL-2 mRNA-style transcript already in 5'-to-3' RNA form: "
                               "5' UTR, CDS, 3' UTR with poly(A) signal")


def pre_mirna():
    sequence = ("UGUCGGGUAGCUUAUCAGACUGAUGUUGACUGUUGAAUCUCAUGGCAACACCAGUCGAUGGGCUGUCUGACA")
    features = [
        feat("precursor_RNA", 0, len(sequence), 1, "pre-miR-21-style hairpin"),
        feat("ncRNA", 7, 29, 1, "mature guide strand (5p)"),
        feat("ncRNA", 46, 67, 1, "passenger strand (3p)"),
    ]
    return _record("pre_miR21", sequence, molecule="RNA", features=features,
                   description="miR-21-style pre-miRNA stem-loop with the 5p and 3p arms annotated")


def sgrna():
    spacer = "GAGUCCGAGCAGAAGAAGAA"
    sequence = spacer + P.SGRNA_SCAFFOLD.replace("T", "U")
    features = [
        feat("ncRNA", 0, 20, 1, "20-nt spacer (EMX1 target)"),
        feat("ncRNA", 20, len(sequence), 1, "SpCas9 sgRNA scaffold"),
    ]
    return _record("EMX1_sgRNA", sequence, molecule="RNA", features=features,
                   description="Single guide RNA for SpCas9: 20-nt EMX1 spacer plus the standard "
                               "tracrRNA scaffold")


def shrna_cassette():
    sense = "GCUGACCCUGAAGUUCAUCUG"
    loop = "UUCAAGAGA"
    anti = str(Seq(sense.replace("U", "T")).reverse_complement()).replace("T", "U")
    sequence = P.U6_PROMOTER.replace("T", "U") + sense + loop + anti + "UUUUUG"
    offset = len(P.U6_PROMOTER)
    features = [
        feat("promoter", 0, offset, 1, "U6 promoter"),
        feat("ncRNA", offset, offset + 21, 1, "shRNA sense arm"),
        feat("misc_feature", offset + 21, offset + 30, 1, "loop"),
        feat("ncRNA", offset + 30, offset + 51, 1, "shRNA antisense arm"),
        feat("terminator", len(sequence) - 6, len(sequence), 1, "Pol III terminator"),
    ]
    return _record("EGFP_shRNA", sequence, molecule="RNA", features=features,
                   description="U6-driven shRNA hairpin against EGFP: sense arm, loop, antisense "
                               "arm, Pol III terminator")


def trna():
    sequence = "GGGCGUGUGGCGUAGUCGGUAGCGCGCUCCCUUAGCAUGGGAGAGGUCUCCGGUUCGAUUCCGGACUCGUCCACCA"
    features = [
        feat("tRNA", 0, len(sequence), 1, "tRNA-Ala"),
        feat("misc_feature", 33, 36, 1, "anticodon"),
    ]
    return _record("tRNA_Ala", sequence, molecule="RNA", features=features,
                   description="tRNA-Ala-style cloverleaf with the anticodon annotated")


def rrna_5s():
    sequence = ("UGCCUGGCGGCCGUAGCGCGGUGGUCCCACCUGACCCCAUGCCGAACUCAGAAGUGAAACGCCGUAGCGCCGAUGGUAG"
                "UGUGGGGUCUCCCCAUGCGAGAGUAGGGAACUGCCAGGCAU")
    features = [feat("rRNA", 0, len(sequence), 1, "5S ribosomal RNA")]
    return _record("rRNA_5S", sequence, molecule="RNA", features=features,
                   description="5S rRNA-style structural RNA, no coding frame")


def lncrna():
    sequence = ("GGCUGGGAGGAUCCAAGUCGCGCUGGGUAUGAGCGCUGGCAGCCUUGGGAACUGUGGGCGGAUCGGGCAUCUCUUGCAG"
                "UGACCCAGAGCUGGAAGCUCUGGAGGCUUGGGCAGAUCUGGAGCUGGGCAACUGGGAGACUCUGGAGGAUCUGGGAACU"
                "GGGAGCUCUGGAGACUGGGAGCUGGAAGACUCUGGAGCUGGGAACUCUGGAGGCUGGGAACUCUGGAGGAUCUGGGAAC"
                "UGUGGGCGGAUCGGGCAUCUCUUGCAGUGACCCAGAGCUGGAAGCUCUGGAGGCUUGGGCAGAUCUGGAGCUGGGCAAC")
    features = [feat("ncRNA", 0, len(sequence), 1, "lncRNA fragment")]
    return _record("lncRNA_fragment", sequence, molecule="RNA", features=features,
                   description="Long non-coding RNA fragment with no substantial open reading frame")


def sirna_fasta():
    return [
        ("siEGFP_guide", "siRNA guide (antisense) strand, 21 nt", "UCAGAUGAACUUCAGGGUCAG"),
        ("siEGFP_passenger", "siRNA passenger (sense) strand, 21 nt", "GACCCUGAAGUUCAUCUGAUU"),
        ("siNEG_guide", "non-targeting control guide strand", "UUCUCCGAACGUGUCACGUUU"),
    ]


def rna_as_dna_minus():
    """A genomic minus-strand DNA record whose transcript is the functional RNA."""
    rna = pre_mirna()
    dna = str(Seq(str(rna.seq).replace("U", "T")).reverse_complement())
    sequence = P.filler(140, seed=241, gc=0.45) + dna + P.filler(120, seed=242, gc=0.45)
    features = [feat("precursor_RNA", 140, 140 + len(dna), -1,
                     "pre-miRNA, encoded on the minus strand")]
    return _record("pre_miR21_genomic_minus", sequence, features=features,
                   description="Genomic DNA whose minus strand encodes the pre-miR-21-style "
                               "hairpin: tests plus/minus-strand resolution before RNA design")


# ================================================ 7. CRISPR and editing =====
CRISPR = "07 CRISPR and genome engineering"


def pspcas9():
    b = Builder()
    b.add("promoter", "U6 promoter", P.U6_PROMOTER)
    b.add("misc_feature", "BbsI cloning site (filler)", "GGTCTTCGAGAAGACCT")
    b.add("ncRNA", "sgRNA scaffold", P.SGRNA_SCAFFOLD)
    b.add("terminator", "Pol III terminator", "TTTTTTT")
    b.gap(80, seed=251)
    b.add("promoter", "CBh promoter", P.filler(281, seed=252, gc=0.55))
    b.add("CDS", "SpCas9 (truncated stand-in)", P.orf(399, seed=253))
    b.add("misc_feature", "NLS", "CCAAAGAAGAAGCGGAAGGTC")
    b.add("misc_feature", "P2A", P.P2A)
    b.add("CDS", "EGFP", P.EGFP_CDS)
    b.add("polyA_signal", "bGH poly(A) signal", P.BGH_POLYA)
    b.gap(90, seed=254)
    b.add("rep_origin", "pUC ori", P.PUC_ORI)
    b.add("CDS", "AmpR", P.AMPR_CDS)
    b.gap(80, seed=255)
    sequence, features = b.build()
    return _record("pSpCas9_2A_GFP", sequence, topology="circular", features=features,
                   description="SpCas9 editing vector stand-in: U6-sgRNA cassette, CBh-Cas9-NLS-"
                               "P2A-EGFP, bGH poly(A), AmpR. The Cas9 CDS is shortened filler.")


def emx1_target():
    sequence = P.EMX1_LOCUS
    features = [feat("misc_feature", 0, len(sequence), 1, "EMX1-style target region")]
    return _record("EMX1_target", sequence, features=features,
                   description="GC-rich human target locus for guide discovery: SpCas9 NGG, SaCas9 "
                               "NNGRRT and Cas12a TTTV sites all occur")


def ecoli_chromosome_target():
    """A chromosomal target for Lambda Red with flanks and a donor cassette."""
    up = P.filler(500, seed=261, gc=0.51)
    gene = "ATG" + P.back_translate(PR.SOD1, "E. coli", seed=262)[3:]
    down = P.filler(500, seed=263, gc=0.51)
    sequence = up + gene + down
    features = [
        feat("gene", len(up), len(up) + len(gene), 1, "sodA (target)"),
        feat("CDS", len(up), len(up) + len(gene), 1, "sodA"),
    ]
    return _record("Ec_sodA_locus", sequence, features=features,
                   description="E. coli chromosomal locus with 500 bp flanks either side of the "
                               "target gene, for Lambda Red recombineering design")


def donor_cassette():
    b = Builder()
    b.add("misc_recomb", "FRT", P.FRT)
    b.add("promoter", "cat promoter", P.filler(120, seed=271, gc=0.45))
    b.add("CDS", "CmR (cat)", P.back_translate(
        "MEKKITGYTTVDISQWHRKEHFEAFQSVAQCTYNQTVQLDITAFLKTVKKNKHKFYPAFIHILARLMNAHPEFRMAMKDGELVIWDSVH"
        "PCYTVFHEQTETFSSLWSEYHDDFRQFLHIYSQDVACYGENLAYFPKGFIENMFFVSANPWVSFTSFDLNVANMDNFFAPVFTMGKYYT"
        "QGDKVLMPLAIQVHHAVCDGFHVGRMLNELQQYCDEWQGGA", "E. coli", seed=272))
    b.add("misc_recomb", "FRT", P.FRT)
    sequence, features = b.build()
    return _record("FRT_CmR_donor", sequence, features=features,
                   description="FRT-flanked chloramphenicol cassette: the donor for a Lambda Red "
                               "replacement, removable afterwards by FLP")


# ====================================================== 8. Verification ======
VERIFY = "08 Verification and sequencing"


def finished_construct():
    return pet28a_egfp()


def sanger_reads():
    construct = str(pet28a_egfp().seq)
    # Reads that walk across the insert, with the kind of end quality trimming
    # a real Sanger read shows: a few ambiguities near the start.
    forward = construct[2800:3650]
    forward = "NNNNNN" + forward[6:40].replace("A", "N", 1) + forward[40:]
    reverse = str(Seq(construct[3500:4350]).reverse_complement())
    return [
        ("T7_promoter_primer_read", "Sanger read from the T7 promoter primer", forward),
        ("T7_terminator_primer_read", "Sanger read from the T7 terminator primer, reverse", reverse),
    ], construct


def tiled_insert_reads():
    """Reads that tile the whole insert plus its junctions, each base read twice.

    Sequenced Construct Validation judges a clone on insert and junction
    coverage, so the library needs one clone that really is fully covered as
    well as the partly covered and mismatched ones.
    """
    construct = str(pet28a_egfp().seq)
    # The insert's own coordinates in the construct, read off its annotation.
    insert = next(
        feature
        for feature in pet28a_egfp().features
        if "EGFP" in str(feature.qualifiers.get("label", [""])[0])
    )
    # Coverage counts a base only where at least two reads agree on it, so the
    # tiling starts and ends far enough out that both junctions are read twice.
    start = int(insert.location.start) - 320
    end = int(insert.location.end) + 320
    reads = []
    position, index = start, 1
    while position < end:
        window = construct[position : min(position + 400, end + 40)]
        # 15 bases are trimmed from the front and 20 from the back by default.
        padded = "N" * 15 + window + "N" * 20
        forward = index % 2 == 1
        reads.append((
            f"clone12_read{index}",
            f"Tiled Sanger read {index} over the insert, "
            + ("forward" if forward else "reverse"),
            padded if forward else str(Seq(padded).reverse_complement()),
        ))
        position += 150
        index += 1
    return reads


def mismatched_read():
    """A read carrying one real point substitution, so validation must flag it."""
    construct = str(pet28a_egfp().seq)
    region = list(construct[2900:3500])
    region[300] = "A" if region[300] != "A" else "G"
    return [("clone_7_read", "Clone 7 read with a single substitution", "".join(region))]


# ============================================== 9. Proteins and primers ======
PROTEIN = "09 Proteins"
OLIGOS = "10 Primers and oligos"


def genpept(name, protein, description, features):
    record = SeqRecord(Seq(protein), id=name[:16], name=name[:16], description=description)
    record.annotations["molecule_type"] = "protein"
    record.annotations["topology"] = "linear"
    record.annotations["data_file_division"] = "SYN"
    record.annotations["accession"] = name[:16]
    for item in features:
        record.features.append(item)
    return record


def primers_fasta():
    return [
        ("EGFP_F_NdeI", "Cloning primer, forward, NdeI tail", "CCCCATATGGTGAGCAAGGGCGAGGAG"),
        ("EGFP_R_XhoI", "Cloning primer, reverse, XhoI tail", "CCCCTCGAGTTACTTGTACAGCTCGTCCATGCC"),
        ("T7_promoter", "Universal sequencing primer", "TAATACGACTCACTATAGGG"),
        ("T7_terminator", "Universal sequencing primer, reverse", "GCTAGTTATTGCTCAGCGG"),
        ("qPCR_EGFP_F", "qPCR primer, forward", "ACGTAAACGGCCACAAGTTC"),
        ("qPCR_EGFP_R", "qPCR primer, reverse", "AAGTCGTGCTGCTTCATGTG"),
    ]


def background_fasta():
    """A background genome fragment for local primer and guide specificity screens."""
    return [
        ("background_contig_1", "Host background contig for specificity screening",
         P.filler(12000, seed=301, gc=0.51)),
        ("background_contig_2", "Second background contig, carries a near-match to the insert",
         P.filler(4000, seed=302, gc=0.49) + P.EGFP_CDS[:120] + P.filler(4000, seed=303, gc=0.49)),
    ]


# ============================================== 11. Edge cases ===============
EDGE = "11 Edge cases"


def edge_cases():
    cases = []
    cases.append(("ambiguous_iupac.gb", _record(
        "ambiguous_IUPAC", "ATGNNNGCWKCYRGATSCVHDBMATGAAAGGGTTTCCCTAA",
        description="Short DNA carrying every IUPAC ambiguity code")))
    cases.append(("no_start_codon.gb", _record(
        "no_start_codon", P.filler(300, seed=311),
        description="300 bp with no ATG on either strand: ORF and translate must find nothing")))
    cases.append(("internal_stops.gb", _record(
        "internal_stops", "ATG" + "TAA" * 5 + "ATGAAAGGG" + "TGA" + "ATGCCC" + "TAG",
        description="Frames crowded with stop codons")))
    cases.append(("very_short.gb", _record(
        "very_short", "ATGTAA", description="Six bases: the shortest complete ORF")))
    cases.append(("lowercase_mixed.gb", _record(
        "lowercase_mixed", "atgGTGagcAAGggcGAGgagCTGttcACCggg" + P.EGFP_CDS[33:],
        description="EGFP CDS with mixed-case bases")))
    cases.append(("circular_junction_orf.gb", _record(
        "circular_junction", P.EGFP_CDS[60:] + P.filler(120, seed=312) + P.EGFP_CDS[:60],
        topology="circular",
        description="Circular record whose CDS runs across the origin: tests wrap-around handling")))
    cases.append(("rna_with_t.gb", _record(
        "rna_declared_with_T", "AUGAAAGGGUUUCCCUAAAUGAAAGGGUUUCCCUAA".replace("U", "T"),
        molecule="RNA",
        description="A record declared RNA whose bases are written with T, not U")))
    return cases


# ========================================================== self-check =======
def self_check() -> list[str]:
    """Every annotated CDS must be a real CDS: in frame, ATG to stop.

    A test library is only useful if a tool's complaint about it is the tool's
    fault and not the library's, so this runs before the library is declared
    built and reports anything that is not well formed.
    """
    from Bio.Data.CodonTable import TranslationError

    problems = []
    for item in MANIFEST:
        path = ROOT / item["path"]
        try:
            records = list(SeqIO.parse(path, "genbank" if path.suffix != ".fasta" else "fasta"))
        except Exception as exc:  # noqa: BLE001
            problems.append(f"{item['file']}: unreadable ({exc})")
            continue
        for record in records:
            if record.annotations.get("molecule_type", "").lower() == "protein":
                continue
            for feature in record.features:
                if feature.type != "CDS":
                    continue
                label = (feature.qualifiers.get("label") or ["CDS"])[0]
                try:
                    piece = feature.extract(record.seq)
                except Exception as exc:  # noqa: BLE001
                    problems.append(f"{item['file']}:{label}: cannot extract ({exc})")
                    continue
                text = str(piece).upper().replace("U", "T")
                if len(text) % 3:
                    problems.append(
                        f"{item['file']}:{label}: {len(text)} nt is not divisible by three"
                    )
                    continue
                if not text.startswith("ATG"):
                    problems.append(f"{item['file']}:{label}: starts with {text[:3]}, not ATG")
                if text[-3:] not in {"TAA", "TAG", "TGA"}:
                    problems.append(f"{item['file']}:{label}: ends with {text[-3:]}, not a stop")
                    continue
                try:
                    protein = str(Seq(text).translate(table=1))
                except TranslationError as exc:
                    problems.append(f"{item['file']}:{label}: will not translate ({exc})")
                    continue
                if "*" in protein[:-1]:
                    problems.append(
                        f"{item['file']}:{label}: internal stop at residue "
                        f"{protein.index('*') + 1} of {len(protein) - 1}"
                    )
    return problems


# ================================================================ main =======
def main():
    for library in ("Sequence Library", "Annotation Library"):
        (ROOT / library).mkdir(parents=True, exist_ok=True)
    (ROOT / "Trash").mkdir(exist_ok=True)

    # 1 - E. coli
    write(PRO, "Vectors", "pET28a_empty.gb", pet28a_empty(), note="empty T7 backbone")
    write(PRO, "Vectors", "minimal_backbone.gb", minimal_backbone(),
          note="ori + marker only, nothing else")
    write(PRO, "Vectors", "pGEX_4T_1.gb", pgex4t1(), note="GST fusion vector")
    write(PRO, "Vectors", "pUC19.gb", puc19(), note="cloning vector, 10-enzyme MCS")
    write(PRO, "Vectors", "pBAD_HisA.gb", pbad(), note="arabinose-inducible")
    write(PRO, "Constructs", "pET28a_EGFP.gb", pet28a_egfp(), note="finished T7 construct")
    write_fasta(PRO, "Inserts", "EGFP_CDS.fasta",
                [("EGFP", "Enhanced GFP coding sequence, ATG to stop", P.EGFP_CDS)],
                note="reference EGFP CDS")
    write(PRO, "Inserts", "KanR_CDS.gb", _record(
        "KanR_CDS", P.KANR_CDS, features=[feat("CDS", 0, len(P.KANR_CDS), 1, "aph(3')-Ia")],
        description="Kanamycin resistance coding sequence, E. coli"), note="prokaryotic CDS")
    write(PRO, "Inserts", "Ec_SOD1_CDS.gb", _record(
        "Ec_sodA_CDS", "ATG" + P.back_translate(PR.SOD1, "E. coli", seed=401)[3:],
        features=[feat("CDS", 0, len(PR.SOD1) * 3 + 3, 1, "sodA (E. coli codon build)")],
        description="E.-coli-codon-built superoxide dismutase CDS"), note="host-optimized CDS")
    write(PRO, "Inserts", "RBD_codon_optimized.gb", _record(
        "SARS2_RBD_Ec", "ATG" + P.back_translate(
            "NITNLCPFGEVFNATRFASVYAWNRKRISNCVADYSVLYNSASFSTFKCYGVSPTKLNDLCFTNVYADSFVIRGDEVRQIAPGQTGKIA"
            "DYNYKLPDDFTGCVIAWNSNNLDSKVGGNYNYLYRLFRKSNLKPFERDISTEIYQAGSTPCNGVEGFNCYFPLQSYGFQPTNGVGYQPY"
            "RVVVLSFELLHAPATVCGPKKST", "E. coli", seed=402)[3:],
        features=[feat("CDS", 0, 678, 1, "SARS-CoV-2 spike RBD, E. coli codon build")],
        description="Viral receptor-binding domain, codon-built for E. coli expression"),
        note="viral gene, heterologous host")

    # 2 - Mammalian
    write(MAM, "Vectors", "pcDNA3_1.gb", pcdna31(), note="transient mammalian vector")
    write(MAM, "Vectors", "pLVX_EF1a_Puro.gb", plvx_puro(), note="lentiviral, stable lines")
    write(MAM, "Constructs", "pcDNA3_1_INS.gb", pcdna31_insulin(), note="finished CMV construct")
    write(MAM, "Genomic", "INS_genomic.gb", ins_genomic(), note="3 exons, 2 introns, annotated")
    write(MAM, "Genomic", "INS_genomic_raw.gb", ins_genomic_unannotated(),
          note="same locus, no annotation")
    write(MAM, "Genomic", "INS_cDNA.gb", ins_cdna(),
          note="the spliced transcript for INS_genomic")
    write(MAM, "Inserts", "Mm_Sod1_CDS.gb", actb_mouse(), note="mouse CDS")
    human, mouse = gapdh_pair()
    write_fasta(MAM, "Inserts", "SOD1_orthologues.fasta", [
        ("Hs_SOD1", "Human-codon-built SOD1 CDS", human),
        ("Mm_SOD1", "Mouse-codon-built SOD1 CDS, same protein", mouse),
    ], note="two orthologous CDSs for alignment")
    write_fasta(MAM, "Inserts", "IL2_CDS.fasta", [
        ("IL2", "Human interleukin-2 precursor CDS with signal peptide",
         "ATG" + P.back_translate(PR.IL2, "Human", seed=403)[3:])],
        note="secreted cytokine CDS")

    # 3 - Insect
    write(INSECT, "Vectors", "pFastBac1.gb", pfastbac1(), note="baculovirus transfer vector")
    write(INSECT, "Inserts", "Sf9_LYZ_CDS.gb", sf9_insert(), note="Sf9 codon build, signal peptide")

    # 4 - Yeast
    write(YEAST, "Vectors", "pYES2.gb", pyes2(), note="episomal S. cerevisiae")
    write(YEAST, "Vectors", "pPICZalpha.gb", ppiczalpha(), note="integrating K. phaffii")
    write(YEAST, "Inserts", "Kp_secreted_CDS.gb", yeast_secreted_cds(), note="secreted glycoprotein")
    write(YEAST, "Inserts", "Sc_SOD1_CDS.gb", adh1_cds(), note="S. cerevisiae codon build")

    # 5 - Plant
    write(PLANT, "Vectors", "pCAMBIA1300.gb", pcambia(), note="Agrobacterium binary vector")
    write(PLANT, "Genomic", "At_SOD1_genomic.gb", at_genomic(), note="2 exons, 1 AT-rich intron")
    write(PLANT, "Genomic", "At_minus_strand_gene.gb", minus_strand_gene(), note="minus-strand gene")

    # 6 - RNA
    write(RNA, "Transcripts", "IL2_mRNA.gb", mrna_transcript(), note="mRNA, 5'UTR-CDS-3'UTR")
    write(RNA, "Non-coding", "pre_miR21.gb", pre_mirna(), note="pre-miRNA hairpin")
    write(RNA, "Non-coding", "EMX1_sgRNA.gb", sgrna(), note="sgRNA, spacer + scaffold")
    write(RNA, "Non-coding", "EGFP_shRNA.gb", shrna_cassette(), note="U6 shRNA cassette")
    write(RNA, "Non-coding", "tRNA_Ala.gb", trna(), note="tRNA")
    write(RNA, "Non-coding", "rRNA_5S.gb", rrna_5s(), note="5S rRNA")
    write(RNA, "Non-coding", "lncRNA_fragment.gb", lncrna(), note="lncRNA, no ORF")
    write_fasta(RNA, "Non-coding", "siRNA_duplexes.fasta", sirna_fasta(), molecule="RNA",
                note="siRNA strands")
    write(RNA, "Genomic source", "pre_miR21_genomic_minus.gb", rna_as_dna_minus(),
          note="RNA gene on the minus strand")

    # 7 - CRISPR
    write(CRISPR, "Vectors", "pSpCas9_2A_GFP.gb", pspcas9(), note="Cas9 + sgRNA vector")
    write(CRISPR, "Targets", "EMX1_target.gb", emx1_target(), note="GC-rich human target")
    write(CRISPR, "Targets", "Ec_sodA_locus.gb", ecoli_chromosome_target(), note="chromosomal target")
    write(CRISPR, "Donors", "FRT_CmR_donor.gb", donor_cassette(), note="Lambda Red donor")

    # 8 - Verification
    write(VERIFY, "Constructs", "pET28a_EGFP_clone3.gb", finished_construct(),
          note="the construct to verify against")
    reads, _ = sanger_reads()
    write_fasta(VERIFY, "Reads", "clone3_sanger_reads.fasta", reads, note="matching reads")
    write_fasta(VERIFY, "Reads", "clone7_mismatch_read.fasta", mismatched_read(),
                note="read with one substitution")
    write_fasta(VERIFY, "Reads", "clone12_tiled_reads.fasta", tiled_insert_reads(),
                note="reads tiling the whole insert and both junctions, 2x depth")

    # 9 - Proteins
    write(PROTEIN, "Annotated", "INS_preproinsulin.gp", genpept(
        "INS_preproins", PR.PREPROINSULIN,
        "Human preproinsulin precursor with signal peptide, B chain, C peptide, A chain and "
        "disulfide bonds annotated",
        [
            feat("sig_peptide", 0, 24, 1, "signal peptide"),
            feat("Region", 24, 54, 1, "insulin B chain"),
            feat("Region", 56, 89, 1, "C peptide"),
            feat("Region", 89, 110, 1, "insulin A chain"),
            feat("Site", 30, 31, 1, "disulfide bond (B7-A7)"),
            feat("Site", 95, 96, 1, "disulfide bond (A6-A11)"),
            feat("Site", 53, 54, 1, "proteolytic cleavage by PC1/3"),
        ]), fmt="genbank", note="GenPept with processing and PTM features")
    write(PROTEIN, "Annotated", "targeting_probe.gp", genpept(
        "target_probe", PR.TARGETING_PROBE,
        "Motif probe: ER signal peptide, N-X-S/T sequons, basic NLS-like cluster, SKL and a "
        "C-terminal KDEL",
        [
            feat("sig_peptide", 0, 18, 1, "ER signal peptide"),
            *(
                [feat("Region", PR.TARGETING_PROBE.find("SKL"),
                      PR.TARGETING_PROBE.find("SKL") + 3, 1, "SKL tripeptide")]
                if "SKL" in PR.TARGETING_PROBE
                else []
            ),
            feat("Region", len(PR.TARGETING_PROBE) - 4, len(PR.TARGETING_PROBE), 1,
                 "KDEL ER-retention signal"),
        ]), fmt="genbank", note="every targeting screen should fire")
    write_fasta(PROTEIN, "Plain", "EGFP_protein.faa",
                [("EGFP", "Enhanced GFP translated product", PR.EGFP_PROTEIN)],
                molecule="protein", note="plain protein FASTA")
    write_fasta(PROTEIN, "Plain", "protein_set.faa", [
        ("SOD1", "Human Cu/Zn superoxide dismutase, cytosolic", PR.SOD1),
        ("LYZ", "Human lysozyme C precursor with signal peptide", PR.LYSOZYME),
        ("IL2", "Human interleukin-2 precursor", PR.IL2),
    ], molecule="protein", note="three proteins in one file")

    # 10 - Primers and background
    write_fasta(OLIGOS, "Primers", "cloning_and_qpcr_primers.fasta", primers_fasta(),
                note="cloning, sequencing and qPCR primers")
    write_fasta(OLIGOS, "Background", "host_background.fasta", background_fasta(),
                note="background for specificity screens")

    # 11 - Edge cases
    for file_name, record in edge_cases():
        write(EDGE, "Awkward inputs", file_name, record, note="edge case")

    problems = self_check()
    import json
    (ROOT / "TEST_LIBRARY_MANIFEST.json").write_text(json.dumps(MANIFEST, indent=2), encoding="utf-8")
    if problems:
        print(f"\n{len(problems)} self-check problem(s):")
        for line in problems:
            print("  -", line)
    else:
        print("self-check: every annotated CDS is in frame, ATG-initiated and stop-terminated")
    print(f"{len(MANIFEST)} files written to {ROOT}")
    total = sum(item["length"] for item in MANIFEST)
    print(f"total {total:,} bases/residues across {len({item['project'] for item in MANIFEST})} projects")


if __name__ == "__main__":
    main()
