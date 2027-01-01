"""Where CloneOne's methods come from, as data rather than as prose.

Several of the computation modules in this package are carefully sourced
in their own docstrings and then hand back a bare number, so the person
reading the number never sees the paper behind it. The citation existed;
it just stopped at the source file.

This module is the catalogue those modules cite into. A paper is written
down once, under a stable ``source_id``, and every module that uses it
refers to that id. That matters because :class:`EvidenceRecord` carries a
``source_id`` which is meant to resolve against the references travelling
beside it: if two modules spelled the same paper differently, a result
built from both would carry a dangling reference.

Declaring provenance here does not compute anything and changes no
result. It makes the sourcing that is already in the docstrings available
to a caller, so a tool screen or an export can show it.

**Nothing in this catalogue is new scholarship.** Every entry is
transcribed from the docstring or the constants of the module that cites
it. Where a DOI or a URL was not already recorded in the project, the
field is left empty rather than guessed at.
"""

from __future__ import annotations

from dataclasses import dataclass, field

from cloneone.core.contracts import EvidenceRecord, ReferenceRecord

# -- the catalogue ----------------------------------------------------------

SOURCES: dict[str, ReferenceRecord] = {
    # Affinity and epitope tags, and the proteases that remove them.
    # Verified against PubMed records rather than transcribed from memory; the
    # two 1988 Bio/Technology papers are not indexed there for that year, so
    # they carry no DOI here rather than a guessed one.
    "waugh_2011": ReferenceRecord(
        source_id="waugh_2011",
        title="An overview of enzymatic reagents for the removal of affinity tags",
        citation="Waugh DS. Protein Expr Purif 80(2):283-293 (2011)",
        doi="10.1016/j.pep.2011.08.005",
    ),
    "schmidt_skerra_2007": ReferenceRecord(
        source_id="schmidt_skerra_2007",
        title=(
            "The Strep-tag system for one-step purification and high-affinity "
            "detection or capturing of proteins"
        ),
        citation="Schmidt TGM, Skerra A. Nat Protoc 2(6):1528-1535 (2007)",
        doi="10.1038/nprot.2007.209",
    ),
    "hanke_1992": ReferenceRecord(
        source_id="hanke_1992",
        title=(
            "Construction of solid matrix-antibody-antigen complexes containing "
            "simian immunodeficiency virus p27 using tag-specific monoclonal "
            "antibody and tag-linked antigen"
        ),
        citation="Hanke T, Szawlowski P, Randall RE. J Gen Virol 73(Pt 3):653-660 (1992)",
        doi="10.1099/0022-1317-73-3-653",
    ),
    "evan_1985": ReferenceRecord(
        source_id="evan_1985",
        title="Isolation of monoclonal antibodies specific for human c-myc proto-oncogene product",
        citation="Evan GI, Lewis GK, Ramsay G, Bishop JM. Mol Cell Biol 5(12):3610-3616 (1985)",
        doi="10.1128/mcb.5.12.3610-3616.1985",
    ),
    "field_1988": ReferenceRecord(
        source_id="field_1988",
        title=(
            "Purification of a RAS-responsive adenylyl cyclase complex from "
            "Saccharomyces cerevisiae by use of an epitope addition method"
        ),
        citation=(
            "Field J, Nikawa J, Broek D, MacDonald B, Rodgers L, Wilson IA, "
            "Lerner RA, Wigler M. Mol Cell Biol 8(5):2159-2165 (1988)"
        ),
        doi="10.1128/mcb.8.5.2159-2165.1988",
    ),
    "hopp_1988": ReferenceRecord(
        source_id="hopp_1988",
        title="A short polypeptide marker sequence useful for recombinant protein identification and purification",
        citation="Hopp TP, Prickett KS, Price VL, et al. Bio/Technology 6:1204-1210 (1988)",
    ),
    "hochuli_1988": ReferenceRecord(
        source_id="hochuli_1988",
        title=(
            "Genetic approach to facilitate purification of recombinant proteins "
            "with a novel metal chelate adsorbent"
        ),
        citation=(
            "Hochuli E, Bannwarth W, Dobeli H, Gentz R, Stuber D. "
            "Bio/Technology 6:1321-1325 (1988)"
        ),
    ),
    # Nearest-neighbour thermodynamics, DNA and RNA.
    "santalucia_hicks_2004": ReferenceRecord(
        source_id="santalucia_hicks_2004",
        title="The thermodynamics of DNA structural motifs",
        citation=("SantaLucia J Jr, Hicks D. Annu Rev Biophys Biomol Struct 33:415-440 (2004)"),
    ),
    "xia_1998": ReferenceRecord(
        source_id="xia_1998",
        title=(
            "Thermodynamic parameters for an expanded nearest-neighbor model "
            "for formation of RNA duplexes with Watson-Crick base pairs"
        ),
        citation="Xia T et al. Biochemistry 37:14719-14735 (1998)",
    ),
    "mathews_1999": ReferenceRecord(
        source_id="mathews_1999",
        title=(
            "Expanded sequence dependence of thermodynamic parameters "
            "improves prediction of RNA secondary structure"
        ),
        citation="Mathews DH et al. J Mol Biol 288:911-940 (1999)",
    ),
    "mathews_2004": ReferenceRecord(
        source_id="mathews_2004",
        title=(
            "Incorporating chemical modification constraints into a dynamic "
            "programming algorithm for prediction of RNA secondary structure"
        ),
        citation="Mathews DH et al. PNAS 101:7287-7292 (2004)",
    ),
    "lu_2006": ReferenceRecord(
        source_id="lu_2006",
        title=(
            "A set of nearest neighbor parameters for predicting the enthalpy "
            "change of RNA secondary structure formation"
        ),
        citation="Lu ZJ, Turner DH, Mathews DH. Nucleic Acids Res 34:4912-4924 (2006)",
    ),
    "nndb_2010": ReferenceRecord(
        source_id="nndb_2010",
        title="NNDB: the nearest neighbor parameter database for predicting stability of nucleic acid secondary structure",
        citation="Turner DH, Mathews DH. Nucleic Acids Res 38:D280-D282 (2010)",
        url="https://rna.urmc.rochester.edu/NNDB/",
    ),
    "seqfold_0_7_18": ReferenceRecord(
        source_id="seqfold_0_7_18",
        title="seqfold 0.7.18",
        citation=(
            "Lattice Automation. The nearest-neighbour tables are transcribed "
            "from this implementation of the Turner and SantaLucia models."
        ),
        url="https://pypi.org/project/seqfold/",
        licence="MIT License, Copyright (c) 2019 Lattice Automation",
    ),
    # Folding.
    "zuker_stiegler_1981": ReferenceRecord(
        source_id="zuker_stiegler_1981",
        title=(
            "Optimal computer folding of large RNA sequences using "
            "thermodynamics and auxiliary information"
        ),
        citation="Zuker M, Stiegler P. Nucleic Acids Res 9:133-148 (1981)",
    ),
    # Base composition and skew.
    "lobry_1996": ReferenceRecord(
        source_id="lobry_1996",
        title="Asymmetric substitution patterns in the two DNA strands of bacteria",
        citation="Lobry JR. Mol Biol Evol 13:660-665 (1996)",
    ),
    "grigoriev_1998": ReferenceRecord(
        source_id="grigoriev_1998",
        title="Analyzing genomes with cumulative skew diagrams",
        citation="Grigoriev A. Nucleic Acids Res 26:2286-2290 (1998)",
    ),
    # Approximate melting temperatures.
    "wallace_1979": ReferenceRecord(
        source_id="wallace_1979",
        title=(
            "Hybridization of synthetic oligodeoxyribonucleotides to phi chi 174 "
            "DNA: the effect of single base pair mismatch"
        ),
        citation="Wallace RB et al. Nucleic Acids Res 6:3543-3557 (1979)",
    ),
    "howley_1979": ReferenceRecord(
        source_id="howley_1979",
        title=("A rapid method for detecting and mapping homology between heterologous DNAs"),
        citation="Howley PM et al. J Biol Chem 254:4876-4883 (1979)",
    ),
    # Alignment.
    "needleman_wunsch_1970": ReferenceRecord(
        source_id="needleman_wunsch_1970",
        title=(
            "A general method applicable to the search for similarities in the "
            "amino acid sequence of two proteins"
        ),
        citation="Needleman SB, Wunsch CD. J Mol Biol 48:443-453 (1970)",
    ),
    "gotoh_1982": ReferenceRecord(
        source_id="gotoh_1982",
        title="An improved algorithm for matching biological sequences",
        citation="Gotoh O. J Mol Biol 162:705-708 (1982)",
    ),
    "saitou_nei_1987": ReferenceRecord(
        source_id="saitou_nei_1987",
        title=("The neighbor-joining method: a new method for reconstructing phylogenetic trees"),
        citation="Saitou N, Nei M. Mol Biol Evol 4:406-425 (1987)",
    ),
    "feng_doolittle_1987": ReferenceRecord(
        source_id="feng_doolittle_1987",
        title=("Progressive sequence alignment as a prerequisite to correct phylogenetic trees"),
        citation="Feng DF, Doolittle RF. J Mol Evol 25:351-360 (1987)",
    ),
    "clustalw_1994": ReferenceRecord(
        source_id="clustalw_1994",
        title=(
            "CLUSTAL W: improving the sensitivity of progressive multiple "
            "sequence alignment through sequence weighting, position-specific "
            "gap penalties and weight matrix choice"
        ),
        citation="Thompson JD, Higgins DG, Gibson TJ. Nucleic Acids Res 22:4673-4680 (1994)",
    ),
    "muscle_2004": ReferenceRecord(
        source_id="muscle_2004",
        title="MUSCLE: multiple sequence alignment with high accuracy and high throughput",
        citation="Edgar RC. Nucleic Acids Res 32:1792-1797 (2004)",
    ),
    "blosum62_1992": ReferenceRecord(
        source_id="blosum62_1992",
        title="Amino acid substitution matrices from protein blocks",
        citation="Henikoff S, Henikoff JG. PNAS 89:10915-10919 (1992)",
    ),
    # Recombineering.
    "murphy_1998": ReferenceRecord(
        source_id="murphy_1998",
        title=(
            "Use of bacteriophage lambda recombination functions to promote "
            "gene replacement in Escherichia coli"
        ),
        citation="Murphy KC. J Bacteriol 180:2063-2071 (1998)",
    ),
    "datsenko_wanner_2000": ReferenceRecord(
        source_id="datsenko_wanner_2000",
        title=(
            "One-step inactivation of chromosomal genes in Escherichia coli K-12 using PCR products"
        ),
        citation="Datsenko KA, Wanner BL. PNAS 97:6640-6645 (2000)",
    ),
    "broach_hicks_1980": ReferenceRecord(
        source_id="broach_hicks_1980",
        title="Replication and recombination functions associated with the yeast plasmid, 2 mu circle",
        citation="Broach JR, Hicks JB. Cell 21:501-508 (1980)",
    ),
    "sternberg_hamilton_1981": ReferenceRecord(
        source_id="sternberg_hamilton_1981",
        title=("Bacteriophage P1 site-specific recombination. I. Recombination between loxP sites"),
        citation="Sternberg N, Hamilton D. J Mol Biol 150:467-486 (1981)",
    ),
    # Translation initiation in E. coli.
    "ringquist_1992": ReferenceRecord(
        source_id="ringquist_1992",
        title="Translation initiation in Escherichia coli: sequences within the ribosome-binding site",
        citation="Ringquist S et al. Mol Microbiol 6:1219-1229 (1992)",
    ),
    "chen_1994": ReferenceRecord(
        source_id="chen_1994",
        title=(
            "Determination of the optimal aligned spacing between the "
            "Shine-Dalgarno sequence and the translation initiation codon of "
            "Escherichia coli mRNAs"
        ),
        citation="Chen H et al. Nucleic Acids Res 22:4953-4957 (1994)",
    ),
    # Solubility.
    "wilkinson_harrison_1991": ReferenceRecord(
        source_id="wilkinson_harrison_1991",
        title="Predicting the solubility of recombinant proteins in Escherichia coli",
        citation="Wilkinson DL, Harrison RG. Bio/Technology 9:443-448 (1991)",
    ),
    "davis_1999": ReferenceRecord(
        source_id="davis_1999",
        title=(
            "New fusion protein systems designed to give soluble expression in Escherichia coli"
        ),
        citation="Davis GD, Elisee C, Newham DM, Harrison RG. Biotechnol Bioeng 65:382-388 (1999)",
    ),
    "idicula_thomas_2005": ReferenceRecord(
        source_id="idicula_thomas_2005",
        title=(
            "Understanding the relationship between the primary structure of "
            "proteins and its propensity to be soluble on overexpression in "
            "Escherichia coli"
        ),
        citation="Idicula-Thomas S, Balaji PV. Protein Sci 14:582-592 (2005)",
    ),
    "swi_2020": ReferenceRecord(
        source_id="swi_2020",
        title="Solubility-Weighted Index: fast and accurate prediction of protein solubility",
        citation="Bhandari BK, Gardner PP, Lim CS. Bioinformatics 36(18):4691-4698 (2020)",
    ),
    # Physicochemical protein properties.
    "kyte_doolittle_1982": ReferenceRecord(
        source_id="kyte_doolittle_1982",
        title="A simple method for displaying the hydropathic character of a protein",
        citation="Kyte J, Doolittle RF. J Mol Biol 157:105-132 (1982)",
    ),
    "ikai_1980": ReferenceRecord(
        source_id="ikai_1980",
        title="Thermostability and aliphatic index of globular proteins",
        citation="Ikai A. J Biochem 88:1895-1898 (1980)",
    ),
    "guruprasad_1990": ReferenceRecord(
        source_id="guruprasad_1990",
        title=(
            "Correlation between stability of a protein and its dipeptide "
            "composition: a novel approach for predicting in vivo stability of "
            "a protein from its primary sequence"
        ),
        citation="Guruprasad K, Reddy BVB, Pandit MW. Protein Eng 4:155-161 (1990)",
    ),
    "pace_1995": ReferenceRecord(
        source_id="pace_1995",
        title=("How to measure and predict the molar absorption coefficient of a protein"),
        citation="Pace CN, Vajdos F, Fee L, Grimsley G, Gray T. Protein Sci 4:2411-2423 (1995)",
    ),
    "bachmair_1986": ReferenceRecord(
        source_id="bachmair_1986",
        title="In vivo half-life of a protein is a function of its amino-terminal residue",
        citation="Bachmair A, Finley D, Varshavsky A. Science 234:179-186 (1986)",
    ),
    "gonda_1989": ReferenceRecord(
        source_id="gonda_1989",
        title="Universality and structure of the N-end rule",
        citation="Gonda DK et al. J Biol Chem 264:16700-16712 (1989)",
    ),
    "expasy_protparam_2003": ReferenceRecord(
        source_id="expasy_protparam_2003",
        title="ExPASy: the proteomics server for in-depth protein knowledge and analysis",
        citation="Gasteiger E et al. Nucleic Acids Res 31(13):3784-3788 (2003)",
        doi="10.1093/nar/gkg563",
        url="https://web.expasy.org/protparam/protparam-doc.html",
    ),
    # Aggregation.
    "aggrescan_2007": ReferenceRecord(
        source_id="aggrescan_2007",
        title=(
            "AGGRESCAN: a server for the prediction and evaluation of hot spots "
            "of aggregation in polypeptides"
        ),
        citation="Conchillo-Sole O et al. BMC Bioinformatics 8:65 (2007)",
    ),
    "de_groot_2005": ReferenceRecord(
        source_id="de_groot_2005",
        title="Prediction of hot spots of aggregation in disease-linked polypeptides",
        citation="de Groot NS, Aviles FX, Vendrell J, Ventura S. BMC Struct Biol 5:18 (2005)",
    ),
    # Predicted structure, and what CloneOne reads off it. Every record below
    # was checked against its PubMed entry rather than transcribed from memory.
    # ProstT5 carries no DOI here because none was recorded in the project: the
    # URL is the one Foldseek's own README links under that name.
    "jumper_2021": ReferenceRecord(
        source_id="jumper_2021",
        title="Highly accurate protein structure prediction with AlphaFold",
        citation="Jumper J, Evans R, Pritzel A, et al. Nature 596(7873):583-589 (2021)",
        doi="10.1038/s41586-021-03819-2",
    ),
    "varadi_2022": ReferenceRecord(
        source_id="varadi_2022",
        title=(
            "AlphaFold Protein Structure Database: massively expanding the structural "
            "coverage of protein-sequence space with high-accuracy models"
        ),
        citation="Varadi M, Anyango S, Deshpande M, et al. Nucleic Acids Res 50(D1):D439-D444 (2022)",
        doi="10.1093/nar/gkab1061",
        url="https://alphafold.ebi.ac.uk",
        licence="CC BY 4.0",
    ),
    "ruff_pappu_2021": ReferenceRecord(
        source_id="ruff_pappu_2021",
        title="AlphaFold and Implications for Intrinsically Disordered Proteins",
        citation="Ruff KM, Pappu RV. J Mol Biol 433(20):167208 (2021)",
        doi="10.1016/j.jmb.2021.167208",
    ),
    "van_kempen_2024": ReferenceRecord(
        source_id="van_kempen_2024",
        title="Fast and accurate protein structure search with Foldseek",
        citation="van Kempen M, Kim SS, Tumescheit C, et al. Nat Biotechnol 42(2):243-246 (2024)",
        doi="10.1038/s41587-023-01773-0",
        licence="GNU GPL v3.0",
    ),
    "prostt5_2024": ReferenceRecord(
        source_id="prostt5_2024",
        title="ProstT5: bilingual language model for protein sequence and structure",
        citation="NAR Genomics and Bioinformatics 6(4):lqae150 (2024)",
        url="https://academic.oup.com/nargab/article/6/4/lqae150/7901286",
    ),
}


def reference(source_id: str) -> ReferenceRecord:
    """One catalogued paper, by id.

    An unknown id is an error rather than a silent omission: a dangling
    ``source_id`` on an evidence record is exactly the defect this
    catalogue exists to prevent.
    """

    try:
        return SOURCES[source_id]
    except KeyError as problem:
        raise KeyError(
            f"{source_id!r} is not in the method source catalogue; "
            "add the paper to SOURCES rather than citing it loosely."
        ) from problem


def references(*source_ids: str) -> list[ReferenceRecord]:
    """The catalogued papers for these ids, in the order given."""

    return [reference(source_id) for source_id in source_ids]


@dataclass(frozen=True)
class MethodProvenance:
    """What a computation module can say about its own method.

    Carried as a module-level constant so a caller that builds a
    :class:`ResultEnvelope` and a caller that draws a screen can both
    reach the same statements, without either having to know which paper
    goes with which calculation.
    """

    evidence: tuple[EvidenceRecord, ...] = ()
    source_ids: tuple[str, ...] = field(default=())

    def __post_init__(self) -> None:
        # Fail at import rather than at render time: a reference that does
        # not resolve is a mistake in the declaration, and the declaration
        # is read once when the module loads.
        for source_id in self.source_ids:
            reference(source_id)
        for record in self.evidence:
            if record.source_id:
                reference(record.source_id)

    @property
    def references(self) -> list[ReferenceRecord]:
        return references(*self.source_ids)

    def as_envelope_fields(self) -> dict[str, list]:
        """Ready to splat into a ``ResultEnvelope(...)`` call."""

        return {"evidence": list(self.evidence), "references": self.references}
