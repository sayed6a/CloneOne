"""Affinity and fusion tags, the proteases that remove them, and what is left.

Phase 7 of the Protein Characterization and Recombinant Protein Production
programme. The gap matrix asked for a "tag table + recalculated properties for
fusion/mature/cleaved forms", which is two things: curated data, and arithmetic
over the sequence a construct actually encodes.

What this module will and will not state
----------------------------------------
Every tag sequence here was checked against a primary record, and a tag whose
sequence could not be checked is **not** in the table. That is why the table is
short and why some obvious entries are missing:

* **3xFLAG is deliberately absent.** Sigma-Aldrich's vector documentation calls
  it 22 residues and SnapGene's feature annotation calls it 24, and the residues
  themselves appear in Sigma's material only inside an image. Two sources
  disagreeing on the length is not a basis for shipping a sequence that users
  will fuse to real constructs.
* **The large fusion partners carry no sequence.** GST, MBP, SUMO and
  thioredoxin are 100-400 residue proteins whose sequences belong to specific
  accessions and vector contexts. Transcribing one from memory is exactly the
  invented-data failure this project refuses, so ``sequence`` is ``None`` and
  ``sequence_absent_reason`` says so. The entries still carry their gene and
  source organism, which is what a user needs to fetch the right record.

``sequence=None`` is load-bearing, not a placeholder: `fusion_forms` refuses to
build a construct from a tag whose sequence is absent rather than returning a
plausible-looking fusion that is missing its tag. This follows the same
declared-as-none versus not-recorded distinction that
``cloneone/services/reproducibility.py`` enforces for units.

The scar
--------
The part worth computing. A protease cuts at a defined position *inside* its
recognition motif, so cleavage does not return the native protein -- it returns
the native protein plus whatever lay between the cut and the protein. TEV
cleaves ENLYFQ/G, so an N-terminally tagged protein comes back with an extra
glycine; HRV 3C cleaves LEVLFQ/GP and leaves Gly-Pro; factor Xa and
enteropeptidase cleave at the C-terminal end of their motifs and leave nothing.

**The scar depends on which terminus the tag was on.** For an N-terminal tag the
protein keeps the residues after the cut; for a C-terminal tag it keeps the
residues before it. TEV at the C-terminus therefore leaves ENLYFQ -- six
residues, not one -- which is a reason the viral proteases are normally used
N-terminally, and is the kind of thing a construct designer should be told
rather than left to work out.

SUMO is not a motif
-------------------
Ulp1 recognises the folded SUMO domain and cleaves after its C-terminal Gly-Gly,
so it leaves no scar and releases the native N-terminus. It has no linear
recognition sequence, so its ``motif`` is ``None`` with a reason, and asking for
a cleaved form with it raises rather than inventing a site to cut.

Sources
-------
- Waugh DS. An overview of enzymatic reagents for the removal of affinity tags.
  Protein Expr Purif 80:283-293 (2011). (Protease recognition sites and the
  cleavage position within each.)
- Schmidt TGM, Skerra A. The Strep-tag system for one-step purification and
  high-affinity detection or capturing of proteins. Nat Protoc 2:1528-1535
  (2007). (Strep-tag II, given residue by residue in the abstract.)
- Hanke T, Szawlowski P, Randall RE. J Gen Virol 73(Pt 3):653-660 (1992).
  (The 14-residue SV5 P/V epitope now called V5.)
- Evan GI, Lewis GK, Ramsay G, Bishop JM. Mol Cell Biol 5:3610-3616 (1985).
  (The c-Myc epitope recognised by 9E10.)
- Field J, Nikawa J, Broek D, et al. Mol Cell Biol 8:2159-2165 (1988).
  (Epitope addition with the influenza haemagglutinin epitope.)
- Hopp TP, Prickett KS, Price VL, et al. Bio/Technology 6:1204-1210 (1988).
  (FLAG.)
- Hochuli E, Bannwarth W, Dobeli H, Gentz R, Stuber D. Bio/Technology
  6:1321-1325 (1988). (Polyhistidine and IMAC.)
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any

from cloneone.core.contracts import EvidenceKind, EvidenceRecord
from cloneone.services.method_sources import MethodProvenance
from cloneone.services.protein_analysis import (
    STANDARD_AMINO_ACIDS,
    calculate_protein_properties,
)

N_TERMINUS = "N"
C_TERMINUS = "C"
TERMINI = (N_TERMINUS, C_TERMINUS)


@dataclass(frozen=True)
class FusionTag:
    """One tag, with its sequence or a stated reason for not holding one."""

    tag_id: str
    name: str
    category: str
    sequence: str | None
    source_id: str
    purification: str
    typical_terminus: tuple[str, ...]
    notes: str
    sequence_absent_reason: str = ""

    def __post_init__(self) -> None:
        if self.sequence is None:
            if not self.sequence_absent_reason:
                raise ValueError(
                    f"{self.tag_id}: a tag without a sequence must say why, so that "
                    "an absent sequence cannot be read as an oversight"
                )
        else:
            if self.sequence_absent_reason:
                raise ValueError(
                    f"{self.tag_id}: a tag with a sequence must not also explain its absence"
                )
            unknown = sorted(set(self.sequence) - set(STANDARD_AMINO_ACIDS))
            if unknown:
                raise ValueError(f"{self.tag_id}: non-standard residues {unknown}")
        for terminus in self.typical_terminus:
            if terminus not in TERMINI:
                raise ValueError(f"{self.tag_id}: unknown terminus {terminus!r}")

    @property
    def length_aa(self) -> int | None:
        return None if self.sequence is None else len(self.sequence)

    def to_dict(self) -> dict[str, Any]:
        return {
            "tag_id": self.tag_id,
            "name": self.name,
            "category": self.category,
            "sequence": self.sequence,
            "length_aa": self.length_aa,
            "sequence_absent_reason": self.sequence_absent_reason,
            "source_id": self.source_id,
            "purification": self.purification,
            "typical_terminus": list(self.typical_terminus),
            "notes": self.notes,
        }


@dataclass(frozen=True)
class Protease:
    """A tag-removal protease, and where in its motif it cuts.

    ``cut_after`` counts residues from the start of ``motif``: TEV's motif is
    ENLYFQG and it cleaves after the sixth residue, so ``cut_after`` is 6 and
    the glycine is what an N-terminally tagged protein keeps.
    """

    protease_id: str
    name: str
    motif: str | None
    cut_after: int | None
    source_id: str
    notes: str
    motif_absent_reason: str = ""

    def __post_init__(self) -> None:
        if self.motif is None:
            if not self.motif_absent_reason:
                raise ValueError(
                    f"{self.protease_id}: a protease with no linear motif must say why"
                )
            if self.cut_after is not None:
                raise ValueError(
                    f"{self.protease_id}: no motif, so there is no position to cut after"
                )
            return
        if self.motif_absent_reason:
            raise ValueError(f"{self.protease_id}: has a motif and a reason for not having one")
        if self.cut_after is None or not 0 < self.cut_after <= len(self.motif):
            raise ValueError(
                f"{self.protease_id}: cut_after {self.cut_after} is outside motif "
                f"{self.motif!r}"
            )
        unknown = sorted(set(self.motif) - set(STANDARD_AMINO_ACIDS))
        if unknown:
            raise ValueError(f"{self.protease_id}: non-standard residues {unknown}")

    def scar(self, terminus: str) -> str:
        """The residues the protein keeps after cleavage.

        An N-terminally tagged protein keeps what lies after the cut; a
        C-terminally tagged one keeps what lies before it. The asymmetry is the
        point: the same protease leaves a different scar at each end.
        """
        if terminus not in TERMINI:
            raise ValueError(f"unknown terminus {terminus!r}")
        if self.motif is None or self.cut_after is None:
            raise ValueError(
                f"{self.protease_id} has no linear recognition motif: "
                f"{self.motif_absent_reason}"
            )
        if terminus == N_TERMINUS:
            return self.motif[self.cut_after :]
        return self.motif[: self.cut_after]

    def to_dict(self) -> dict[str, Any]:
        return {
            "protease_id": self.protease_id,
            "name": self.name,
            "motif": self.motif,
            "cut_after": self.cut_after,
            "motif_absent_reason": self.motif_absent_reason,
            "scar_n_terminal_tag": None if self.motif is None else self.scar(N_TERMINUS),
            "scar_c_terminal_tag": None if self.motif is None else self.scar(C_TERMINUS),
            "source_id": self.source_id,
            "notes": self.notes,
        }


# -- the tag table ----------------------------------------------------------

TAGS: dict[str, FusionTag] = {
    tag.tag_id: tag
    for tag in (
        FusionTag(
            tag_id="his6",
            name="Hexahistidine (His6)",
            category="affinity",
            sequence="HHHHHH",
            source_id="hochuli_1988",
            purification="Immobilised metal affinity chromatography (Ni-NTA, Co)",
            typical_terminus=(N_TERMINUS, C_TERMINUS),
            notes=(
                "Six histidines. Adds no aromatic residue, so it does not change "
                "the extinction coefficient and a tagged protein cannot be "
                "quantified at 280 nm any better than the untagged one."
            ),
        ),
        FusionTag(
            tag_id="his8",
            name="Octahistidine (His8)",
            category="affinity",
            sequence="HHHHHHHH",
            source_id="hochuli_1988",
            purification="Immobilised metal affinity chromatography (Ni-NTA, Co)",
            typical_terminus=(N_TERMINUS, C_TERMINUS),
            notes="Longer polyhistidine; same chemistry as His6, tighter binding.",
        ),
        FusionTag(
            tag_id="his10",
            name="Decahistidine (His10)",
            category="affinity",
            sequence="HHHHHHHHHH",
            source_id="hochuli_1988",
            purification="Immobilised metal affinity chromatography (Ni-NTA, Co)",
            typical_terminus=(N_TERMINUS, C_TERMINUS),
            notes="Longer polyhistidine, used where His6 binds too weakly.",
        ),
        FusionTag(
            tag_id="flag",
            name="FLAG",
            category="epitope",
            sequence="DYKDDDDK",
            source_id="hopp_1988",
            purification="Anti-FLAG immunoaffinity; elution with FLAG peptide or low pH",
            typical_terminus=(N_TERMINUS, C_TERMINUS),
            notes=(
                "Strongly acidic, and its own C-terminal DDDDK is an "
                "enteropeptidase site, so the tag can be removed without a "
                "separate cleavage sequence."
            ),
        ),
        FusionTag(
            tag_id="ha",
            name="Influenza haemagglutinin epitope (HA)",
            category="epitope",
            sequence="YPYDVPDYA",
            source_id="field_1988",
            purification="Anti-HA immunoaffinity; detection by western blot",
            typical_terminus=(N_TERMINUS, C_TERMINUS),
            notes=(
                "Carries three tyrosines, so it raises the extinction "
                "coefficient and the mass-based A280 of the fusion."
            ),
        ),
        FusionTag(
            tag_id="myc",
            name="c-Myc epitope",
            category="epitope",
            sequence="EQKLISEEDL",
            source_id="evan_1985",
            purification="Anti-Myc (9E10) immunoaffinity; detection by western blot",
            typical_terminus=(N_TERMINUS, C_TERMINUS),
            notes="Residues 410-419 of human c-Myc, recognised by 9E10.",
        ),
        FusionTag(
            tag_id="v5",
            name="V5 epitope",
            category="epitope",
            sequence="GKPIPNPLLGLDST",
            source_id="hanke_1992",
            purification="Anti-V5 immunoaffinity; detection by western blot",
            typical_terminus=(N_TERMINUS, C_TERMINUS),
            notes=(
                "The 14-residue epitope from the P and V proteins of simian "
                "virus 5. Contains no tryptophan, tyrosine or cysteine."
            ),
        ),
        FusionTag(
            tag_id="strep_ii",
            name="Strep-tag II",
            category="affinity",
            sequence="WSHPQFEK",
            source_id="schmidt_skerra_2007",
            purification="Strep-Tactin; elution with desthiobiotin under physiological conditions",
            typical_terminus=(N_TERMINUS, C_TERMINUS),
            notes=(
                "Eight residues, given as Trp-Ser-His-Pro-Gln-Phe-Glu-Lys in the "
                "source. The tryptophan adds 5500 M^-1 cm^-1 at 280 nm, which "
                "matters when the untagged protein has few aromatics."
            ),
        ),
        FusionTag(
            tag_id="gst_sj26",
            name="Glutathione S-transferase (GST, Sj26)",
            category="solubility-and-affinity",
            sequence=None,
            sequence_absent_reason=(
                "A 211-residue protein from Schistosoma japonicum whose sequence "
                "varies by vector. CloneOne does not bundle it: fetch the "
                "sequence for the vector in use and supply it as a partner."
            ),
            source_id="waugh_2011",
            purification="Glutathione sepharose; elution with reduced glutathione",
            typical_terminus=(N_TERMINUS,),
            notes=(
                "Roughly 26 kDa and dimeric, which changes the apparent size on "
                "gel filtration as well as the mass."
            ),
        ),
        FusionTag(
            tag_id="mbp_male",
            name="Maltose-binding protein (MBP, malE)",
            category="solubility-and-affinity",
            sequence=None,
            sequence_absent_reason=(
                "A ~370-residue E. coli protein; the mature and precursor forms "
                "differ by the signal sequence and vectors differ again. Supply "
                "the sequence for the construct in use."
            ),
            source_id="waugh_2011",
            purification="Amylose resin; elution with maltose",
            typical_terminus=(N_TERMINUS,),
            notes="Roughly 42 kDa; often the largest single contributor to a fusion's mass.",
        ),
        FusionTag(
            tag_id="sumo_smt3",
            name="SUMO (Smt3)",
            category="solubility",
            sequence=None,
            sequence_absent_reason=(
                "A ~98-residue domain whose exact boundaries differ between SUMO "
                "and SUMO-star vectors. Supply the sequence for the vector in use."
            ),
            source_id="waugh_2011",
            purification="Usually paired with a His tag; SUMO itself is not an affinity handle",
            typical_terminus=(N_TERMINUS,),
            notes=(
                "Removed by Ulp1, which reads the folded domain rather than a "
                "linear site and so releases the native N-terminus with no scar."
            ),
        ),
        FusionTag(
            tag_id="trx_a",
            name="Thioredoxin (TrxA)",
            category="solubility",
            sequence=None,
            sequence_absent_reason=(
                "A 109-residue E. coli protein; bundling one vector's variant "
                "would misdescribe the others. Supply the sequence in use."
            ),
            source_id="waugh_2011",
            purification="No intrinsic affinity handle; usually paired with a His tag",
            typical_terminus=(N_TERMINUS,),
            notes="Used to promote soluble expression in the E. coli cytoplasm.",
        ),
    )
}


# -- the proteases ----------------------------------------------------------

PROTEASES: dict[str, Protease] = {
    protease.protease_id: protease
    for protease in (
        Protease(
            protease_id="tev",
            name="Tobacco etch virus (TEV) protease",
            motif="ENLYFQG",
            cut_after=6,
            source_id="waugh_2011",
            notes=(
                "Cleaves ENLYFQ/G. The P1' residue tolerates substitution -- "
                "glycine and serine are cleaved most efficiently -- so a "
                "construct may read ENLYFQ/S instead, leaving a serine. Proline "
                "at P2' blocks cleavage."
            ),
        ),
        Protease(
            protease_id="hrv_3c",
            name="Human rhinovirus 3C (PreScission) protease",
            motif="LEVLFQGP",
            cut_after=6,
            source_id="waugh_2011",
            notes=(
                "Cleaves LEVLFQ/GP and leaves Gly-Pro. Active at 4 C, which is "
                "why it is preferred for labile proteins."
            ),
        ),
        Protease(
            protease_id="thrombin",
            name="Thrombin",
            motif="LVPRGS",
            cut_after=4,
            source_id="waugh_2011",
            notes=(
                "Cleaves LVPR/GS and leaves Gly-Ser. Less specific than the "
                "viral proteases: secondary cleavage at other basic residues is "
                "reported, so a clean cut is not guaranteed by the motif alone."
            ),
        ),
        Protease(
            protease_id="factor_xa",
            name="Factor Xa",
            motif="IEGR",
            cut_after=4,
            source_id="waugh_2011",
            notes=(
                "Cleaves IEGR/ and leaves no scar, which is its advantage. The "
                "motif is also given as I(E/D)GR, and the residue after the cut "
                "should not be proline or arginine. Secondary cleavage is "
                "reported more often than for the viral proteases."
            ),
        ),
        Protease(
            protease_id="enteropeptidase",
            name="Enteropeptidase (enterokinase)",
            motif="DDDDK",
            cut_after=5,
            source_id="waugh_2011",
            notes=(
                "Cleaves DDDDK/ and leaves no scar. The residue after the cut "
                "should not be proline. This is also the C-terminal half of the "
                "FLAG tag, so FLAG is removable without a separate site."
            ),
        ),
        Protease(
            protease_id="ulp1",
            name="SUMO protease (Ulp1)",
            motif=None,
            cut_after=None,
            motif_absent_reason=(
                "Ulp1 recognises the folded SUMO domain, not a linear sequence, "
                "and cleaves after its C-terminal Gly-Gly. There is no motif to "
                "search for and no scar to add: it releases the native "
                "N-terminus, whatever that residue is, with proline the known "
                "exception."
            ),
            source_id="waugh_2011",
            notes=(
                "Leaves no scar, which is the reason to choose SUMO. A proline "
                "immediately after the cleavage point is poorly cleaved."
            ),
        ),
    )
}


# -- construct arithmetic ---------------------------------------------------


def _clean(sequence: str, label: str) -> str:
    cleaned = "".join(str(sequence or "").split()).upper().removesuffix("*")
    if not cleaned:
        raise ValueError(f"{label} is empty.")
    unknown = sorted(set(cleaned) - set(STANDARD_AMINO_ACIDS))
    if unknown:
        raise ValueError(
            f"{label} carries non-standard residues {unknown}. Fusion arithmetic "
            "needs a definite sequence; translate or correct it first."
        )
    return cleaned


def tag_sequence(tag_id: str, partner_sequence: str | None = None) -> str:
    """The residues a tag contributes, from the table or from the caller.

    A tag whose sequence this project does not hold can still be used, but the
    caller has to supply it. Refusing to guess is the whole point of
    `sequence_absent_reason`.
    """
    tag = TAGS[tag_id]
    if tag.sequence is not None:
        if partner_sequence:
            raise ValueError(
                f"{tag_id} has a curated sequence; supplying another would silently "
                "replace a sourced value with an unsourced one"
            )
        return tag.sequence
    if not partner_sequence:
        raise ValueError(f"{tag_id} has no bundled sequence. {tag.sequence_absent_reason}")
    return _clean(partner_sequence, f"the supplied {tag_id} sequence")


def build_fusion(
    protein: str,
    tag_id: str,
    *,
    terminus: str = N_TERMINUS,
    protease_id: str | None = None,
    linker: str = "",
    partner_sequence: str | None = None,
) -> dict[str, Any]:
    """Assemble the three sequences a tagged construct involves.

    Returns the native protein, the fusion as expressed, and -- when a protease
    is named -- the product cleavage actually returns, which is the native
    protein plus the scar.
    """
    if terminus not in TERMINI:
        raise ValueError(f"unknown terminus {terminus!r}")
    if tag_id not in TAGS:
        raise KeyError(f"unknown tag {tag_id!r}")
    native = _clean(protein, "The protein sequence")
    tag = tag_sequence(tag_id, partner_sequence)
    linker_residues = _clean(linker, "The linker") if linker else ""

    protease = None
    motif = ""
    scar = ""
    if protease_id is not None:
        if protease_id not in PROTEASES:
            raise KeyError(f"unknown protease {protease_id!r}")
        protease = PROTEASES[protease_id]
        if protease.motif is None:
            raise ValueError(
                f"{protease.name} cannot be placed as a sequence: "
                f"{protease.motif_absent_reason}"
            )
        motif = protease.motif
        scar = protease.scar(terminus)

    if terminus == N_TERMINUS:
        fusion = tag + linker_residues + motif + native
    else:
        fusion = native + motif + linker_residues + tag

    cleaved = None
    if protease is not None:
        cleaved = scar + native if terminus == N_TERMINUS else native + scar

    return {
        "tag_id": tag_id,
        "tag_sequence": tag,
        "tag_sequence_supplied_by_caller": TAGS[tag_id].sequence is None,
        "terminus": terminus,
        "linker": linker_residues,
        "protease_id": protease_id,
        "recognition_motif": motif or None,
        "scar": scar if protease is not None else None,
        "native_sequence": native,
        "fusion_sequence": fusion,
        "cleaved_sequence": cleaved,
        "added_residues": len(fusion) - len(native),
        "residues_left_after_cleavage": None if cleaved is None else len(cleaved) - len(native),
    }


def fusion_forms(
    protein: str,
    tag_id: str,
    *,
    terminus: str = N_TERMINUS,
    protease_id: str | None = None,
    linker: str = "",
    partner_sequence: str | None = None,
    half_life_context: str = "E. coli (in vivo)",
) -> dict[str, Any]:
    """`build_fusion`, with each form's physicochemical properties.

    The properties come from `calculate_protein_properties`, not from a second
    implementation: a fusion's mass, pI, charge and A280 are the same
    calculation applied to a different sequence, and computing them separately
    here would be two things to keep in step.
    """
    construct = build_fusion(
        protein,
        tag_id,
        terminus=terminus,
        protease_id=protease_id,
        linker=linker,
        partner_sequence=partner_sequence,
    )
    forms = {
        "native": construct["native_sequence"],
        "fusion": construct["fusion_sequence"],
    }
    if construct["cleaved_sequence"] is not None:
        forms["cleaved"] = construct["cleaved_sequence"]

    properties = {
        name: calculate_protein_properties(sequence, half_life_context=half_life_context)
        for name, sequence in forms.items()
    }

    native = properties["native"]
    fusion = properties["fusion"]
    return {
        **construct,
        "properties": properties,
        "deltas": {
            "mass_da_added_by_tag": round(
                fusion["molecular_weight_da"] - native["molecular_weight_da"], 6
            ),
            "pi_native": native["theoretical_pi"],
            "pi_fusion": fusion["theoretical_pi"],
            "a280_native_1gl": native["absorbance_0_1_percent_reduced"],
            "a280_fusion_1gl": fusion["absorbance_0_1_percent_reduced"],
        },
        "limitations": [
            (
                "Sequence arithmetic only. Whether a tag is accessible, whether "
                "the protease reaches its site in the folded fusion, and whether "
                "cleavage goes to completion are experimental questions this "
                "does not address."
            ),
            (
                "The N-end rule half-life of the cleaved form is reported from "
                "its new N-terminal residue, which is the scar when there is "
                "one. That is a sequence-derived estimate, not a measurement."
            ),
            *(
                [
                    (
                        "Secondary cleavage at sites other than the recognition "
                        "motif is reported for this protease and is not modelled."
                    )
                ]
                if protease_id in {"thrombin", "factor_xa", "enteropeptidase"}
                else []
            ),
        ],
    }


def tag_rows() -> list[dict[str, Any]]:
    """The tag table, for a screen or an export."""
    return [
        {
            "Tag": tag.name,
            "Category": tag.category,
            "Sequence": tag.sequence if tag.sequence is not None else "not bundled",
            "Length (aa)": tag.length_aa if tag.length_aa is not None else "",
            "Purification": tag.purification,
        }
        for tag in TAGS.values()
    ]


def protease_rows() -> list[dict[str, Any]]:
    """The protease table, including the scar at each terminus."""
    rows = []
    for protease in PROTEASES.values():
        linear = protease.motif is not None
        rows.append(
            {
                "Protease": protease.name,
                "Recognition": protease.motif if linear else "no linear motif",
                "Cleaves after": (
                    f"residue {protease.cut_after}" if linear else "the SUMO domain's Gly-Gly"
                ),
                "Scar, N-terminal tag": (
                    protease.scar(N_TERMINUS) or "none" if linear else "none"
                ),
                "Scar, C-terminal tag": (
                    protease.scar(C_TERMINUS) or "none" if linear else "not applicable"
                ),
            }
        )
    return rows


# -- what this module can say about its own method --------------------------
PROVENANCE = MethodProvenance(
    evidence=(
        EvidenceRecord(
            kind=EvidenceKind.DATABASE_ANNOTATION,
            statement=(
                "Tag and protease entries were read from their primary sources "
                "and carry the reference that fixes each sequence."
            ),
            method="Curated table; no sequence is inferred or completed",
            source_id="waugh_2011",
            limitations=(
                "The table is deliberately incomplete. A tag whose sequence "
                "could not be verified against a primary record is absent, and "
                "the large fusion partners carry no sequence at all: their "
                "residues depend on the vector, so the caller supplies them. "
                "3xFLAG is absent because two vendor sources disagree on its "
                "length."
            ),
        ),
        EvidenceRecord(
            kind=EvidenceKind.DIRECT_CALCULATION,
            statement=(
                "Fusion, cleaved and native forms were assembled from the "
                "construct's parts and their properties recomputed for each."
            ),
            method=(
                "Concatenation in the order the terminus implies, with the scar "
                "taken from the cleavage position inside the recognition motif"
            ),
            source_id="waugh_2011",
            limitations=(
                "Sequence arithmetic only: accessibility of the tag, access of "
                "the protease to its site in the folded fusion, and completeness "
                "of cleavage are experimental questions. Secondary cleavage by "
                "thrombin, factor Xa and enteropeptidase is documented in the "
                "notes and is not modelled."
            ),
        ),
    ),
    source_ids=(
        "waugh_2011",
        "schmidt_skerra_2007",
        "hanke_1992",
        "evan_1985",
        "field_1988",
        "hopp_1988",
        "hochuli_1988",
    ),
)
