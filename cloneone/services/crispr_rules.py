"""Versioned, source-linked CRISPR effector rules for CloneOne Stage 8.

Only native DNA-targeting effectors with explicit PAM orientation and spacer
rules are enabled.  Engineered PAM variants, RNA targeting, base editors,
prime editors and nickases require separate validation and are not inferred.
"""

from __future__ import annotations

from dataclasses import asdict, dataclass
from typing import Any

RULE_CATALOG_RELEASE = "2026.08.29-r1"
RULE_CATALOG_REVIEW_STATUS = "source-linked; pending independent scientific review"


@dataclass(frozen=True)
class RuleReference:
    source_id: str
    title: str
    citation: str
    doi: str
    url: str
    supports: str


@dataclass(frozen=True)
class CrisprEffectorRule:
    rule_id: str
    system: str
    crispr_class: str
    crispr_type: str
    effector: str
    organism: str
    target_molecule: str
    pam_iupac: str
    pam_side: str
    guide_lengths: tuple[int, ...]
    default_guide_length: int
    seed_side: str
    seed_length: int
    cleavage_offsets: tuple[int, int]
    cleavage_labels: tuple[str, str]
    pam_interpretation: str
    guide_architecture: str
    on_target_method: str
    off_target_method: str
    bulges_supported: bool
    base_editing_support: str
    nickase_support: str
    limitations: tuple[str, ...]
    references: tuple[RuleReference, ...]
    version: str = "1"

    def to_dict(self) -> dict[str, Any]:
        data = asdict(self)
        data["catalog_release"] = RULE_CATALOG_RELEASE
        data["review_status"] = RULE_CATALOG_REVIEW_STATUS
        return data


JINEK_2012 = RuleReference(
    source_id="jinek-2012-spcas9",
    title="A programmable dual-RNA-guided DNA endonuclease in adaptive bacterial immunity",
    citation="Jinek M et al. Science. 2012;337:816–821.",
    doi="10.1126/science.1225829",
    url="https://www.science.org/doi/10.1126/science.1225829",
    supports="SpCas9 RNA-guided DNA cleavage and cleavage approximately three bases upstream of PAM.",
)

HSU_2013 = RuleReference(
    source_id="hsu-2013-spcas9-specificity",
    title="DNA targeting specificity of RNA-guided Cas9 nucleases",
    citation="Hsu PD et al. Nature Biotechnology. 2013;31:827–832.",
    doi="10.1038/nbt.2647",
    url="https://pmc.ncbi.nlm.nih.gov/articles/PMC3969858/",
    supports="SpCas9 mismatch position, number and distribution affect specificity.",
)

RAN_2015 = RuleReference(
    source_id="ran-2015-sacas9",
    title="In vivo genome editing using Staphylococcus aureus Cas9",
    citation="Ran FA et al. Nature. 2015;520:186–191.",
    doi="10.1038/nature14299",
    url="https://pmc.ncbi.nlm.nih.gov/articles/PMC4393360/",
    supports="SaCas9 NNGRRT PAM and activity with 21–23 nucleotide guides.",
)

ZETSCHE_2015 = RuleReference(
    source_id="zetsche-2015-cas12a",
    title="Cpf1 is a single RNA-guided endonuclease of a class 2 CRISPR-Cas system",
    citation="Zetsche B et al. Cell. 2015;163:759–771.",
    doi="10.1016/j.cell.2015.09.038",
    url="https://doi.org/10.1016/j.cell.2015.09.038",
    supports="Cas12a/Cpf1 5′ T-rich PAM, crRNA architecture, PAM-proximal seed and staggered cleavage.",
)

KLEINSTIVER_2016 = RuleReference(
    source_id="kleinstiver-2016-cas12a-specificity",
    title="Genome-wide specificities of CRISPR-Cas Cpf1 nucleases in human cells",
    citation="Kleinstiver BP et al. Nature Biotechnology. 2016;34:869–874.",
    doi="10.1038/nbt.3620",
    url="https://pmc.ncbi.nlm.nih.gov/articles/PMC4980201/",
    supports="AsCas12a/LbCas12a 23 nt protospacer, 5′ T-rich PAM and mismatch sensitivity context.",
)

TSAI_2015 = RuleReference(
    source_id="tsai-2015-guide-seq",
    title="GUIDE-seq enables genome-wide profiling of off-target cleavage by CRISPR-Cas nucleases",
    citation="Tsai SQ et al. Nature Biotechnology. 2015;33:187–197.",
    doi="10.1038/nbt.3117",
    url="https://pmc.ncbi.nlm.nih.gov/articles/PMC4320685/",
    supports="Experimental off-target detection shows sequence-only nomination is not validation.",
)


EFFECTOR_RULES = {
    "spcas9-native-ngg": CrisprEffectorRule(
        rule_id="spcas9-native-ngg",
        system="Type II CRISPR-Cas9",
        crispr_class="Class 2",
        crispr_type="Type II-A",
        effector="SpCas9",
        organism="Streptococcus pyogenes",
        target_molecule="DNA",
        pam_iupac="NGG",
        pam_side="3prime",
        guide_lengths=(20,),
        default_guide_length=20,
        seed_side="pam-proximal",
        seed_length=10,
        cleavage_offsets=(17, 17),
        cleavage_labels=("non-target strand", "target strand"),
        pam_interpretation="Canonical 5′-NGG-3′ PAM located immediately 3′ of the oriented protospacer.",
        guide_architecture="20 nt spacer; scaffold/direct-repeat sequence is not appended by CloneOne.",
        on_target_method="Not calculated: no organism-agnostic validated activity model is applied.",
        off_target_method="Strict NGG PAM plus mismatch-count and PAM-proximal seed screening.",
        bulges_supported=False,
        base_editing_support="Not implemented; editor identity and activity window are not inferred.",
        nickase_support="Not implemented; D10A/H840A strand-specific design requires a separate mode.",
        limitations=(
            "Sequence compatibility does not establish chromatin accessibility, editing efficiency or biological outcome.",
            "The ten-base seed is a conservative screening segment, not a universal binary specificity boundary.",
            "Only canonical NGG PAM sites are enumerated; non-canonical or engineered-variant PAMs are excluded.",
        ),
        references=(JINEK_2012, HSU_2013, TSAI_2015),
    ),
    "sacas9-native-nngrrt": CrisprEffectorRule(
        rule_id="sacas9-native-nngrrt",
        system="Type II CRISPR-Cas9",
        crispr_class="Class 2",
        crispr_type="Type II-A",
        effector="SaCas9",
        organism="Staphylococcus aureus",
        target_molecule="DNA",
        pam_iupac="NNGRRT",
        pam_side="3prime",
        guide_lengths=(21, 22, 23),
        default_guide_length=21,
        seed_side="pam-proximal",
        seed_length=10,
        cleavage_offsets=(18, 18),
        cleavage_labels=("non-target strand", "target strand"),
        pam_interpretation="Native 5′-NNGRRT-3′ PAM immediately 3′ of the oriented protospacer.",
        guide_architecture="Select 21, 22 or 23 nt; the source study found strongest activity across that range.",
        on_target_method="Not calculated: no organism-agnostic validated SaCas9 activity model is applied.",
        off_target_method="Strict NNGRRT PAM plus mismatch-count and conservative PAM-proximal seed screening.",
        bulges_supported=False,
        base_editing_support="Not implemented; engineered SaCas9 editors require their own validated rules.",
        nickase_support="Not implemented; nickase mutation and paired-guide geometry are not inferred.",
        limitations=(
            "The cleavage boundary is represented as three bases upstream of PAM for the chosen guide length.",
            "The ten-base seed is a conservative screen and is not presented as a validated SaCas9 score.",
            "Engineered SaCas9 PAM variants such as KKH are not represented by this native rule.",
        ),
        references=(RAN_2015, TSAI_2015),
    ),
    "ascas12a-native-tttv": CrisprEffectorRule(
        rule_id="ascas12a-native-tttv",
        system="Type V CRISPR-Cas12a",
        crispr_class="Class 2",
        crispr_type="Type V-A",
        effector="AsCas12a (AsCpf1)",
        organism="Acidaminococcus sp. BV3L6",
        target_molecule="DNA",
        pam_iupac="TTTV",
        pam_side="5prime",
        guide_lengths=(23,),
        default_guide_length=23,
        seed_side="pam-proximal",
        seed_length=8,
        cleavage_offsets=(18, 23),
        cleavage_labels=("non-target strand", "target strand"),
        pam_interpretation="Canonical 5′-TTTV-3′ PAM immediately 5′ of the oriented protospacer; V = A, C or G.",
        guide_architecture="23 nt spacer; Cas12a direct-repeat sequence is not appended by CloneOne.",
        on_target_method="Not calculated: no cross-organism validated AsCas12a activity model is applied.",
        off_target_method="Strict TTTV PAM plus mismatch-count and conservative PAM-proximal seed screening.",
        bulges_supported=False,
        base_editing_support="Not implemented; Cas12a editor windows and enzyme variants require separate rules.",
        nickase_support="Not implemented; no nickase geometry is inferred.",
        limitations=(
            "Reported staggered cut boundaries are expected positions and may be heterogeneous in experimental contexts.",
            "The eight-base seed is a conservative computational screen informed by PAM-proximal sensitivity, not a validated score.",
            "Relaxed T-rich PAMs and engineered Cas12a variants are excluded.",
        ),
        references=(ZETSCHE_2015, KLEINSTIVER_2016, TSAI_2015),
    ),
    "lbcas12a-native-tttv": CrisprEffectorRule(
        rule_id="lbcas12a-native-tttv",
        system="Type V CRISPR-Cas12a",
        crispr_class="Class 2",
        crispr_type="Type V-A",
        effector="LbCas12a (LbCpf1)",
        organism="Lachnospiraceae bacterium ND2006",
        target_molecule="DNA",
        pam_iupac="TTTV",
        pam_side="5prime",
        guide_lengths=(23,),
        default_guide_length=23,
        seed_side="pam-proximal",
        seed_length=8,
        cleavage_offsets=(18, 23),
        cleavage_labels=("non-target strand", "target strand"),
        pam_interpretation="Canonical 5′-TTTV-3′ PAM immediately 5′ of the oriented protospacer; V = A, C or G.",
        guide_architecture="23 nt spacer; Cas12a direct-repeat sequence is not appended by CloneOne.",
        on_target_method="Not calculated: no cross-organism validated LbCas12a activity model is applied.",
        off_target_method="Strict TTTV PAM plus mismatch-count and conservative PAM-proximal seed screening.",
        bulges_supported=False,
        base_editing_support="Not implemented; Cas12a editor windows and enzyme variants require separate rules.",
        nickase_support="Not implemented; no nickase geometry is inferred.",
        limitations=(
            "Reported staggered cut boundaries are expected positions and may be heterogeneous in experimental contexts.",
            "The eight-base seed is a conservative computational screen informed by PAM-proximal sensitivity, not a validated score.",
            "Relaxed T-rich PAMs and engineered Cas12a variants are excluded.",
        ),
        references=(ZETSCHE_2015, KLEINSTIVER_2016, TSAI_2015),
    ),
}


def crispr_systems() -> tuple[str, ...]:
    return tuple(dict.fromkeys(rule.system for rule in EFFECTOR_RULES.values()))


def effector_rules(system: str | None = None) -> tuple[CrisprEffectorRule, ...]:
    rules = tuple(EFFECTOR_RULES.values())
    if system is None:
        return rules
    selected = tuple(rule for rule in rules if rule.system == system)
    if not selected:
        raise ValueError(f"No validated effector rule is available for: {system}")
    return selected


def get_effector_rule(rule_id: str) -> CrisprEffectorRule:
    try:
        return EFFECTOR_RULES[str(rule_id)]
    except KeyError as exc:
        raise KeyError(f"Unknown CRISPR effector rule: {rule_id}") from exc


def rule_catalog_manifest() -> dict[str, Any]:
    return {
        "release": RULE_CATALOG_RELEASE,
        "review_status": RULE_CATALOG_REVIEW_STATUS,
        "systems": list(crispr_systems()),
        "effectors": [rule.to_dict() for rule in effector_rules()],
        "unsupported": [
            "Cas13 and other RNA-targeting effectors",
            "base editors",
            "prime editors",
            "nickases and paired-nickase geometry",
            "engineered PAM variants",
            "bulge-aware off-target search",
        ],
    }


def effector_label(rule) -> str:
    """How the tools name an effector rule in a chooser, web and app alike."""
    return f"{rule.effector} · {rule.pam_iupac} · {rule.default_guide_length} nt default"
