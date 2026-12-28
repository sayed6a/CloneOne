from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any

from Bio.Data import CodonTable
from Bio.Seq import Seq

# Transitional service layer: it calls the legacy scientific modules retained from
# the v1.6 workbench while presenting a stable API independent from Streamlit.
# `cloneone.legacy.expression_architecture` is imported inside the two functions
# that use it, not here, because importing it at module level is a cycle:
# `expression_architecture` needs `HOST_CATALOG` from
# `cloneone.services.expression_hosts`, and reaching that submodule executes
# `cloneone/services/__init__.py`, which imports this module, which would be
# back at `expression_architecture` while it is still half-executed. The cycle
# predates the move of the legacy modules into the package; what the move
# changed is that it stopped being hidden by the order imports happened to
# arrive in. Nothing outside this module imports these three names from here.
from cloneone.legacy.expression_tools import (
    PREFERRED,
    RESTRICTION_SITES,
    OptimizationResult,
    buffer_guidance,
    build_change_log,
    expression_assessment,
    find_sites,
    gc_percent,
    optimize_cds,
    optimize_disfavored_cds,
)
from cloneone.services.expression_host_analysis import EXPRESSION_GOALS, recipient_context_analysis
from cloneone.services.expression_hosts import resolve_host
from cloneone.services.expression_preflight import inspect_expression_input
from cloneone.services.protein_dna_design import design_dna_from_protein, load_codon_frequencies
from cloneone.services.protein_profiling import profile_protein_expression


@dataclass
class ExpressionDesignRequest:
    target_cds: str
    donor_group: str
    expression_host: str
    host_profile: str
    five_prime_enabled: bool = False
    codon_strategy: str = "Balanced optimization"
    n_components: list[dict[str, Any]] = field(default_factory=list)
    c_components: list[dict[str, Any]] = field(default_factory=list)
    start_codon_action: str = "Keep original"
    native_stop_action: str = "Keep native stop"
    final_stop_codon: str = "Host preferred"
    target_gc: tuple[int,int] = (40,65)
    avoid_sites: list[str] = field(default_factory=list)
    recipient: dict = field(default_factory=dict)
    source_record: dict | None = None
    codon_frequencies: dict | None = None


@dataclass
class ExpressionDesignResult:
    transition: dict
    design: Any
    optimization: Any
    assessment: dict
    buffer_guidance: list
    preflight: dict = field(default_factory=dict)


def _components(specs, position, pref):
    from cloneone.legacy.expression_architecture import resolve_component

    out=[]
    for item in specs:
        out.append(resolve_component(
            item["name"], position, pref,
            item.get("protein_seq", ""), item.get("dna_seq", "")
        ))
    return out


def run_expression_design(req: ExpressionDesignRequest) -> ExpressionDesignResult:
    recipient = resolve_host(req.expression_host)
    if recipient['status'] != 'resolved' and req.recipient.get('taxonomy'):
        recipient = resolve_host(req.expression_host, req.recipient.get('system'), taxonomy=req.recipient['taxonomy'])
    if recipient['status'] != 'resolved':
        raise ValueError('Validate the recipient host before expression design; no fallback profile is used.')
    if req.host_profile != recipient.get('profile', ''):
        raise ValueError('The codon profile does not match the validated recipient or its disclosed surrogate.')
    if recipient['genetic_code'] not in {1, 11}:
        raise ValueError('This host uses a different genetic code. Use the code-aware protein-to-DNA design before GOI assembly.')
    preflight = inspect_expression_input(req.target_cds, donor_group=req.donor_group,
        recipient=recipient, source_record=req.source_record)
    if preflight['blockers']:
        raise ValueError(' '.join(preflight['blockers']))
    frequencies = load_codon_frequencies(req.codon_frequencies, recipient['genetic_code']) if req.codon_frequencies else None
    if frequencies and frequencies['host'] != req.expression_host:
        raise ValueError('The supplied codon-frequency table must name this exact recipient.')
    pref=PREFERRED.get(req.host_profile)
    if not pref:
        # A deterministic codon is needed only to encode explicitly selected tags.
        # No host preference is inferred from this neutral encoding.
        table=CodonTable.unambiguous_dna_by_id[recipient['genetic_code']]
        pref={aa:sorted(c for c,a in table.forward_table.items() if a==aa)[0] for aa in set(table.forward_table.values())}
        pref['*']=sorted(table.stop_codons)[0]
    from cloneone.legacy.expression_architecture import (
        design_expression_construct,
        donor_expression_transition,
    )

    transition=donor_expression_transition(req.donor_group, req.expression_host, recipient)
    n=_components(req.n_components,"N",pref)
    c=_components(req.c_components,"C",pref)
    protein = str(Seq(req.target_cds).translate()).removesuffix('*')
    already = []
    for items, side in [(n, 'N'), (c, 'C')]:
        for item in list(items):
            n_match=protein.startswith(item.protein_seq) or (req.target_cds[:3].upper() in {'ATG','GTG','TTG'} and protein[1:].startswith(item.protein_seq))
            if item.protein_seq and (n_match if side == 'N' else protein.endswith(item.protein_seq)):
                items.remove(item)
                already.append(f'{item.name} already occurs at the {side} terminus; no duplicate component was added.')
    if n and any(x.kind == 'signal_peptide' for x in n) and preflight['profile']['features'].get('signal_peptide_candidate'):
        raise ValueError('An N-terminal signal/anchor candidate is already present. Select and validate the intended mature-product boundary before adding another secretion leader.')
    design=design_expression_construct(
        req.target_cds, req.donor_group, req.expression_host, pref,
        five_prime_enabled=req.five_prime_enabled,
        rare_codon_mode=req.codon_strategy,
        n_components=n, c_components=c,
        start_codon_action=req.start_codon_action,
        native_stop_action=req.native_stop_action,
        final_stop_codon=req.final_stop_codon,
        recipient=recipient,
    )
    pre=design.preoptimization_cds
    lo,hi=req.target_gc
    if not req.host_profile or frequencies:
        opt = _constraint_optimization(pre, req, recipient, frequencies)
    elif req.codon_strategy=="No codon changes":
        opt=optimize_cds(pre,req.host_profile,target_gc_low=lo,target_gc_high=hi,avoid_sites=[],strength="Conservative")
        opt.optimized=pre
        opt.changed_codons=0
        opt.optimized_gc=opt.original_gc
        opt.optimized_preferred_fraction=opt.original_preferred_fraction
        opt.protein_unchanged=True
        opt.changes=[]
        opt.removed_sites=[]
        opt.remaining_sites=find_sites(pre,sorted(set(RESTRICTION_SITES)|set(req.avoid_sites)))
        opt.warnings=[]
        if not lo<=opt.original_gc<=hi:
            opt.warnings.append('Unchanged sequence remains outside the selected overall GC range.')
        if any(name in req.avoid_sites for name,_,_ in opt.remaining_sites):
            opt.warnings.append('Selected restriction sites remain because No codon changes preserves the supplied CDS.')
    elif req.codon_strategy=="Replace disfavored codons only":
        opt=optimize_disfavored_cds(
            pre,req.host_profile,target_gc_low=lo,target_gc_high=hi,avoid_sites=req.avoid_sites,
            five_prime_codons=20 if req.five_prime_enabled else 0
        )
    else:
        strength="Aggressive" if req.codon_strategy=="Strong optimization" else "Balanced"
        opt=optimize_cds(pre,req.host_profile,target_gc_low=lo,target_gc_high=hi,avoid_sites=req.avoid_sites,strength=strength)
    assessment=expression_assessment(opt.protein,req.host_profile)
    assessment['recipient']=recipient
    assessment['preflight']=preflight
    designed_profile=profile_protein_expression(opt.protein.removesuffix('*'),
        domain=recipient['system'],origin=req.donor_group,host=recipient['name'])
    assessment['recipient_analysis']=recipient_context_analysis(designed_profile,recipient,req.donor_group,EXPRESSION_GOALS[0])
    opt.warnings.extend(already + [recipient['explanation']])
    tag="His6" if any(x.get("name")=="His6" for x in req.n_components+req.c_components) else "None"
    buffers=buffer_guidance(assessment["properties"],assessment["tm_regions"],tag=tag)
    return ExpressionDesignResult(transition,design,opt,assessment,buffers,preflight)


def _constraint_optimization(pre, req, recipient, frequencies):
    protein=str(Seq(pre).translate(table=recipient['genetic_code']))
    warnings=[]
    if req.codon_strategy == 'No codon changes':
        optimized=pre
    else:
        result=design_dna_from_protein(protein, host=req.expression_host,
            genetic_code=recipient['genetic_code'], add_stop=protein.endswith('*'),
            frequencies=frequencies, avoid_sites=req.avoid_sites, target_gc=req.target_gc,
            template_dna=pre)
        optimized=result['sequence']; warnings.extend(result['unresolved_constraints'])
    before=find_sites(pre, sorted(set(RESTRICTION_SITES)|set(req.avoid_sites)))
    after=find_sites(optimized, sorted(set(RESTRICTION_SITES)|set(req.avoid_sites)))
    changes=build_change_log(pre, optimized, protein, [x for x in before if x not in after], five_prime_codons=0)
    for change in changes:
        change['reason']='Supplied frequency table / selected sequence constraints' if frequencies else 'Selected sequence constraints; no host-frequency claim'
    if not req.target_gc[0] <= gc_percent(optimized) <= req.target_gc[1]:
        warnings.append('The resulting sequence remains outside the selected overall GC interval.')
    if any(x[0] in req.avoid_sites for x in after):
        warnings.append('Selected restriction sites remain in the resulting sequence.')
    warnings.append('Preferred-codon match is not calculated in this frequency/constraints mode.')
    opt=OptimizationResult(pre,optimized,protein,req.expression_host,len(changes),len(pre)//3,
        gc_percent(pre),gc_percent(optimized),0.0,0.0,str(Seq(optimized).translate(table=recipient['genetic_code']))==protein,
        warnings,[x for x in before if x not in after],after,changes)
    opt.preference_available=False
    return opt


# -- how a GOI optimization page presents its settings and results --------
#
# No Streamlit and no Qt: the workbench page and the Mac screen both call
# these, so the choices, the wording and the tables cannot drift.

START_CODON_ACTIONS = ("Keep original", "ATG as start", "Remove start codon")
# What the design engine calls each of them.
START_CODON_ENGINE_VALUES = {
    "Keep original": "Keep original",
    "ATG as start": "Use ATG",
    "Remove start codon": "Remove start",
}
CODON_STRATEGY_LABELS = (
    "Keep original codons",
    "Change poor-fit codons only",
    "Balanced optimization",
    "Strong optimization",
)
CODON_STRATEGIES = {
    "Keep original codons": "No codon changes",
    "Change poor-fit codons only": "Replace disfavored codons only",
    "Balanced optimization": "Balanced optimization",
    "Strong optimization": "Strong optimization",
}
FINAL_STOP_CHOICES = ("Host preferred", "TAA", "TAG", "TGA", "No stop codon")
DEFAULT_AVOID_SITES = (
    "NcoI",
    "NdeI",
    "EcoRI",
    "BamHI",
    "XhoI",
    "NheI",
    "HindIII",
    "BsaI",
    "BsmBI",
)
STRONG_OPTIMIZATION_WARNING = (
    "Strong optimization makes the largest synonymous change set and should be chosen "
    "deliberately rather than used as the default."
)
C_TAG_STOP_WARNING = (
    "A C-terminal tag/fusion requires removal of the GOI terminal stop codon before translation "
    "can continue into the tag."
)
N_TAG_START_NOTE = (
    "For an N-terminal fusion, the translation start belongs to the complete fusion and the GOI's "
    "original start is not duplicated internally."
)
ATG_ALREADY_PRESENT = (
    "GOI already begins with ATG. Selecting ATG as start will not add a second ATG."
)
START_REMOVED_NOTE = (
    "Removing the start codon leaves the GOI without an initiator of its own: whatever is "
    "upstream in the construct — the vector's own ATG at the cloning site, or an N-terminal "
    "fusion — must supply it, in frame."
)
NO_START_TO_REMOVE = (
    "The GOI does not begin with a start codon, so there is none to remove."
)
PROTEIN_CHANGED_ERROR = (
    "The final codon-optimization step changed the designed protein sequence. Do not use this "
    "sequence."
)
POOR_FIT_NOTE = (
    "'Poor-fit' uses CloneOne's host-preference heuristic; it is not a formal rare-codon "
    "frequency database."
)
RNA_IN_CDS_WARNING = (
    "RNA sequence or RNA-gene evidence was detected. GOI Optimization is the CDS expression "
    "workflow and will not optimize functional RNA. Use RNA Expression Cloning for rRNA, tRNA, "
    "snRNA, snoRNA and other RNA-expression designs."
)
OPTIMIZATION_METHOD_NOTE = (
    "Codon changes and expression assessments are deterministic, sequence-derived design aids. "
    "They do not establish expression, folding, toxicity, regulatory suitability or experimental "
    "success."
)
REPORT_NOTE = (
    "The report contains DNA FASTA, protein FASTA, PDF, modification log, JSON summary and "
    "optional purification guidance."
)


def avoidable_enzymes() -> list[str]:
    """The enzymes whose sites a designed gene can be asked to avoid.

    They are the ones the cloning tools can add a recognition site for, plus
    the Type IIS enzymes Golden Gate uses, so a site avoided while the gene is
    designed is a site that can still be used to clone it.
    """

    from cloneone.legacy.enzyme_data import TYPE_IIS, conventional_site_addition_names

    names = set(conventional_site_addition_names()) | set(TYPE_IIS) | set(RESTRICTION_SITES)
    return sorted(names, key=str.casefold)


def start_codon_engine_value(label: str) -> str:
    """The start-codon action the design engine expects, from the label shown."""

    return START_CODON_ENGINE_VALUES.get(str(label), "Keep original")


def codon_strategy_for(label: str) -> str:
    """The strategy name the design engine expects, from the label a page shows."""

    return CODON_STRATEGIES[label]


def cds_is_usable(sequence: str) -> bool:
    """True for an unambiguous A/C/G/T coding sequence whose length is a multiple of three."""

    sequence = str(sequence or "")
    return bool(sequence) and len(sequence) % 3 == 0 and all(base in "ACGT" for base in sequence)


# The initiator codons a bacterial or eukaryotic CDS may begin with.
START_CODONS = ("ATG", "GTG", "TTG", "CTG")


def has_terminal_stop(sequence: str) -> bool:
    return str(sequence or "").endswith(("TAA", "TAG", "TGA"))


def first_codon(sequence: str) -> str:
    sequence = str(sequence or "")
    return sequence[:3] if len(sequence) >= 3 else "—"


def start_codon_note(sequence: str, action: str = "") -> str:
    """What to say about the GOI's own first codon, for the action chosen."""

    if not sequence:
        return ""
    codon = first_codon(sequence)
    if action == "Remove start codon":
        return START_REMOVED_NOTE if codon in START_CODONS else NO_START_TO_REMOVE
    if codon == "ATG":
        return ATG_ALREADY_PRESENT
    return (
        f"The GOI starts with {codon}, not ATG. Choose ATG as start only when that is intended "
        "for the expression construct."
    )


def protein_property_metrics(assessment: dict) -> list[tuple[str, str]]:
    """The four protein numbers shown beside an optimized GOI."""

    properties = assessment["properties"]
    return [
        ("Protein length", f"{properties.get('length_aa', 0)} aa"),
        ("Molecular weight", f"{properties.get('molecular_weight_kDa', 0):.2f} kDa"),
        ("Theoretical pI", f"{properties.get('theoretical_pI', 0):.2f}"),
        ("GRAVY", f"{properties.get('gravy', 0):.3f}"),
    ]


def expression_risk_rows(assessment: dict) -> list[dict[str, str]]:
    return [
        {"Check": check, "Level": level, "Interpretation": interpretation}
        for check, level, interpretation in assessment["risks"]
    ]


def buffer_guidance_rows(guidance) -> list[dict[str, str]]:
    return [
        {"Parameter": parameter, "Starting suggestion": suggestion, "Rationale": rationale}
        for parameter, suggestion, rationale in guidance or []
    ]


def optimization_metric_rows(design, optimization) -> list[dict[str, object]]:
    """The before-and-after numbers of one optimization run."""

    return [
        {
            "Measure": "Designed CDS before optimization (bp)",
            "Value": len(design.preoptimization_cds),
        },
        {"Measure": "Final CDS (bp)", "Value": len(optimization.optimized)},
        {"Measure": "GC before optimization (%)", "Value": round(optimization.original_gc, 2)},
        {"Measure": "GC final (%)", "Value": round(optimization.optimized_gc, 2)},
        {
            "Measure": "Codons changed",
            "Value": f"{optimization.changed_codons}/{optimization.total_codons}",
        },
        {
            "Measure": "Protein preserved during codon optimization",
            "Value": bool(optimization.protein_unchanged),
        },
    ]
