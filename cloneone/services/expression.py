from __future__ import annotations
from dataclasses import dataclass, field
from typing import Any

# Transitional service layer: it calls the legacy scientific modules retained from
# the v1.6 workbench while presenting a stable API independent from Streamlit.
from expression_architecture import (
    donor_expression_transition, resolve_component, design_expression_construct,
)
from expression_tools import (
    PREFERRED, optimize_cds, optimize_disfavored_cds,
    expression_assessment, buffer_guidance,
    find_sites, RESTRICTION_SITES,
)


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


@dataclass
class ExpressionDesignResult:
    transition: dict
    design: Any
    optimization: Any
    assessment: dict
    buffer_guidance: list


def _components(specs, position, pref):
    out=[]
    for item in specs:
        out.append(resolve_component(
            item["name"], position, pref,
            item.get("protein_seq", ""), item.get("dna_seq", "")
        ))
    return out


def run_expression_design(req: ExpressionDesignRequest) -> ExpressionDesignResult:
    pref=PREFERRED[req.host_profile]
    transition=donor_expression_transition(req.donor_group, req.expression_host)
    n=_components(req.n_components,"N",pref)
    c=_components(req.c_components,"C",pref)
    design=design_expression_construct(
        req.target_cds, req.donor_group, req.expression_host, pref,
        five_prime_enabled=req.five_prime_enabled,
        rare_codon_mode=req.codon_strategy,
        n_components=n, c_components=c,
        start_codon_action=req.start_codon_action,
        native_stop_action=req.native_stop_action,
        final_stop_codon=req.final_stop_codon,
    )
    pre=design.preoptimization_cds
    lo,hi=req.target_gc
    if req.codon_strategy=="No codon changes":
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
    tag="His6" if any(x.get("name")=="His6" for x in req.n_components+req.c_components) else "None"
    buffers=buffer_guidance(assessment["properties"],assessment["tm_regions"],tag=tag)
    return ExpressionDesignResult(transition,design,opt,assessment,buffers)
