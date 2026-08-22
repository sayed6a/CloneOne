
from __future__ import annotations
from dataclasses import dataclass, asdict
from Bio.Seq import Seq
import re

DONOR_GROUPS = [
    "Bacterium",
    "Bacteriophage",
    "Cyanophage",
    "Virus",
    "Fungus",
    "Yeast",
    "Alga",
    "Plant",
    "Insect",
    "Mammal",
    "Other eukaryote",
    "Custom / unknown",
]

EXPRESSION_HOSTS = {
    "E. coli BL21(DE3)": {"group":"Bacterium","system":"prokaryotic"},
    "E. coli K-12": {"group":"Bacterium","system":"prokaryotic"},
    "Bacillus subtilis": {"group":"Bacterium","system":"prokaryotic"},
    "Saccharomyces cerevisiae": {"group":"Yeast","system":"eukaryotic"},
    "Komagataella phaffii": {"group":"Yeast","system":"eukaryotic"},
    "Sf9 / Sf21": {"group":"Insect","system":"eukaryotic"},
    "High Five": {"group":"Insect","system":"eukaryotic"},
    "HEK293": {"group":"Mammal","system":"eukaryotic"},
    "CHO": {"group":"Mammal","system":"eukaryotic"},
    "Custom expression host": {"group":"Custom / unknown","system":"custom"},
}

# Short, commonly used peptide tags / cleavage sites are represented as amino-acid strings.
# Longer fusion proteins are user-supplied unless a verified sequence is curated later.
COMPONENT_LIBRARY = {
    "None":{"kind":"none","position":"either","aa":"","host_groups":"all","source_note":"No component."},
    "His6":{"kind":"affinity_tag","position":"either","aa":"HHHHHH","host_groups":"all",
            "source_note":"Generic polyhistidine tag; exact DNA is host-optimized by CloneOne."},
    "His8":{"kind":"affinity_tag","position":"either","aa":"HHHHHHHH","host_groups":"all",
            "source_note":"Generic polyhistidine tag; exact DNA is host-optimized by CloneOne."},
    "FLAG":{"kind":"epitope_tag","position":"either","aa":"DYKDDDDK","host_groups":"all",
            "source_note":"Short peptide tag. Exact placement should be checked experimentally."},
    "HA":{"kind":"epitope_tag","position":"either","aa":"YPYDVPDYA","host_groups":"all",
          "source_note":"Short peptide tag."},
    "Myc":{"kind":"epitope_tag","position":"either","aa":"EQKLISEEDL","host_groups":"all",
           "source_note":"Short peptide tag."},
    "Strep-tag II":{"kind":"affinity_tag","position":"either","aa":"WSHPQFEK","host_groups":"all",
                    "source_note":"Short affinity tag."},
    "Twin-Strep":{"kind":"affinity_tag","position":"either","aa":"WSHPQFEKGGGSGGGSGGSAWSHPQFEK",
                  "host_groups":"all","source_note":"Two Strep-tag II motifs separated by a flexible linker."},
    "TEV site":{"kind":"protease_site","position":"either","aa":"ENLYFQG","host_groups":"all",
                "source_note":"TEV protease recognition sequence; cleavage behavior depends on context."},
    "HRV 3C site":{"kind":"protease_site","position":"either","aa":"LEVLFQGP","host_groups":"all",
                   "source_note":"HRV 3C protease recognition sequence."},
    "Flexible linker (GGGGS)x2":{"kind":"linker","position":"either","aa":"GGGGSGGGGS","host_groups":"all",
                                 "source_note":"Generic flexible Gly/Ser linker."},
    "pelB signal peptide":{"kind":"signal_peptide","position":"N","aa":"",
                           "host_groups":["Bacterium"],
                           "requires_user_sequence":True,
                           "source_note":"N-terminal E. coli periplasmic targeting signal. requires a user-supplied/verified sequence before assembly."},
    "GST":{"kind":"fusion_protein","position":"either","aa":"",
           "host_groups":"all","requires_user_sequence":True,
           "source_note":"GST sequence depends on the selected expression vector/source; user-supplied verified sequence required."},
    "SUMO":{"kind":"fusion_protein","position":"either","aa":"",
            "host_groups":"all","requires_user_sequence":True,
            "source_note":"SUMO fusion sequence is source/vector-specific; user-supplied verified sequence required."},
    "MBP":{"kind":"fusion_protein","position":"either","aa":"",
           "host_groups":["Bacterium"],"requires_user_sequence":True,
           "source_note":"MBP fusion sequence is vector/source-specific; user-supplied verified sequence required."},
    "Yeast secretion leader":{"kind":"signal_peptide","position":"N","aa":"",
                              "host_groups":["Yeast"],"requires_user_sequence":True,
                              "source_note":"Select an experimentally validated yeast secretion leader; exact sequence is user-supplied."},
    "Mammalian secretion leader":{"kind":"signal_peptide","position":"N","aa":"",
                                  "host_groups":["Mammal"],"requires_user_sequence":True,
                                  "source_note":"Exact secretion leader is construct-specific; user-supplied verified sequence required."},
    "Insect secretion leader":{"kind":"signal_peptide","position":"N","aa":"",
                               "host_groups":["Insect"],"requires_user_sequence":True,
                               "source_note":"Exact secretion leader is construct-specific; user-supplied verified sequence required."},
}

@dataclass
class ArchitectureComponent:
    name:str
    position:str
    kind:str
    protein_seq:str
    dna_seq:str
    source_note:str

@dataclass
class ConstructDesign:
    donor_group:str
    expression_host:str
    five_prime_required:bool
    five_prime_enabled:bool
    rare_codon_mode:str
    native_stop_action:str
    final_stop_codon:str
    n_components:list
    c_components:list
    preoptimization_cds:str
    preoptimization_protein:str
    target_start:int
    target_end:int
    design_changes:list
    warnings:list

def donor_expression_transition(donor_group, expression_host):
    target=EXPRESSION_HOSTS.get(expression_host,{"group":"Custom / unknown","system":"custom"})
    target_group=target["group"]
    target_system=target["system"]

    donor_prok = donor_group in {"Bacterium","Bacteriophage","Cyanophage"}
    donor_euk = donor_group in {"Fungus","Yeast","Alga","Plant","Insect","Mammal","Other eukaryote"}
    target_prok = target_system=="prokaryotic"
    target_euk = target_system=="eukaryotic"

    # Same broad system => 5' transition adaptation is locked OFF by default.
    same_broad_system=(donor_prok and target_prok) or (donor_euk and target_euk)
    same_group=(donor_group==target_group)

    five_prime_required = not (same_broad_system and same_group)
    if donor_group=="Custom / unknown" or target_system=="custom":
        five_prime_required=True

    explanation=(
        "Donor and expression host are closely matched; 5′ host-transition adaptation is locked off by default."
        if not five_prime_required else
        f"Host transition detected ({donor_group} → {target_group}); 5′ expression adaptation is available."
    )
    return {
        "target_group":target_group,
        "target_system":target_system,
        "five_prime_required":five_prime_required,
        "explanation":explanation,
    }

def component_options_for_host(expression_host, position):
    group=EXPRESSION_HOSTS.get(expression_host,{"group":"Custom / unknown"})["group"]
    names=[]
    for name,meta in COMPONENT_LIBRARY.items():
        if name=="None":
            continue
        if meta.get("position") not in {"either",position}:
            continue
        allowed=meta.get("host_groups","all")
        if allowed=="all" or group in allowed:
            names.append(name)
    return names

def aa_to_dna(aa_seq, preferred_map):
    dna=[]
    for aa in aa_seq:
        if aa not in preferred_map:
            raise ValueError(f"No codon available for amino acid {aa!r}.")
        dna.append(preferred_map[aa])
    return "".join(dna)

def resolve_component(name, position, preferred_map, custom_aa="", custom_dna=""):
    meta=COMPONENT_LIBRARY[name]
    if meta.get("requires_user_sequence"):
        aa=re.sub(r"[^ACDEFGHIKLMNPQRSTVWY]","",custom_aa.upper())
        dna=re.sub(r"[^ACGT]","",custom_dna.upper())
        if not aa and not dna:
            raise ValueError(f"{name} requires a verified user-supplied amino-acid or DNA sequence.")
        if dna:
            if len(dna)%3:
                raise ValueError(f"{name}: custom DNA length must be divisible by 3.")
            translated=str(Seq(dna).translate())
            if "*" in translated:
                translated=translated.replace("*","")
            if aa and translated!=aa:
                raise ValueError(f"{name}: custom DNA translation does not match supplied protein sequence.")
            aa=translated
        else:
            dna=aa_to_dna(aa,preferred_map)
    else:
        aa=meta.get("aa","")
        dna=aa_to_dna(aa,preferred_map) if aa else ""
    return ArchitectureComponent(
        name=name,position=position,kind=meta["kind"],protein_seq=aa,dna_seq=dna,
        source_note=meta.get("source_note","")
    )

def design_expression_construct(
    target_cds,
    donor_group,
    expression_host,
    preferred_map,
    five_prime_enabled=False,
    rare_codon_mode="Balanced optimization",
    n_components=None,
    c_components=None,
    native_stop_action="Keep if no C-terminal component",
    final_stop_codon="Host preferred",
):
    target=re.sub(r"[^ACGT]","",target_cds.upper())
    if not target or len(target)%3:
        raise ValueError("Target CDS must contain A/C/G/T only and have length divisible by 3.")

    transition=donor_expression_transition(donor_group,expression_host)
    if not transition["five_prime_required"]:
        five_prime_enabled=False

    n_components=n_components or []
    c_components=c_components or []
    warnings=[]
    design_changes=[]

    # Target stop handling
    target_protein=str(Seq(target).translate())
    native_stop_present=target_protein.endswith("*")
    coding_target=target[:-3] if native_stop_present else target
    target_protein_no_stop=str(Seq(coding_target).translate())

    if "*" in target_protein_no_stop:
        warnings.append("Target CDS contains an internal stop codon.")

    has_c_components=bool(c_components)
    remove_native=False
    if native_stop_action=="Remove native stop":
        remove_native=True
    elif native_stop_action=="Keep native stop":
        remove_native=False
    elif native_stop_action=="Keep if no C-terminal component":
        remove_native=has_c_components

    if native_stop_present and remove_native:
        design_changes.append({
            "start":len(coding_target),
            "end":len(target),
            "position_1based":len(coding_target)+1,
            "category":"stop_codon",
            "original":target[-3:],
            "final":"",
            "reason":"native stop codon removed for final expression architecture",
            "protein_changed":False,
        })
        target_core=coding_target
    else:
        target_core=target

    if has_c_components and native_stop_present and not remove_native:
        warnings.append("C-terminal components are present but the native stop codon was retained; downstream components will not be translated.")

    n_dna="".join(c.dna_seq for c in n_components)
    c_dna="".join(c.dna_seq for c in c_components)

    target_start=len(n_dna)
    target_end=target_start+len(target_core)

    # Track component additions as design changes.
    cursor=0
    for c in n_components:
        design_changes.append({
            "start":cursor,"end":cursor+len(c.dna_seq),"position_1based":cursor+1,
            "category":"tag","original":"","final":c.dna_seq,"reason":f"added N-terminal component: {c.name}",
            "component":c.name,"protein_changed":True,
        })
        cursor += len(c.dna_seq)

    cursor=target_end
    for c in c_components:
        design_changes.append({
            "start":cursor,"end":cursor+len(c.dna_seq),"position_1based":cursor+1,
            "category":"tag","original":"","final":c.dna_seq,"reason":f"added C-terminal component: {c.name}",
            "component":c.name,"protein_changed":True,
        })
        cursor += len(c.dna_seq)

    pre=n_dna+target_core+c_dna

    # Add final stop when requested/needed.
    if final_stop_codon!="None":
        if final_stop_codon=="Host preferred":
            stop=preferred_map.get("*","TAA")
        else:
            stop=final_stop_codon
        if not pre.endswith(("TAA","TAG","TGA")):
            design_changes.append({
                "start":len(pre),"end":len(pre)+3,"position_1based":len(pre)+1,
                "category":"stop_codon","original":"","final":stop,
                "reason":"final translation stop added","protein_changed":False,
            })
            pre += stop

    protein=str(Seq(pre).translate())
    if "*" in protein[:-1]:
        warnings.append("Pre-optimization construct contains an internal stop codon.")

    if five_prime_enabled:
        design_changes.append({
            "start":0,"end":min(60,len(pre)),"position_1based":1,
            "category":"five_prime_adaptation","original":"","final":"",
            "reason":"5′ host-transition adaptation enabled for the early coding region",
            "protein_changed":False,
            "annotation_only":True,
        })

    return ConstructDesign(
        donor_group=donor_group,
        expression_host=expression_host,
        five_prime_required=transition["five_prime_required"],
        five_prime_enabled=five_prime_enabled,
        rare_codon_mode=rare_codon_mode,
        native_stop_action=native_stop_action,
        final_stop_codon=final_stop_codon,
        n_components=[asdict(c) for c in n_components],
        c_components=[asdict(c) for c in c_components],
        preoptimization_cds=pre,
        preoptimization_protein=protein,
        target_start=target_start,
        target_end=target_end,
        design_changes=design_changes,
        warnings=warnings,
    )
