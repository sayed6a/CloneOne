
from __future__ import annotations

import re
from dataclasses import asdict, dataclass

from Bio.Seq import Seq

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

from cloneone.services.expression_hosts import HOST_CATALOG, resolve_host

# Compatibility view: the catalogue is the single recipient identity source.
EXPRESSION_HOSTS = {name: {"group": meta["group"], "system": meta["system"]}
                    for name, meta in HOST_CATALOG.items()}
EXPRESSION_HOSTS["Custom expression host"] = {"group":"Custom / unknown", "system":"custom"}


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
    start_codon_action:str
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

def donor_expression_transition(donor_group, expression_host, recipient=None):
    target=recipient or EXPRESSION_HOSTS.get(expression_host,{"group":"Custom / unknown","system":"custom"})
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
        "Donor and expression host are closely matched; early coding-region adaptation is optional and still requires sequence inspection."
        if not five_prime_required else
        f"Host transition detected ({donor_group} → {target_group}); 5′ expression adaptation is available."
    )
    return {
        "target_group":target_group,
        "target_system":target_system,
        "five_prime_required":five_prime_required,
        "explanation":explanation,
    }

def component_options_for_host(expression_host, position, recipient=None):
    group=(recipient or EXPRESSION_HOSTS.get(expression_host,{"group":"Custom / unknown"}))["group"]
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
        aa="".join(custom_aa.split()).upper()
        dna="".join(custom_dna.split()).upper()
        if set(aa)-set("ACDEFGHIKLMNPQRSTVWY") or set(dna)-set("ACGT"):
            raise ValueError(f"{name}: unsupported symbols must be resolved; none are silently deleted.")
        if not aa and not dna:
            raise ValueError(f"{name} requires a verified user-supplied amino-acid or DNA sequence.")
        if dna:
            if len(dna)%3:
                raise ValueError(f"{name}: custom DNA length must be divisible by 3.")
            translated=str(Seq(dna).translate())
            if "*" in translated:
                raise ValueError(f"{name}: a component must not contain translation stops.")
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
    start_codon_action="Keep original",
    native_stop_action="Keep native stop",
    final_stop_codon="Host preferred",
    recipient=None,
):
    """Assemble the coding architecture before synonymous optimization.

    Start-codon handling is deliberately separate from codon optimization. A first
    codon such as GTG is not a synonymous methionine codon under the standard
    translation table, so CloneOne only changes it to ATG when the user explicitly
    requests start-codon normalization.
    """
    target="".join(target_cds.split()).upper()
    if not target or len(target)%3 or set(target)-set("ACGT"):
        raise ValueError("Target CDS must contain A/C/G/T only and have length divisible by 3.")

    transition=donor_expression_transition(donor_group,expression_host,recipient)

    n_components=n_components or []
    c_components=c_components or []
    warnings=[]
    design_changes=[]

    # Target stop handling.
    target_protein=str(Seq(target).translate())
    native_stop_present=target_protein.endswith("*")
    coding_target=target[:-3] if native_stop_present else target
    target_protein_no_stop=str(Seq(coding_target).translate())
    if "*" in target_protein_no_stop:
        warnings.append("Target CDS contains an internal stop codon.")

    # A C-terminal component must be placed before the target's native stop codon.
    has_c_components=bool(c_components)
    remove_native=(native_stop_action=="Remove native stop")
    if has_c_components and native_stop_present and not remove_native:
        raise ValueError(
            "A C-terminal tag/component was selected while the target stop codon is still present. "
            "Enable 'Remove target stop codon before a C-terminal tag' first."
        )

    target_core=coding_target if (native_stop_present and remove_native) else target

    n_component_dna="".join(c.dna_seq for c in n_components)
    c_dna="".join(c.dna_seq for c in c_components)

    # Start codon belongs to the complete translated construct. When an N-terminal
    # fusion is added, the target's original initiator codon must not remain buried
    # at the tag/target junction. Move the chosen start to the 5' end of the fusion
    # unless the first supplied N-terminal component already begins with ATG.
    original_start=target_core[:3]
    n_start_prefix=""
    if n_components:
        if len(target_core)<3:
            raise ValueError("Target CDS is too short to define a start codon.")
        requested_start="ATG" if start_codon_action=="Use ATG" else original_start
        component_supplies_atg=n_component_dna.startswith("ATG")
        if start_codon_action=="Remove start" and not component_supplies_atg:
            # The GOI is to contribute no initiator: nothing is placed at the 5'
            # end of the fusion, so what is upstream in the vector must start it.
            requested_start=""
            warnings.append(
                "Start codon removal was requested and the N-terminal fusion does not begin with ATG: "
                "the completed fusion has no start codon of its own and the vector must supply one in frame."
            )
        if component_supplies_atg:
            effective_start="ATG"
            if start_codon_action=="Keep original" and original_start!="ATG":
                warnings.append(
                    f"The first N-terminal component already begins with ATG, so the completed fusion uses ATG "
                    f"instead of the target's original {original_start} start codon."
                )
        else:
            effective_start=requested_start
            n_start_prefix=effective_start

        # Remove the target initiator from the internal fusion junction. Its role is
        # now fulfilled by the 5' start codon of the complete N-terminal fusion.
        target_core=target_core[3:]
        n_dna=n_start_prefix+n_component_dna
        target_start=len(n_dna)
        design_changes.append({
            "start":0,
            "end":3,
            "position_1based":1,
            "category":"start_codon",
            "original":original_start,
            "final":effective_start,
            "reason":"translation start placed at the 5′ end of the N-terminal fusion; original target initiator removed from the internal junction",
            "protein_changed":True,
        })
        warnings.append(
            "N-terminal fusion selected: the translation start is placed at the 5′ end of the complete fusion and "
            "the target's original initiator codon is removed from the internal tag/target junction."
        )
    else:
        n_dna=""
        target_start=0
        # Explicit start-codon normalization for a target without an N-terminal fusion.
        if start_codon_action=="Remove start":
            if original_start in {"ATG","GTG","TTG","CTG"} and len(target_core)>=6:
                target_core=target_core[3:]
                design_changes.append({
                    "start":0,
                    "end":3,
                    "position_1based":1,
                    "category":"start_codon",
                    "original":original_start,
                    "final":"",
                    "reason":"start codon removed at the user's request; the construct supplies the initiator upstream",
                    "protein_changed":True,
                })
                warnings.append(
                    "Start codon removed from the GOI. The construct must supply an initiator upstream, in frame "
                    "with the gene: the vector's own ATG at the cloning site, or an N-terminal fusion."
                )
            else:
                warnings.append(
                    "Start-codon removal was requested, but the GOI does not begin with a start codon that can be "
                    "removed; the sequence was left as it is."
                )
        elif start_codon_action=="Use ATG" and len(target_core)>=3 and original_start!="ATG":
            target_core="ATG"+target_core[3:]
            design_changes.append({
                "start":0,
                "end":3,
                "position_1based":1,
                "category":"start_codon",
                "original":original_start,
                "final":"ATG",
                "reason":"start codon explicitly normalized to ATG",
                "protein_changed":str(Seq(original_start).translate()) != "M",
            })
            if original_start in {"GTG","TTG","CTG"}:
                warnings.append(
                    f"Start codon changed from {original_start} to ATG by user choice. Alternative start codons can be "
                    "context-dependent; verify the intended translation system/vector."
                )

    target_end=target_start+len(target_core)

    # Track component additions in final-sequence coordinates. A separately added
    # 5' start codon is not colored as part of the tag; it has its own start-codon
    # category in the sequence audit view.
    cursor=len(n_start_prefix)
    for c in n_components:
        design_changes.append({
            "start":cursor,"end":cursor+len(c.dna_seq),"position_1based":cursor+1,
            "category":"n_terminal_tag","original":"","final":c.dna_seq,
            "reason":f"added N-terminal component: {c.name}",
            "component":c.name,"protein_changed":True,
        })
        cursor += len(c.dna_seq)

    if native_stop_present and remove_native:
        # This position is an audit position. The removed bases are absent from the final sequence.
        design_changes.append({
            "start":target_start+len(target_core),
            "end":target_start+len(target_core),
            "position_1based":target_start+len(target_core)+1,
            "category":"stop_codon",
            "original":target[-3:],
            "final":"",
            "reason":"target stop codon removed before C-terminal extension/final stop handling",
            "protein_changed":False,
        })

    cursor=target_end
    for c in c_components:
        design_changes.append({
            "start":cursor,"end":cursor+len(c.dna_seq),"position_1based":cursor+1,
            "category":"c_terminal_tag","original":"","final":c.dna_seq,
            "reason":f"added C-terminal component: {c.name}",
            "component":c.name,"protein_changed":True,
        })
        cursor += len(c.dna_seq)

    pre=n_dna+target_core+c_dna

    # Final stop handling. The requested final stop applies to the completed construct.
    stop_codons=("TAA","TAG","TGA")
    if final_stop_codon in {"None","No stop codon"}:
        if pre.endswith(stop_codons):
            old=pre[-3:]
            design_changes.append({
                "start":len(pre)-3,"end":len(pre),"position_1based":len(pre)-2,
                "category":"stop_codon","original":old,"final":"",
                "reason":"final stop codon removed by user choice","protein_changed":False,
            })
            pre=pre[:-3]
    else:
        stop=preferred_map.get("*","TAA") if final_stop_codon=="Host preferred" else final_stop_codon
        if pre.endswith(stop_codons):
            old=pre[-3:]
            if old!=stop:
                design_changes.append({
                    "start":len(pre)-3,"end":len(pre),"position_1based":len(pre)-2,
                    "category":"stop_codon","original":old,"final":stop,
                    "reason":"final stop codon set for the completed construct","protein_changed":False,
                })
                pre=pre[:-3]+stop
        else:
            design_changes.append({
                "start":len(pre),"end":len(pre)+3,"position_1based":len(pre)+1,
                "category":"stop_codon","original":"","final":stop,
                "reason":"final stop codon added","protein_changed":False,
            })
            pre += stop

    protein=str(Seq(pre).translate())
    if "*" in protein[:-1]:
        warnings.append("Designed construct contains an internal stop codon.")

    if five_prime_enabled:
        design_changes.append({
            "start":target_start,"end":min(target_start+60,target_end),"position_1based":target_start+1,
            "category":"five_prime_adaptation","original":"","final":"",
            "reason":"early target coding region is eligible for host-fit codon changes",
            "protein_changed":False,
            "annotation_only":True,
        })

    return ConstructDesign(
        donor_group=donor_group,
        expression_host=expression_host,
        five_prime_required=transition["five_prime_required"],
        five_prime_enabled=five_prime_enabled,
        rare_codon_mode=rare_codon_mode,
        start_codon_action=start_codon_action,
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
