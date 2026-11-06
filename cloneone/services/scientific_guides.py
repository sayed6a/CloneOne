"""Versioned, source-linked educational catalogs for CloneOne Stage 9.

The catalog contains application reference data only.  It is immutable, rebuilt
in memory on import, and never stores user searches or selections.
"""

from __future__ import annotations

import csv
import io
import json
from collections.abc import Iterable
from dataclasses import asdict, dataclass
from typing import Any

GUIDE_CATALOG_RELEASE = "2026.08.29-r1"
GUIDE_CATALOG_SCHEMA_VERSION = "1"
GUIDE_CATALOG_REVIEW_STATUS = "source-linked; pending independent scientific review"

CLONING = "Cloning Strategy Guide"
INTEGRATION = "Genome Integration Guide"
CRISPR = "CRISPR-Cas System Guide"
GUIDE_TYPES = (CLONING, INTEGRATION, CRISPR)


@dataclass(frozen=True)
class GuideReference:
    source_id: str
    citation: str
    url: str
    supports: str
    source_role: str = "primary research"


@dataclass(frozen=True)
class GuideArticle:
    article_id: str
    guide_type: str
    title: str
    category: str
    summary: str
    principle: str
    components: tuple[str, ...]
    workflow: tuple[str, ...]
    use_cases: tuple[str, ...]
    advantages: tuple[str, ...]
    limitations: tuple[str, ...]
    facts: tuple[tuple[str, str], ...]
    validation: tuple[str, ...]
    references: tuple[GuideReference, ...]
    compatible_tools: tuple[str, ...] = ()
    warning: str = "Educational planning information only; verify the design and protocol experimentally."
    version: str = "1"

    @property
    def fact_map(self) -> dict[str, str]:
        return dict(self.facts)

    def to_dict(self) -> dict[str, Any]:
        data = asdict(self)
        data["components"] = list(self.components)
        data["workflow"] = list(self.workflow)
        data["use_cases"] = list(self.use_cases)
        data["advantages"] = list(self.advantages)
        data["limitations"] = list(self.limitations)
        data["facts"] = dict(self.facts)
        data["validation"] = list(self.validation)
        data["compatible_tools"] = list(self.compatible_tools)
        data["references"] = [asdict(reference) for reference in self.references]
        return data


def _ref(source_id: str, citation: str, url: str, supports: str, role: str = "primary research") -> GuideReference:
    return GuideReference(source_id, citation, url, supports, role)


COHEN_1973 = _ref("doi:10.1073/pnas.70.11.3240", "Cohen et al. (1973), PNAS 70:3240–3244", "https://doi.org/10.1073/pnas.70.11.3240", "Restriction-enzyme cleavage and ligase-mediated recombinant plasmid construction.")
MARCHUK_1991 = _ref("doi:10.1093/nar/19.5.1154", "Marchuk et al. (1991), Nucleic Acids Research 19:1154", "https://doi.org/10.1093/nar/19.5.1154", "Direct cloning of PCR products through terminal A/T complementarity.")
GIBSON_2009 = _ref("doi:10.1038/nmeth.1318", "Gibson et al. (2009), Nature Methods 6:343–345", "https://doi.org/10.1038/nmeth.1318", "Isothermal assembly of overlapping DNA molecules.")
ENGLER_2008 = _ref("doi:10.1371/journal.pone.0003647", "Engler et al. (2008), PLOS ONE 3:e3647", "https://doi.org/10.1371/journal.pone.0003647", "Type IIS restriction-ligation assembly and scar control.")
ENGLER_2009 = _ref("doi:10.1371/journal.pone.0005553", "Engler et al. (2009), PLOS ONE 4:e5553", "https://doi.org/10.1371/journal.pone.0005553", "One-pot ordered assembly of multiple modules.")
HARTLEY_2000 = _ref("doi:10.1101/gr.143000", "Hartley et al. (2000), Genome Research 10:1788–1795", "https://doi.org/10.1101/gr.143000", "Site-specific recombination cloning with Gateway att sites.")
ASLANIDIS_1990 = _ref("doi:10.1093/nar/18.20.6069", "Aslanidis and de Jong (1990), Nucleic Acids Research 18:6069–6074", "https://doi.org/10.1093/nar/18.20.6069", "Ligation-independent cloning with designed complementary ends.")
ZHU_2007 = _ref("pmid:17907578", "Zhu et al. (2007), BioTechniques 43:354–359", "https://pubmed.ncbi.nlm.nih.gov/17907578/", "In-Fusion homologous-overlap cloning.")
SHUMAN_1994 = _ref("pmid:7798275", "Shuman (1994), Journal of Biological Chemistry 269:32678–32684", "https://pubmed.ncbi.nlm.nih.gov/7798275/", "Topoisomerase I covalent DNA joining used by TOPO cloning.")
MA_1987 = _ref("doi:10.1016/0378-1119(87)90376-3", "Ma et al. (1987), Gene 58:201–216", "https://doi.org/10.1016/0378-1119(87)90376-3", "Assembly of DNA molecules by homologous recombination in yeast.")
CATCH_2015 = _ref("doi:10.1038/ncomms9101", "Jiang et al. (2015), Nature Communications 6:8101", "https://doi.org/10.1038/ncomms9101", "Cas9-assisted targeting of chromosome segments for cloning.")
DATSENKO_2000 = _ref("doi:10.1073/pnas.120163297", "Datsenko and Wanner (2000), PNAS 97:6640–6645", "https://doi.org/10.1073/pnas.120163297", "Lambda Red recombination for targeted bacterial chromosome modification.")
RIED_1987 = _ref("pmid:3319780", "Ried and Collmer (1987), Gene 57:239–246", "https://pubmed.ncbi.nlm.nih.gov/3319780/", "sacB counterselection for allelic exchange.")
GROTH_2000 = _ref("doi:10.1073/pnas.090527097", "Groth et al. (2000), PNAS 97:5995–6000", "https://doi.org/10.1073/pnas.090527097", "phiC31 integrase-mediated site-specific integration.")
CHOI_2006 = _ref("doi:10.1038/nprot.2006.24", "Choi and Schweizer (2006), Nature Protocols 1:153–161", "https://doi.org/10.1038/nprot.2006.24", "Site-specific mini-Tn7 chromosome insertion in bacteria.")
HOCKEMEYER_2009 = _ref("doi:10.1038/nbt.1562", "Hockemeyer et al. (2009), Nature Biotechnology 27:851–857", "https://doi.org/10.1038/nbt.1562", "Targeted integration at AAVS1 in human pluripotent stem cells.")
BEVAN_1984 = _ref("doi:10.1093/nar/12.22.8711", "Bevan (1984), Nucleic Acids Research 12:8711–8721", "https://doi.org/10.1093/nar/12.22.8711", "Agrobacterium binary-vector system for plant transformation.")
MARINELLI_2008 = _ref("doi:10.1371/journal.pone.0003957", "Marinelli et al. (2008), PLOS ONE 3:e3957", "https://doi.org/10.1371/journal.pone.0003957", "Bacteriophage recombineering of electroporated DNA.")
JIANG_2013 = _ref("doi:10.1038/nbt.2508", "Jiang et al. (2013), Nature Biotechnology 31:233–239", "https://doi.org/10.1038/nbt.2508", "CRISPR-assisted genome editing in bacteria.")
FRASER_1996 = _ref("doi:10.1111/j.1365-2583.1996.tb00048.x", "Fraser et al. (1996), Insect Molecular Biology 5:141–151", "https://doi.org/10.1111/j.1365-2583.1996.tb00048.x", "piggyBac transposon mobility in insect cells.")
SCHRODER_2002 = _ref("doi:10.1016/S0092-8674(02)00864-4", "Schröder et al. (2002), Cell 110:521–529", "https://doi.org/10.1016/S0092-8674(02)00864-4", "Lentiviral integration-site distribution in the human genome.")

JINEK_2012 = _ref("doi:10.1126/science.1225829", "Jinek et al. (2012), Science 337:816–821", "https://doi.org/10.1126/science.1225829", "RNA-guided Cas9 DNA cleavage.")
HSU_2013 = _ref("doi:10.1038/nbt.2647", "Hsu et al. (2013), Nature Biotechnology 31:827–832", "https://doi.org/10.1038/nbt.2647", "SpCas9 targeting specificity and mismatch effects.")
RAN_2015 = _ref("doi:10.1038/nature14299", "Ran et al. (2015), Nature 520:186–191", "https://doi.org/10.1038/nature14299", "SaCas9 genome-editing activity and PAM definition.")
ZETSCHE_2015 = _ref("doi:10.1016/j.cell.2015.09.038", "Zetsche et al. (2015), Cell 163:759–771", "https://doi.org/10.1016/j.cell.2015.09.038", "Cas12a/Cpf1 crRNA architecture, T-rich PAM and staggered DNA cleavage.")
KLEINSTIVER_2016 = _ref("doi:10.1038/nbt.3620", "Kleinstiver et al. (2016), Nature Biotechnology 34:869–874", "https://doi.org/10.1038/nbt.3620", "Genome-wide Cas12a targeting specificity.")
ABUDAYYEH_2016 = _ref("doi:10.1126/science.aaf5573", "Abudayyeh et al. (2016), Science 353:aaf5573", "https://doi.org/10.1126/science.aaf5573", "Cas13a/C2c2 RNA-guided RNA targeting.")
SMARGON_2017 = _ref("doi:10.1016/j.molcel.2016.12.023", "Smargon et al. (2017), Molecular Cell 65:618–630", "https://doi.org/10.1016/j.molcel.2016.12.023", "Cas13b RNA targeting and flanking-site preferences.")
KONERMANN_2018 = _ref("doi:10.1016/j.cell.2018.02.033", "Konermann et al. (2018), Cell 173:665–676", "https://doi.org/10.1016/j.cell.2018.02.033", "Cas13d compact RNA targeting and transcript knockdown.")
MAKAROVA_2025 = _ref("doi:10.1038/s41564-025-02180-8", "Makarova et al. (2025), Nature Microbiology", "https://doi.org/10.1038/s41564-025-02180-8", "Current evolutionary classification: two classes, seven types and 46 subtypes.", "classification review")


def _article(article_id: str, guide_type: str, title: str, category: str, summary: str, principle: str, *, components: Iterable[str], workflow: Iterable[str], use_cases: Iterable[str], advantages: Iterable[str], limitations: Iterable[str], facts: dict[str, str], validation: Iterable[str], references: Iterable[GuideReference], compatible_tools: Iterable[str] = (), warning: str | None = None) -> GuideArticle:
    return GuideArticle(
        article_id, guide_type, title, category, summary, principle,
        tuple(components), tuple(workflow), tuple(use_cases), tuple(advantages),
        tuple(limitations), tuple(facts.items()), tuple(validation), tuple(references),
        tuple(compatible_tools), warning or "Educational planning information only; verify the design and protocol experimentally.",
    )


def _cloning_articles() -> tuple[GuideArticle, ...]:
    common_validation = ("Confirm both junctions by sequencing.", "Verify construct size and topology with an orthogonal assay.")
    return (
        _article("cloning-restriction-ligation", CLONING, "Restriction–ligation cloning", "Restriction based", "Digest vector and insert with compatible enzymes, then join with DNA ligase.", "Restriction endonucleases create defined ends; ligase seals compatible DNA termini.", components=("Vector and insert DNA", "Compatible restriction enzymes", "DNA ligase"), workflow=("Map unique sites and internal conflicts.", "Plan compatible ends and orientation.", "Digest, purify, ligate and screen."), use_cases=("Single-fragment subcloning", "Transfers between vectors with suitable sites"), advantages=("Simple, established and inexpensive", "Exact junctions can be predicted"), limitations=("Requires suitable sites", "Background from undigested/self-ligated vector is possible"), facts={"Insert number/size":"Usually one or a few inserts; capacity depends on vector, fragment quality and workflow.", "Sequence constraints":"Selected restriction sites must be unique or intentionally retained.", "Scar outcome":"Restriction-site sequence commonly remains at the junction."}, validation=common_validation, references=(COHEN_1973,), compatible_tools=("Restriction Mapper", "Design Primers", "Design Plasmid")),
        _article("cloning-directional-restriction", CLONING, "Directional restriction cloning", "Restriction based", "Use two different non-compatible ends to constrain insert orientation.", "Distinct enzyme-generated ends reduce vector recircularization and force one insert orientation.", components=("Vector and insert DNA", "Two compatible enzyme pairs", "DNA ligase"), workflow=("Choose two unique flanking sites.", "Check buffer and methylation constraints.", "Digest, ligate and verify orientation."), use_cases=("Expression constructs", "Orientation-sensitive cassettes"), advantages=("Strong orientation control", "Lower compatible-end vector background"), limitations=("Two acceptable unique sites are required", "Sequential digests may be needed"), facts={"Insert number/size":"Typically one insert; practical size is vector- and preparation-dependent.", "Sequence constraints":"Both sites must be absent from protected internal sequence.", "Scar outcome":"One restriction-site-derived sequence at each junction is typical."}, validation=common_validation, references=(COHEN_1973,), compatible_tools=("Restriction Mapper", "Design Primers", "Design Plasmid")),
        _article("cloning-ta", CLONING, "TA cloning", "End compatibility", "Capture PCR products carrying terminal 3′ A overhangs in a T-overhang vector.", "Single-base A/T complementarity supports ligation without a designed restriction site.", components=("A-tailed PCR product", "T-overhang vector", "DNA ligase where required"), workflow=("Confirm polymerase end behavior.", "Prepare or obtain compatible vector.", "Ligate/topoisomerase-capture and screen both orientations."), use_cases=("Rapid PCR-product capture", "Intermediate sequencing clones"), advantages=("No internal restriction-site requirement", "Minimal primer additions"), limitations=("Usually non-directional", "Insert ends and polymerase errors require sequencing"), facts={"Insert number/size":"Normally one PCR product; efficiency declines with difficult or poor-quality amplicons.", "Sequence constraints":"Requires compatible terminal A/T chemistry.", "Scar outcome":"No restriction scar, although terminal bases and vector context remain."}, validation=common_validation, references=(MARCHUK_1991,), compatible_tools=("Design Primers", "Plasmid Mapper")),
        _article("cloning-blunt", CLONING, "Blunt-end cloning", "End compatibility", "Join flush-ended DNA fragments without cohesive overhangs.", "Ligase seals base-paired blunt termini, with no sequence-specific overhang.", components=("Blunt-ended vector", "Blunt-ended insert", "DNA ligase"), workflow=("Generate and verify blunt ends.", "Reduce vector background.", "Ligate and screen orientation."), use_cases=("Fragments lacking convenient cohesive sites", "End-polished DNA"), advantages=("No overhang sequence constraint", "Any blunt end can join another"), limitations=("Non-directional", "Often less efficient and higher-background than cohesive-end assembly"), facts={"Insert number/size":"Usually one insert; performance is concentration and fragment dependent.", "Sequence constraints":"No overhang constraint, but termini must be ligatable.", "Scar outcome":"Potentially seamless if intended blunt boundaries are exact."}, validation=common_validation, references=(COHEN_1973,), compatible_tools=("Design Primers", "Plasmid Mapper")),
        _article("cloning-gibson", CLONING, "Gibson assembly", "Homology based", "Join overlapping DNA fragments in a single isothermal reaction.", "Exonuclease exposes complementary overlaps, polymerase fills gaps and ligase seals nicks.", components=("Linear vector and fragments", "Designed terminal overlaps", "Exonuclease/polymerase/ligase mix"), workflow=("Choose ordered junctions and overlaps.", "Generate fragments with accurate overlaps.", "Assemble, transform and screen complete junction set."), use_cases=("Seamless assembly", "Multi-fragment constructs", "Large construct reconstruction"), advantages=("No restriction-site requirement at junctions", "Flexible ordered multi-fragment assembly"), limitations=("Repeated overlaps can misassemble", "Efficiency depends on fragment quality, overlap design and complexity"), facts={"Insert number/size":"Supports multi-fragment and large-DNA assembly, but no universal maximum should be inferred from one report.", "Sequence constraints":"Unique, compatible overlaps are required; repeats complicate assignment.", "Scar outcome":"Seamless at correctly designed native junctions."}, validation=common_validation + ("Sequence every assembled junction, not only the outer boundaries.",), references=(GIBSON_2009,), compatible_tools=("Design Primers", "Design Plasmid", "Plasmid Mapper")),
        _article("cloning-golden-gate", CLONING, "Golden Gate assembly", "Type IIS assembly", "Use Type IIS enzymes and ligase to assemble ordered parts through designed overhangs.", "Type IIS cleavage outside recognition sites permits user-defined junction overhangs and removal of recognition sites from the product.", components=("Domesticated parts", "Type IIS enzyme", "DNA ligase", "Destination vector"), workflow=("Assign unique junction overhangs.", "Check/remove conflicting sites.", "Cycle digestion/ligation and screen full assembly."), use_cases=("Modular multi-part assembly", "Reusable part libraries"), advantages=("Ordered one-pot assembly", "Recognition sites can disappear from final junctions"), limitations=("Internal Type IIS sites require redesign or accommodation", "Overhang fidelity and part stoichiometry matter"), facts={"Insert number/size":"Designed for multiple ordered parts; demonstrated part counts are not universal maxima.", "Sequence constraints":"Chosen Type IIS sites and junction overhangs must be compatible with every part.", "Scar outcome":"Can be scarless at native junctions; designed fusion scars may remain."}, validation=common_validation + ("Confirm part order and all fusion junctions.",), references=(ENGLER_2008, ENGLER_2009), compatible_tools=("Restriction Mapper", "Design Primers", "Design Plasmid")),
        _article("cloning-gateway", CLONING, "Gateway recombination cloning", "Site-specific recombination", "Transfer inserts between entry and destination vectors through att-site recombination.", "Phage-lambda-derived recombination proteins exchange DNA segments flanked by compatible att sites.", components=("Entry clone", "Destination vector", "Appropriate recombination enzyme mix"), workflow=("Create or obtain att-flanked entry clone.", "Choose reading-frame-compatible destination.", "Perform transfer and verify junctions/expression context."), use_cases=("Moving one insert across vector panels", "High-throughput expression-clone generation"), advantages=("Reusable entry clones", "Directional, standardized transfer"), limitations=("Proprietary reagent ecosystem may apply", "att-derived junction sequences can affect fusion context"), facts={"Insert number/size":"Usually one entry cassette per transfer unless a multi-site system is explicitly used.", "Sequence constraints":"Correct att-site identity, order and reading frame are required.", "Scar outcome":"att-derived recombination sequences remain."}, validation=common_validation, references=(HARTLEY_2000,), compatible_tools=("Design Primers", "Design Plasmid")),
        _article("cloning-in-fusion", CLONING, "In-Fusion / homologous-overlap cloning", "Homology based", "Join linearized vector and inserts through short homologous terminal overlaps.", "Processed homologous ends anneal and are repaired after transformation according to the selected implementation.", components=("Linearized vector", "Overlap-bearing insert(s)", "Method-specific enzyme mix"), workflow=("Design unique terminal overlaps.", "Generate clean vector and insert fragments.", "Assemble, transform and verify junctions."), use_cases=("Seamless subcloning", "One or several inserts"), advantages=("Flexible junctions", "No restriction site need at the join"), limitations=("Product-specific instructions vary", "Repeat-rich overlaps can be ambiguous"), facts={"Insert number/size":"One or multiple fragments depending on implementation; do not assume a universal capacity.", "Sequence constraints":"Accurate homologous overlaps and a linear vector are required.", "Scar outcome":"Seamless when overlaps reproduce the intended junction."}, validation=common_validation, references=(ZHU_2007,), compatible_tools=("Design Primers", "Design Plasmid")),
        _article("cloning-lic", CLONING, "Ligation-independent cloning (LIC)", "Homology based", "Create complementary single-stranded vector and insert ends that anneal without in-vitro ligase.", "Controlled exonuclease/polymerase treatment exposes designed complementary tails.", components=("LIC-prepared vector", "Overlap-bearing insert", "Method-specific end-processing reagents"), workflow=("Design compatible non-palindromic tails.", "Prepare matching vector/insert ends.", "Anneal, transform and verify."), use_cases=("Protein-expression cloning", "Directional seamless insertion"), advantages=("No ligase step", "Directional junctions can be designed"), limitations=("End processing must be controlled", "Vector system and tails must match"), facts={"Insert number/size":"Commonly one insert; capacity is system dependent.", "Sequence constraints":"Compatible LIC tails are mandatory.", "Scar outcome":"May be seamless or leave designed tail-derived residues."}, validation=common_validation, references=(ASLANIDIS_1990,), compatible_tools=("Design Primers", "Design Plasmid")),
        _article("cloning-topo", CLONING, "TOPO cloning", "Topoisomerase mediated", "Capture compatible DNA ends with vector-bound topoisomerase I.", "Covalently bound topoisomerase transfers the vector phosphodiester linkage to an incoming DNA end.", components=("Method-compatible TOPO vector", "Compatible PCR product or DNA fragment"), workflow=("Match insert-end chemistry to vector format.", "Combine using the product-specific workflow.", "Screen orientation and sequence."), use_cases=("Rapid PCR-product capture", "Entry-clone construction"), advantages=("Fast and no added ligase", "Low-complexity setup"), limitations=("Vector format and licensing/cost constraints", "Some formats are non-directional"), facts={"Insert number/size":"Normally one insert; practical limits are product dependent.", "Sequence constraints":"Insert end chemistry must match the selected TOPO vector.", "Scar outcome":"Vector/end-design dependent; no universal scar claim."}, validation=common_validation, references=(SHUMAN_1994,), compatible_tools=("Design Primers", "Plasmid Mapper")),
        _article("cloning-yeast-hr", CLONING, "Yeast homologous-recombination assembly", "In-vivo homology based", "Co-transform overlapping fragments for assembly by yeast homologous recombination.", "Yeast repair machinery recombines shared terminal homology into a maintained construct.", components=("Yeast host", "Overlapping fragments", "Selectable yeast-compatible vector context"), workflow=("Design unambiguous overlaps.", "Co-transform fragments into an appropriate strain.", "Recover and validate complete construct."), use_cases=("Multi-fragment assembly", "Large DNA construction", "Yeast-compatible constructs"), advantages=("Uses efficient yeast recombination", "Can assemble complex constructs"), limitations=("Requires yeast handling and recovery", "Repeats can drive unintended rearrangements"), facts={"Insert number/size":"Supports multi-fragment/large constructs; outcome depends strongly on design and host.", "Sequence constraints":"Sufficient unique terminal homology is required.", "Scar outcome":"Seamless at native homologous junctions."}, validation=common_validation + ("Check for rearrangement across repeat-rich regions.",), references=(MA_1987,), compatible_tools=("Design Primers", "Design Plasmid", "Plasmid Mapper")),
        _article("cloning-recombineering", CLONING, "Recombineering-assisted cloning", "Recombination engineering", "Use phage-derived homologous-recombination functions to modify or retrieve DNA in vivo.", "Recombination proteins promote exchange between a substrate and homologous chromosomal or episomal DNA.", components=("Recombineering-competent host", "Homology-bearing substrate", "Selection or screening design"), workflow=("Define exact target and homology boundaries.", "Choose selection/counterselection or screen.", "Recover and verify intended and unintended changes."), use_cases=("BAC or large-clone modification", "Targeted retrieval or replacement"), advantages=("No convenient restriction sites required", "Targets large resident DNA molecules"), limitations=("Host/system dependent", "Background and unintended recombination require careful screening"), facts={"Insert number/size":"Targets range from small edits to larger cassettes; system-specific efficiency governs feasibility.", "Sequence constraints":"Target-specific homology and a compatible recombination system are required.", "Scar outcome":"Scarless or marker-bearing depending on donor/selection design."}, validation=common_validation, references=(DATSENKO_2000,), compatible_tools=("Design Primers", "Plasmid Mapper")),
        _article("cloning-crispr-assisted", CLONING, "CRISPR-assisted cloning", "Targeted DNA capture", "Use programmable nuclease cleavage to release or enrich a defined DNA segment for downstream assembly/capture.", "Guide-directed cleavage creates planned boundaries without depending on naturally positioned restriction sites.", components=("Target DNA", "Validated nuclease/guide system", "Compatible capture or assembly vector"), workflow=("Define target boundaries and verify guide uniqueness.", "Model cleavage and capture junctions.", "Capture and comprehensively verify the clone."), use_cases=("Targeted capture of long genomic segments", "Difficult boundaries lacking restriction sites"), advantages=("Programmable target boundaries", "Can complement homology-based assembly"), limitations=("Guide and nuclease behavior add failure modes", "Not equivalent to routine guide editing in CloneOne"), facts={"Insert number/size":"Reported for large genomic segments, but source demonstrations are not a universal capacity guarantee.", "Sequence constraints":"Supported PAMs, unique targets and compatible capture junctions are required.", "Scar outcome":"Depends on cleavage repair and downstream assembly design."}, validation=common_validation, references=(CATCH_2015,), compatible_tools=("CRISPR-Cas Guide RNA and PAM Finder", "Design Primers", "Plasmid Mapper"), warning="Educational planning only. CloneOne does not simulate laboratory DNA capture efficiency or establish biosafety suitability."),
    )


def _integration_articles() -> tuple[GuideArticle, ...]:
    common_validation = ("Confirm both integration junctions.", "Verify copy number and absence/presence of residual backbone as appropriate.", "Test genotype and phenotype independently.")
    return (
        _article("integration-allelic-exchange", INTEGRATION, "Bacterial allelic exchange / suicide vector", "Bacteria", "Replace a chromosomal allele through homologous crossover with a non-replicating delivery vector.", "Homology arms drive one or two crossover events; selection and counterselection distinguish intermediate and resolved states.", components=("Non-replicating or conditionally replicating vector", "Two homology arms", "Selection/counterselection scheme"), workflow=("Define intended allele and flanking homology.", "Plan first-crossover selection and resolution.", "Screen both desired and parental resolutions."), use_cases=("Markerless bacterial deletions or replacements",), advantages=("Can create precise markerless changes",), limitations=("Species/strain compatibility varies", "Counterselection can produce escape mutants"), facts={"Suitable organisms":"Bacteria with a compatible delivery and recombination system.", "Selection/counterselection":"Positive selection followed by sacB or another validated counterselection where appropriate.", "Homology requirements":"Two target-specific arms; required length is organism and system dependent.", "Common failure points":"Vector replication, counterselection escape, single-crossover retention and unintended resolution."}, validation=common_validation, references=(RIED_1987,), compatible_tools=("Design Primers", "Design Plasmid")),
        _article("integration-lambda-red", INTEGRATION, "Lambda Red recombineering", "Bacteria", "Use phage Lambda recombination proteins to integrate a homologous linear donor into bacterial DNA.", "Exo, Beta and Gam activities support recombination of electroporated linear substrates in compatible bacterial hosts.", components=("Compatible Lambda Red expression system", "Linear donor with homology", "Selection or sensitive screen"), workflow=("Design donor and homology boundaries.", "Induce the compatible recombination system.", "Recover candidates and verify locus plus off-target genotype."), use_cases=("E. coli gene disruption", "Targeted cassette insertion"), advantages=("Direct linear-DNA editing", "Shorter homology than classic allelic exchange may be usable in validated contexts"), limitations=("Host and induction dependent", "Selection scars may remain unless separately resolved"), facts={"Suitable organisms":"Best established in E. coli and adapted systems; compatibility must be verified.", "Selection/counterselection":"Commonly selectable cassettes; optional later marker removal.", "Homology requirements":"Target-specific donor homology; do not assume one universal arm length.", "Common failure points":"Low competent-cell quality, wrong target boundaries, donor degradation and background resistance."}, validation=common_validation, references=(DATSENKO_2000,), compatible_tools=("Design Primers", "Plasmid Mapper")),
        _article("integration-integrase", INTEGRATION, "Site-specific integrase systems", "Multiple organisms", "Insert cargo by recombination between defined attachment sites.", "A cognate recombinase recognizes attachment sites and catalyses directional DNA integration, sometimes with additional directionality factors for reversal.", components=("Validated integrase system", "Cognate attachment sites", "Cargo and target contexts"), workflow=("Confirm attachment-site identity and orientation.", "Define cargo and expression context.", "Verify junctions, copy number and off-target integration."), use_cases=("Defined landing pads", "Stable transgene integration"), advantages=("Predictable junction identity at a validated target", "Can be efficient in diverse hosts"), limitations=("Pseudo-sites and host-context effects are possible", "Excision directionality differs by system"), facts={"Suitable organisms":"Bacteria and engineered eukaryotic cells, depending on integrase and target site.", "Selection/counterselection":"Often positive selection; marker removal requires an independent design.", "Homology requirements":"No long homology arms, but exact cognate attachment sites are essential.", "Common failure points":"Incorrect site orientation, pseudo-site integration, cargo rearrangement and variable expression."}, validation=common_validation, references=(GROTH_2000,), compatible_tools=("Design Primers", "Design Plasmid")),
        _article("integration-transposon", INTEGRATION, "Transposon integration", "Bacteria / insect cells", "Use a transposase to mobilize a cargo bounded by compatible transposon ends.", "The transposase recognizes terminal elements and inserts the cargo into genomic target sites with system-specific preferences.", components=("Cargo flanked by transposon ends", "Compatible transposase source", "Selection/screening system"), workflow=("Choose a host-validated transposon.", "Separate transposase from cargo when required.", "Map insertion site, copy number and cargo integrity."), use_cases=("Stable insertion", "Mutagenesis libraries", "Insect-cell engineering with validated piggyBac systems"), advantages=("Does not require target-specific homology", "Can support efficient stable insertion"), limitations=("Insertion position/copy number may be variable", "Remobilization and insertion bias are system specific"), facts={"Suitable organisms":"Bacteria or insect/eukaryotic cells only with a host-validated transposon system.", "Selection/counterselection":"Positive selection is common; counterselection is implementation dependent.", "Homology requirements":"None; terminal transposon elements and transposase compatibility are required.", "Common failure points":"Multiple insertions, cargo truncation, biased loci and continued transposase activity."}, validation=common_validation, references=(CHOI_2006, FRASER_1996), compatible_tools=("Design Primers", "Design Plasmid")),
        _article("integration-yeast-hr", INTEGRATION, "Yeast homologous integration", "Yeast", "Integrate a cassette at a chosen yeast locus using endogenous homologous recombination.", "A linear donor recombines with homologous chromosomal flanks.", components=("Linear donor cassette", "Target-specific homology arms", "Selection or screen"), workflow=("Choose locus and exact boundaries.", "Design donor and selection/marker-removal logic.", "Verify both junctions, copy number and phenotype."), use_cases=("Gene tagging", "Promoter replacement", "Stable pathway integration"), advantages=("Precise targetable integration", "Multi-fragment construction can be combined with integration"), limitations=("Strain ploidy and locus accessibility matter", "Repeated homology may cause rearrangement"), facts={"Suitable organisms":"Saccharomyces and other yeast with validated homologous-recombination workflows.", "Selection/counterselection":"Auxotrophic or drug selection; recyclable markers where validated.", "Homology requirements":"Target-specific arms; necessary length varies by species and design.", "Common failure points":"Wrong-locus recombination, mixed alleles in polyploids, tandem copies and rearrangements."}, validation=common_validation, references=(MA_1987,), compatible_tools=("Design Primers", "Design Plasmid")),
        _article("integration-mammalian-safe-harbor", INTEGRATION, "Mammalian HDR / safe-harbor targeting", "Mammalian cell lines", "Direct a donor to a characterized locus using targeted cleavage and homology-directed repair.", "A nuclease-induced break can stimulate donor-templated repair; safe-harbor claims are cell-type and application specific.", components=("Validated target nuclease/guide", "Homology donor", "Cell-compatible delivery and selection plan"), workflow=("Justify locus and cell context.", "Design guide and donor without conflating activity with safety.", "Verify alleles, copy number, backbone absence and expression stability."), use_cases=("Stable transgene insertion", "Reporter or engineered cell-line generation"), advantages=("Defined target locus", "Potentially controlled expression context"), limitations=("HDR efficiency and cellular responses vary", "A named safe harbor is not universally safe"), facts={"Suitable organisms":"Validated mammalian cell lines; not a clinical recommendation.", "Selection/counterselection":"Positive enrichment/selection is common; clonal isolation may be needed.", "Homology requirements":"Target-specific donor arms and locus-specific design.", "Common failure points":"Indels on non-integrated alleles, concatemer/backbone insertion, mixed clones and off-target editing."}, validation=common_validation, references=(HOCKEMEYER_2009,), compatible_tools=("CRISPR-Cas Guide RNA and PAM Finder", "Design Primers", "Design Plasmid"), warning="Research-planning information only. CloneOne does not assess clinical safety, cell-line suitability or regulatory acceptability."),
        _article("integration-plant-t-dna", INTEGRATION, "Agrobacterium T-DNA integration", "Plants", "Deliver DNA between T-DNA border sequences from Agrobacterium into plant cells.", "Virulence functions transfer border-defined T-DNA, which may integrate into the plant genome.", components=("Binary vector with T-DNA borders", "Compatible Agrobacterium strain", "Plant transformation and selection system"), workflow=("Place cargo within validated borders.", "Match vector/strain to plant workflow.", "Regenerate/select and characterize insertion structure."), use_cases=("Stable plant transformation", "Transient expression where separately designed"), advantages=("Established binary-vector architecture",), limitations=("Copy number and integration structure can vary", "Plant species/genotype and tissue workflow matter"), facts={"Suitable organisms":"Plant species with an established Agrobacterium transformation method.", "Selection/counterselection":"Plant-selectable marker or marker-free screen as validated.", "Homology requirements":"No target homology for conventional T-DNA integration.", "Common failure points":"Backbone transfer, truncated borders, multiple/rearranged copies and regeneration artifacts."}, validation=common_validation, references=(BEVAN_1984,), compatible_tools=("Design Primers", "Design Plasmid")),
        _article("integration-phage-bred", INTEGRATION, "Bacteriophage recombineering (BRED)", "Bacteriophages", "Co-electroporate phage DNA and a homologous substrate into recombineering-capable bacteria.", "Bacterial recombination functions generate mixed primary plaques containing engineered phage genomes.", components=("Purified phage DNA", "Homologous donor substrate", "Compatible recombineering host"), workflow=("Define phage target and donor homology.", "Recover primary plaques in the compatible host.", "Screen, purify and reverify independent plaques."), use_cases=("Targeted bacteriophage deletion, insertion or replacement"), advantages=("Can engineer phages without convenient selection",), limitations=("Primary plaques may be mixed", "Host/phage compatibility and essential genes constrain recovery"), facts={"Suitable organisms":"Bacteriophages recoverable in a compatible bacterial recombineering host.", "Selection/counterselection":"May use PCR screening rather than selectable markers.", "Homology requirements":"Target-specific donor homology is required.", "Common failure points":"Mixed plaques, nonviable edits, wild-type carryover and incorrect host range."}, validation=common_validation, references=(MARINELLI_2008,), compatible_tools=("Design Primers", "Plasmid Mapper")),
        _article("integration-crispr-assisted", INTEGRATION, "CRISPR-assisted genome integration", "Multiple organisms", "Combine guide-directed cleavage with a donor and a host repair pathway to enrich targeted integration.", "Programmable cleavage creates selection pressure for repair, but repair outcome is governed by the organism/cell context and donor design.", components=("Host-supported CRISPR effector/guide", "Donor DNA", "Validated delivery, selection and repair context"), workflow=("Select only a host-supported effector and repair route.", "Design target, donor and blocking changes where justified.", "Characterize every target allele and unintended insertion."), use_cases=("Bacterial editing", "Targeted eukaryotic integration research"), advantages=("Programmable target selection", "Can enrich desired recombination"), limitations=("Cleavage can be lethal or mutagenic", "Guide nomination does not prove editing outcome"), facts={"Suitable organisms":"Only organisms/cells with an experimentally validated effector, delivery and repair workflow.", "Selection/counterselection":"May be cleavage-based, marker-based or both.", "Homology requirements":"Required for HDR/recombineering donors; alternative repair routes differ.", "Common failure points":"Escape mutations, donor-independent repair, off-target cleavage and unintended donor insertion."}, validation=common_validation, references=(JIANG_2013, HOCKEMEYER_2009), compatible_tools=("CRISPR-Cas Guide RNA and PAM Finder", "Design Primers", "Design Plasmid")),
        _article("integration-viral-vector-profile", INTEGRATION, "Integrating viral-vector profile", "Eukaryotic viral vectors", "Use an integrating viral-vector system only with platform-specific biosafety, cargo and insertion-profile review.", "Reverse-transcribed or vector-derived DNA may integrate through virus-specific machinery; integration is not targeted solely by the transfer-vector sequence.", components=("Complete validated vector system", "Transfer construct", "Appropriate containment and cell system"), workflow=("Review vector generation and biosafety requirements.", "Treat insertion profile and copy number as experimental variables.", "Map integrations and test stability/function."), use_cases=("Stable research-cell modification where a validated vector platform is justified"), advantages=("Can provide efficient delivery and stable expression in supported cell types",), limitations=("Insertional effects, cargo limits and packaging/helper requirements", "CloneOne does not design or certify a complete viral-vector system"), facts={"Suitable organisms":"Supported eukaryotic research cells under an institutionally approved vector workflow.", "Selection/counterselection":"Platform and application dependent.", "Homology requirements":"Not typically target-homology directed for conventional integrating lentiviral vectors.", "Common failure points":"Variable copy number, insertional effects, rearranged cargo and incomplete packaging-system assessment."}, validation=common_validation, references=(SCHRODER_2002,), compatible_tools=("Design Primers", "Plasmid Mapper"), warning="High-level educational comparison only. CloneOne does not provide viral production instructions or certify biosafety."),
    )


def _crispr_articles() -> tuple[GuideArticle, ...]:
    common_validation = ("Sequence the target locus and all relevant alleles.", "Measure activity and specificity experimentally in the intended biological context.")
    return (
        _article("crispr-spcas9", CRISPR, "Streptococcus pyogenes Cas9 (SpCas9)", "Class 2 · Type II-A", "A widely used RNA-guided DNA endonuclease with an NGG PAM in the native rule supported by CloneOne.", "An sgRNA directs Cas9 to complementary double-stranded DNA adjacent to a compatible PAM; HNH and RuvC nuclease domains cleave opposing strands.", components=("SpCas9", "crRNA:tracrRNA or sgRNA", "DNA target with native NGG PAM"), workflow=("Define the biological target.", "Nominate strict native-PAM guides.", "Experimentally evaluate activity, specificity and repair outcome."), use_cases=("DNA knockout/editing research", "Targeted DNA cleavage", "CRISPR-assisted integration"), advantages=("Extensively studied", "Many established research workflows"), limitations=("PAM limits target placement", "Mismatch tolerance and off-target behavior are context dependent"), facts={"Class/type":"Class 2, Type II-A", "Effector":"SpCas9", "Target molecule":"Double-stranded DNA", "PAM/PFS":"Native CloneOne rule: 3′ NGG PAM", "Guide architecture":"crRNA plus tracrRNA or fused sgRNA; CloneOne reports the spacer only.", "Targeting mechanism":"RNA–DNA complementarity plus PAM recognition.", "Cleavage pattern":"Predominantly blunt double-strand break near three bases upstream of PAM; heterogeneous ends can occur.", "Off-target considerations":"Mismatch position/number, PAM, chromatin and delivery context matter; CloneOne's local mismatch screen is not genome-wide safety validation."}, validation=common_validation, references=(JINEK_2012, HSU_2013, MAKAROVA_2025), compatible_tools=("CRISPR-Cas Guide RNA and PAM Finder",)),
        _article("crispr-sacas9", CRISPR, "Staphylococcus aureus Cas9 (SaCas9)", "Class 2 · Type II-A", "A smaller Cas9 ortholog with a more restrictive native PAM rule supported by CloneOne.", "A guide RNA directs SaCas9 to PAM-adjacent double-stranded DNA for double-strand cleavage.", components=("SaCas9", "Compatible guide RNA", "DNA target with native NNGRRT PAM"), workflow=("Confirm SaCas9 is appropriate for the delivery context.", "Nominate strict NNGRRT guides.", "Validate cleavage and specificity experimentally."), use_cases=("DNA editing where compact effector size is useful",), advantages=("Smaller coding sequence than SpCas9",), limitations=("More restrictive PAM", "Do not transfer SpCas9 scoring assumptions directly"), facts={"Class/type":"Class 2, Type II-A", "Effector":"SaCas9", "Target molecule":"Double-stranded DNA", "PAM/PFS":"Native CloneOne rule: 3′ NNGRRT PAM", "Guide architecture":"SaCas9-compatible crRNA/tracrRNA or sgRNA.", "Targeting mechanism":"RNA–DNA complementarity plus SaCas9 PAM recognition.", "Cleavage pattern":"Cas9-family double-strand cleavage near the PAM-proximal end of the protospacer.", "Off-target considerations":"SaCas9-specific PAM and mismatch evidence are required; CloneOne does not provide a validated activity score."}, validation=common_validation, references=(RAN_2015, MAKAROVA_2025), compatible_tools=("CRISPR-Cas Guide RNA and PAM Finder",)),
        _article("crispr-as-lb-cas12a", CRISPR, "Acidaminococcus / Lachnospiraceae Cas12a", "Class 2 · Type V-A", "Cas12a effectors use a T-rich 5′ PAM and a crRNA, producing staggered DNA cleavage.", "Cas12a recognizes a 5′ PAM, processes/uses a crRNA and cleaves both DNA strands through a RuvC-centered mechanism.", components=("AsCas12a or LbCas12a", "Compatible crRNA", "DNA target with native TTTV PAM"), workflow=("Choose the exact ortholog.", "Nominate strict native TTTV sites.", "Validate activity, specificity and repair junctions."), use_cases=("DNA editing with T-rich PAM placement", "Multiplex crRNA-array research"), advantages=("Distinct PAM space from Cas9", "Staggered cleavage and compact crRNA architecture"), limitations=("Ortholog rules and temperature/context effects differ", "Cas9 guide assumptions are not interchangeable"), facts={"Class/type":"Class 2, Type V-A", "Effector":"AsCas12a or LbCas12a (treated as separate native rules by the finder)", "Target molecule":"Double-stranded DNA", "PAM/PFS":"Native CloneOne rule: 5′ TTTV PAM", "Guide architecture":"Cas12a crRNA; no tracrRNA is required.", "Targeting mechanism":"5′ PAM recognition followed by RNA–DNA pairing.", "Cleavage pattern":"Staggered double-strand cleavage with ortholog/context-dependent product distributions.", "Off-target considerations":"PAM, mismatch position, ortholog and cellular context matter; bulges and non-canonical PAMs are outside CloneOne's finder."}, validation=common_validation, references=(ZETSCHE_2015, KLEINSTIVER_2016, MAKAROVA_2025), compatible_tools=("CRISPR-Cas Guide RNA and PAM Finder",)),
        _article("crispr-cas13a", CRISPR, "Cas13a", "Class 2 · Type VI-A", "An RNA-guided RNA-targeting effector; CloneOne presents it for education but does not design Cas13 guides.", "A crRNA directs Cas13a to complementary single-stranded RNA, activating HEPN-domain target cleavage and context-dependent collateral RNA cleavage in vitro or in some systems.", components=("A validated Cas13a ortholog", "Ortholog-compatible crRNA", "RNA target"), workflow=("Choose an ortholog and application-specific evidence base.", "Account for transcript isoforms and RNA accessibility.", "Validate target and collateral effects experimentally."), use_cases=("RNA detection research", "RNA knockdown/editing-platform research"), advantages=("Targets RNA without permanent genomic change",), limitations=("Ortholog-specific rules", "Collateral effects and cellular activity are context dependent"), facts={"Class/type":"Class 2, Type VI-A", "Effector":"Cas13a", "Target molecule":"Single-stranded RNA", "PAM/PFS":"No DNA PAM; PFS preferences are ortholog/context specific and not implemented by CloneOne.", "Guide architecture":"Cas13a-specific direct repeat plus spacer crRNA.", "Targeting mechanism":"crRNA-directed RNA recognition activates HEPN RNase domains.", "Cleavage pattern":"Target RNA cleavage; collateral RNase activity can occur depending on system/context.", "Off-target considerations":"Transcript isoforms, abundance, RNA structure, partial complementarity and collateral effects require empirical evaluation."}, validation=common_validation, references=(ABUDAYYEH_2016, MAKAROVA_2025), warning="Educational only. CloneOne Stage 9 does not implement Cas13 guide design or RNA off-target prediction."),
        _article("crispr-cas13b", CRISPR, "Cas13b", "Class 2 · Type VI-B", "An RNA-guided RNA nuclease family with ortholog-specific flanking preferences; no CloneOne design rule is enabled.", "Cas13b uses a crRNA to recognize and cleave complementary RNA through HEPN nuclease domains.", components=("A validated Cas13b ortholog", "Compatible crRNA", "RNA target"), workflow=("Select ortholog-specific evidence.", "Model transcript context without assuming a universal PFS.", "Validate activity and unintended RNA effects."), use_cases=("RNA knockdown and detection research"), advantages=("RNA-level targeting",), limitations=("PFS and guide rules vary", "No native CloneOne finder support"), facts={"Class/type":"Class 2, Type VI-B", "Effector":"Cas13b", "Target molecule":"Single-stranded RNA", "PAM/PFS":"No DNA PAM; reported flanking preferences are ortholog specific.", "Guide architecture":"Cas13b-specific crRNA direct repeat and spacer.", "Targeting mechanism":"crRNA-directed RNA recognition and HEPN-dependent cleavage.", "Cleavage pattern":"Target and context-dependent collateral RNA cleavage.", "Off-target considerations":"RNA structure, partial matches, transcript context and collateral activity are not captured by DNA-guide models."}, validation=common_validation, references=(SMARGON_2017, MAKAROVA_2025), warning="Educational only. CloneOne Stage 9 does not implement Cas13 guide design or RNA off-target prediction."),
        _article("crispr-cas13d", CRISPR, "Cas13d", "Class 2 · Type VI-D", "A compact RNA-targeting Cas13 family used in transcript knockdown research; no CloneOne design rule is enabled.", "A Cas13d-compatible crRNA directs the HEPN-containing effector to RNA targets.", components=("A validated Cas13d ortholog", "Compatible crRNA", "RNA target"), workflow=("Choose exact ortholog and transcript.", "Account for isoforms and target accessibility.", "Measure knockdown, specificity and collateral effects."), use_cases=("Transcript knockdown", "RNA-targeting research"), advantages=("Compact effector", "RNA targeting without direct genome cleavage"), limitations=("Activity and collateral behavior are context dependent", "No native CloneOne finder support"), facts={"Class/type":"Class 2, Type VI-D", "Effector":"Cas13d", "Target molecule":"Single-stranded RNA", "PAM/PFS":"No DNA PAM; do not infer a universal PFS.", "Guide architecture":"Cas13d-specific direct repeat and spacer crRNA.", "Targeting mechanism":"crRNA-directed RNA recognition and HEPN nuclease activation.", "Cleavage pattern":"RNA cleavage with context-dependent collateral behavior.", "Off-target considerations":"Transcript isoforms, expression, structure and partial matches require RNA-specific experimental validation."}, validation=common_validation, references=(KONERMANN_2018, MAKAROVA_2025), warning="Educational only. CloneOne Stage 9 does not implement Cas13 guide design or RNA off-target prediction."),
    )


_ARTICLES = _cloning_articles() + _integration_articles() + _crispr_articles()


def guide_articles(guide_type: str | None = None) -> tuple[GuideArticle, ...]:
    if guide_type is None:
        return _ARTICLES
    if guide_type not in GUIDE_TYPES:
        raise ValueError(f"Unknown guide type: {guide_type}")
    return tuple(article for article in _ARTICLES if article.guide_type == guide_type)


def get_guide(article_id: str) -> GuideArticle:
    for article in _ARTICLES:
        if article.article_id == article_id:
            return article
    raise KeyError(article_id)


def search_guides(query: str = "", *, guide_type: str | None = None, category: str | None = None) -> tuple[GuideArticle, ...]:
    terms = tuple(part.casefold() for part in query.split() if part.strip())
    results = guide_articles(guide_type)
    if category:
        results = tuple(article for article in results if article.category == category)
    if terms:
        results = tuple(
            article for article in results
            if all(term in json.dumps(article.to_dict(), sort_keys=True).casefold() for term in terms)
        )
    return tuple(sorted(results, key=lambda article: (article.category.casefold(), article.title.casefold())))


def guide_catalog_manifest() -> dict[str, Any]:
    references = {reference.source_id for article in _ARTICLES for reference in article.references}
    return {
        "catalog_release": GUIDE_CATALOG_RELEASE,
        "schema_version": GUIDE_CATALOG_SCHEMA_VERSION,
        "review_status": GUIDE_CATALOG_REVIEW_STATUS,
        "article_count": len(_ARTICLES),
        "reference_count": len(references),
        "guide_counts": {guide_type: len(guide_articles(guide_type)) for guide_type in GUIDE_TYPES},
        "persistence": "bundled application reference data; no user search or selection storage",
    }


def articles_json(articles: Iterable[GuideArticle]) -> str:
    return json.dumps({"manifest": guide_catalog_manifest(), "articles": [article.to_dict() for article in articles]}, indent=2, ensure_ascii=False) + "\n"


def articles_csv(articles: Iterable[GuideArticle]) -> str:
    output = io.StringIO()
    fields = ("article_id", "guide_type", "title", "category", "summary", "principle", "facts", "compatible_tools", "references", "review_status")
    writer = csv.DictWriter(output, fieldnames=fields)
    writer.writeheader()
    for article in articles:
        writer.writerow({
            "article_id": article.article_id,
            "guide_type": article.guide_type,
            "title": article.title,
            "category": article.category,
            "summary": article.summary,
            "principle": article.principle,
            "facts": json.dumps(article.fact_map, ensure_ascii=False, sort_keys=True),
            "compatible_tools": "; ".join(article.compatible_tools),
            "references": "; ".join(reference.source_id for reference in article.references),
            "review_status": GUIDE_CATALOG_REVIEW_STATUS,
        })
    return output.getvalue()


def articles_markdown(articles: Iterable[GuideArticle]) -> str:
    selected = tuple(articles)
    lines = ["# CloneOne Scientific Guides", "", f"Catalog: {GUIDE_CATALOG_RELEASE}", f"Review status: {GUIDE_CATALOG_REVIEW_STATUS}", ""]
    for article in selected:
        lines.extend((f"## {article.title}", "", article.summary, "", f"**Principle:** {article.principle}", "", "### Key facts", ""))
        lines.extend(f"- **{name}:** {value}" for name, value in article.facts)
        for heading, values in (("Components", article.components), ("Workflow overview", article.workflow), ("Use cases", article.use_cases), ("Advantages", article.advantages), ("Limitations", article.limitations), ("Validation", article.validation)):
            lines.extend(("", f"### {heading}", ""))
            lines.extend(f"- {value}" for value in values)
        lines.extend(("", "### References", ""))
        lines.extend(f"- [{reference.citation}]({reference.url}) — {reference.supports}" for reference in article.references)
        lines.extend(("", f"> {article.warning}", ""))
    return "\n".join(lines).rstrip() + "\n"


# -- how a guide page presents an article ----------------------------------
#
# These helpers hold no Streamlit and no Qt: the web page and the Mac screen
# both call them, so the two cannot drift in wording or in order.

GUIDE_PAGE_DESCRIPTIONS: dict[str, str] = {
    CLONING: "Select one established cloning strategy and read its junction constraints, validation needs and evidence.",
    INTEGRATION: "Select one genome-integration strategy and review organism context, failure modes and validation requirements.",
    CRISPR: "Select one CRISPR-Cas system and review its targeting rules, experimental context and limitations.",
}
GUIDE_PAGE_NOTICE = (
    "Educational and planning reference only. Choose a strategy manually, consult the cited sources "
    "and use an organism- and institution-approved protocol before experimental work."
)
GUIDE_SUPPORT_NOTE = (
    "This guide does not launch a tool, transfer data or create an experimental design."
)
GUIDE_READ_ONLY_NOTE = (
    "The guide is read-only: no comparison, search, ranking, save, download, "
    "AI hand-off or tool-launch action is provided."
)
GUIDE_EDUCATIONAL_STATUS = "Educational reference only"
GUIDE_PARTIAL_STATUS = "Partially supported by validated calculations"
_RENAMED_TOOLS = {
    "Restriction Mapper": "Find Restriction Sites & Map",
    "Plasmid Mapper": "Illustrate Plasmid/Vector/Multiple CDS",
    "Design Plasmid": "Design and Generate Plasmid/Vector",
}


def guide_support_tools(article: GuideArticle) -> tuple[str, ...]:
    """The article's compatible tools under the names CloneOne uses today."""

    return tuple(_RENAMED_TOOLS.get(tool, tool) for tool in article.compatible_tools)


def guide_support_status(article: GuideArticle) -> tuple[str, str]:
    """The "CloneOne support" status line and the instructions under it."""

    tools = guide_support_tools(article)
    if not tools:
        return (
            GUIDE_EDUCATIONAL_STATUS,
            "CloneOne currently explains this strategy but does not implement a validated calculation for it.",
        )
    return (
        GUIDE_PARTIAL_STATUS,
        "Within CloneOne, the relevant calculations are located under Tools → Basic Tools: "
        + ", ".join(tools)
        + ". Select settings manually and review the evidence and limitations shown with each result.",
    )


def guide_catalog_caption(guide_type: str) -> str:
    """The one-line catalog note: release, how many strategies, review status."""

    manifest = guide_catalog_manifest()
    return (
        f"Catalog {GUIDE_CATALOG_RELEASE} · {manifest['guide_counts'][guide_type]} strategies · "
        f"{GUIDE_CATALOG_REVIEW_STATUS}"
    )


def guide_fact_rows(article: GuideArticle) -> list[dict[str, str]]:
    """The article's key facts as display rows."""

    return [{"Fact": name, "Detail": value} for name, value in article.facts]


def guide_list_sections(article: GuideArticle) -> tuple[tuple[str, tuple[str, ...]], ...]:
    """The article's bullet-list sections, in the order a guide page shows them."""

    return (
        ("Components", article.components),
        ("Workflow overview", article.workflow),
        ("Use cases", article.use_cases),
        ("Advantages", article.advantages),
        ("Limitations", article.limitations),
        ("Validation", article.validation),
    )


def guide_reference_rows(article: GuideArticle) -> list[dict[str, str]]:
    """The article's citations as display rows, each with its link."""

    return [
        {
            "Citation": reference.citation,
            "Supports": reference.supports,
            "Source role": reference.source_role,
            "URL": reference.url,
        }
        for reference in article.references
    ]
