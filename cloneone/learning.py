"""Curated learning-track metadata for the public CloneOne showcase.

The catalogue is intentionally conceptual.  It links to authoritative methods
and product documentation instead of presenting a universal wet-lab protocol.
Laboratory users must follow their institution's training, risk assessment,
equipment manuals and the current instructions for the exact reagent or kit.
"""

from __future__ import annotations

from dataclasses import dataclass


@dataclass(frozen=True)
class LearningReference:
    title: str
    url: str


@dataclass(frozen=True)
class CourseTrack:
    course_id: str
    title: str
    category: str
    summary: str
    objectives: tuple[str, ...]
    selection_guidance: tuple[str, ...]
    common_problems: tuple[str, ...]
    interpretation: str
    safety: str
    related_tools: tuple[str, ...]
    references: tuple[LearningReference, ...]


NCBI_SEQUENCE = LearningReference(
    "NCBI sequence-analysis resources",
    "https://www.ncbi.nlm.nih.gov/guide/sequence-analysis/",
)
NCBI_GENBANK = LearningReference(
    "NCBI GenBank overview",
    "https://www.ncbi.nlm.nih.gov/genbank/",
)
NCBI_BLAST = LearningReference(
    "NCBI BLAST",
    "https://blast.ncbi.nlm.nih.gov/Blast.cgi",
)
PRIMER3 = LearningReference("Primer3 manual", "https://primer3.org/manual.html")
ADDGENE_PROTOCOLS = LearningReference(
    "Addgene molecular-biology protocols",
    "https://www.addgene.org/protocols/",
)
NEB_CLONING = LearningReference(
    "NEB traditional cloning guide",
    "https://www.neb.com/en-gb/tools-and-resources/usage-guidelines/cloning-guide",
)
MIQE = LearningReference(
    "MIQE 2.0 qPCR reporting and validation guidelines",
    "https://pubmed.ncbi.nlm.nih.gov/40272429/",
)
CYTIVA = LearningReference(
    "Cytiva chromatography handbooks",
    "https://www.cytivalifesciences.com/en/us/support/handbooks",
)
THERMO_QUANT = LearningReference(
    "NanoDrop instrument and application resources",
    "https://www.thermofisher.com/uk/en/home/industrial/spectroscopy-elemental-isotope-analysis/molecular-spectroscopy/uv-vis-spectrophotometry/instruments/nanodrop/resources.html",
)
ONT = LearningReference(
    "Oxford Nanopore document repository",
    "https://nanoporetech.com/resources/document-repository",
)
PACBIO = LearningReference(
    "PacBio featured documentation",
    "https://www.pacb.com/support/documentation/",
)


GENERAL_SAFETY = (
    "Educational planning only. Use trained personnel, an approved risk assessment, "
    "institutional biosafety rules and the current manufacturer protocol for the exact system."
)


COURSE_TRACKS: tuple[CourseTrack, ...] = (
    CourseTrack(
        "sequence-retrieval",
        "Gene and protein sequence retrieval",
        "Sequence foundations",
        "Find traceable DNA or protein records and preserve identifiers, versions, features and topology.",
        ("Distinguish genomic, transcript, CDS and protein records.", "Choose FASTA or an annotation-rich format without losing provenance."),
        ("Prefer curated/reference records when the experimental question permits.", "Record accession versions and organism/assembly context before design."),
        ("Mixing transcript and genomic coordinates.", "Copying sequence without its accession version or feature annotations."),
        "Confirm molecule type, expected length, feature coordinates, genetic code and record version before downstream analysis.",
        "Do not upload identifiable human genetic, patient, confidential or controlled sequence data to the public application.",
        ("ORF Finder", "Translate", "Vectors & Biological Parts Database"),
        (NCBI_SEQUENCE, NCBI_GENBANK, NCBI_BLAST),
    ),
    CourseTrack(
        "primer-design",
        "Primer-design strategies",
        "DNA amplification",
        "Plan detection, cloning, qPCR and sequencing primers with explicit target and specificity assumptions.",
        ("Relate primer purpose to product size and placement.", "Interpret Tm, GC, secondary-structure and local specificity results."),
        ("Start with assay purpose and target boundaries.", "Use a current database search when genome-wide specificity matters."),
        ("Treating predicted Tm as an experimental annealing temperature.", "Ignoring variants, repeats, paralogues or cloning tails."),
        "A computationally acceptable pair is a candidate, not proof of efficient or specific amplification.",
        GENERAL_SAFETY,
        ("Design Primers", "Suggested Cloning Primers"),
        (PRIMER3, NCBI_BLAST),
    ),
    CourseTrack(
        "pcr",
        "PCR strategy and controls",
        "DNA amplification",
        "Connect template quality, primer design, polymerase choice, controls and expected products.",
        ("Plan positive, negative and no-template controls.", "Separate design assumptions from measured amplification."),
        ("Choose polymerase and cycling guidance for target length, fidelity and downstream use.", "Use the exact reagent manual as the operational source."),
        ("Contamination and nonspecific products.", "Changing several variables at once during troubleshooting."),
        "Evaluate product size, control behavior, replicate consistency and downstream sequence confirmation together.",
        GENERAL_SAFETY,
        ("Design Primers", "Find Restriction Sites & Map"),
        (NEB_CLONING, ADDGENE_PROTOCOLS),
    ),
    CourseTrack(
        "gel-electrophoresis",
        "Gel electrophoresis and documentation",
        "DNA amplification",
        "Use gel separation and imaging to evaluate product size, integrity and controls without over-interpreting band intensity.",
        ("Match gel conditions and ladder to the fragment-size range.", "Document uncropped images, controls and exposure settings."),
        ("Select gel chemistry and imaging according to sample type and laboratory policy.", "Preserve original image files and lane metadata."),
        ("Saturated images or missing controls.", "Assuming a correctly sized band proves sequence identity."),
        "A band supports approximate size and yield; sequence identity requires an appropriate confirmation method.",
        GENERAL_SAFETY,
        ("Find Restriction Sites & Map", "Sequenced Construct Validation"),
        (ADDGENE_PROTOCOLS,),
    ),
    CourseTrack(
        "rna-cdna",
        "RNA handling, reverse transcription and cDNA",
        "RNA and expression",
        "Plan RNA quality checks, DNase controls, reverse transcription and cDNA use while tracking strand and transcript assumptions.",
        ("Recognize RNA-quality and genomic-DNA risks.", "Choose priming strategy according to transcript and downstream assay."),
        ("Use validated RNA-quality criteria for the sample type.", "Include minus-RT controls when genomic DNA could confound results."),
        ("RNase contamination and degraded RNA.", "Primer placement that cannot distinguish cDNA from genomic DNA."),
        "Interpret cDNA results in the context of RNA quality, RT controls, transcript structure and normalization strategy.",
        GENERAL_SAFETY,
        ("Design Primers", "Translate"),
        (MIQE,),
    ),
    CourseTrack(
        "qpcr",
        "qPCR and RT-qPCR design",
        "RNA and expression",
        "Design and report quantitative assays with efficiency, controls, reference targets and transparent analysis assumptions.",
        ("Distinguish relative and absolute quantification.", "Apply MIQE-oriented assay validation and reporting."),
        ("Choose dye or probe chemistry for the specificity and multiplexing need.", "Validate efficiency, dynamic range and reference stability experimentally."),
        ("Unvalidated reference genes.", "Interpreting Cq differences without efficiency and control checks."),
        "Report amplification behavior, controls, efficiency, replicate handling and analysis method—not only a final fold-change.",
        GENERAL_SAFETY,
        ("Design Primers",),
        (MIQE, PRIMER3),
    ),
    CourseTrack(
        "construct-optimization",
        "Construct and coding-sequence optimization",
        "Molecular design",
        "Review reading frame, regulatory context, codon choices, repeats, motifs, tags and host-specific constraints without changing protein intent silently.",
        ("Separate deterministic sequence edits from biological predictions.", "Preserve a traceable relationship to the source sequence."),
        ("Define host, compartment, expression goal and vector before optimization.", "Review every sequence change and junction explicitly."),
        ("Optimizing one metric while introducing another constraint.", "Losing the original sequence or change history."),
        "A score or codon metric is supporting evidence; expression must be tested in the intended biological system.",
        GENERAL_SAFETY,
        ("GOI Optimization Tool", "Final Construct Validation"),
        (NCBI_SEQUENCE,),
    ),
    CourseTrack(
        "expression-cassettes",
        "Expression-cassette design",
        "Molecular design",
        "Arrange promoters, leaders, coding sequences, tags, terminators and selection elements with host and vector context.",
        ("Recognize orientation, spacing and reading-frame dependencies.", "Track the provenance and evidence status of each biological part."),
        ("Select parts for the intended host and expression architecture.", "Validate junctions and complete construct sequence before ordering or cloning."),
        ("Combining parts validated in incompatible hosts.", "Missing terminators, frame checks or duplicated restriction sites."),
        "Treat part annotations and compatibility notes as evidence with scope, not universal guarantees.",
        GENERAL_SAFETY,
        ("Design Plasmid", "Vectors & Biological Parts Database", "Final Construct Validation"),
        (NCBI_GENBANK, ADDGENE_PROTOCOLS),
    ),
    CourseTrack(
        "cloning-strategies",
        "Choosing a cloning strategy",
        "Cloning",
        "Compare restriction/ligation, overlap assembly, Type IIS and recombination approaches using sequence and workflow constraints.",
        ("Match method to fragment number, sequence constraints and scar requirements.", "Plan independent construct validation."),
        ("Inspect internal sites, repeats, fragment ends and vector architecture first.", "Prefer the simplest validated strategy that meets the design constraints."),
        ("Ignoring destination-vector architecture.", "Treating assembly success as sequence confirmation."),
        "Evaluate predicted junctions and complete final sequence, then confirm experimentally with appropriate controls and sequencing.",
        GENERAL_SAFETY,
        ("Cloning Strategy Guide", "GOI Cloning Tool", "Final Construct Validation"),
        (NEB_CLONING, ADDGENE_PROTOCOLS),
    ),
    CourseTrack(
        "competent-cells",
        "Chemical and electrocompetent cells",
        "Transformation",
        "Understand competency, host genotype, DNA quality and method selection without substituting for strain-specific protocols.",
        ("Compare chemical and electrocompetent workflows conceptually.", "Identify factors that affect transformation efficiency and recovery."),
        ("Follow the exact strain/vendor protocol and local biosafety procedures.", "Use electrocompetent cells when required by construct size or library complexity."),
        ("Salt carryover during electroporation.", "Using an unsuitable host genotype or antibiotic selection."),
        "Interpret efficiency only with the correct controls, DNA input definition and plating fraction.",
        GENERAL_SAFETY,
        ("Cloning Strategy Guide",),
        (ADDGENE_PROTOCOLS,),
    ),
    CourseTrack(
        "transformation",
        "Heat-shock and electroporation strategy",
        "Transformation",
        "Select a transformation method for host, DNA construct and experimental objective.",
        ("Relate host, construct size and DNA preparation to method choice.", "Plan selection and recovery controls."),
        ("Use a validated protocol for the exact bacterial, yeast or other host.", "Do not transfer E. coli conditions to another host without evidence."),
        ("Arcing, low recovery or inappropriate selection.", "Comparing efficiencies calculated with different inputs or definitions."),
        "Colonies establish recovery under selection; they do not independently prove construct identity.",
        GENERAL_SAFETY,
        ("Cloning Strategy Guide",),
        (LearningReference("Addgene bacterial transformation", "https://www.addgene.org/protocols/bacterial-transformation/"),),
    ),
    CourseTrack(
        "protein-expression",
        "Protein expression and harvest",
        "Protein workflow",
        "Plan host, construct, induction, localization, solubility and harvest decisions around the protein objective.",
        ("Connect sequence architecture to expression host and purification plan.", "Separate expression level from soluble, functional yield."),
        ("Begin with small, controlled comparisons and preserve uninduced/negative controls.", "Choose harvest timing using measured expression and stability."),
        ("High total expression but low soluble protein.", "Proteolysis, aggregation or incorrect compartment targeting."),
        "Assess total and soluble fractions, apparent size, identity and activity using fit-for-purpose controls.",
        GENERAL_SAFETY,
        ("GOI Optimization Tool", "Translate"),
        (ADDGENE_PROTOCOLS,),
    ),
    CourseTrack(
        "protein-extraction",
        "Protein extraction, lysis and ultrasonication",
        "Protein workflow",
        "Choose a lysis approach based on host, localization, protein stability and downstream purification.",
        ("Recognize heat, shear, proteolysis and buffer-compatibility risks.", "Plan clarified, soluble and insoluble fraction checks."),
        ("Use equipment-specific validated settings and cooling controls.", "Select buffer additives for the protein and downstream chromatography."),
        ("Overheating during sonication.", "A buffer component that interferes with the next purification or assay."),
        "Compare fractions and recovery, not only the concentration of one final sample.",
        GENERAL_SAFETY,
        ("Protein Properties",),
        (ADDGENE_PROTOCOLS,),
    ),
    CourseTrack(
        "protein-purification",
        "HPLC and tag-affinity purification with ÄKTA",
        "Protein workflow",
        "Connect separation principle, tag chemistry, resin compatibility, sample preparation and chromatogram interpretation.",
        ("Distinguish affinity, ion-exchange, size-exclusion and reversed-phase objectives.", "Read UV, conductivity, pressure and fraction data together."),
        ("Choose chromatography by protein property and downstream requirement.", "Follow column, resin and instrument limits from current documentation."),
        ("Column overload or incompatible buffers.", "Pooling by UV peak alone without identity/purity checks."),
        "A chromatogram shows separation behavior; identity, purity, recovery and function need orthogonal measurements.",
        GENERAL_SAFETY,
        ("Protein Properties",),
        (CYTIVA,),
    ),
    CourseTrack(
        "quantification",
        "DNA, RNA and protein quantification",
        "Measurement",
        "Choose NanoDrop, Qubit, BCA or Bradford measurements according to analyte, range, contaminants and required specificity.",
        ("Distinguish absorbance, fluorescence and colorimetric assays.", "Use blanks, standards and dilution logic appropriately."),
        ("Use absorbance for rapid concentration/purity context and analyte-specific assays when specificity matters.", "Check assay compatibility with detergents, reducers and buffer components."),
        ("Reporting values outside the validated range.", "Comparing methods as if they measure identical chemical properties."),
        "Report method, standards, dilution, range and replicate behavior alongside the concentration.",
        GENERAL_SAFETY,
        ("Sequence input quality checks", "Protein Properties"),
        (THERMO_QUANT,),
    ),
    CourseTrack(
        "genetic-modification",
        "Knockout, insertion, deletion and point-mutation strategies",
        "Genome engineering",
        "Compare homologous recombination, recombineering and targeted-editing strategies with repair and validation plans.",
        ("Define the intended genotype and validation evidence before designing.", "Distinguish selection, screening and final confirmation."),
        ("Choose donor and selection logic for the host and modification scale.", "Plan junction and whole-region confirmation plus phenotype controls."),
        ("Screening only one junction.", "Confusing marker acquisition with the intended genomic change."),
        "A confirmed edit requires evidence appropriate to both junctions, the edited interval, copy number where relevant and biological interpretation.",
        GENERAL_SAFETY,
        ("Genome Integration Guide", "Design Primers", "Sequenced Construct Validation"),
        (NCBI_SEQUENCE,),
    ),
    CourseTrack(
        "crispr-editing",
        "CRISPR-based gene editing",
        "Genome engineering",
        "Select an effector and targeting architecture using PAM/PFS, guide, repair, delivery, off-target and validation constraints.",
        ("Distinguish nuclease targeting rules and repair outcomes.", "Plan local and broader off-target assessment with explicit limitations."),
        ("Start with organism, target molecule, desired edit and available delivery system.", "Use a current organism-specific evidence base before experimental work."),
        ("Applying one effector's PAM rules to another.", "Reporting in-silico guide rank as editing efficiency or specificity."),
        "Guide discovery is a planning step; edit identity, zygosity, unintended outcomes and phenotype require experimental validation.",
        GENERAL_SAFETY,
        ("CRISPR-Cas System Guide", "CRISPR-Cas Guide RNA and PAM Finder"),
        (NCBI_SEQUENCE,),
    ),
    CourseTrack(
        "sequencing-strategy",
        "Sanger, Oxford Nanopore and PacBio strategy selection",
        "Sequencing",
        "Choose a sequencing approach by molecule length, throughput, accuracy objective, structural complexity and analysis plan.",
        ("Match platform strengths to sample and decision.", "Plan controls, coverage and confirmation before generating data."),
        ("Use Sanger for focused read confirmation and long-read platforms when phasing or long-range structure matters.", "Consult current platform documentation for library and analysis requirements."),
        ("Insufficient coverage of critical junctions.", "Selecting a platform without defining the variant or structure that must be resolved."),
        "Interpret base quality, depth, strand support, alignment context and platform-specific error modes together.",
        GENERAL_SAFETY,
        ("Design Primers", "Sequenced Construct Validation"),
        (ONT, PACBIO),
    ),
    CourseTrack(
        "alignment-analysis",
        "Sequence alignment and analysis",
        "Sequence analysis",
        "Choose local or global alignment, reference orientation and reporting conventions for the scientific question.",
        ("Distinguish similarity, identity, homology and annotation evidence.", "Interpret mismatches, gaps, coverage and strand explicitly."),
        ("Use local search for related regions and global alignment for end-to-end comparison when appropriate.", "Preserve reference version and coordinate system."),
        ("Aligning the wrong strand or record version.", "Calling biological function from similarity alone."),
        "Review alignment score, coverage, identity, gap structure, sequence quality and independent annotation evidence.",
        GENERAL_SAFETY,
        ("Sequenced Construct Validation", "ORF Finder", "Translate"),
        (NCBI_BLAST, NCBI_SEQUENCE),
    ),
)


def get_course(course_id: str) -> CourseTrack:
    """Return a course by stable identifier."""
    for course in COURSE_TRACKS:
        if course.course_id == course_id:
            return course
    raise KeyError(course_id)


# Short, evidence-oriented curricula. These are conceptual learning modules, not
# laboratory protocols; operational parameters remain with validated local SOPs.
COURSE_LESSONS: dict[str, tuple[tuple[str, str], ...]] = {
    "sequence-retrieval": (("1. Define the biological object", "Separate genomic DNA, transcript, CDS and protein before downloading any record."), ("2. Preserve provenance", "Record accession.version, organism, assembly, strand, topology and feature coordinates."), ("3. Verify before design", "Compare expected length and translation with annotations; resolve discrepancies before primer or construct work.")),
    "primer-design": (("1. State the assay claim", "Detection, cloning, qPCR and sequencing require different placement and validation logic."), ("2. Design candidate pairs", "Review target bounds, Tm balance, GC content, repeats and predicted dimers; keep non-annealing cloning tails separate."), ("3. Establish specificity", "Use an appropriate background search and verify experimentally with controls and product confirmation.")),
    "pcr": (("1. Build the assay map", "Define template, expected amplicon, polymerase purpose and positive, negative and no-template controls."), ("2. Run a controlled comparison", "Change one justified factor at a time and use the exact reagent instructions as the operating reference."), ("3. Confirm the product", "Interpret size with controls, then use sequence confirmation when identity matters.")),
    "gel-electrophoresis": (("1. Match separation to question", "Choose ladder and matrix for the expected size range, sample type and required resolution."), ("2. Document objectively", "Retain original image, exposure, lane map and controls; avoid saturated images."), ("3. Make only supported claims", "Band position supports approximate size; a correctly sized band does not prove sequence identity.")),
    "rna-cdna": (("1. Protect RNA integrity", "Plan extraction, RNase control and a quality assessment suitable for the sample."), ("2. Control DNA carryover", "Use DNase treatment where appropriate and include a minus-RT control for expression assays."), ("3. Interpret cDNA in context", "Link results to transcript architecture, priming strategy and the reference-target plan.")),
    "qpcr": (("1. Define quantification", "Choose relative or absolute quantification and predefine controls, reference targets and replication."), ("2. Validate the assay", "Assess specificity, efficiency, dynamic range and reference stability before drawing biological conclusions."), ("3. Report transparently", "Use MIQE-oriented reporting for sample handling, assay design, data processing and exclusions.")),
    "construct-optimization": (("1. Freeze the biological intent", "Set the source protein, host, localization and expression objective before sequence edits."), ("2. Review changes as a design record", "Evaluate codon choices alongside motifs, repeats, restriction sites, regulatory context and junctions."), ("3. Validate experimentally", "A sequence score is not expression evidence; compare the final construct with the original and test the intended system.")),
    "expression-cassettes": (("1. Map the architecture", "Identify promoter, untranslated region, CDS, tag, terminator, marker and replication context."), ("2. Check compatibility", "Review host, orientation, spacing, frame and part provenance together."), ("3. Validate the full construct", "Confirm all junctions and complete sequence before interpreting expression results.")),
    "cloning-strategies": (("1. Start from constraints", "Assess fragment number, internal sites, repeats, desired scar and destination-vector architecture."), ("2. Select the simplest adequate method", "Compare restriction/ligation, overlap assembly, Type IIS and recombination against those constraints."), ("3. Plan confirmation", "Predicted junctions are design evidence; verify the complete final construct experimentally.")),
    "competent-cells": (("1. Match host to construct", "Consider genotype, DNA quality, selection marker and library/construct complexity."), ("2. Protect transformation competence", "Use the exact strain/vendor procedure and prevent salts or contaminants from compromising the preparation."), ("3. Read controls correctly", "Calculate efficiency only with defined DNA input, plating fraction and appropriate positive/negative controls.")),
    "transformation": (("1. Choose the method", "Relate host, construct and purpose to chemical transformation or electroporation without transferring conditions between organisms."), ("2. Plan recovery and selection", "Use validated host-specific conditions and controls for recovery and antibiotic selection."), ("3. Confirm identity", "Colonies indicate recovery under selection; use screening and sequencing to establish construct identity.")),
    "protein-expression": (("1. Design the comparison", "Choose host, construct architecture, induction concept, localization and harvest endpoint."), ("2. Measure soluble yield", "Compare total and soluble fractions with uninduced/negative controls rather than relying on total expression."), ("3. Link to function", "Confirm apparent size, identity, purity and activity using methods appropriate to the protein.")),
    "protein-extraction": (("1. Define the fraction needed", "Plan lysis around host, localization, stability and downstream purification."), ("2. Control damage", "Manage heat, shear and proteolysis with equipment-appropriate safeguards and validated buffers."), ("3. Compare recovery", "Review clarified, soluble and insoluble fractions before optimizing the final sample.")),
    "protein-purification": (("1. Choose the separation principle", "Match affinity, ion exchange, size exclusion or other chromatography to the protein and downstream need."), ("2. Prepare a compatible sample", "Check buffer, resin, column and instrument constraints before loading."), ("3. Interpret the chromatogram", "Evaluate UV, conductivity, pressure, fractions, purity and identity together—not a peak alone.")),
    "quantification": (("1. Select an assay fit for purpose", "Distinguish absorbance, fluorescence and colorimetric measurements by analyte, range and interference."), ("2. Build measurement quality", "Use compatible blanks, standards, dilution logic and technical replication."), ("3. Report context", "State method, standard, dilution, range and replicate behavior with the concentration.")),
    "genetic-modification": (("1. Specify the genotype", "Define intended change, host, selection/screening logic and validation evidence before design."), ("2. Design confirmation with the edit", "Plan evidence for both junctions, edited interval and relevant copy-number or phenotype checks."), ("3. Separate claims", "Selection and screening nominate candidates; sequence validation establishes the engineered genotype.")),
    "crispr-editing": (("1. Define the editing problem", "Set organism, target molecule, desired outcome and delivery constraints before selecting an effector."), ("2. Apply effector-specific rules", "Use the correct PAM/PFS, guide architecture and repair context; do not transfer assumptions across systems."), ("3. Validate outcomes", "Guide ranking is not editing performance; test edit identity, unintended outcomes and phenotype experimentally.")),
    "sequencing-strategy": (("1. Define the unresolved feature", "Specify whether the decision needs a local junction, long-range phase, structural variant or high-throughput evidence."), ("2. Match platform and coverage", "Use platform documentation for current library/analysis requirements and plan coverage of all critical regions."), ("3. Interpret evidence", "Combine base quality, depth, strand support, alignment context and platform-specific error modes.")),
    "alignment-analysis": (("1. Select the comparison model", "Choose local or global alignment, reference version and orientation for the biological question."), ("2. Inspect the alignment", "Evaluate coverage, identity, gaps, coordinates and sequence quality rather than one summary score."), ("3. Limit inference", "Similarity supports a relationship; biological function requires independent annotation and experimental evidence.")),
}


def course_lessons(course_id: str) -> tuple[tuple[str, str], ...]:
    return COURSE_LESSONS[course_id]
