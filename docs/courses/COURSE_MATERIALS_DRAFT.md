# Course materials and guide authoring pack

Status: instructional draft, not a released course. Reference sequences, screenshots, exact tool settings and numerical answer keys must be frozen and verified before publication. This pack provides teaching text, practical tasks and three-question assessment briefs; it does not fabricate results.

## How to teach each part

Explain the idea in about 150–300 plain-language words, define new terms, cite the relevant source, then demonstrate one example. Let the learner repeat the task on the next example before moving to the third. Show a readable screenshot of the input/settings and one of the result; identify controls by their exact displayed names. Ask the three questions only after the learner produces the required evidence. Give an explanation after each attempt, not just “wrong”.

Scientific statements need appropriate literature; software instructions must match the current UI. Instructors must run each fixture using the published settings. Answer keys are not finalized from biological memory or guessed screen outputs. A conceptual expected answer below is a rubric, not a numeric engine-result fixture.

## Keep all practical work inside the course

Every practical task below is performed in its lesson's **Practical tools** panel. The panel embeds the same live tool used in the main Tools section. Show the introduction, example, task, working tool, results and three questions in one course workspace. Learners should never have to leave the course to run a required tool or paste its results back.

For each part, list every required executable tool/stage in task order and select one active tool at a time. The learner explicitly loads the supplied example, checks settings, runs the tool and reviews its warnings/results. When the task needs another tool, carry the appropriate sequence/result forward inside the same lesson. Keep previous results available for comparison and use the actual participant run to unlock its questions. Changing example or relevant settings marks affected results as needing a new run. Question retries preserve the practical work.

For example, in M02 the learner selects **TAQ** and loads its CDS, runs **ORF Finder**, sends the chosen interval to **Translate** in the same panel, then reviews the translated reference. In a protein-analysis part, that protein can continue into **Protein Sequence Analysis** without leaving the course. Next, **INS** loads the matching annotated record and selected transcript/CDS; the learner compares those representations with the relevant eukaryotic analysis and translation tools. Finally, **R16** remains labelled noncoding RNA, and the questions address its biological role rather than treating incidental translation as a protein product. These instructions describe the intended course flow; settings and numerical results still require fixture validation.

Each lesson's authoring metadata must identify example representation, biological context, ordered tool/stage IDs, accepted settings, any input/result hand-offs, and required evidence for its three questions. Keep unsupported strategy comparisons and their cited worksheets in the same workspace, with no pretend executable tool. Real screenshots support the instructions; they supplement the live practical panel.

## Three example bundles

| Bundle | What learners receive | Purpose | Current source status |
|---|---|---|---|
| TAQ | Annotated T. aquaticus polymerase locus, extracted CDS, reference protein | Prokaryotic coding and expression | J04639 is a candidate identified by the [DSMZ strain record](https://bacdive.dsmz.de/pdf/16714?doi=10.13145%2Fbacdive16714.20190402.4); accession version/annotation still to validate |
| INS | Genomic locus, annotated transcript, extracted CDS, precursor protein | Eukaryotic exon/CDS interpretation and expression | [INS Gene](https://www.ncbi.nlm.nih.gov/gene/3630), [NM_000207.3](https://www.ncbi.nlm.nih.gov/nuccore/NM_000207.3); NG_007114.1 and NP_000198.1 are candidate matching records |
| R16 | Annotated 16S rRNA gene and a clearly labelled RNA representation | Noncoding RNA and RNA construct exercises | Species proposed as T. aquaticus. L09663 is reported as partial in the [DSMZ record](https://bacdive.dsmz.de/pdf/16714?doi=10.13145%2Fbacdive16714.20190402.4); never label it complete |

Supplementary fixtures: sequence-defined teaching backbones, explicitly supplied promoter/terminator modules, known-answer constructs, synthetic sequencing reads, and controlled-error comparison constructs. These support the three biological examples; they are not extra biological study targets. Name every vector part and distinguish synthetic instructional data from natural reference records and laboratory observations.

## Starter explanation: DNA, transcript, CDS and protein

A gene is a region of DNA. A transcript is an RNA copy after its processing steps. The coding sequence, or CDS, is the part translated into a protein; it does not include every base of the transcript. Some exon sequence belongs to untranslated regions. When analysing insulin, compare the annotated genomic record with a specific transcript, then extract that transcript’s CDS. Do not translate an entire intron-containing genomic fragment and call the result insulin. [INS reference record](https://www.ncbi.nlm.nih.gov/gene/3630), [Bell et al., primary insulin-gene study](https://pubmed.ncbi.nlm.nih.gov/6243748/).

## Starter explanation: insulin processing

RNA processing and protein processing are different stages. Splicing removes introns from pre-mRNA; other processing events help form mature RNA. Translating the selected INS CDS produces a precursor sequence. Signal-peptide removal and later cleavage are protein-processing events, not intron removal. An in-silico translation does not show that a chosen laboratory host will make mature, active insulin. [INS annotation](https://www.ncbi.nlm.nih.gov/gene/3630).

## Starter explanation: 16S is not a protein target

16S rRNA is a ribosomal RNA example. Keep the sequence’s annotated biological role alongside its characters: a DNA file can encode a noncoding RNA. A chance ORF in such a sequence does not establish a protein product. Its course tasks concern RNA identity, orientation, annotations, cassette planning and sequence verification. In the protein course it is a comparison that tests whether the learner knows when translation-based interpretation is inappropriate. Reference context: [T. aquaticus genome study](https://pmc.ncbi.nlm.nih.gov/articles/PMC4605624/).

## Course 1 — Molecular Cloning

The course starts with sequence analysis and ends with sequenced-construct validation. Complete the common parts and all 13 strategy parts. Execute only supported tool paths; unsupported strategies use source-linked educational comparison exercises. Sequence-specific settings and expected numerical results are authored after fixture validation.

### M01 — Identify and inspect sequences

**Examples:** TAQ, then INS, then R16.

**Practical task:** Record source, molecule, completeness, length and annotations; use the sequence input and Complement and Reverse for a strand-orientation exercise.

**Evidence to review:** A provenance worksheet and the observed reverse-complement result.

**Three assessment briefs:**

1. Which record did you analyse, and is it coding DNA or an rRNA gene?
2. What length does the tool report, and does it agree with the pinned input?
3. How does reversing orientation change the displayed sequence without changing its biological identity?

**Reading:** [NCBI GenBank](https://www.ncbi.nlm.nih.gov/genbank/).

### M02 — Coding sequence, ORFs and translation

**Examples:** TAQ, then INS, then R16.

**Practical task:** Use ORF Finder and Translate with the recorded genetic-code choices. For INS first compare genomic DNA, selected transcript and extracted CDS. For R16 discuss incidental ORFs rather than selecting a false protein target.

**Evidence to review:** Selected coding interval/frame for TAQ and INS, matching translated reference, and a noncoding interpretation for R16.

**Three assessment briefs:**

1. Which frame/interval matches the chosen reference coding sequence?
2. Why does translating the INS genomic interval differ from translating its annotated CDS?
3. Why does an ORF in R16 not prove that 16S encodes a protein?

**Reading:** [INS gene study](https://pubmed.ncbi.nlm.nih.gov/6243748/).

### M03 — Eukaryotic exons and transcript processing

**Examples:** INS; compare coding TAQ and noncoding R16.

**Practical task:** Use Eukaryotic CDS & Transcript Analysis with annotation-rich INS files. Record exon intervals, UTRs, introns, strand and selected transcript. Compare joined transcript sequence with its CDS.

**Evidence to review:** Annotation-backed exon/CDS table and transcript identity, not guessed splicing from raw FASTA.

**Three assessment briefs:**

1. Which intervals are removed during formation of the selected INS transcript?
2. Which retained exon bases are untranslated rather than CDS?
3. Does the selected output demonstrate capping or polyadenylation chemistry, or only sequence/annotation information?

**Reading:** [INS gene study](https://pubmed.ncbi.nlm.nih.gov/6243748/).

### M04 — CDS versus RNA expression objectives

**Examples:** TAQ and INS CDS, then R16.

**Practical task:** Review GOI Optimization Tool for coding objectives and RNA Expression Cloning for the noncoding objective. Specify recipient host, intent and supplied evidence. Use identical inputs to compare settings, not to promise biological output.

**Evidence to review:** A saved educational comparison of coding and RNA objectives with warnings.

**Three assessment briefs:**

1. Which objective preserves a protein reading frame and which preserves a functional RNA sequence?
2. Which result changed when the host or objective changed?
3. Which evidence would be needed before claiming the RNA is correctly processed or a protein is active?

**Reading:** [INS annotation](https://www.ncbi.nlm.nih.gov/gene/3630).

### M05 — Choose a backbone and inspect restriction sites

**Examples:** TAQ, INS CDS, R16 DNA representation.

**Practical task:** Use Find Restriction Sites & Map and the sequence-defined teaching backbone. Record topology, chosen enzymes, insert internal sites and map coordinates.

**Evidence to review:** Site table and map for each source/backbone; an explanation of a compatible and incompatible choice.

**Three assessment briefs:**

1. Which selected enzyme cuts inside your insert?
2. How does circular topology affect the interpretation of fragments?
3. Which enzyme/site pair is supported by your displayed result for the proposed cloning design?

**Reading:** [Cloning strategy catalog](../../cloneone/services/scientific_guides.py).

### M06 — Design primers and junctions

**Examples:** TAQ, INS CDS, R16.

**Practical task:** Use Design Primers or Suggested Cloning Primers with the lesson-specific intervals and assembly plan. Record annealing region separately from added tails; review specificity scope.

**Evidence to review:** Primer pair, amplicon, displayed Tm and junction/tail evidence.

**Three assessment briefs:**

1. Which primer bases anneal to the source and which are assembly tails?
2. What product length does your selected pair report?
3. What does the specificity result cover, and what background was not examined?

**Reading:** [Primer3 manual](https://primer3.org/manual.html).

### M07 — Review a finished construct

**Examples:** All three, with completed teaching constructs.

**Practical task:** Use Final Construct Validation and the mapping tools. Check orientation, junctions, imported versus designed features, reading frame where applicable and RNA intent where applicable.

**Evidence to review:** Validation output tied to the exact construct fingerprint, with unresolved warnings.

**Three assessment briefs:**

1. Which source interval is present in the final construct?
2. Does the relevant CDS remain in frame, or is the construct an RNA objective?
3. Which warning prevents you from claiming full biological validation?

**Reading:** [Cloning strategy catalog](../../cloneone/services/scientific_guides.py).

### M08 — Compare controlled errors

**Examples:** Each corresponding clean construct and a synthetic error case.

**Practical task:** Compare a known-answer construct with one labelled substitution, indel or orientation error. Review the displayed consequences rather than merely choosing the clean file.

**Evidence to review:** Correct identification of the injected error and its scope.

**Three assessment briefs:**

1. Where does the controlled error differ from the reference?
2. Does the error affect a coding frame, an RNA sequence, or a junction?
3. Which additional evidence would you request before accepting the construct?

**Reading:** [Cloning strategy catalog](../../cloneone/services/scientific_guides.py).

### M09 — Sequenced construct validation

**Examples:** TAQ, then INS, then R16 constructs.

**Practical task:** Use Sequenced Construct Validation with labelled synthetic read fixtures. Include sufficient coverage, a mismatch case and an insufficient-coverage case. Exercise real tool trimming/grouping/selection controls supported by the application.

**Evidence to review:** Reference-linked read evidence, aligned intervals, mismatch calls and an explicit coverage decision.

**Three assessment briefs:**

1. Which region is supported by the supplied reads?
2. Which mismatch or indel is supported by the displayed evidence?
3. Can this read set verify the entire construct, and which region remains unresolved?

**Reading:** [NCBI sequence resources](https://www.ncbi.nlm.nih.gov/guide/sequence-analysis/).

### M10 — Final interpretation and reporting

**Examples:** All three completed cases.

**Practical task:** Review the result identity and limitations; download the available maps/tables/report artifacts. Assemble the three case checklists without treating the exports as independent biological experiments.

**Evidence to review:** A final checklist for each case; it does not require upload of private experimental data.

**Three assessment briefs:**

1. Which exported artifact refers to the construct version you verified?
2. Which conclusions are directly supported and which remain predictions?
3. Which future laboratory test would address one unresolved claim?

**Reading:** [Cloning strategy catalog](../../cloneone/services/scientific_guides.py).

## Molecular Cloning — strategy parts

Each branch is separately assessed with three questions. Use the pinned TAQ, INS-CDS and R16 inputs to compare suitability one by one; a method-specific teaching backbone may differ. Establish a support matrix by inspecting the actual GOI Cloning Tool and backend before authoring runnable settings. Existing catalog descriptions are not proof that an engine implements a strategy. Educational branches require literature-backed evidence worksheets instead of a fabricated tool run.

### S01 — Restriction–ligation cloning

**Task:** Inspect the example’s insert/backbone evidence and complete a method-specific worksheet for this strategy. Use a real tool run only after support has been verified. Record source identities, junction requirements and a validation decision.

**Three assessment briefs:**

1. Which displayed cut sites permit joining the selected insert and backbone?
2. What compatible ends does your chosen digestion produce?
3. Does your evidence establish insert orientation, or must it be checked separately?

**Literature:** [Cohen et al. (1973), PNAS 70:3240–3244](https://doi.org/10.1073/pnas.70.11.3240).

### S02 — Directional restriction cloning

**Task:** Inspect the example’s insert/backbone evidence and complete a method-specific worksheet for this strategy. Use a real tool run only after support has been verified. Record source identities, junction requirements and a validation decision.

**Three assessment briefs:**

1. Which two enzyme choices avoid the insert internal sites in your result?
2. How do the two different ends constrain orientation?
3. Which junction/map result would reveal an incorrect insertion?

**Literature:** [Cohen et al. (1973), PNAS 70:3240–3244](https://doi.org/10.1073/pnas.70.11.3240).

### S03 — TA cloning

**Task:** Inspect the example’s insert/backbone evidence and complete a method-specific worksheet for this strategy. Use a real tool run only after support has been verified. Record source identities, junction requirements and a validation decision.

**Three assessment briefs:**

1. Does the evidence specify suitable insert and vector terminal chemistry?
2. Why can a DNA sequence alone not prove that an A-overhang is present?
3. How would you check insert identity and orientation after TA cloning?

**Literature:** [Marchuk et al. (1991), Nucleic Acids Research 19:1154](https://doi.org/10.1093/nar/19.5.1154).

### S04 — Blunt-end cloning

**Task:** Inspect the example’s insert/backbone evidence and complete a method-specific worksheet for this strategy. Use a real tool run only after support has been verified. Record source identities, junction requirements and a validation decision.

**Three assessment briefs:**

1. What evidence supports blunt-ended substrates?
2. Why is orientation ambiguous in this example?
3. Which validation would distinguish the two orientations?

**Literature:** [Cohen et al. (1973), PNAS 70:3240–3244](https://doi.org/10.1073/pnas.70.11.3240).

### S05 — Gibson assembly

**Task:** Inspect the example’s insert/backbone evidence and complete a method-specific worksheet for this strategy. Use a real tool run only after support has been verified. Record source identities, junction requirements and a validation decision.

**Three assessment briefs:**

1. Which adjacent parts share the displayed overlap sequence?
2. What ambiguity or repeat did your junction review reveal?
3. Which predicted junction must the sequencing evidence confirm?

**Literature:** [Gibson et al. (2009), Nature Methods 6:343–345](https://doi.org/10.1038/nmeth.1318).

### S06 — Golden Gate assembly

**Task:** Inspect the example’s insert/backbone evidence and complete a method-specific worksheet for this strategy. Use a real tool run only after support has been verified. Record source identities, junction requirements and a validation decision.

**Three assessment briefs:**

1. Which internal Type IIS site conflicts with the selected design?
2. Do the selected overhangs uniquely connect the intended part order?
3. Which result distinguishes a desired assembled junction from a retained recognition site?

**Literature:** [Engler et al. (2008), PLOS ONE 3:e3647](https://doi.org/10.1371/journal.pone.0003647), [Engler et al. (2009), PLOS ONE 4:e5553](https://doi.org/10.1371/journal.pone.0005553).

### S07 — Gateway recombination cloning

**Task:** Inspect the example’s insert/backbone evidence and complete a method-specific worksheet for this strategy. Use a real tool run only after support has been verified. Record source identities, junction requirements and a validation decision.

**Three assessment briefs:**

1. Which attachment-site identities belong to the source and destination?
2. What recombination-derived sequence remains in the educational product?
3. Could that added sequence change a coding fusion or RNA objective?

**Literature:** [Hartley et al. (2000), Genome Research 10:1788–1795](https://doi.org/10.1101/gr.143000).

### S08 — In-Fusion / homologous-overlap cloning

**Task:** Inspect the example’s insert/backbone evidence and complete a method-specific worksheet for this strategy. Use a real tool run only after support has been verified. Record source identities, junction requirements and a validation decision.

**Three assessment briefs:**

1. Which ends provide the intended homologous overlap?
2. Which source interval and orientation does the proposed junction join?
3. What part of this exercise is actually supported by the current CloneOne engine?

**Literature:** [Zhu et al. (2007), BioTechniques 43:354–359](https://pubmed.ncbi.nlm.nih.gov/17907578/).

### S09 — Ligation-independent cloning (LIC)

**Task:** Inspect the example’s insert/backbone evidence and complete a method-specific worksheet for this strategy. Use a real tool run only after support has been verified. Record source identities, junction requirements and a validation decision.

**Three assessment briefs:**

1. Which overlap design belongs to the supplied LIC system?
2. Which substrate-processing requirement is not represented by a FASTA file?
3. What junction evidence would test whether the intended construct was obtained?

**Literature:** [Aslanidis and de Jong (1990), Nucleic Acids Research 18:6069–6074](https://doi.org/10.1093/nar/18.20.6069).

### S10 — TOPO cloning

**Task:** Inspect the example’s insert/backbone evidence and complete a method-specific worksheet for this strategy. Use a real tool run only after support has been verified. Record source identities, junction requirements and a validation decision.

**Three assessment briefs:**

1. Which vector/end-chemistry requirement is stated in the supplied source?
2. Can the tool sequence establish that a topoisomerase-bound substrate is present?
3. How would the result distinguish insert identity from insertion orientation?

**Literature:** [Shuman (1994), Journal of Biological Chemistry 269:32678–32684](https://pubmed.ncbi.nlm.nih.gov/7798275/).

### S11 — Yeast homologous-recombination assembly

**Task:** Inspect the example’s insert/backbone evidence and complete a method-specific worksheet for this strategy. Use a real tool run only after support has been verified. Record source identities, junction requirements and a validation decision.

**Three assessment briefs:**

1. Which homology regions connect the chosen fragments?
2. Which repeated region could lead to an alternative assembly?
3. Which junctions need independent sequencing confirmation?

**Literature:** [Ma et al. (1987), Gene 58:201–216](https://doi.org/10.1016/0378-1119(87)90376-3).

### S12 — Recombineering-assisted cloning

**Task:** Inspect the example’s insert/backbone evidence and complete a method-specific worksheet for this strategy. Use a real tool run only after support has been verified. Record source identities, junction requirements and a validation decision.

**Three assessment briefs:**

1. Which sequence identities define the proposed homology arms?
2. Which part of the donor design is copied into the expected locus?
3. Does the result show a designed sequence or measured recombination success?

**Literature:** [Datsenko and Wanner (2000), PNAS 97:6640–6645](https://doi.org/10.1073/pnas.120163297).

### S13 — CRISPR-assisted cloning

**Task:** Inspect the example’s insert/backbone evidence and complete a method-specific worksheet for this strategy. Use a real tool run only after support has been verified. Record source identities, junction requirements and a validation decision.

**Three assessment briefs:**

1. What role does the CRISPR target have in this cloning strategy?
2. Which repair/donor assumptions remain outside the sequence finder?
3. Which validation would support the intended final sequence rather than target nomination alone?

**Literature:** [Jiang et al. (2015), Nature Communications 6:8101](https://doi.org/10.1038/ncomms9101).

## Integration and CRISPR guide coverage

Retain all 10 genome-integration and 6 CRISPR articles as simplified guides with a short purpose, the components involved, a sequence-based example, evidence needed, support status and source citations. Do not equate generic guide matching with safe-harbor validation, gene editing, recombination performance or RNA-targeting activity. Where not executable, show the relevant input/junction interpretation using an educational worksheet and clearly say there is no corresponding CloneOne run. No invented screenshot for an absent engine.

## Course 2 — Protein Expression Analysis

For every part analyse TAQ, then INS, then R16 in its appropriate noncoding comparison role. Protein metrics for R16 are not a valid learning objective. The course includes prokaryotic and eukaryotic contexts without claiming that every host can process insulin correctly.

### P01 — Select the coding target

**Examples:** TAQ and INS; R16 as negative comparison.

**Practical task:** Compare annotated CDS with genomic DNA/transcript using ORF Finder, Eukaryotic CDS & Transcript Analysis and Translate.

**Evidence to review:** Correct coding intervals and the reason R16 is excluded from protein prediction.

**Three assessment briefs:**

1. Which input contains the selected CDS rather than the full genomic locus?
2. Which reference protein matches your translation?
3. Why should R16 not be assessed as a protein-expression target?

**Reading:** [INS gene study](https://pubmed.ncbi.nlm.nih.gov/6243748/).

### P02 — Read protein-analysis results

**Examples:** TAQ and INS precursor; R16 comparison.

**Practical task:** Use Protein Sequence Analysis on the verified translations. Read length, composition and available physicochemical outputs; document which sequence was analysed.

**Evidence to review:** Output table tied to full-length polymerase or INS precursor, not substituted mature chains.

**Three assessment briefs:**

1. What protein length does the tool report for your selected input?
2. Which displayed property helps interpret your expression objective?
3. Why would the INS precursor and mature insulin not have identical sequence-derived properties?

**Reading:** [INS annotation](https://www.ncbi.nlm.nih.gov/gene/3630).

### P03 — Compare expression hosts

**Examples:** TAQ and INS; RNA context for R16.

**Practical task:** Use GOI Optimization Tool and expression-context controls to compare one recorded prokaryotic and one eukaryotic recipient. Keep the source sequence unchanged for the first comparison.

**Evidence to review:** Comparison of actual host-context results and their evidence labels.

**Three assessment briefs:**

1. Which output changed when you changed the recipient host?
2. Which INS processing requirement is not guaranteed by the selected host profile?
3. Does R16 require a protein-expression objective or an RNA-specific objective?

**Reading:** [INS annotation](https://www.ncbi.nlm.nih.gov/gene/3630).

### P04 — Review CDS optimization

**Examples:** TAQ and INS CDS; exclude R16.

**Practical task:** Use supported coding optimization controls. Compare original and designed CDS, translation identity, feature/junction consequences and scientific warnings.

**Evidence to review:** Original/design fingerprints and a verified preserved protein translation where required.

**Three assessment briefs:**

1. Which sequence bases changed and did the protein translation change?
2. Which optimisation criterion was actually evaluated?
3. Why does that criterion not demonstrate improved measured expression?

**Reading:** [NCBI sequence resources](https://www.ncbi.nlm.nih.gov/guide/sequence-analysis/).

### P05 — Targeting and secretion

**Examples:** INS precursor and TAQ comparison; R16 limitation.

**Practical task:** Use Protein Targeting & Secretion Analysis. Distinguish motif/heuristic outputs from supplied model evidence. Interpret signal-peptide context without promising localization.

**Evidence to review:** Reported candidates, evidence category and a bounded interpretation.

**Three assessment briefs:**

1. Which reported region is relevant to the selected INS secretion objective?
2. Is this output a sequence rule, imported model evidence or a laboratory observation?
3. Why does a predicted signal peptide not establish mature insulin secretion?

**Reading:** [INS annotation](https://www.ncbi.nlm.nih.gov/gene/3630).

### P06 — Inspect expression cassette design

**Examples:** TAQ/INS coding constructs and R16 RNA cassette comparison.

**Practical task:** Review supplied promoter, translation context, orientation and terminator modules. Use Eukaryotic Expression Cassette Validator for the appropriate INS eukaryotic intent; distinguish propagation host from expression host.

**Evidence to review:** Annotation-backed cassette checks and remaining warnings.

**Three assessment briefs:**

1. Which module supplies the expression context for the chosen host?
2. Which sequence junction or orientation did the validator flag?
3. How does an RNA cassette objective differ from a CDS expression cassette?

**Reading:** [Cloning strategy catalog](../../cloneone/services/scientific_guides.py).

### P07 — Interpret precursor maturation and evidence

**Examples:** INS primary case, TAQ enzyme case, R16 comparison.

**Practical task:** Compare the INS precursor translation with curated processing annotations, then separate sequence predictions from tests of protein activity or RNA function.

**Evidence to review:** A worksheet separating RNA processing, protein processing and measured functional evidence.

**Three assessment briefs:**

1. Which step removes introns and which step removes protein segments?
2. Does your translation represent a precursor or mature insulin?
3. Which missing measurement prevents a claim of active insulin, polymerase or functional RNA?

**Reading:** [INS annotation](https://www.ncbi.nlm.nih.gov/gene/3630).

### P08 — Final expression-analysis portfolio

**Examples:** All three cases.

**Practical task:** Summarise the source, objective, tool evidence, host choice and limitations. Connect sequence correctness to the Molecular Cloning validation exercises without treating it as proof of expression.

**Evidence to review:** Three concise evidence interpretations; R16 correctly remains noncoding.

**Three assessment briefs:**

1. Which final artifact corresponds to the source sequence and settings you analysed?
2. What claim is supported by the analysis and what remains unmeasured?
3. What next experiment would test the unresolved expression/function claim?

**Reading:** [NCBI sequence resources](https://www.ncbi.nlm.nih.gov/guide/sequence-analysis/).

## Guide layout and worked-example template

For every listed Basic Tool, workflow stage and scientific guide, author these headings:

1. What this does — one everyday-language paragraph.
2. When to use it — a concrete question.
3. What you need — accepted file type and annotated-versus-raw distinction.
4. Try it — copy/download the correct TAQ, INS or R16 input; numbered controls/settings/actions.
5. What you should see — fixture-backed output, not a screenshot alone.
6. Read the result — a labelled input screenshot and result screenshot with accessible captions.
7. Common mistakes — wrong molecule, wrong strand/frame, missing annotations, stale outputs or incomplete coverage as relevant.
8. What the result cannot prove — one task-specific limitation.
9. References — sources tied to specific claims.

Include Protein Sequence Analysis even though the present Home Basic Tool summary omits it. Derive coverage from the actual public tool registry, not a manually shortened list. Preserve the CDS and RNA final-validation identities separately. AI Review remains optional explanation of consent and preview behaviour; no remote request is required to complete a course.

## Screenshot and result authoring checklist

Capture the current application in a disposable instructional session. Input screenshot: show record ID, selected tool and essential settings. Result screenshot: show outcome plus warnings/limits; hide private names and credentials. Record lesson ID, input SHA-256, expected-result fixture hash, app commit, browser/viewport, language, capture date and caption. Store packaged assets with deterministic names, e.g. `m02-ins-cds-input-en.png`. Validate source and wheel image paths. Do not rely on absolute machine paths or optional external image URLs.

For sequenced validation, label reads synthetic in the UI, screenshot and lesson. Provide coverage, mismatch and indel cases with exact planted truth recorded privately for grading. Rerun exercises after tool changes; old screenshots must not be accepted as evidence that the current program behaves the same.

## Assessment authoring and answer-key release gate

This draft defines 31 assessed parts: 10 common molecular parts, 13 strategy branches and 8 protein parts; exactly **93 question briefs**. Final questions need stable IDs, version, type/options, expected answer or tolerance, evidence requirements, explanation, source and misconception tested. Some briefs need conversion to structured result comparisons after verified runs; no unreviewed free-text automatic scoring.

Every tool-derived answer needs an actual versioned fixture. Public lesson files must not grant certificate status or expose private registry credentials. Questions and sample expected outputs can be educationally visible, but certificate decisions must be recalculated through the trusted assessment boundary; client-supplied score/pass booleans are never authoritative.
