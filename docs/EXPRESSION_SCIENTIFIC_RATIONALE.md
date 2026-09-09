# Scientific rationale for the CloneOne input and expression revision

**Scope:** the delivered CloneOne 1.3.0 source with 480 passing baseline tests, extended without changing the donor list or version. Literature and manufacturer documentation were reviewed on 8–9 September 2026. This is a targeted scientific software review, not a systematic review or an experimental validation of expression yields.

The design question is what can be established about an input and its proposed expression product **before cloning**. The implementation separates input identity, sequence observations, model evidence, recipient requirements and proposed changes. A selected host or source label is not evidence that the construct is biologically compatible. Likewise, a sequence score is not an experimentally calibrated probability of soluble expression.

## 1. Input identity and coding integrity

FASTA is not a universal metadata schema. CloneOne recognizes explicit gene/organism fields and the documented UniProt OS/GN convention, while retaining the original header/accession. GenBank source/CDS annotations take precedence when a coding feature is selected. It does not infer a single gene name from the first feature on a multi-gene genome. The chosen display name is a user-controlled label carried through analysis and reports. [UniProt FASTA header documentation](https://www.uniprot.org/help/fasta-headers).

The initial orientation screen asks a narrow question: does the complete supplied interval, in either orientation, have a supported start, an in-frame terminal stop and no internal stop under the stated code? ATG, GTG and TTG cover the three starts requested for this interface. They are not all possible initiation codons. Interpretation depends on the NCBI genetic code and initiation context, so mitochondrial/other-code annotations must not be silently treated as nuclear or standard bacterial coding sequences. [NCBI genetic-code tables](https://www.ncbi.nlm.nih.gov/Taxonomy/Utils/wprintgc.cgi).

**Implementation:** `sequence_utils.coding_boundary_summary` preserves ambiguous bases; `sequence_orientation_summary` evaluates both complete orientations without modifying the sequence. `sequence_io.sequence_metadata` and `rename_sequence_document` keep display identity separate from provenance. All shared/legacy input controls call the same summary helper. A small session cache avoids repeating orientation calculations on unchanged inputs. No sequence enters a global cross-user cache.

**Limits:** a UTR-containing fragment, a long genome or a genuine partial CDS may remain unknown. An apparent start-to-stop interval is a candidate, not proof of the biological product. Known-base GC and ambiguity are reported separately. Full ORF and transcript tools remain responsible for selecting internal/spliced products.

## 2. Recipient identity is separate from a codon model

NCBI Taxonomy provides organism names and lineage; it does not describe the expression phenotype of every cell line or engineered derivative. CloneOne therefore first identifies the selected recipient, then states whether it has a bundled heuristic preset, a disclosed surrogate, a supplied frequency table or only generic sequence constraints. An ambiguous custom name remains unresolved. [NCBI taxonomy name/status lookup](https://www.ncbi.nlm.nih.gov/Taxonomy/TaxIdentifier/tax_identifier.cgi), [NCBI Taxonomy database update](https://academic.oup.com/nar/article/53/D1/D1711/7848842).

The registry contains common bacterial production contexts, B/BL21 and K-12 derivatives, probiotics and other bacterial species; archaeal representatives; yeast, insect and mammalian systems; algae and zebrafish. Its categories support construct review. They are not a universal ranking of commercially useful hosts, and an organoid is not treated as a validated antibody-production platform simply because it is mammalian.

**Implementation:** `expression_hosts.resolve_host` uses exact curated aliases or explicit taxonomy evidence. For a custom taxon it walks represented ancestors from nearest to more distant and uses a profile only when there is a unique supported match. E. coli has more than one strain-labelled preset, so an unlisted E. coli strain does not arbitrarily inherit one. A custom human cell line can disclose the existing HEK293 surrogate, without claiming cell-line-specific measurements. Category conflicts are rejected. Unknown/custom eukaryotes never receive bacterial initiation rules.

The existing preferred-codon maps were audited: BL21/K-12, Sf9/High Five and HEK293/CHO share maps within each pair. That fact is visible in the result. It would be misleading to represent new strain names as independently calibrated optimization algorithms. A validated, complete frequency table can drive the existing design search; its source, release, host and genetic code follow the output.

## 3. Sequence inspection must precede recoding

Annotations identifying introns or a joined CDS provide evidence that a genomic input needs transcript/CDS resolution. Short splice-like motifs alone are insufficient to identify an intron or classify the source organism. The update blocks whole annotated genomic products with unresolved introns/split coding features, routes the researcher to the existing eukaryotic analysis workflow, and describes weak motif matches as candidates. An imported taxonomic label can contradict the donor selection; the software reports that conflict without claiming sequence-only organism identification.

This is an implementation inference from the distinction between annotated genomic/transcript records and short sequence observations. It intentionally does not introduce a trained intron or taxonomic classifier. Existing transcript matching, GFF/GTF/BED import, isoform comparisons and selected-feature extraction remain in use.

Both prokaryotic and eukaryotic DNA contexts are screened regardless of the selected source label. The result may contain regulatory candidates, missing boundaries, an existing N-terminal hydrophobic region or an imported-annotation conflict. These findings cannot eliminate every false positive/negative, but they prevent several concrete forms of blind recoding.

**Implementation:** `expression_preflight.inspect_expression_input` runs before construct assembly. Source and recipient genetic-code conflicts are handled explicitly. Existing terminal fusion sequences are not appended a second time, including an N-terminal His sequence immediately after an initiator. An existing signal/anchor candidate blocks automatic addition of a second selected secretion leader until a mature product has been chosen. A sequence match does not prove that a feature was engineered or is already experimentally optimal.

## 4. Manufacturer documents imply construct-specific checks

| Context | Evidence and implication | Implemented response |
|---|---|---|
| E. coli pET/BL21 derivatives | The pET manual distinguishes host/vector expression architecture and strain features, including supplemental tRNAs and oxidizing-cytoplasm contexts. A strain label is not a measured codon-frequency model. | Promoter/polymerase and export-context review; Rosetta and Origami notes; explicit shared/surrogate codon basis |
| Komagataella/Pichia | Alpha-factor fusions depend on cleavage junctions and processing; the mature N terminus can be affected by Kex2/Ste13 context. | Examine the existing leader and intended mature boundary; do not infer a whole alpha-factor signal from KR alone or append a duplicate leader |
| Insect cells | Baculovirus/vector design and secretion signals are distinct components; secretory glycosylation cannot be inferred from a sequon alone. | Separate insect-cell context; ask for the actual vector/pathway and product processing requirements |
| CHO/HEK systems | Commercial expression systems specify cell, vector and production context. A generic mammalian label cannot reproduce all those conditions. | Recipient-specific transcript/secretion/processing review, with species surrogates clearly disclosed |
| Algae and fish | These categories do not establish compartment, tissue, delivery or codon frequencies. | Require construct-specific context; distinguish algal nuclear/chloroplast expression; no silent mammalian or yeast default |

The bacterial rules are informed by the [Novagen/Merck pET System Manual, TB055](https://www.sigmaaldrich.com/deepweb/assets/sigmaaldrich/product/documents/147/299/tb055.pdf). The yeast processing rule is informed by the [Thermo Fisher EasySelect Pichia manual](https://documents.thermofisher.com/TFS-Assets/LSG/manuals/easyselect_man.pdf) and its [yeast-expression technical guidance](https://www.thermofisher.com/us/en/home/technical-resources/technical-reference-library/protein-expression-support-center/yeast-expression-support-getting-started.html). These documents support context checks, not a promise of increased yield from a particular synonymous sequence.

For insect systems, the [manufacturer's insect-expression handbook](https://www.thermofisher.com/us/en/home/life-science/protein-biology/protein-biology-learning-center/protein-biology-resource-library/protein-expression-handbook/pex-handbook-insect-cell-based-protein-expression.html) distinguishes bacmid generation, insect-cell expression and vector-specific secretion components. For mammalian systems the [ExpiCHO user guide](https://documents.thermofisher.com/TFS-Assets/LSG/manuals/MAN0014337_expicho_expression_system_UG.pdf) and [Expi293 user guide](https://documents.thermofisher.com/TFS-Assets/LSG/manuals/MAN0019402_Expi293_ExpressionSystem_3L_UG.pdf) provide system context. Their operating procedures are not replaced by CloneOne's sequence screens.

A vector map helps locate a leader, tag, promoter or junction, but a map is not a validation of processing in a recipient. The [SnapGene pPICZα A map](https://www.snapgene.com/plasmids/yeast_plasmids/pPICZ%28alpha%29_A) was treated as construct context alongside the manufacturer's manual, not as evidence that every alpha-factor fusion will secrete correctly. No supplier vector database is bundled by this revision.

## 5. Protein regions must be inspectable and evidence-labelled

The existing protein module already contained signal/anchor, Tat-like, lipobox-like, hydrophobic, low-complexity, glycosylation and selected terminal/functional motif screens. The audit found that a separate targeting path used different hydropathy criteria and omitted overlapping N-X-S/T matches. The revision routes those paths through shared primitives. Agreement between duplicate code paths is now a consistency check, not two independent biological predictions.

SignalP 6 is a trained signal-peptide model with signal classes and cleavage predictions. CloneOne's hydrophobic N-terminal candidate has a different evidential scope. It does not infer a cleavage boundary. A supplied SignalP result retains the method/version, organism mode, probabilities, original-sequence identity and any predicted cleavage position. [SignalP 6 paper](https://www.nature.com/articles/s41587-021-01156-3).

The LPXTG family illustrates why short motifs need architecture. Cell-wall sorting signals have been studied in the context of downstream hydrophobic and charged regions. CloneOne therefore distinguishes a weak LPXTG-like match from a candidate supported by downstream membrane/basic-tail context. It still does not claim experimental anchoring or universal coverage of Gram-positive sorting mechanisms. [Schneewind and colleagues, cell-wall sorting study](https://pmc.ncbi.nlm.nih.gov/articles/PMC413927/).

Exact regions are reported using inclusive 1-based residue positions and displayed as sequence text with highlighted context. Internal coordinates remain zero-based, half-open. N- and C-terminal location is stated explicitly. Basic clusters, N-X-S/T sequons and terminal retention/targeting patterns remain candidates: they do not independently prove nuclear import, glycan occupancy or localization.

**Implementation:** shared primitives live in `protein_profiling.py`; `eukaryotic_analysis.analyze_protein_targeting` and legacy `expression_tools` adapt their established outputs to those calculations. `expression_host_analysis.py` combines actual sequence observations with the recipient and product objective. `protein_expression_panels.py` shows the matched region, sequence and evidence and maps it to a translation-verified CDS when available.

## 6. Folding, solubility, stability and extraction require different evidence

| Property or question | What this update can report | What it cannot establish from that result |
|---|---|---|
| Theoretical pI | Sequence-derived value; acidic/basic relative to pH 7 | A universally optimal purification pH or solubility |
| GRAVY | Mean Kyte–Doolittle hydropathy; positive/negative direction and scale | A calibrated soluble-expression probability |
| Instability index | Composition estimate with the conventional 40 threshold and explanation | Experimental half-life, storage stability or degradation in a particular host |
| Hydrophobic segments | Alpha-helical membrane/signal/anchor candidates with coordinates | Definitive topology, beta-barrel exclusion or easy extraction |
| Low complexity/basic clusters | Inspectable composition/motif candidates | A validated 3D fold, disorder assignment or nuclear localization |
| Cysteines/sequons | Sequence burden and processing questions | Disulfide connectivity or glycan occupancy |
| Tags | Candidate fusion/cleavage strategies and retained existing sequences | Guaranteed solubility after fusion or tag removal |

The values and instability interpretation follow the [ExPASy ProtParam documentation](https://web.expasy.org/protparam/protparam-doc.html). pI and GRAVY are not converted into generic “good/bad” labels because the desired compartment, formulation and protein function determine what is useful.

Published MBP work supports treating a solubility tag as a construct option whose effect depends on the fusion. It does not justify predicting that any insoluble target will be rescued. CloneOne distinguishes affinity capture from soluble expression and reminds the user to assess the product after cleavage. [Nallamsetty and Waugh, MBP fusion study](https://pmc.ncbi.nlm.nih.gov/articles/PMC2129132/), [Hewitt and colleagues, MBP expression study](https://pmc.ncbi.nlm.nih.gov/articles/PMC3169393/).

The selected-host result gives concrete actions for membrane extraction, required processing and a soluble-domain alternative. It does not generate an unmeasured detergent/buffer optimum or shelf-life estimate. Existing sequence-based purification guidance remains labelled as a starting point.

## 7. Domain, HMM and structure evidence

InterProScan combines member-database signatures; their output fields and score scales must retain their originating method. CDD domain annotations likewise need the database/method identity. The revision continues the existing evidence schema instead of flattening every hit into a universal confidence score. [InterProScan 5 output specification](https://interproscan-docs.readthedocs.io/en/v5/OutputFormats.html), [NCBI Conserved Domain Database](https://www.ncbi.nlm.nih.gov/Structure/cdd/cdd.shtml), [CDD database paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC6943070/).

The new HMMER adapter interprets hmmscan and hmmsearch domain tables correctly: the protein is the query for hmmscan and the target for hmmsearch. Protein alignment coordinates, HMM coordinates and envelope coordinates are separate. Independent domain E-values are retained alongside conditional E-values and domain scores. The review threshold is explicitly not a Pfam gathering cutoff or HMMER inclusion flag. An empty/unmatched table cannot prove that a particular protein was analyzed. [HMMER 3.3 user's guide, author manual mirrored by Institut Pasteur](https://gensoft.pasteur.fr/docs/hmmer/3.3/Userguide.pdf), [HMMER source project](https://github.com/EddyRivasLab/hmmer).

Imported evidence is bound to the exact sequence by the shared hash/schema contract. Native formats additionally use the original FASTA or native MD5/length fields. This authenticates sequence correspondence and schema, **not the provenance of a user-created output file**. Completed/failed/unrun states remain distinct. Models that have not run do not produce negative predictions.

The existing JSON contract can represent CDD, Pfam, topology, disorder, solubility and structure results. The new native adapter makes common HMM output easier to use. No external model weights or biological reference databases are installed or shipped. InterProScan 6 has its own current output documentation; this release's native TSV adapter is explicitly for version 5 rather than assuming cross-version compatibility. [InterProScan 6 output documentation](https://interproscan6.readthedocs.io/latest/output/).

## 8. Protein-to-DNA design and evidence continuity

Synonymous optimization can change DNA features while leaving signal peptides, membrane segments and functional motifs intact. Removing such a region is a protein-product decision. CloneOne makes those decisions explicit through selected residue boundaries and an optional initiator. It warns when a chosen boundary crosses an imported region and never automatically deletes a hydrophobic stretch.

The existing DNA-design search remains the single implementation. It evaluates selected recognition sites, composition/GC and supported codon preferences or supplied frequencies. It verifies translation and reports unresolved sequence constraints. A code that conflicts with the validated recipient/compartment is rejected. Custom-host identity and any surrogate remain attached through the handoff. Source-domain evidence accompanies the design but is not relabelled as a new model run on the changed protein.

The existing linked-DNA analysis requires an exact CDS-to-protein translation match. Without the original CDS, original transcript/regulatory motifs are marked unassessed. A new DNA design can still be evaluated. Optional RNA folding retains the earlier bounded local-window implementation; its result is not evidence of expression yield or protein folding.

## 9. Scientific regression evidence and remaining uncertainty

The audit's synthetic counterexamples cover overlapping sequons, ambiguous nucleotide handling, source metadata, internal protein stops and shared codon presets. New regressions cover category mismatch, unresolved custom hosts, custom taxonomy surrogates, genomic introns before recoding, weak splice-like motifs, terminal-tag duplication, both HMMER program orientations, exact-sequence evidence binding, recipient genetic codes, name/report continuity and stale state through handoffs.

The previous release's RNA, Sanger-indel, cloning, annotated-CDS and circular-coordinate regressions remain part of the suite. Final test totals and browser observations are in the supplied validation report. Passing tests establish the specified software behavior on those cases. They do not establish sensitivity/specificity on a curated biological benchmark or validate expression in all listed hosts.

The most useful future validation data would be a versioned, permission-compatible benchmark of experimentally characterized leaders, membrane proteins, soluble domains and failed/successful expression constructs, with source/recipient/assay provenance. Such a benchmark is deliberately not fabricated from product names, codon presets or synthetic regression sequences. Any later calibrated model should be evaluated on held-out biological data and retain these existing evidence and handoff contracts.
