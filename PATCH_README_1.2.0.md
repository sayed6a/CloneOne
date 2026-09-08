# CloneOne 1.2.0 — Protein Expression Profiling Update

This release expands **Protein Sequence Analysis** into a host-aware recombinant-protein profiling tool while preserving all existing CDS and RNA workflows.

## Biological separation

The visible tool name remains **Protein Sequence Analysis** in both Basic Tools sections.

- **Prokaryotic Analysis** applies bacterial/archaeal/phage context and prokaryotic expression-host interpretation.
- **Eukaryotic Analysis** applies mammalian/insect/yeast/fungal/viral context and eukaryotic expression-host interpretation.

## Built-in sequence-derived screening

CloneOne reports conservative *candidate* features rather than claiming database-grade annotation:

- N-terminal secretion/signal-anchor candidates
- Tat-like N-terminal context in prokaryotic mode
- bacterial lipobox-like candidates
- transmembrane-like hydrophobic regions
- low-complexity regions
- cysteine/disulfide burden
- eukaryotic N-X-S/T glycosylation sequons
- selected N/C-terminal recognition/localization motifs
- selected functional motif candidates
- host-aware expression liabilities

## External evidence architecture

The tool lists the appropriate validation layer for each analysis and does not fabricate results from resources it has not queried. Supported future/optional adapters include NCBI CDD, Pfam/HMMER, InterPro, UniProt, PROSITE, SignalP, Phobius, DeepTMHMM, PSORTb, DeepLoc, IUPred, NetSurfP, Protein-Sol, AGGRESCAN3D, Foldseek, PHROGs and HHpred.

No large protein/domain/reference database is bundled into the public distribution.

## Interpretation rule

The host assessment is a rule-based compatibility summary, **not a probability of soluble expression, functional expression, or shelf life**. Functional domains and externally validated motifs should be reviewed before truncation or sequence engineering.
