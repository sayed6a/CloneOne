# CloneOne 1.1.0 RNA update

## Scope

CloneOne 1.1.0 adds RNA-specific analysis and expression planning while keeping the established CDS/protein workflow independent.

### Basic Tools

- `Prokaryotic Analysis -> RNA Sequence Analysis`: prokaryotic RNA rules only.
- `Eukaryotic Analysis -> RNA Sequence Analysis`: eukaryotic RNA rules only.
- Both entries intentionally use the same visible tool name.
- ORF Finder and Translate retain their existing purpose and only add RNA detection/routing guardrails.

### Cloning Workflow

- `CDS Expression Cloning`: existing GOI optimization/cloning/validation/primer/AI-review stages.
- `RNA Expression Cloning`: separate RNA-class, host, objective, transcription-system and processing-aware workflow.
- Structural/regulatory RNA is never automatically codon-optimized.
- The RNA workflow does not bundle promoter, vector, RNA-reference or biological-part sequences. A cassette is assembled only from user-supplied regulatory/processing DNA plus the supplied RNA gene.

## Scientific implementation boundary

The built-in RNA classifier is annotation-first and intentionally conservative. Raw sequence-only classification uses transparent screening rules for a small set of common RNA cases and must not be confused with Rfam/Infernal or tRNAscan-SE family-model confirmation.

Optional local ViennaRNA support can calculate MFE/ensemble/centroid structure information if the Python `RNA` package is installed. It is not required for core RNA classification and no sequence is sent to an external server.

## Important current limitations

- Rfam/Infernal databases/models are not bundled or queried automatically.
- tRNAscan-SE is not bundled or invoked automatically.
- Raw ambiguous RNA sequences may remain `uncertain`, by design.
- RNA Expression Cloning currently creates the expression plan and an optional linear DNA cassette from user-supplied parts; it does not invent promoter sequences or automatically choose a proprietary/reference vector.
- A generated DNA cassette does not establish functional RNA expression. rRNA/tRNA/snRNA/snoRNA can require host-specific processing, modification, localization and RNP/ribosome assembly.

## Validation targets added

Regression coverage includes annotated/raw bacterial 16S, human-like 18S, RNA-alphabet detection, mammalian Pol-I/Pol-II/Pol-III routing, prokaryotic rRNA processing-aware planning, user-supplied cassette assembly, Basic Tools domain separation and RNA guardrail source checks.

## Release version

`1.1.0`
