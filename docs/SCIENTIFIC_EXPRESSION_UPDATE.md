# CloneOne 1.3.0 scientific and expression revision

Prepared for Sayed Abdullah, 8 September 2026.

## Baseline and scope

This revision is based on the latest supplied **CloneOne_current_422_tests.tar.gz**, whose application and package declare **1.3.0**. Archive SHA256: `56407608b80af04023dfdc834c2edf5a6f866b69e592db8f5075c67284a6294e`. Its historical filename is not its test count: the clean retained source passes **425 tests** in the validation environment. macOS resource-fork files and dependency environments are excluded from source packaging.

Version **1.3.0** is retained in the application, package and lockfile. The lockfile's old 1.1.0 entry is reconciled. No remote GitHub commit or deployment has been modified. The supplied theme, navigation and window structure are retained; the requested controls and result tables are added inside existing RNA, Protein Sequence Analysis and DNA workflows.

Your latest transcript-to-genome comparison, GFF/GTF/BED annotations, gene-model PNGs, isoform comparisons and UCSC links are preserved. The implementation prompt was written before the changes and is included at `docs/EXPRESSION_ANALYSIS_UPDATE_PROMPT.md`.

## Using the new protein and DNA analysis

1. Open **Protein Sequence Analysis**. Load a protein, or load DNA/RNA and explicitly select its CDS. Imported CDS phase, strand and genetic code are applied. An internal stop requires selection of a particular uninterrupted product; it is never silently deleted.
2. Choose source context, expression host and the desired product/compartment. The comparison covers E. coli cytoplasm/periplasm, Bacillus secretion, S. cerevisiae, Komagataella, Sf9/Sf21, High Five, HEK293/HEK293T and CHO.
3. Supply the matching CDS and optional 5′ transcript context. Only an exact translation match under the stated code is accepted. Original DNA motifs cannot be inferred from a protein alone.
4. Run the analysis. Inspect actual N-terminal, C-terminal and internal sequences, hydrophobic/TM candidates, targeting motifs, glycosylation sequons, basic clusters and low-complexity regions. The tables show amino-acid coordinates and their linked CDS bases. Host priorities state their rules and constraints, rather than a probability of expression.
5. In **New DNA sequence design from this protein**, choose explicit residue boundaries and host. Initiator methionine addition is optional and recorded. Select enzymes and a GC interval. The search preserves the selected translated product and reports remaining sites, homopolymers and overall/local GC violations. It does not guarantee a feasible synonymous solution.
6. Inspect/download the designed FASTA and annotated GenBank, and use the handoff to **GOI Cloning Tool**. Host, genetic code, selected region and prior evidence provenance travel with the DNA. Prior model coordinates refer to the original protein; a changed protein requires new predictions.

The protein report PDF continues to contain physicochemical calculations. CSV contains expression-region/host tables; JSON contains the complete expression evidence. Newly generated DNA has FASTA/GenBank exports. Source RNA is preserved unless the user makes an explicit, recorded change.

## Evidence imports and folding

All imports are local, within **Import model / database evidence**. No user sequence is automatically transmitted.

| Format | Identity and provenance required | Meaning |
|---|---|---|
| CloneOne evidence JSON | Exact sequence SHA256, molecule, method/version, database/release, run status and zero-based half-open regions | Validated import contract for SignalP, topology, InterPro/Pfam/CDD/UniProt, disorder, solubility, structure and RNA/reference evidence |
| SignalP 6 `prediction_results.txt` | Original model-input FASTA, matching ID, version and organism mode | Signal type and reported cleavage boundary; completed OTHER result remains distinguishable from not-run |
| InterProScan 5 TSV | Matching ID, exact protein MD5/length, program version and database release | Signature regions with their original member-method score; missing TSV rows do not prove a no-hit result |
| Infernal default `tblout` | Original FASTA, ID, cmscan/cmsearch choice, version and Rfam release | Score, inclusion flag, strand and region; optional verified accession-to-class mapping enables RNA-feature selection |
| tRNAscan-SE table | Original FASTA, ID, version, taxonomic mode and model release | Coordinates, anticodon/isotype, score and special flags; flagged rows are retained without automatic acceptance |

Native RNA table import is enabled for DNA input. RNA-alphabet evidence can use the JSON contract matching that exact alphabet. Infernal fmt 2 and alternative program output formats are not silently reinterpreted; convert them explicitly or use the JSON contract. Native parsers were verified with synthetic format fixtures; the proprietary/trained models were not executed in this validation.

A JSON template is available on request within the evidence panel. Required example fields:

```json
{
  "schema_version": 1,
  "sequence_sha256": "SHA256_OF_THE_EXACT_UPPERCASE_SEQUENCE",
  "molecule_type": "protein",
  "method": "SignalP",
  "method_version": "ACTUAL_VERSION",
  "database": {"name": "none", "release": "not applicable"},
  "run_status": "completed",
  "coordinate_system": "zero-based-half-open",
  "settings": {"organism": "eukarya"},
  "hits": [{"start": 0, "end": 20, "type": "signal_peptide", "label": "Imported signal prediction"}]
}
```

Use `not_run`, `unavailable`, `failed`, `timed_out` or `completed` accurately; only completed evidence may contain successful predictions. The software verifies schema and sequence identity, not the authenticity of a claimed external output. Model versions/releases must be the ones actually used. A prediction of cleavage is not experimental proof of maturation.

**Optional RNA folding:** the existing panels can invoke an installed ViennaRNA Python package in a separate process. The limit is 1,500 nt per explicitly selected window, with a 20-second UI timeout and recorded model settings, temperature, version and sequence hash. It reports MFE/ensemble/centroid evidence. Missing packages, failure and timeout have separate outcomes. This does not predict protein tertiary structure, RNA modifications, pseudoknots, RNP assembly or expression yield.

**Protein folding/solubility:** the built-in layer is a sequence risk screen. Cysteine count does not determine disulfide topology; a glycosylation sequon does not establish occupancy; hydropathy is not a complete topology model, especially for beta barrels. Structure, disorder and solubility models can supply imported evidence. No automatic 3D structure or calibrated soluble-yield prediction is claimed.

## Codon-frequency input

The optional JSON object must contain `host`, `source`, `release`, `genetic_code` and `frequencies`. The host must exactly match the selected design host label. `frequencies` maps every sense codon in the selected genetic code to a finite nonnegative count/frequency, including explicit zeros; the sum for each amino acid must be positive. Codon keys may use T or U, normalized to T. Stops are optional. The source is recorded, not independently authenticated. Without this file the program labels its codon preferences as heuristic. Relative codon adaptation to an imported table is not an expression probability.

## Review implementation map

| Review | Implemented behaviour | Main code and verification |
|---|---|---|
| F01 | Sequence/settings fingerprints invalidate RNA/protein plans, cassettes, primers, designs, results and downloads | `analysis_identity.py`; RNA/protein/eukaryotic UI; Streamlit state tests |
| F02 | Copy count, strand, promoter/terminator annotation direction, both-strand transcription paths and preservation checks; absent functional evidence stays UNVERIFIED | `construct_validation.py`; architecture and reverse-path regressions |
| F03 | Explicit whole-record or selected RNA feature; compound/minus extraction, precursor flanks, unresolved-strand rejection | `rna_expression.py`, `feature_coordinates.py`; synthetic and NCBI extraction cases |
| F04 | RNA labels and lengths cannot establish database-backed family identity; bounded U1/U11/U12 matching; coding tRNA-ligase is not tRNA | `rna_analysis.py`; review regressions and U1/U6/U11/U12 records |
| F05 | Separate source, host, compartment and objective; mitochondrial scope resolved ahead of nuclear rules; unsupported context remains unverified | `rna_expression.py` and RNA UI; mitochondrial-plan regression |
| F06 | Golden Gate checks Type IIS cut geometry, defined compatible overhangs, internal/junction sites, PCR fragments and removal of sites | `cloning_tools.py`, `restriction_tools.py`; BsaI/BsmBI/AarI fragment reconstruction tests |
| F07 | Circular overlap slicing and both insert/vector preparation; repeat ambiguity explicit; homology view clearly scoped to plasmid assembly | `cloning_tools.py`; origin and overlap cases. Genomic integration requires an explicit locus and is not inferred from this view |
| F08 | Sanger insertion/deletion events, quality filtering, supported consensus, unknown coverage, minimum-read support and structured no-alignment | `sanger_tools.py`, sequencing callers; indel/support/quality regressions |
| F09 | CDS `codon_start`, `transl_table`, supported `transl_except`, partial/pseudo evidence and comparison with imported protein | `cds_annotations.py`, eukaryotic/translation services; alternate-code/Sec and NCBI CDS comparisons |
| F10 | Shared both-strand recognition scanner with separate cut coordinates; final synonymous constraints and accurate unchanged-CDS reporting | `restriction_tools.py`, `expression_tools.py`, `expression.py`, `protein_dna_design.py`; reverse Type IIS and local-GC cases |
| F11 | Internal stops rejected or explicitly separated; overlapping sequons retained; actual sequence regions and host constraints displayed | Protein profiling/host/DNA services and panels; sequence/stop/overlap/native-evidence cases |
| F12 | Independent RNA/cassette/transcript scopes, noncoding stop option disabled, immutable feature transforms and annotated exports | `construct_validation.py`, `feature_coordinates.py`, `sequence_utils.py`; GenBank/mirrored-exon/partial-boundary cases |
| F13 | Bounded optional ViennaRNA worker with sequence identity, model settings, version, timeout and explicit state | `rna_folding.py`, evidence controls; malformed/oversize/timeout tests |

Broader recommendations: GFF3/GTF/genePred imports explicitly validate contig, strand, phase and bounds; `.gp` remains GenPept. BED12 and your transcript matching remain available. Partial exact-block matches cannot delete unmatched transcript bases to invent a CDS. Matching is bounded and explicitly not a splice-aware aligner. Primer3 conditions are centralized; full tailed-oligo structures and annealing Tm remain separate, with >60-nt structure calls marked not-run. Circular CRISPR boundary sites are supported; specificity remains scoped to the supplied background. AI review remains a request preview and cannot upgrade scientific finding statuses.

## Reference panel and reproducibility

The updated application passes **480 tests**, including scientific regressions and Streamlit workflow-state checks; the clean supplied baseline passes **425**. Validation used Python 3.12.13, Biopython 1.88, Streamlit 1.62.0, primer3-py 2.3.1 and pytest 9.1.1. This was a source-level run with the recorded environment, not a fresh installation of every locked dependency. Test logs and dependency versions are included in `docs/validation`.

The separate development data archive contains 13 exact NCBI GenBank snapshots and synthetic negative-control files. No reference database or model weights are bundled into the application. `benchmarks/reference_panel.json` pins both accession versions and file/sequence SHA256 values.

The panel covers INS, GAPDH, ACTB, RPLP0 and HPRT1 mRNA; genomic INS; E. coli K-12 and M. jannaschii RNA annotations; human mitochondrial RNA annotations; U1, U6, U11 and U12. It tests CDS translation against imported proteins, feature extraction against INSDC/Biopython extraction, mirrored compound coordinates and RNA-subtype handling. Genomic mitochondrial CDS maturation is outside this panel's RNA-feature scope. Incomplete-stop or unsupported translation exceptions require explicit curated processing evidence; the tool does not invent poly(A)-completed coding DNA.

Run from the updated source directory after extracting the data archive:

```bash
python -m pytest -q
python benchmarks/run_reference_benchmark.py --data /path/to/CloneOne_Reference_Test_Data/references --output reference_results.json
```

The reference run completed **613 checks across 13 records, including 289 RNA features**. All passed. These are checks of annotation handling and sequence invariants, not 613 biological experiments. Without a trained family-model run, all 289 blind RNA inputs remain unresolved; this is reported rather than counted as correct negatives. Model-based precision/recall, protein-solubility accuracy and experimental expression performance remain unmeasured.

The manifest and runner permit repeatable checks; missing files are NOT_RUN and changed bytes fail. Public data and annotation snapshots can change while accession sequence versions remain the same, so retain the supplied exact files for a repeatable run. Synthetic cases are explicitly labelled and are not database examples.

## Scientific sources

- [Rfam 15](https://academic.oup.com/nar/article/53/D1/D258/7889252) and [Rfam annotation documentation](https://docs.rfam.org/en/latest/genome-annotation.html): family-model evidence and specialized RNA tools.
- [tRNAscan-SE 2.0](https://academic.oup.com/nar/article/49/16/9077/6355886) and [official source](https://github.com/UCSC-LoweLab/tRNAscan-SE): taxonomic models and special tRNA flags.
- [SignalP 6.0 paper](https://www.nature.com/articles/s41587-021-01156-3) and [official output documentation](https://github.com/fteufel/signalp-6.0/blob/main/installation_instructions.md): signal classes, cleavage and native result format.
- [InterProScan output documentation](https://interproscan-docs.readthedocs.io/en/v5/OutputFormats.html): exact protein digest, length, signature coordinates and member-method scores.
- [INSDC feature table](https://www.insdc.org/submitting-standards/feature-table/) and [NCBI feature guidance](https://www.ncbi.nlm.nih.gov/genbank/feature_table/): CDS phase, code, exceptional translation and feature semantics.
- [ViennaRNA RNAfold documentation](https://viennarna.readthedocs.io/en/latest/man/RNAfold.html): model-dependent RNA folding and ensemble calculations.
- [Golden Gate](https://journals.plos.org/plosone/article?id=10.1371/journal.pone.0003647), [Gibson assembly](https://pubmed.ncbi.nlm.nih.gov/19363495/) and [Primer3](https://pubmed.ncbi.nlm.nih.gov/22730293/): assembly and thermodynamic calculation principles.
- [Kudla et al.](https://www.science.org/doi/10.1126/science.1170160): expression effects of synonymous sequence context; codon preferences alone do not establish yield.
- Every reference file's direct NCBI source and SHA256 are recorded in the panel manifest. The original scientific review contains the broader literature discussion.
