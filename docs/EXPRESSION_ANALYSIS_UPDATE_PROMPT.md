# Implementation prompt: CloneOne expression analysis update

Requested by Sayed Abdullah; prepared 7 September 2026 before implementation.

Initial baseline: CloneOne.zip. User subsequently supplied CloneOne_current_422_tests.tar.gz; use that latest archive as the final source/patch baseline and preserve its transcript-analysis additions. Apply all recommendations in
CloneOne_Scientific_Code_Review(1).md, including findings F01–F13 and the broader
analysis improvements. Incorporate the intended RNA workflow from the supplied
RNA revision/visualization packages. Enhance the existing Protein Sequence Analysis
tab with linked protein and coding-DNA analysis. Produce working code, meaningful
regressions, an applicability-checked patch, and a clean source ZIP.

## Constraints

- Preserve the latest archive version 1.3.0 (superseding the initial 1.0.0 baseline); reconcile its 1.1.0 lock entry to 1.3.0. Keep version 1.3.0 in application, package and lock metadata.
- Keep the existing theme, navigation and layout patterns. Add the requested
  capabilities inside existing protein, DNA and RNA workflows. Keep RNA expression
  separate from CDS expression, with action-based progression to cloning.
- Preserve user RNA sequence unless a deliberate, recorded edit is requested.
  Codon optimization must never apply to noncoding/structural RNA.
- Retain coordinate/provenance contracts. Internal coordinates are zero-based,
  half-open; displayed residue/base positions are explicitly one-based.
- Run locally; never transmit user sequences automatically. No bundled reference
  database or proprietary model weights. Evidence imports must identify the exact
  sequence, method, version/database release, coordinates and run status.
- Do not equate heuristic screens with trained models, domain annotations, solved
  structures, soluble-expression probabilities or experimental validation.

## Required implementation

1. F01: fingerprint every scientific input and setting, invalidate derived RNA and
   protein results/downloads on changes, and avoid repeated expensive scans.
2. F02–F05: extract selected RNA features including compound/minus-strand locations;
   retain unresolved strand; separate whole-record and feature intent; classify from
   scoped annotation/evidence rather than labels/length. Resolve compartment before
   class, distinguish host/source/objective, and preserve biological requirements
   independently of whether a component is supplied in insert or vector. Validate
   architecture using PASS/FAIL/UNVERIFIED/NOT APPLICABLE and explicit evidence.
3. F06–F07/F10/F12: share strand-aware restriction coordinates and construct checks;
   model Type IIS cleavage, compatible ends, PCR preparation, removed recognition
   sites, internal/final junction sites; correct circular overlaps; preserve all
   payload features through assembly and immutable map/annotated export. Require
   an explicit locus for genomic recombination rather than inferring one from a
   plasmid insertion coordinate.
4. F08–F09: retain indels/quality/coverage in Sanger verification and observed
   consensus; handle no alignment. Honor annotated CDS codon_start, transl_table,
   recognized transl_except, partial/pseudo status and imported translation checks.
5. F11/new protein scope: reject internal stops rather than concatenate products;
   enumerate overlapping motifs. Show actual N-terminal, C-terminal and internal
   motif sequences with residue and linked nucleotide coordinates. Distinguish
   export signals, signal anchors, TM candidates, targeting/retention motifs,
   glycosylation sequons, low complexity, hydrophobic/charge/composition risks.
   Provide transparent folding/solubility risk interpretation and compare suitable
   host/compartment choices across bacteria, yeast, insect and mammalian systems.
   Incorporate optional imported SignalP/topology/domain/structure evidence with
   provenance; do not invent model results when unavailable.
6. Link protein to its validated CDS/genetic code; analyze both levels, including
   coding integrity, local GC, repeat/homopolymer/restriction and context-dependent
   regulatory motifs, 5′ RNA structure where available, and full construct junctions.
   Let users select an explicit protein region and carry it, host and evidence into
   new DNA sequence design; preserve translation and report unresolved constraints.
   Accept documented host codon-frequency tables and label preset heuristics.
7. F13/evidence: add validated RNA family/tRNA/reference and protein evidence imports,
   bounded optional local folding with timeout/settings/version/hash, and separate
   not-run/unavailable/failed/timed-out/completed states. Report precursor versus
   mature sequence scope and limitations of structure interpretation.
8. Broader review: preserve compound/fuzzy annotation evidence; support explicitly
   typed GFF3/GTF/genePred transcript annotation without reinterpreting GenPept .gp;
   keep raw ORF/splice hypotheses exploratory. Record consistent primer thermodynamic
   settings and full-oligo versus annealing metrics/model limits. Handle circular
   CRISPR boundary sites, retain local specificity scope, and prevent AI prose from
   upgrading absent/failed scientific evidence.
9. Add a development-only pinned benchmark specification/runner and synthetic negative
   controls. Do not claim biological accuracy from software test counts. Document
   every review recommendation, implementation location and verification evidence.

## Acceptance

Run the baseline suites plus regressions for every reproduced defect and new
scientific invariant. Exercise GUI state transitions with Streamlit AppTest.
Verify both-strand/circular/compound/overlap/indel cases and actual exported sequence
and feature continuity. Check optional-engine failure paths. Apply the generated
patch to a clean latest-archive copy and compare it with the delivered source tree.
Record tests, environment, baseline hashes, changes and remaining evidence limits in
the update notes. Include this prompt in the deliverable and then implement it.
