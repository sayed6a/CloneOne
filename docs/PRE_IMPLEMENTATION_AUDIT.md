# CloneOne audit before the input, interface and expression revision

## Baseline and audit scope

The baseline is the delivered CloneOne 1.3.0 scientific-expression update, confirmed by the user with 480 passing tests. Its source ZIP SHA256 is `db2964b1713e4f6c268f6e8daef607ff89d9cf1467b83eba679bbc71796d419e`. The inventory covers the entire 255-file package; detailed inspection follows the existing input, navigation, comments, protein and GOI execution paths. This document records the design decisions before application-code changes.

The latest correction takes precedence: **keep the GOI donor list unchanged**. Add the Prokaryotic/Eukaryotic hierarchy to the recipient selector. A separate host list or a second protein-analysis engine must not be added independently to every screen.

## Existing functionality and precise changes

| Requested area | Existing implementation | Change to make in the existing path |
|---|---|---|
| Uploaded/pasted sequences | `sequence_utils.parse_sequence_upload`, `services/sequence_io.py`, `SequenceDocument`, and `ui/sequence_input.py` | Extend metadata interpretation and reuse the document contract; preserve the tested GenBank/SnapGene/CDS adapters |
| Gene naming | `final_review_tools.suggested_gene_name`; GOI and cloning each have name fields | Reuse one metadata resolver for all callers; prefer the selected CDS over the first gene on a multi-gene record; preserve editable display identity separately from accession/provenance |
| Input summaries | Shared loader currently shows Molecule, Length, Format and Topology | Change this existing summary to molecule type, length, GC and orientation; retain topology internally for circular algorithms |
| Other DNA entry fields | Legacy workbench uploader/editor, homology-arm controls, vector/insert/review inputs, RNA components, cassette parts, linked CDS and assembly input | Route metadata and summary helpers into each existing entry path; avoid a second uploader or duplicate summary on the same input |
| Orientation | `coding_boundary_summary`, six-frame ORF service, annotated feature strands and `cds_annotations.py` already exist | Extend the boundary helper and reuse table-aware translation; separate annotated orientation from a complete-CDS screen and retain unknown/ambiguous outcomes |
| Host lists | `expression_tools.HOSTS/PREFERRED`, `expression_architecture.EXPRESSION_HOSTS`, protein `HOSTS/HOST_CONTEXTS`, eukaryotic host profiles | Establish a common host registry with compatibility aliases; every existing selector and service consumes it |
| GOI analysis | `run_expression_design` already wraps construct assembly, recoding, protein assessment and buffer guidance | Run common input/host checks first; reuse this orchestration entry point and existing design handoffs |
| Protein properties | `calculate_protein_properties` already computes pI, GRAVY, instability, half-life and composition | Retain calculations and add interpretable ranges without calling pI or GRAVY universally good/bad; expose existing instability interpretation |
| Targeting and membrane regions | Legacy `expression_tools` screens, `protein_profiling.py`, and `eukaryotic_analysis.analyze_protein_targeting` overlap | Consolidate low-level sequence screens and keep compatibility adapters for existing outputs |
| Protein model evidence | `scientific_evidence.py` already validates JSON, native SignalP and InterProScan; `evidence_controls.py` renders imports | Extend this existing contract for new supported methods; reuse sequence hashes, coordinates and run statuses |
| Protein-to-DNA workflow | `protein_expression_panels.py` and `protein_dna_design.py` already show exact regions and create selected-product DNA | Add domain-boundary and existing-leader checks to this workflow; do not create a second DNA designer |
| Comments | `support_comments.py`, Support form, admin moderation and Supabase deployment SQL already exist | Extend the existing comment model/form with institution and parent/reply relationships; select a Git-backed storage adapter through the same service |
| Navigation and scrolling | `application.py` router, `showcase.py`, `basic_tools.py` and legacy workbench callbacks | Share route reset and scroll requests across the existing shells; retain explicit scientific handoffs |
| Appearance | `branding.py`, `basic_style.py`, showcase/workbench CSS | Repair the existing responsive logo/header and centralize contrast rules; avoid competing theme overrides |
| Language | No application translation catalog; session clearing deletes nonpreserved keys | Add one language preference outside biological data reset and a shared translation catalog; keep stable internal IDs and unmodified sequences |
| Guides/Home labels | Correct guide content already exists; navigation labels and return paths are inconsistent | Update labels and navigation only; keep guide content and renderer functions |

## Specific duplication and inconsistency found

The principal protein screens are spread across three execution paths. Two use Kyte–Doolittle hydropathy, while the targeting tool uses hydrophobic-residue fraction and charged-residue counts. Their thresholds and region merging differ. These are different screens, not independent confirmation of a transmembrane segment. A shared primitive must state the method, with any alternate method explicitly selected and labelled.

The main protein profile retains overlapping N-X-S/T sequons using lookahead. The separate targeting tool uses ordinary nonoverlapping regex matches. Thus an update to the main profile alone cannot make both interfaces scientifically consistent. The legacy property helper also deletes stop symbols and unsupported residues, whereas the main protein service validates them. Validation must be shared before either route produces a property report.

Host names are maintained in several dictionaries. Existing preferred-codon maps are compact heuristics; B/BL21 and K-12 share a map, as do Sf9/High Five and HEK293/CHO. Different labels therefore do not establish strain-specific optimization. The GOI UI currently falls back to an E. coli preset for bacterial hosts without their own map. This must become explicit, evidence-labelled profile selection rather than silent substitution.

`donor_expression_transition` uses the selected donor label to enable or lock early-CDS adaptation. It does not inspect the sequence. The revision must separate donor metadata, observed sequence features, recipient requirements and user-approved design actions. A donor label cannot prove that a leader already works or that an exon-containing genomic input is suitable for recoding.

The shared input renderer does not serve every DNA entry path. Replacing its summary alone would leave GOI/vector/homology/review inputs inconsistent. Conversely, inserting it wholesale into each legacy tool would duplicate upload controls and disrupt handoffs. Shared metadata/summary functions should be called within those existing controls.

Scroll-to-top logic is concentrated in the legacy workbench. The showcase setter changes one state value and does not reset destination navigation. Home guide buttons switch to Resources, whose back button only knows the Resources overview. These are state-routing gaps; they do not require new page implementations.

Dark mode inherits hard-coded dark-blue headings and download text from Basic Tools CSS. Navigation/header elements use nested columns and small top padding. These are concrete candidates for the reported contrast/clipping issues; touch and clipping causes still require viewport/browser verification before claiming a fix.

## Recipient hierarchy and custom entries

The donor list remains exactly as it is. Recipient group is a mutually exclusive selection, followed by host family and host/strain where appropriate. E. coli B means the bacterial B lineage, distinct from mammalian B lymphocytes. Probiotic status is not itself a codon profile. Algae and zebrafish require an explicit organism and cellular expression context; neither should inherit a mammalian nuclear profile merely because it is eukaryotic.

A custom name first resolves to a documented organism/category. Record the original text, resolved name, taxonomic identifier or curated alias, selected supported profile and reason for the match. Exact aliases may reuse a supported profile. More distant relationships are surrogate assumptions and must be stated as such; a taxonomic match is not validation of expression yield or codon usage. Unknown or ambiguous entries must not enable an undisclosed default optimizer. Organism-specific codon tables use the existing validated table-import contract.

## Scientific limits retained in the implementation

- A complete start-to-stop interval supports a CDS candidate. It does not establish the true biological gene or organism. GTG/TTG start interpretation and stop codons depend on the stated genetic code and initiation context.
- Imported exon/CDS/intron annotations can support an input conflict; GT/AG motifs alone cannot reliably establish introns. Raw uncertain inputs should link to the existing eukaryotic analysis tool.
- Sequence can reveal a known leader or tag match, but cannot prove whether the region was engineered or already experimentally optimized. Absence of a hit is not proof of absence from all models/databases.
- Signal compatibility depends on pathway and recipient context. A bacterial hydrophobic N-terminus cannot be assumed to function as a yeast secretion signal.
- Domain and topology evidence guide proposed product boundaries; deleting a hydrophobic segment can destroy folding, activity or interactions. No automatic deletion is justified by hydropathy alone.
- Taxonomic proximity, codon adaptation, instability index and GRAVY must not be converted into uncalibrated probabilities of soluble expression or extraction success.

## Verification and preservation

The package contains 205 Python files and 13 calls to the shared input renderer. Targeted pre-change probes reproduced:

| Probe | Existing result | Required correction |
|---|---|---|
| `MNNSTAGLAKDEL` | Main profile finds sequons at 2 and 3; targeting tool finds only 2 | Shared overlapping motif enumeration |
| FASTA `record_1 [gene=fimH] [organism=Escherichia coli]` | Display name is `record_1`; organism is absent from canonical annotations | Parse explicit header fields without altering sequence |
| Boundary input `ATGNAAATAA` | Helper reports 9 bases and an in-frame CDS after removing N | Preserve ambiguous bases and report unresolved coding integrity |
| Language preference through clear-all | Unlisted language key is removed | Preserve language as an interface preference |
| Legacy properties for `MK*AC` | Reports a four-residue product after removing the stop | Reject internal stops consistently |
| Codon preset comparison | BL21/K-12, Sf9/High Five and HEK293/CHO each share an identical map | Disclose shared heuristics and use evidence-specific tables where available |

Preserve the tested RNA, Sanger-indel, CDS, restriction, circular-coordinate, transcript and evidence-import fixes. Add focused regressions for the shared implementations and exercise their legacy callers. Retain old API adapters where needed, while replacing duplicated computation behind them. GUI tests must cover metadata renaming, cross-domain recipients, navigation resets, persistent language and all affected handoffs. Browser checks must separately cover narrow/touch layouts and dark contrast.

No remote repository, comment record or deployment is changed by this audit. Production comment storage still requires configured credentials and a chosen Git repository. The final update must document the exact baseline, new test results and any external-model/configuration requirements.

## Sources informing the scientific boundaries

- [NCBI genetic codes](https://www.ncbi.nlm.nih.gov/Taxonomy/Utils/wprintgc.cgi): start codons, translation tables and compartment-specific code assignments.
- [NCBI taxonomy name/status lookup](https://www.ncbi.nlm.nih.gov/Taxonomy/TaxIdentifier/tax_identifier.cgi): distinguish recognized, synonym, ambiguous and unresolved names.
- [ExPASy ProtParam documentation](https://web.expasy.org/protparam/protparam-doc.html): instability-index threshold and the definition/limits of sequence-derived properties.
- [SignalP 6.0](https://www.nature.com/articles/s41587-021-01156-3): model-based signal classes and cleavage predictions are distinct from hydropathy screening.
- [Thermo Fisher yeast-expression guidance](https://www.thermofisher.com/us/en/home/technical-resources/technical-reference-library/protein-expression-support-center/yeast-expression-support/yeast-expression-support-getting-started.html): leader processing and mature N-terminal context require host/construct-specific assessment.

The code findings above are from direct source inspection and synthetic software probes, not inferred from these external sources.
