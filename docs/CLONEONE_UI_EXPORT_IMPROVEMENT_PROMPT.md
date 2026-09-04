# CloneOne Basic Tools and Cloning Workflow Improvement Prompt

## Objective

Update CloneOne so its Basic Tools and Cloning Workflow present one consistent,
low-repetition scientific interface. Keep sequence processing in the current
memory-only session model, preserve typed sequence/result hand-offs, and keep
all biological claims explicitly computational and method-labelled.

## Global interface and export rules

- Use one visual language for tool titles, numbered sections, heading sizes,
  spacing, cards, buttons and tables.
- Use the exact heading `Export Output` for result exports. Put each download
  control inside that section and label it `Download <specific result> as
  <format>` where practical.
- Put `Method and References` after `Export Output` and make it the final
  scientific section of every tool.
- Brand every Basic Tool and Cloning Workflow export with immutable CloneOne
  application name, version and UTC download date. Put the actual logo at the
  upper left of a reserved PDF header. For CSV, use visible leading comment
  rows for the CloneOne wordmark, version and date because CSV cannot embed an
  image. Put a small translucent logo plus visible version/date in a reserved
  lower-right band on raster figures so it does not cover scientific content.
  Preserve the requested file format, parser validity and map resolution.
- Divide Basic Tools, in both the Tools page and sidebar, into the biological
  groups `Prokaryotic Analysis` and `Eukaryotic Analysis`. Inside each group,
  retain the functional headings `Sequence Analysis`, `Primer and Mapping` and
  `Molecular Design`, sourced from one canonical registry. Reuse shared protein,
  primer, mapping, plasmid-design and CRISPR engines in both groups rather than
  duplicating implementations.
- Retain one integrated `Cloning Workflow` for prokaryotic and eukaryotic
  constructs, including E. coli, yeast, Pichia, insect and mammalian expression
  host choices.
- Use the visible name `Protein Sequence Analysis` while retaining the existing
  internal route and state identifiers.
- For newly added tools, export properties and analysis rows as CSV. Add a
  sequence download only after the tool generates or transforms a DNA/protein
  sequence; do not re-download an unchanged analysis input as though it were a
  new result.
- Do not persist sequence content, infer ownership, or imply experimental,
  expression, specificity, safety or regulatory validation.

## Sequence input and session reset

- Preserve the selected `Sequence source` mode when the user chooses `Clear
  all session data`.
- Clear uploaded files, pasted sequence text, names, parsed records and
  results. Rotate the uploader widget identity so a previous browser file is
  not still selected.
- In `Paste sequence` mode show only the sequence name and paste field. In
  `Upload file` mode show only the uploader. Switching modes must remove stale
  controls and values immediately.
- Support multi-record and multi-file input where the tool permits it,
  including protein FASTA extensions such as `.faa`, `.fa`, `.fasta`, `.aa`,
  `.pep`, `.prot` and `.protein`.

## ORF Finder

- Keep ORF discovery, candidate ranking, candidate DNA and identified
  regulatory context.
- Regulatory context must contain only identified features with valid assigned
  coordinates and orientation; omit unidentified or unlocated features.
- Do not expose translation or protein physicochemical analysis in ORF Finder.
  A selected complete ORF is sent to Translate for translation.
- Keep candidate CSV and selected ORF DNA FASTA in `Export Output`; remove the
  `Show all six frames` export/control.

## Translate

- Make Translate a separate direct DNA-to-protein tool. Accept uploaded DNA,
  pasted DNA, or the selected DNA interval handed off from ORF Finder.
- An ORF Finder hand-off transfers only the selected ORF DNA and provenance.
  Show that DNA for review and do not translate it until the user manually
  clicks `Translate six reading frames`.
- After `Translate six reading frames`, show six separate read-only sequence
  slots in the order `+1`, `+2`, `+3`, `-1`, `-2`, `-3`. Represent amino acids
  with one-letter symbols, methionine as `M`, and stop codons as `*`.
- In every frame, highlight each non-overlapping segment from `M` through its
  first following `*` with a light-blue background and black text. Do not
  highlight a methionine that has no downstream stop. Treat this as a visual
  aid only, not an ORF call or ranking.
- Do not show ORF tables, ranked/suggested ORFs, shared ORF candidates,
  codon-alignment tables, a default DNA output, or protein reports here.
- Let the user select one frame, optionally view its translated DNA interval
  highlighted, proceed to Protein Sequence Analysis, download all six protein
  sequences as CSV, or download the selected frame as a protein FASTA record.
- A Protein Sequence Analysis hand-off transfers only the selected protein
  sequence; the user must manually click `Calculate protein properties` there.
- Keep ORF/protein calculations used internally out of the visible Translate
  result surface; mention the separation in Method and References.

## Protein Sequence Analysis

- Accept direct protein sequences and common protein file formats, including
  `.faa` and multi-record protein FASTA.
- Keep physicochemical, amino-acid and atomic composition analysis in this
  standalone tool only. Do not repeat it in Translate or ORF Finder.
- Export a PDF only. The report order is protein sequence first, then length,
  properties, composition and assumptions/limitations. Use ASCII-safe unit
  labels such as `M^-1 cm^-1 at 280 nm`; never render replacement-square
  glyphs for scientific units.

## Eukaryotic CDS & Transcript Analysis

- Accept DNA or RNA interpreted explicitly as CDS/cDNA, transcript/mRNA,
  annotated genomic DNA or unannotated genomic DNA.
- Preserve imported CDS, exon, intron, transcript and UTR coordinates. Never
  infer exon structure, splice isoforms or a confirmed protein from unannotated
  genomic DNA.
- Keep exact Kozak-core and polyadenylation motif matches labelled as motif
  candidates. State that the -3/+4 class is vertebrate-oriented and is not a
  host-specific initiation model for yeast or insect systems.
- Show a selected candidate's DNA before translation. Translate only after an
  explicit click, then allow hand-off to Protein Sequence Analysis or Protein
  Targeting & Secretion Analysis.
- Export the inspection as CSV. Offer protein FASTA only after manual
  translation generates the protein.

## Protein Targeting & Secretion Analysis

- Accept protein input and a mammalian, insect, yeast, Pichia or other
  eukaryotic host context.
- Report exact N-X-S/T, basic-cluster/NLS-like, terminal retention/PTS1-like and
  declared hydrophobic-window findings as candidates with coordinates.
- Do not claim SignalP/DeepLoc-equivalent cleavage, topology or localization.
  Export the findings as CSV only because the input protein is not altered.

## Eukaryotic Expression Cassette Validator

- Accept annotated DNA/vector records and select transient, stable/integrating,
  episomal/shuttle or baculovirus-transfer intent.
- Treat only coordinate-assigned user annotations as identified modules. Check
  promoter, CDS and termination/polyadenylation boundaries together with only
  the propagation, selection and maintenance modules required by the declared
  design intent.
- Do not require a eukaryotic origin solely for an integrating construct, and
  do not require a classical MCS when a seamless or pre-existing assembly
  junction is suitable.
- Export validation checks and identified modules as CSV only; validation does
  not generate a new DNA sequence.

## Design Primers

- Make forward and reverse terminal restriction-site attachment independently
  optional. If no site is selected for an end, omit both its restriction site
  and protective bases.
- Before designing primers, use the existing restriction scanner to check each
  selected enzyme against the exact post-codon-control target and the complete
  uploaded sequence. Show counts and 1-based positions. If an enzyme cuts
  inside the target, disable design until the user chooses another enzyme or
  explicitly confirms continuation; retain a warning in confirmed results.
- Use one primer sequence naming convention and `Forward primer`/
  `Reverse primer` orientation. Do not duplicate complement and annealing
  sequence fields as competing names.
- Show the full template with the forward and reverse binding intervals marked
  and labelled; report the reverse oligo in its own 5-prime-to-3-prime
  orientation.
- Provide only the complete primer-table CSV in `Export Output`, including
  thermodynamic, target, amplicon, warning and marked-template fields.

## Find Restriction Sites & Map

- In `Enzymes and Topology`, choose end type first, then popular/all/custom
  enzymes and sequence topology. Show cutter and non-cutter tables side by
  side.
- Support both linear and circular maps, including circular origin-spanning
  cuts. Render the complete sequence from 0 bp to its length with readable
  coordinate labels, restriction-site labels and collision-free leader lanes.
- Provide zoom controls and a 600 dpi PNG export. Remove sequence navigation,
  editable sequence-window controls and `Open in Illustrate Plasmid/Vector/Multiple CDS`.
- Run an in-silico digest and show complete wrapped fragment sequences with
  start/end coordinates. Offer only the enzyme/site CSV, map PNG and digest
  fragment CSV exports.

## Illustrate Plasmid/Vector/Multiple CDS

- Keep the map editor and source annotation behavior.
- In `Export Output`, provide only the map PNG and annotated GenBank file.
- Keep `Method and References` after the export controls.

## Design and Generate Plasmid/Vector

- Allow multiple user-supplied annotated plasmid/sequence files, naming each
  source and selecting individual annotated parts from each source.
- Detect and display annotation-derived modules across bacterial, yeast,
  insect, mammalian/other cell-line, plant and other supported host contexts.
  Do not ship or silently query a biological-parts/vector database.
- Let users choose module order and orientation, combine modules from supplied
  records, and add explicitly named manual sequences.
- Block assembly when the propagation/selection, expression boundary,
  assembly-junction and host-compatibility requirements selected for that
  design are missing. A classical MCS and a separate linker/spacer are not
  universal requirements.
  Keep additional CDS cargo optional where the selected design mode allows it;
  require promoter/upstream linker ordering before an optional CDS and a
  terminator/polyA boundary after it.
- Keep the audit, map, GenBank, FASTA and feature exports branded and clearly
  marked as draft/user-supplied designs.

## CRISPR-Cas Guide RNA and PAM Finder

- After guide generation, show candidate guides, then local CRISPR off-target
  screening, then the optional genome/background sequence input.
- Remove the entire explicit hand-off section and all tool hand-off buttons.
- Keep notifications at the end of the result flow, followed by `Export Output`
  and then `Method and References`.
- Offer only guide-candidate CSV and off-target CSV downloads.

## Acceptance checks

- Clear-all preserves the current input mode and empties the corresponding
  controls; switching modes never resurrects stale data.
- Translate exposes exactly six direct frame slots and no ORF/protein report
  tables; ORF hand-off remains un-translated until a manual click, complete
  M-to-stop segments are highlighted, and selected-frame Protein Sequence
  Analysis hand-off, all-frame CSV and selected-frame FASTA exports work.
- `.faa` uploads reach Protein Sequence Analysis and produce a sequence-first
  PDF with readable units.
- Optional cloning-primer restriction tails omit unused site/clamp components,
  and internal target sites require explicit confirmation before design.
- Primer CSV contains one clearly named primer sequence per orientation and
  marked forward/reverse template regions.
- Linear and circular restriction maps render at 600 dpi, cover the complete
  coordinate range, avoid label collisions, and digest fragments wrap in the
  result table.
- Design and Generate Plasmid/Vector detects modules from multiple supplied annotated records and
  blocks incomplete host-aware designs.
- CRISPR has no explicit hand-off surface and only the two requested CSV
  exports.
- Prokaryotic and Eukaryotic Analysis show separate tool lists while shared
  engines remain available in both and the Cloning Workflow remains unified.
- Unannotated eukaryotic genomic DNA is not translated; eukaryotic sequence
  analysis adds protein FASTA only after explicit manual translation.
- Eukaryotic targeting and cassette-validation properties export as CSV only.
- PDFs visibly contain the logo, version and date in a reserved top header;
  CSVs visibly contain CloneOne/version/date comment rows; raster figures
  visibly contain the small non-obstructive logo and version/date in a reserved
  lower-right band.
