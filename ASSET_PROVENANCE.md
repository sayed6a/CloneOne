# Asset and data provenance register

| Asset | Purpose | Recorded provenance | Redistribution status |
|---|---|---|---|
| `cloneone/assets/cloneone_logo.png` | CloneOne application branding | Owner-provided project asset; creation/commissioning evidence must be retained by the rights holder | Published with the source as the project's identifier; use as the mark of another product is not permitted (see `TRADEMARKS.md`) |

SHA-256 for the currently reviewed logo:

`d72139396a3bc7f4415d03896eaed33e327d8ccf5a2f295c085786caf415a98f`

## Scientific data and parameters

Where a number in CloneOne comes from someone else's work, this is the record
of whose and from where. Facts and measurements are not owned, but their
source is part of the result, and a reader is entitled to check it.

| Data | Where CloneOne gets it | Source and terms |
|---|---|---|
| Restriction enzymes: recognition sites, cut positions, ends, overhangs, methylation and commercial availability | Read at runtime from Biopython's `Bio.Restriction.CommOnly`; **no enzyme table is copied into this repository** | Biopython's registry is generated from REBASE (Roberts RJ et al., *Nucleic Acids Research*). CloneOne cites REBASE and links to it wherever enzyme data is shown. Biopython ships under the Biopython License Agreement. |
| Genetic codes and codon tables for translation | `Bio.Data.CodonTable` at runtime | NCBI's genetic-code tables, through Biopython. |
| Preferred synonymous codons used by the optimizer (`expression_tools.PREFERRED`) | Written into CloneOne | **CloneOne's own heuristic table, not a published codon-usage database.** The interface says so where it is used; a documented host frequency table can be supplied by the user instead, and is then used in its place. |
| AGGRESCAN per-residue aggregation propensities (a3v), hot-spot threshold and window rule | Written into `cloneone/services/protein_aggregation.py` | Conchillo-Solé O et al., *BMC Bioinformatics* 2007;8:65 (Additional File 1 and the server help file); the experimental scale is de Groot NS et al., *BMC Structural Biology* 2005;5:18. Both are open-access (BioMed Central). Reimplemented from the published method; the AGGRESCAN server's own code is not used. |
| Wilkinson–Harrison solubility canonical variable: coefficients 15.43 and 29.56, offset 0.03, discriminant CV' 1.71 | Written into `cloneone/services/protein_solubility.py` | Wilkinson DL, Harrison RG, *Bio/Technology* 1991;9:443–448, as revised by Davis GD et al. 1999 and restated by Idicula-Thomas S, Balaji P, *Protein Science* 2005. Reimplemented from the published equations. |
| Solubility-Weighted Index per-residue weights and logistic coefficients (81.0581, −62.7775) | Written into `cloneone/services/protein_solubility.py` | Bhandari BK, Gardner PP, Lim CS, *Bioinformatics* 2020. Values as published and as given in `SWI/swi.py` of `github.com/Gardner-BinfLab/SoDoPE_paper_2020`; check that repository's licence before redistributing its code — CloneOne reimplements the method and copies no code from it. |
| Signal peptides and affinity tags named in the frame-integrity check (pelB, OmpA, DsbA, PhoA, MalE, STII, His6, Strep-II, FLAG, Myc, HA, S-tag, T7-tag) | Written into `cloneone/services/frame_integrity.py` | Published peptide sequences in common laboratory use, carried as reference text for recognition. Product names belong to their owners; see `TRADEMARKS.md`. |
| Shine–Dalgarno spacing window (about 4–14 nt) | `cloneone/services/frame_integrity.py` | Ringquist S et al., *Molecular Microbiology* 1992;6:1219; Chen H et al., *Nucleic Acids Research* 1994;22:4953. |
| Host catalogue, expression architectures, guide articles and every rule table in `cloneone/services` | Written into CloneOne | CloneOne's own compilation. Where a rule follows a specific publication, the module names it. |
| Interface translations (German, Chinese) | `cloneone/data/ui_de.json`, `ui_zh.json` | Machine-translated with OPUS-MT models and reviewed; recorded in `THIRD_PARTY_NOTICES.md`. |

A method reimplemented from its paper is CloneOne's own code. No scientific
database, no vendor catalogue and no service's source code is redistributed
here. Before adding a parameter table, record where each number comes from in
the module that holds it and add a row above.

## Images and branding

No third-party stock image library is intentionally bundled. Before replacing or
adding an asset, record its creator, source, acquisition date, licence, permitted
uses, attribution requirements, modifications and checksum. A generated asset
must be described as generated; it must not be presented as a human-created or
exclusive work without evidence supporting that claim.
