# Third-party software notices

CloneOne depends on third-party software. Each component remains governed by its
own licence. Pinning or listing a package here does not replace the licence text
supplied by that package or its upstream project.

| Component | Current project constraint | Licence family / notice |
|---|---|---|
| Streamlit | `1.67.0` | Apache License 2.0 |
| Biopython | `>=1.83` | Biopython License Agreement |
| sgffp | `>=0.21,<0.22` | MIT |
| pandas | `>=2.2` | BSD 3-Clause |
| primer3-py and Primer3 | `>=2.0.3`, **not bundled** | GNU GPL v2. CloneOne does not ship it: the app bundle excludes it, and the tools that need it name it and the line that installs it into the person's own extras folder (`cloneone/extras.py`). Installing it is the person's own act on their own Mac. |
| ReportLab | `>=4.2` | BSD-style |
| XlsxWriter | `>=3.2` | BSD 2-Clause |
| Pillow | `>=10.0` | HPND/MIT-CMU-style project licence |
| NumPy | `>=1.26` | BSD 3-Clause, with separately licensed bundled components |

CloneOne's own source is published under GPL-3.0-or-later (see `LICENSE`), which
is compatible with Primer3's GPL-2.0-or-later terms. The tag workflow verifies the
source but does not create a source archive or binary package. Before
distributing a binary package, generate a complete dependency inventory and
preserve the notices each component requires.

Scientific publications, data services and external databases cited in the
interface are references, not bundled data licences. CloneOne 2.21.0 contains no
bundled vector or biological-part sequence database.

### Reference data in the repository, not in the application

The repository vendors a few database records so the scientific reference tests
in `tests/science/` can check CloneOne against outside values without a network.
They are **not part of the application**: `pyproject.toml` packages only
`cloneone*`, so no test data reaches the wheel, the Mac app or the Windows
installer. They are redistributed by the repository, which is why they are
attributed here. Each record is named in full rather than by a wildcard, so
that a record added later cannot inherit an attribution written for the ones
already here; a test in `tests/test_ip_compliance_v2181.py` holds the table
and the directory to each other.

| Data | Where | Licence / terms |
| --- | --- | --- |
| UniProtKB entries P00698, P69905, P02769, P00760 | `tests/science/data/uniprot_P00698.json`, `tests/science/data/uniprot_P69905.json`, `tests/science/data/uniprot_P02769.json`, `tests/science/data/uniprot_P00760.json` | Creative Commons Attribution 4.0 International (CC BY 4.0), as stated in the UniProt release README. © 2002-2024 UniProt Consortium. Retrieved 18 December 2026, unmodified. |
| GenBank records J01749.1 (pBR322) and L09137.2 (pUC19) | `tests/science/data/pBR322_J01749.1.gb`, `tests/science/data/pUC19_L09137.2.gb` | NCBI GenBank flatfiles, retrieved unmodified. The terms covering GenBank records have not been verified in this project; see `docs/protein_production/third_party_licensing.md`. |

## Dependencies added by the input/host revision

- Requests (`>=2.31`): Apache License 2.0; used for explicit name-only taxonomy lookup.
- defusedxml (`>=0.7`): Python Software Foundation License; parses taxonomy XML defensively.
- The committed `uv.lock` records exact dependency versions for the prepared build.

## CloneOne for Mac (optional `desktop` and `macos-build` extras)

The Mac app (`cloneone-desktop`, `CloneOne.app`) adds these components. The web
deployment does not install them.

| Component | Constraint | Licence family / notice |
|---|---|---|
| PySide6 / Qt for Python (`PySide6`, `PySide6_Essentials`, `PySide6_Addons`, `shiboken6`) | `==6.11.3` | GNU LGPL v3 (Qt community edition); the app bundle is built in one-folder mode so the Qt libraries stay separate and replaceable |
| Qt WebEngine (inside PySide6 Addons) | as above | LGPL v3, with Chromium components under BSD-style and other open-source licences listed by Qt in its WebEngine third-party notices |
| PyInstaller | `==6.22.3` (build only) | GNU GPL v2 with the PyInstaller bootloader exception, which allows the bundled bootloader in applications under any licence |
| pytest-qt | `==4.5.0` (development only) | MIT |

The `CloneOne.app` built by `tools/build_macos_app.py` is ad-hoc signed and not
yet notarised by Apple. It bundles the runtime dependencies above **except
primer3-py**, which is left out from the time CloneOne was not GPL-licensed and
could not carry Primer3's GPL v2 code. Now that CloneOne is GPL-3.0-or-later the
two may travel together, as they do in the Windows app, so this is a packaging
choice and no longer a licence requirement; the Mac app is unchanged for now.
Primer design and oligo thermodynamics are switched off until
the person installs primer3-py themselves, into
`~/Library/Application Support/CloneOne/Extras`, which CloneOne puts on the
import path at startup; the tools that need it show the licence reason and the
exact install command. Before the app is shared beyond the owner, obtain a
qualified licence review covering the remaining LGPL (Qt) obligations, and add a
Developer ID signature and Apple notarization.

## CloneOne for Windows

The Windows app (`CloneOne.exe`, built by `tools/build_windows_app.py` on
GitHub's Windows runners) carries the same runtime components as the Mac app,
**including primer3-py and Primer3**: CloneOne is GPL-3.0-or-later and Primer3
is GPL-2.0-or-later, so the two may be distributed together under GPL v3. The
GPL v2 text travels in `licenses\GPL-2.0.txt`, and the C and Cython source of
libprimer3 and its bindings travels inside the program in `_internal\primer3`.
Primer3 was developed at the Whitehead Institute and Howard Hughes Medical
Institute by Steve Rozen, Andreas Untergasser, Maido Remm, Triinu Koressaar,
Helen Skaletsky and others; primer3-py is by Ben Pruitt, Nick Conway and
contributors (https://github.com/libnano/primer3-py).

Each build also carries `licenses\SOURCE.txt`, which names the repository
commit it was built from, so the corresponding CloneOne source can be found.
Qt stays in separate, replaceable DLLs in `_internal\PySide6` (LGPL v3).

| Component | Constraint | Licence family / notice |
|---|---|---|
| Inno Setup | 6 (build only) | Inno Setup licence (free for any use); makes the installer and its uninstaller |

The Windows program is not code-signed, so Windows SmartScreen warns the first
time it is opened until a code-signing certificate is used.

## Nearest-neighbour thermodynamic tables (MIT)

`cloneone/services/nucleic_thermodynamics.py` carries the Turner
nearest-neighbour parameters for RNA (Xia et al. 1998; Mathews et al. 1999;
NNDB, Turner & Mathews 2010) and the SantaLucia & Hicks (2004) parameters
for DNA. The values are taken from **seqfold 0.7.18**, which encodes that
model and is published under the MIT licence: Copyright (c) 2019 Lattice
Automation. The full notice is in [licenses/MIT-seqfold.txt](licenses/MIT-seqfold.txt),
and the module repeats it in its own header. seqfold itself is not a
dependency and is not distributed with CloneOne; the folding code that uses
the tables is CloneOne's own.

The seqfold set is the stacking and loop parameters only. The measured lookup
table of unstable triloops and stable tetraloops and hexaloops was transcribed
separately from Mathews et al. (2004) Table 2 and Lu, Turner & Mathews (2006)
Table 2, and flush coaxial stacking is implemented in CloneOne's own folding
code. What the model still does not do, and what that costs, is recorded in
[docs/SCIENTIFIC_LIMITS.md](docs/SCIENTIFIC_LIMITS.md): coaxial stacking across
a single intervening mismatch, the measured 2x2 internal-loop table, the
logarithmic multibranch term, and pseudoknots, which the recurrences cannot
express.

Checked against a published folding, not against itself: yeast tRNA-Phe folds
into its cloverleaf, all 21 base pairs in the right place, at -23.4 kcal/mol
against the -22.3 mfold 3.0 publishes for the same molecule, with the acceptor
stem scored stack by stack exactly as mfold prints its own working. Both are
held by tests in `tests/test_rna_structure.py`.

## Offline interface translation

German and Chinese catalogues were built with OPUS-MT models and curated corrections. Model weights are not distributed. Upstream attribution, conversion revisions, licences and review scope are recorded in [UI translation provenance](docs/UI_TRANSLATION_PROVENANCE.md). The build-only CTranslate2 and SentencePiece packages are not production dependencies.
