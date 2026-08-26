# CloneOne 2.13.4

CloneOne is a molecular sequence design, expression, cloning and verification workspace. Version 2.13.4 adds installation/download guidance and a manual, preview-only AI Review foundation while preserving deterministic scientific calculations.

## Highlights

- Installable `cloneone` Python package.
- Streamlit workbench under `cloneone/ui/`.
- Streamlit-independent core/service/storage/platform layers.
- Cross-platform CLI and environment diagnostics.
- Python 3.11–3.13 support; Python 3.12 recommended for development.
- Automated tests/builds prepared for Windows, macOS and Linux.
- Git/VS Code repository configuration included.
- Explicit ATG start-codon control and safer C-terminal stop/tag handling.
- Color-coded final CDS audit view plus one complete expression-report ZIP export.
- Wrapped PDF report tables for readable long text and modification records.
- Direct sequence import for FASTA-family/plain text plus annotation-aware GenBank/NCBI/ApE, EMBL, and binary SnapGene `.dna` plasmid files.
- Multi-record and annotated-CDS selection for uploaded sequence files.
- Stateful workflow tabs with one-click progression from Expression Design to Construct & Expression Vector/Plasmid, Cloning Strategy, Construct Review, and Verification & Report.
- Structured primer workspace with separate cloning, detection/confirmation, and Sanger sequencing tabs.
- Restriction-cloning primer anatomy with a 6-base 5′ ladder/clamp, labeled enzyme site, optional frame bases, and construct-complementary region.
- C-For/C-Rev, D-For/D-Rev and sequencing-primer naming plus a downloadable Excel primer/construct workbook.
- Circular-plasmid-aware flanking primer placement, including designs that cross the linearized plasmid origin.
- Tutorial pages for installation and the connected CloneOne workflow.
- Configurable web and desktop release links shared by Tutorial and About.
- Manual AI Review request previews with no automatic provider selection or data transmission.

## Quick start

Create an isolated Python environment and install the project from this directory.

### macOS / Linux

```bash
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install --upgrade pip
python -m pip install -e ".[dev]"
cloneone
```

### Windows PowerShell

```powershell
py -3.12 -m venv .venv
.\.venv\Scripts\Activate.ps1
python -m pip install --upgrade pip
python -m pip install -e ".[dev]"
cloneone
```

Alternative launch commands:

```bash
python -m cloneone
streamlit run app.py
```

Useful diagnostics:

```bash
cloneone --version
cloneone --doctor
python -m pytest -q
```

See [`DEVELOPMENT.md`](DEVELOPMENT.md) for VS Code, GitHub and cross-platform development instructions and [`CHANGELOG.md`](CHANGELOG.md) for the release history.

## Download-link configuration

Tutorial and About read official release links from environment variables. Unconfigured links remain disabled and display **Coming soon**.

```text
CLONEONE_WEB_URL
CLONEONE_DOWNLOAD_WINDOWS_URL
CLONEONE_DOWNLOAD_MAC_APPLE_URL
CLONEONE_DOWNLOAD_MAC_INTEL_URL
CLONEONE_DOWNLOAD_LINUX_URL
CLONEONE_SOURCE_URL
```

Only HTTP and HTTPS links are enabled.

## Architecture

```text
UI (Streamlit today; replaceable later)
        ↓
Service layer
        ↓
Scientific engines
        ↓
Core data models
        ↓
Project storage / database adapter
```

The scientific service layer is intentionally separated from Streamlit. Transitional scientific modules remain top-level modules so the current workbench continues to function while functionality is progressively migrated into the `cloneone` package.

## Repository/data policy

Source code, tests, documentation and small example sequences belong in Git. Local virtual environments, generated reports, user projects, large sequencing datasets, confidential constructs and secrets should remain outside version control. The supplied `.gitignore` applies safe defaults for these categories.

## Scientific status

CloneOne 2.13.4 is still a research/development tool. The existing host codon presets and several expression/design heuristics are prototype data inherited from the earlier workbench. They should be replaced by curated, versioned scientific datasets and validated methods before being used as experimentally predictive recommendations. AI Review is advisory and cannot replace deterministic checks, primary literature or experimental validation.

## Licensing note

No project-level software license has yet been declared in this source tree. Before public distribution, choose an appropriate project license and review the licenses and redistribution requirements of all dependencies, including `primer3-py`.
# CloneOne


## Installation verification

CloneOne 2.13.0 checks the active Python runtime and scientific dependency stack before launching the UI. Python 3.12 is recommended; Python 3.11–3.13 are supported. Run `cloneone --doctor` for a readable check or `python verify_cloneone.py` to write `CloneOne_environment_report.txt` and `CloneOne_environment_report.json`. If NumPy, pandas, Biopython or another compiled dependency cannot import cleanly, CloneOne stops before UI launch and prints a repair command using the same Python interpreter.
