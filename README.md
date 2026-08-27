# CloneOne 2.13.8

CloneOne is a molecular sequence design, expression, cloning and verification workspace. Version 2.13.8 activates the first low-risk Basic Tool: deterministic IUPAC complement, reverse and reverse-complement operations with shared sequence input, provenance, downloads, project saving and typed handoffs. The public showcase, login gate, Project Directory and existing Cloning Tools remain intact.

## Highlights

- Installable `cloneone` Python package.
- Streamlit workbench under `cloneone/ui/`.
- Streamlit-independent core/service/storage/platform layers.
- Canonical sequence, source-provenance, coordinate, evidence and result contracts.
- Compatibility adapters that preserve existing parser and scientific-engine outputs.
- Public Home, Tools, Resources and Support showcase navigation.
- Home Overview/About and explicit Basic Tools/Cloning Tools workspace choices.
- One consolidated Project Directory with editable creation workspace and read-only saved paths.
- Unified Basic Tools sidebar with active Complement and Reverse plus disabled placeholders for later validated stages.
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
- Public Resources for Tutorial and Downloads, plus public Contact & Support and FAQ.
- Login required before project-directory or scientific-tool access; public showcase pages remain available.
- Configurable web and desktop release links in the Download resource.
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

## Authentication configuration

CloneOne uses Streamlit's OpenID Connect login support. Public showcase pages do not require login, while project directories and scientific workspaces do. Provider credentials belong in `.streamlit/secrets.toml` or the deployment secret manager and must never be committed to Git. CloneOne does not store passwords; account creation, verification, password policy and recovery remain with the configured identity provider.

For local UI development and automated tests only, an explicit bypass is available:

```text
CLONEONE_AUTH_MODE=development
```

Do not enable that mode in a public deployment. `CLONEONE_AUTH_PROVIDER` can select a named provider when multiple OIDC providers are configured.

## Download-link configuration

The Download resource reads official release links from environment variables. Unconfigured links remain disabled and display **Coming soon**.

```text
CLONEONE_WEB_URL
CLONEONE_DOWNLOAD_WINDOWS_URL
CLONEONE_DOWNLOAD_MAC_APPLE_URL
CLONEONE_DOWNLOAD_MAC_INTEL_URL
CLONEONE_DOWNLOAD_LINUX_URL
CLONEONE_SOURCE_URL
```

Only HTTP and HTTPS links are enabled.

The Contact & Support page can additionally read `CLONEONE_SUPPORT_URL` and `CLONEONE_SUPPORT_EMAIL`. If neither is configured, it clearly shows that the official contact channel is not yet published.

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

The Stage 2 application router keeps the public showcase, Basic Tools shell and consolidated Project Directory in separate UI modules. The scientific service layer remains separated from Streamlit, and transitional scientific modules remain top-level modules so the established Cloning Tools workbench continues to function while capabilities are progressively migrated into the `cloneone` package.

## Repository/data policy

Source code, tests, documentation and small example sequences belong in Git. Local virtual environments, generated reports, user projects, large sequencing datasets, confidential constructs and secrets should remain outside version control. The supplied `.gitignore` applies safe defaults for these categories.

## Scientific status

CloneOne 2.13.8 is still a research/development tool. Complement and Reverse is the only active Basic Tool in Stage 3; the remaining Basic Tools entries are intentionally disabled until their own validation stages. The existing host codon presets and several expression/design heuristics are prototype data inherited from the earlier workbench. They should be replaced by curated, versioned scientific datasets and validated methods before being used as experimentally predictive recommendations. AI Review is advisory and cannot replace deterministic checks, primary literature or experimental validation.

## Licensing note

No project-level software license has yet been declared in this source tree. Before public distribution, choose an appropriate project license and review the licenses and redistribution requirements of all dependencies, including `primer3-py`.
# CloneOne


## Installation verification

CloneOne 2.13.0 checks the active Python runtime and scientific dependency stack before launching the UI. Python 3.12 is recommended; Python 3.11–3.13 are supported. Run `cloneone --doctor` for a readable check or `python verify_cloneone.py` to write `CloneOne_environment_report.txt` and `CloneOne_environment_report.json`. If NumPy, pandas, Biopython or another compiled dependency cannot import cleanly, CloneOne stops before UI launch and prints a repair command using the same Python interpreter.
