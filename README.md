# CloneOne 2.1

CloneOne is a molecular sequence design, expression, cloning and verification workspace. Version 2.1 stabilizes the Core 2.0 architecture for cross-platform development and packaging while preserving the existing scientific workbench behavior.

## Highlights

- Installable `cloneone` Python package.
- Streamlit workbench under `cloneone/ui/`.
- Streamlit-independent core/service/storage/platform layers.
- Cross-platform CLI and environment diagnostics.
- Python 3.11–3.13 support; Python 3.12 recommended for development.
- Automated tests/builds prepared for Windows, macOS and Linux.
- Git/VS Code repository configuration included.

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

See [`DEVELOPMENT.md`](DEVELOPMENT.md) for VS Code, GitHub and cross-platform development instructions and [`CHANGELOG.md`](CHANGELOG.md) for the v2.1 changes.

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

CloneOne 2.1 is still a research/development tool. The existing host codon presets and several expression/design heuristics are prototype data inherited from the earlier workbench. They should be replaced by curated, versioned scientific datasets and validated methods before being used as experimentally predictive recommendations.

## Licensing note

No project-level software license has yet been declared in this source tree. Before public distribution, choose an appropriate project license and review the licenses and redistribution requirements of all dependencies, including `primer3-py`.
# CloneOne
