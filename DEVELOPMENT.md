# CloneOne development setup

CloneOne is designed to use the same repository on macOS, Windows and Linux. Python 3.12 is the recommended development version; the package metadata supports Python 3.11–3.13.

## Authentication during development

CloneOne 2.13.8 keeps the public showcase available before login and requires authentication before project-directory or scientific-tool access. Configure a real OpenID Connect provider from `.streamlit/secrets.toml.example` when testing authentication. Never commit `.streamlit/secrets.toml`.

For local interface development only, start CloneOne with the explicit development bypass.

macOS/Linux:

```bash
CLONEONE_AUTH_MODE=development cloneone
```

Windows PowerShell:

```powershell
$env:CLONEONE_AUTH_MODE="development"
cloneone
```

Do not set `CLONEONE_AUTH_MODE=development` in a public or shared deployment.

## 1. Use one stable working directory

Do not develop inside a ZIP archive and do not keep changing the working-folder name for every release. Keep one repository directory named `CloneOne`; Git records the versions.

### macOS / Linux

```bash
mkdir -p ~/Projects
cd ~/Projects
```

### Windows PowerShell

```powershell
New-Item -ItemType Directory -Force "$HOME\Projects" | Out-Null
Set-Location "$HOME\Projects"
```

For the first local source copy, place/extract the project as:

```text
Projects/
└── CloneOne/
    ├── cloneone/
    ├── tests/
    ├── pyproject.toml
    ├── README.md
    └── ...
```

`pyproject.toml` must be directly inside the `CloneOne` repository folder, not inside another nested copy of the project directory.

## 2. Create an isolated environment

From the repository root:

### macOS / Linux

```bash
python3.12 -m venv .venv
source .venv/bin/activate
```

### Windows PowerShell

```powershell
py -3.12 -m venv .venv
.\.venv\Scripts\Activate.ps1
```

## 3. Install CloneOne for development

```bash
python -m pip install --upgrade pip
python -m pip install -e ".[dev]"
```

`pyproject.toml` is the authoritative dependency definition. `requirements.txt` is retained only for compatibility with tools that still expect it.

On Apple Silicon, `primer3-py` may require local compiler tools if a matching wheel is unavailable. If pip reports a compiler/build failure, install the Xcode Command Line Tools and retry:

```bash
xcode-select --install
```

## 4. Open and connect VS Code

From the repository root:

```bash
code .
```

In VS Code:

1. Install the recommended Python, Pylance and Ruff extensions when prompted.
2. Open the Command Palette.
3. Run **Python: Select Interpreter**.
4. Select the interpreter inside `.venv`.
5. Open a new integrated terminal; the environment should activate automatically.
6. Use the **Testing** panel to discover and run pytest tests.
7. Use the **Source Control** panel for Git staging, commits, branches, pulls and pushes.

The shared `.vscode/` configuration is safe to commit. Machine-specific virtual environments and caches are ignored.

## 5. Verify the installation

```bash
cloneone --version
cloneone --doctor
python -m pytest -q
```

Run the application with any of:

```bash
cloneone
python -m cloneone
streamlit run app.py
```

For a headless machine:

```bash
cloneone --no-browser
```

A custom port can be selected with:

```bash
cloneone --port 8502
```

## 6. First GitHub upload

Create an empty GitHub repository named `CloneOne`. When creating it, do not add a separate README, `.gitignore`, or license if you intend to push this existing source tree unchanged.

Then, from the `CloneOne` folder:

```bash
git init -b main
git status
git add .
git commit -m "Initialize CloneOne 2.1"
git remote add origin <YOUR-GITHUB-REPOSITORY-URL>
git push -u origin main
```

Use either the SSH or HTTPS repository URL that GitHub provides. Verify the connection with:

```bash
git remote -v
```

After the first push, VS Code's Source Control panel can be used for normal commit/push/pull operations.

## 7. Normal Git workflow

Keep `main` stable and develop changes on feature branches:

```bash
git switch main
git pull
git switch -c feature/my-change
```

After editing:

```bash
python -m pytest -q
git add .
git commit -m "Describe the change"
git push -u origin feature/my-change
```

Open a pull request and merge only after tests pass. The supplied GitHub Actions workflow is prepared to test Python 3.12 on Windows, macOS and Linux whenever code is pushed or a pull request is opened.

## 8. Repository/data policy

The included `.gitignore` excludes virtual environments, caches, secrets, generated reports and the default root-level `data/`, `projects/`, and `outputs/` folders.

Do not commit confidential constructs, unpublished sequencing datasets, large FASTQ files, local secrets or user-generated project data. Future curated scientific reference datasets that are part of CloneOne itself should be stored inside a dedicated package resource directory such as `cloneone/resources/`, not the ignored root-level `data/` directory.
