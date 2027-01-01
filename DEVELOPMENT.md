# CloneOne development setup

CloneOne is designed to use the same repository on macOS, Windows and Linux. Python 3.12 is the recommended development version; the package metadata supports Python 3.11–3.13.

## Public access model

The public CloneOne 2.21.0 application has no authentication flow, account store or development login
bypass. The implemented tools open directly. Project Directory and server-side
project saving are disabled in the public interface. Do not add authentication
secrets to Streamlit Community Cloud for this release.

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
git commit -m "Release CloneOne 2.16.1 navigation and moderated support update"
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

## 8. Streamlit deployment

Deploy `app.py` from the reviewed GitHub branch with Python 3.12. The repository
is public and licensed under GPL-3.0-or-later, so never commit a secret, signing
key or credential: set them in the Streamlit deployment's own secrets instead.
Complete `docs/STREAMLIT_DEPLOYMENT_CHECKLIST.md` before each public deployment.

## 9. Repository/data policy

The included `.gitignore` excludes virtual environments, caches, secrets, generated reports and the default root-level `data/`, `projects/`, and `outputs/` folders.

Do not commit confidential constructs, unpublished sequencing datasets, large FASTQ files, local secrets or user-generated project data. Future curated scientific reference datasets that are part of CloneOne itself should be stored inside a dedicated package resource directory such as `cloneone/resources/`, not the ignored root-level `data/` directory.

## 10. Building CloneOne for Mac

```bash
.venv/bin/python tools/build_macos_app.py            # dist/CloneOne.app
.venv/bin/python tools/build_macos_app.py --install  # and copy to ~/Applications
```

The build refuses to start without `cloneone/data/trial_public_key.json`, since
an app that cannot check a trial key is of no use to anyone, and it checks that
every short code in `cloneone/data/trial_codes.json` verifies against it.

By default the app is signed ad-hoc. That is enough to run it on the Mac that
built it, and nowhere else: on another Mac, Gatekeeper refuses the first open
and the person has to go to System Settings ▸ Privacy & Security ▸ Open Anyway.

### A copy for other people

A build to hand out needs a Developer ID Application certificate in the login
keychain and a notarytool profile. The profile is stored once, which is also
where the app-specific password stays, out of this repository and out of the
shell history:

```bash
xcrun notarytool store-credentials cloneone-notary \
    --apple-id <apple id> --team-id <TEAMID> --password <app-specific password>
```

Then:

```bash
.venv/bin/python tools/build_macos_app.py \
    --sign-identity "Developer ID Application: NAME (TEAMID)" \
    --notarize --keychain-profile cloneone-notary
```

`security find-identity -v -p codesigning` lists the identities this Mac holds;
the build checks the one given is there before spending minutes on PyInstaller.
`CLONEONE_SIGN_IDENTITY` and `CLONEONE_NOTARY_PROFILE` set the same two values.

This signs every nested binary first, deepest first, and the bundle last,
because signing a container invalidates what was signed inside it afterwards.
Qt arrives as real frameworks and each is signed as a bundle, not as the binary
inside it, which would leave the framework's own seal stale. The bundle is
signed with the hardened runtime, a secure timestamp and
`packaging/CloneOne.entitlements`; `--deep` is not used, as Apple keeps it for
testing and it does not sign nested code properly.

`packaging/CloneOne.entitlements` asks for two things, each with its reason
written beside it in the file: library validation is turned off because
Primer3 is installed by the user and signed by someone else, and unsigned
executable memory is allowed because CPython writes and runs libffi closures
for ctypes. Everything else the hardened runtime protects stays protected, so
keep the file this short.

Notarising uploads the app to Apple, waits for the answer and staples it to the
bundle. The staple is what lets the app open on a Mac that is offline.

### The download

`--package` writes the zip people download, `CloneOne-<version>-macos-arm64.zip`,
and its `SHA256SUMS.txt`, both into `dist/`. Do not make that zip by hand. Plain
`zip -r` stores what a symlink points at rather than the link, and PySide6 ships
Qt as real frameworks held together by symlinks, so an app archived that way
loses its framework structure; `codesign` then calls the bundle format ambiguous
and refuses it. `--package` archives with `ditto`,
unpacks the result and verifies *that* copy, and for a notarised build also runs
`spctl --assess` on it, which is the same question Gatekeeper asks.
`tests/desktop/test_release_archive.py` measures both archives against the real
`codesign` on a small bundle with one framework.

It runs after notarising, so the zip carries the staple:

```bash
.venv/bin/python tools/build_macos_app.py \
    --sign-identity "Developer ID Application: NAME (TEAMID)" \
    --notarize --keychain-profile cloneone-notary --package
```
### Declaring the deployment role

`CLONEONE_DEPLOYMENT_ROLE` is `local`, `public` or `admin`. A process that does
not set it is treated as **public**, because that is the assumption that fails
safe: a public deployment that forgot the variable would otherwise skip the
public-only checks, including public secret isolation, and report them as
passed.

The consequence for development is that `--deployment-check` assumes a public
deployment unless told otherwise, and that `app.py` refuses to serve while
administrator or service-role secrets are readable. Set
`CLONEONE_DEPLOYMENT_ROLE=local` in your shell or `.env` when running the public
app alongside `admin_app.py`; the administrator portal and the desktop build are
unaffected.

### Dependency and distribution checks

Edit core dependencies in `pyproject.toml`, then run `uv lock` followed by
`python scripts/sync_requirements.py`, and commit both `uv.lock` and
`requirements.txt`.

`requirements.txt` carries exact `==` pins for the whole runtime closure,
generated from `uv.lock`. It is not a mirror of the floors in `pyproject.toml`:
Streamlit Community Cloud installs from it and reads neither `uv.lock` nor
`pyproject.toml`, so floors there would let two deploys of the same commit
install different libraries -- including the ones doing the arithmetic beneath
a validated result. The floors stay in `pyproject.toml` for anyone installing
CloneOne as a library. `python scripts/sync_requirements.py --check` is the CI
gate, and `tests/test_requirements_pinned_v2210.py` holds the same claim.
Python installations require primer3-py. The Windows spec collects Primer3
into the bundle. The macOS app omits it and provides a fallback installation
path. Before publishing, check the frozen files and notices against the
platform specification and record the bundled versions with the release.

### Support storage operations

Use Supabase for sustained traffic. The private Git backend reserves the
last 25 records and 50,000 bytes for moderation overhead. At 475 records
or 600,000 serialized bytes, pause submissions and migrate to a database
or archive complete inactive threads under the applicable retention policy.
Keep archives private. Check remaining parent links before resuming.
Review legacy deleted rows and reapply deletion to redact their content.
For erasure requests, inventory backups, clones and Git history with the
repository administrator. Verify removal separately for each retained copy.
