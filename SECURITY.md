# Security and responsible disclosure

Report a suspected security or privacy issue privately to
**support@cloneone.de**. Do not include real sequences, credentials, patient
information or confidential files. Provide the affected page, app version,
approximate time and reproducible steps using synthetic data.

Use **privacy@cloneone.de** for privacy requests, **contact@cloneone.de** for
general enquiries and **admin@cloneone.de** for operator administration. These
addresses are public contact routes; they are not application credentials.

## CloneOne for Mac

The desktop application runs entirely on the person's own Mac.

- It opens no network port, starts no server and accepts no connection. The
  Streamlit engine an earlier version embedded has been removed.
- The only outbound request is an organism-name lookup to NCBI Taxonomy, made
  on an explicit action, carrying no sequence or file content, following no
  redirects and bounded in time and response size.
- Imported files are parsed by Biopython and CloneOne's own readers; a file
  that cannot be read is reported rather than guessed at. Sequence names are
  validated before they become file names: path separators, control
  characters, leading dots and reserved characters are refused.
- The library is opened read-only when another Mac holds its lock.
- Heavy optional calculations (ViennaRNA folding, transcript matching) run in
  a disposable subprocess with an address-space and CPU limit and a timeout,
  and never interpolate input into code.
- The app is ad-hoc signed for the owner's Mac. A Developer ID signature and
  Apple notarization are required before distribution.
- Primer3 is not bundled; the folder the app adds to its import path
  (`~/Library/Application Support/CloneOne/Extras`) is the person's own, and
  what they install there runs with the app's privileges.

## Checking a download before you run it

Neither desktop program is code-signed. Windows SmartScreen will warn the first
time the installer runs, and macOS Gatekeeper will refuse the app until it is
opened through **Open Anyway**. Clicking past either warning means running a
program whose origin the operating system could not confirm, so it is worth
checking the file is the one the build produced.

Every Windows build writes `SHA256SUMS.txt` beside the installer and the
portable zip, and prints the same digests into the **summary of the Actions run
that built them**. The Mac build writes the same list beside its zip. Compare
the file you downloaded against the digest there:

**Windows** (PowerShell):

```powershell
Get-FileHash .\CloneOne-2.21.0-windows-x64-setup.exe -Algorithm SHA256
```

**macOS or Linux**, including for the Mac app's zip:

```bash
shasum -a 256 CloneOne-2.21.0-macos-arm64.zip
# or, against a whole list at once, in the folder holding the files:
shasum -a 256 -c SHA256SUMS.txt
```

**What this does and does not establish.** A matching digest shows the download
arrived whole and is byte-for-byte what the build produced. It does **not**
show who produced it. A digest list published beside the file it describes is
only as trustworthy as whoever published both, so anyone able to replace a
download on a file host can replace the list next to it. The digests in the
Actions run summary are the useful comparison, because they belong to the run
rather than to the file host — a download offered from anywhere else can be held
against them. None of this is a substitute for a code-signing certificate, which
remains the outstanding item for both platforms.

The Mac app's zip is made by hand (`ditto -c -k --keepParent dist/CloneOne.app
CloneOne-<version>-macos-arm64.zip`), so its digest has to be recorded by hand
as well:

```bash
python tools/checksums.py write dist/SHA256SUMS.txt dist/CloneOne-*-macos-arm64.zip
```

## Public deployment controls

- No login, password, account database, billing integration or advertising SDK.
- XSRF/CORS protections enabled; detailed public exception output hidden.
- Per-file, file-count and 30 MB session limits enforced before parsing.
- Scientific workload-size gates, eight per-process calculation slots and one
  genome-scale slot prevent an unbounded queue from exhausting the process.
- Project Directory and public server-side result saving disabled.
- No user sequence logging, user tracking SDK or shared sequence-result cache.
- Tool/session cleanup controls and a short disconnected-session expiry.

## Comments and administrator boundary

Comments are disabled unless explicitly enabled with a reviewed HTTPS host. The
public API key can insert pending comments and read approved public fields only;
database RLS prevents public approval, update and deletion. Redirects, private
network endpoints and oversized API responses are rejected. A session limiter and
database burst/queue guards reduce basic abuse.

The administrator portal must be a separate private deployment. It uses a bounded
PBKDF2-SHA256 password hash, TOTP, failed-attempt throttling, 15-minute idle expiry
and eight-hour absolute expiry. The Supabase service-role key must never enter the
public app or repository.

## Monitoring and recovery

CloneOne records only coarse operation names, outcomes, size buckets and duration
buckets. It does not pass sequences, filenames, names, emails, comment text or IP
addresses to its application security logger. One anonymous start event is recorded
per Streamlit session. The offline log summarizer accepts only allowlisted event
fields and never echoes unrelated log lines. GitHub Actions run tests, CodeQL,
static checks, dependency auditing, scheduled health checks and verified release
builds; Dependabot proposes dependency updates.

Follow **docs/INCIDENT_RESPONSE.md** and **docs/OPERATIONS_RUNBOOK.md** for
containment, secret rotation, clean redeployment and rollback. These controls
reduce risk but cannot guarantee that attacks, outages or source exposure are
impossible. Streamlit Community Cloud capacity and perimeter controls remain
provider-managed.

Cloudflare or another edge provider protects only traffic that actually passes
through that provider. Protecting cloneone.de does not protect direct access to
the separate streamlit.app URL. See **docs/DEPLOYMENT_ARCHITECTURE.md**.

## Supported data

Use synthetic, public or non-confidential research sequences only. Identifiable
human genetic, patient, clinical, regulated, confidential and proprietary data
are outside the public beta's accepted use.

## Maintainer response

Do not publish a suspected vulnerability before the operator has had a reasonable
opportunity to investigate and release a correction.
