# CloneOne privacy information

Last reviewed: 4 December 2026

This document covers two products: **CloneOne for Mac**, the desktop
application, and the public web deployment configured for Streamlit Community
Cloud. Each has its own section; they do not share a privacy story. Both
require final review before public launch.

## Operator and contact

- Intended operator: Hizbullah Khan
- Website: cloneone.de
- General contact: contact@cloneone.de
- Privacy contact: privacy@cloneone.de
- Technical support and security contact: support@cloneone.de
- Operator administration: admin@cloneone.de
- Legally serviceable address: Kotigram, Lower Dir, 18800, Khyber Pakhtunkhwa, Pakistan

## CloneOne for Mac

CloneOne for Mac is the desktop application; the sections after this one
describe the separate public web deployment. The two keep data very
differently, and nothing below this heading applies to the Mac app.

**Your sequences do not leave your Mac.** The library is ordinary folders and
files in `~/Documents/CloneOne Library`, which you can open in Finder, back up
and delete yourself. Beside them CloneOne keeps a SQLite index of item
identity, links, history, tags, stars and notes, with a daily copy. Settings
live in `~/Library/Application Support/CloneOne`. Results a tool produces wait
in `.cloneone/pending` inside the library until you save or discard them.
CloneOne writes no log file and no crash report.

**No account and no measurement.** There is no login, no update check, no
analytics, no telemetry and no advertising component. The app opens no network
port and listens for no connection.

**The trial key is checked on your Mac, not online.** The key carries a
signature the app checks itself; nothing is sent anywhere to check it. Once a
key is accepted, CloneOne keeps a copy of it in
`~/Library/Application Support/CloneOne` and records two times: when the trial
was first opened and when the app was last seen running. It keeps those two
times in four places, so that reinstalling does not start the year
again: `trial.json` in the settings folder, `.cloneone/state.json` inside the
library, an item in your login Keychain named `org.cloneone.desktop.trial`,
and the macOS preferences domain of the same name. The record holds no name, email address,
device identifier or library content, only the two times, filed under a
fingerprint of the key. It also reads the date the library index was last
changed, so a clock set backwards can be noticed. None of it leaves the Mac.

**The two things that leave the Mac, and only when you ask.** In the host
chooser, validating a custom strain or cell line sends *the organism name you
typed* to NCBI's public Taxonomy service (`eutils.ncbi.nlm.nih.gov`) and reads
back the taxonomy identifier, lineage and genetic code. No sequence, file name,
library content or identifier of yours is sent, the request follows no
redirects, and the tool works offline without it — it simply reports that the
lookup needs the network. NCBI processes the request under its own terms.

In the protein structure section, looking up a predicted model sends *the
UniProt accession you typed* to the AlphaFold Protein Structure Database at
EMBL-EBI (`alphafold.ebi.ac.uk`) and reads back which model belongs to it, then
downloads that public model file. **No sequence of yours is sent** — not the one
on screen, not the construct, not a fragment of either — and no file name,
library content or identifier of yours goes with it. The request follows no
redirects, CloneOne names itself and no user in the request, and the model file
is fetched only from `alphafold.ebi.ac.uk` itself: a download URL pointing
anywhere else is refused rather than followed. EMBL-EBI processes the request
under its own terms.

That lookup is a convenience and nothing depends on it. Download a model from
`alphafold.ebi.ac.uk` in a browser, or use one you already hold, open the file
in the same section, and the identical confidence profile is produced with no
request made at all.

**The structure search makes no request.** Foldseek runs on your Mac, against a
database you downloaded with Foldseek's own command. Your sequence and your
structure go to a program on your own machine and nowhere else. CloneOne sends
nothing to Foldseek's servers, downloads no database, and shows you the exact
command it runs.

**Software you add yourself.** Primer design uses Primer3, which CloneOne does
not ship because of its licence. The install command the app shows runs `pip`
on your Mac and fetches the package from PyPI, which sees that request as it
would any other; CloneOne sends nothing with it and learns nothing about it.

**A shared library.** A library kept on a shared volume is readable by whoever
can read that volume. CloneOne opens it read-only while another Mac has it
open, which protects the files, not their confidentiality.

## CloneOne for Windows

CloneOne for Windows is the same desktop application and keeps data the same
way as the Mac app above, with these differences. The library is in
`Documents\CloneOne Library` in your user folder unless you choose another,
and settings, the trial key and `trial.json` live in `%APPDATA%\CloneOne`.
Windows has no Keychain or macOS preferences system, so the two trial times are
kept in two places only: `trial.json` in the settings folder and
`.cloneone\state.json` inside the library. Primer3 is included in the Windows
app, so there is no separate install step and no request to PyPI. Uninstalling
CloneOne removes the program but leaves your library and settings, which you
can delete yourself.

## The public web deployment

Everything from here to the end describes the web deployment, not the Mac app.

### Data CloneOne asks users to provide

CloneOne has no account, login, billing or advertising system. The application
does not ask for an email address, billing address or password. Users may paste
or upload biological sequence files to an analysis tool. If enabled, Support
comments may include an optional display name and a public comment.

### Processing and storage

Sequence inputs and calculated results are processed within the current
Streamlit session. The public interface does not intentionally save them to
persistent project storage, a database, a shared application cache or an
application log. Download controls transfer a result to the user's browser only
after the user chooses the download.

Tool reset, **Clear all session data**, switching out of an isolated Basic Tool
and returning to the showcase remove CloneOne's references to corresponding
session values. Closing or disconnecting the browser ends the connection;
server-side cleanup follows Streamlit's configured disconnected-session expiry.
These controls do not constitute a guarantee of cryptographic erasure from
physical memory.

Support comments are disabled by default and, when enabled, are stored separately
from scientific sessions for moderation.
They are pending until approved, then the display name, comment and any CloneOne
reply may be shown publicly. Do not include sequence data, confidential material
or personal/sensitive information in a comment. The private admin portal can link
to provider dashboards and moderate comments; CloneOne does not intentionally
store raw IP addresses in its own comments or operational events.

### Hosting and technical data

The public application is intended to run on Streamlit Community Cloud. The
hosting platform may process connection, security, diagnostic and usage data
under its own terms and privacy policies. Community Cloud currently hosts apps
in the United States. Its workspace analytics can report total/recent viewers and
may identify signed-in or invited viewers to authorized workspace members.
CloneOne adds no advertising tracker, marketing cookie or third-party analytics
script of its own in this release.

CloneOne emits coarse operational security events containing an event name,
outcome, operation category, input-size bucket and duration bucket. CloneOne does
not intentionally include sequence content, filenames, names, email addresses,
comment text or IP addresses in these application events. Provider-managed logs
and security systems may independently process connection metadata.

CloneOne 2.21.0 also emits one anonymous application-start event per Streamlit
session. An offline command can aggregate CloneOne events from a downloaded log
into session/tool counts and size/duration buckets. It ignores and does not repeat
other log lines. These counts are operational estimates, not user profiles.

Direct-tool route analytics are disabled by default. If the operator explicitly
sets `CLONEONE_PUBLIC_ANALYTICS_ENABLED=true`, CloneOne writes at most one route
view per tool and session containing only the allowlisted event name, public
tool ID and application version. Sequence data, filenames, results, names,
emails, IP addresses and session identifiers are not accepted by this event API.

## Data users must not submit

Do not submit identifiable human genetic information, patient information,
clinical records, regulated health data, confidential research data, trade
secrets, proprietary sequences or material you are not authorized to process.

### File limits

- Plasmid/vector: 1 MB per file
- Gene of interest/insert: 1 MB per file
- Genome: 25 MB per file
- Total uploaded files: 30 MB per browser session

Compressed archives are not accepted in the initial public beta.

CloneOne contains no bundled vector or biological-part sequence database.
Plasmid-design backbones and components are supplied by the user, remain in the
current Streamlit session and follow the same reset/session lifecycle controls
as all other user-derived scientific data.

Optional CRISPR genome/background files, guide candidates and local off-target
results follow the same memory/session-only lifecycle. CloneOne does not query a
remote genome service or intentionally retain these sequences after reset or
session expiry.

The Scientific Guides contain bundled static reference text and source links.
The selected article exists only in Streamlit session state and is not intentionally
logged or persisted. Guides provide no search, comparison, save, hand-off or
download controls.

## Contact email

Email sent to `contact@cloneone.de`, `privacy@cloneone.de`,
`support@cloneone.de` or `admin@cloneone.de` is outside the sequence-analysis
session and will be handled by the email provider used for that domain. Users
must not attach sequence data, credentials, patient data or confidential project
files to a message. The operator must limit mailbox access and handle each
message according to its purpose, even when aliases forward to one mailbox.

## Changes

Material changes to data handling should be reflected in this notice before the
changed application is deployed.

### Support comment retention

Hiding a comment keeps its contents for moderation. Choosing deleted replaces
the name and text and clears the institution, reply and publication date in
the current store. The identifier, thread links, status and creation date
remain. This applies to new deletion decisions. Older deleted records need
to be processed again. Private Git history, clones and provider backups may
retain previous contents. Contact support for a review of remaining copies.
