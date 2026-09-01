# CloneOne public beta privacy information

Last reviewed: 31 August 2026

This draft describes CloneOne 2.18.0 as configured for Streamlit Community
Cloud. It requires final review and the operator address before public launch.

## Operator and contact

- Intended operator: Hira Ahmad
- Website: cloneone.de
- General contact: contact@cloneone.de
- Privacy contact: privacy@cloneone.de
- Technical support and security contact: support@cloneone.de
- Operator administration: admin@cloneone.de
- Legally serviceable address: **TO BE CONFIRMED BEFORE PUBLICATION**

## Data CloneOne asks users to provide

CloneOne has no account, login, billing or advertising system. The application
does not ask for an email address, billing address or password. Users may paste
or upload biological sequence files to an analysis tool. If enabled, Support
comments may include an optional display name and a public comment.

## Processing and storage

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

## Hosting and technical data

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

CloneOne 2.18.0 also emits one anonymous application-start event per Streamlit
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

## File limits

- Plasmid/vector: 1 MB per file
- Gene of interest/insert: 1 MB per file
- Genome: 25 MB per file
- Total uploaded files: 30 MB per browser session

Compressed archives are not accepted in the initial public beta.

The Vectors & Biological Parts Database contains static application reference data only.
Catalog searches are not intentionally logged or persisted. Plasmid designs,
their component selections, sequences and exports remain in the current
Streamlit session and are cleared by the same reset/session lifecycle controls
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
