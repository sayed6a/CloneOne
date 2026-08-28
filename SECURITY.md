# Security and responsible disclosure

Report a suspected security or privacy issue to `support@cloneone.de`. Do not
include real sequence data, credentials, patient information or confidential
files in the initial report. Provide the affected page, app version, approximate
time and reproducible steps using synthetic data.

## Public deployment controls

- No login, password, account database, billing integration or advertising SDK.
- No committed Streamlit secrets template or provider credential handling.
- XSRF protection and CORS safety settings enabled.
- Detailed exception output hidden from public users.
- Strict per-file and per-session upload limits applied before parsing.
- Project Directory and public-interface filesystem saving disabled.
- No user sequence logging or shared sequence cache in the application layer.
- Tool and session cleanup controls plus a short disconnected-session expiry.

## Supported data

Use synthetic, public or non-confidential research sequences only. Identifiable
human genetic, patient, clinical, regulated, confidential and proprietary data
are outside the public beta's accepted use.

## Maintainer response

Do not publish a suspected vulnerability before the operator has had a
reasonable opportunity to investigate and release a correction.
