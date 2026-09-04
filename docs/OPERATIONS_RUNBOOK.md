# CloneOne public operations runbook

## Deployment model

- Public app: **app.py**, open access, no account, payment, ads or project storage.
- Admin app: **admin_app.py**, separate private deployment, PBKDF2 password plus
  TOTP, service-role key available only there.
- Comments: optional dedicated Supabase project with RLS. Set
  **CLONEONE_COMMENTS_ENABLED=true** only after applying and verifying the SQL.
- Scientific inputs/results: current Streamlit session only; there is no sequence
  backup because there is no intended persistent sequence store.

## Capacity and overload

Streamlit Community Cloud does not give CloneOne a guaranteed concurrent-user
number. Capacity depends on the deployed resource allocation, input sizes and tool
mix. The application limits uploads before parsing, admits at most eight concurrent
scientific actions per process and at most one genome-scale action. A busy request
is rejected with a retry message instead of being queued without a bound.

Before announcing a capacity figure, load-test the deployed release with synthetic
inputs that represent expected small, medium and maximum workloads. Record latency,
memory, CPU, error rate and recovery after the test. Do not load-test the shared
public service without provider permission.

## Routine checks

- GitHub checks the documented Streamlit health endpoint twice per hour when the
  `CLONEONE_PUBLIC_APP_URL` repository variable is configured. Enable Actions
  failure notifications and verify the first scheduled run manually.
- Daily during launch: app availability, failed health runs, recent exceptions,
  moderation queue size and failed admin-login outcomes.
- Weekly: dependency and CodeQL results, pending Dependabot changes, provider
  security notices and comment-queue growth.
- Before each release: complete the deployment checklist, test rollback and record
  the deployed SHA, tag, Python version and Streamlit version.
- Never enable debug output or log pasted/uploaded biological content.

Run `cloneone --deployment-check` in both public and admin deployments. Download
Streamlit logs only to an access-controlled operator device; run
`cloneone --summarize-security-log PATH` for anonymous aggregate session/tool
counts and delete exported logs according to the approved retention policy.

## Recovery and rollback

1. Pause or make private the affected app.
2. Follow **docs/INCIDENT_RESPONSE.md** if compromise is possible.
3. Redeploy the last known-good tag from a clean checkout.
4. Rotate affected secrets; verify database RLS and admin isolation.
5. Run synthetic smoke tests, then reopen gradually.

Git tags, the remote repository and tag-triggered release-evidence artifacts are
the code recovery sources. Provider backup/restore is used only for moderated
comments. Free-plan Supabase backups are not downloadable; choose a plan/process
that meets the defined comment RPO/RTO. A periodic restore drill is required; a
backup that has never been restored is not considered verified.

## Remaining infrastructure boundary

CloneOne 2.19.1 includes health checks, release verification, deployment checks and
privacy-safe aggregate log summaries. It still does not provide a managed SOC,
DDoS guarantee, multi-region failover or a fixed availability target. A WAF on
cloneone.de does not cover direct streamlit.app traffic. Production-scale claims
require controlled hosting behind a tested WebSocket-compatible edge, durable
alerts, defined RPO/RTO and verified backups. Those services must still receive
no biological sequences.

## Public mailbox operations

- `contact@cloneone.de`: general enquiries.
- `support@cloneone.de`: technical support and responsible security disclosure.
- `privacy@cloneone.de`: privacy requests.
- `admin@cloneone.de`: operator administration and the forwarding destination.

Test every alias from an external mail provider after DNS or forwarding changes.
Keep mailbox credentials out of GitHub and Streamlit, restrict mailbox access to
the operator, enable the strongest authentication the mail provider supports and
review spam/quarantine for missed legal, privacy or security messages. A public
email address does not create or authorize an admin-portal account.
