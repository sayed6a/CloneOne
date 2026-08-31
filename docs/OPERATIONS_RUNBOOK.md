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

- Daily during launch: app availability, recent exceptions, moderation queue size
  and failed admin-login outcomes.
- Weekly: dependency and CodeQL results, pending Dependabot changes, provider
  security notices and comment-queue growth.
- Before each release: complete the deployment checklist, test rollback and record
  the deployed SHA, tag, Python version and Streamlit version.
- Never enable debug output or log pasted/uploaded biological content.

## Recovery and rollback

1. Pause or make private the affected app.
2. Follow **docs/INCIDENT_RESPONSE.md** if compromise is possible.
3. Redeploy the last known-good tag from a clean checkout.
4. Rotate affected secrets; verify database RLS and admin isolation.
5. Run synthetic smoke tests, then reopen gradually.

Git tags and the remote repository are the code backup. Provider backup/restore is
used only for moderated comments. A periodic restore drill is required; a backup
that has never been restored is not considered verified.

## 2.17.0 infrastructure gate

Do not claim production-scale protection until a deployment architecture adds
managed edge rate limiting/bot mitigation, health checks and alerts, durable
privacy-preserving aggregate metrics, tested backup retention and a defined
availability target. These services must still receive no biological sequences.
