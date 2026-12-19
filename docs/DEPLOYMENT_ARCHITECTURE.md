# CloneOne 1.1.0 deployment architecture

## Recommended public-beta arrangement

1. **cloneone.de** is the public landing and legal-information website, served
   over HTTPS by the domain/web provider.
2. **cloneone.streamlit.app** (or another chosen Streamlit subdomain) runs the
   public scientific application from the reviewed GitHub deployment branch.
3. **admin deployment** is a separate private Streamlit app. It has administrator
   credentials and the optional comments service-role key; the public app does not.
4. **Supabase comments** are optional and disabled by default. They store comments
   only, never scientific sequences or calculated results.
5. **GitHub Actions** performs tests, security/dependency checks, release evidence
   and a scheduled request to Streamlit's documented health endpoint.

The public application stays open, free and advertising-free. It has no account,
payment system or Project Directory. Sequence inputs and outputs remain in the
current Streamlit session.

## What Community Cloud provides

Community Cloud provides the application container, HTTPS Streamlit subdomain,
cloud logs, reboot controls and basic app analytics. The analytics page reports
total viewers and recent unique viewers. Resource allocations and limits are
provider-managed and may change; CloneOne therefore publishes no guaranteed
concurrent-user number.

The deployment-health workflow checks:

    https://YOUR-APP.streamlit.app/~/+/_stcore/health

Community Cloud serves the app below `/~/+`. The same path without that prefix
returns Streamlit's wrapper page whether or not the app is running. The check
adds the prefix itself for streamlit.app addresses.

Set the GitHub repository variable **CLONEONE_PUBLIC_APP_URL** to the app base URL.
If a reviewed non-Streamlit host is used, also set
**CLONEONE_PUBLIC_APP_ALLOWED_HOST**. Enable GitHub Actions failure notifications
for the operator. Scheduled Actions are a useful beta check, not an availability
SLA or a complete incident-alerting service.

## Domain and edge-protection boundary

Putting cloneone.de behind Cloudflare or another CDN protects the landing page
served from that domain. It does **not** place the separate streamlit.app origin
behind that WAF. Embedding the Streamlit app in an iframe also does not prevent
direct access to the Streamlit URL.

To make an edge WAF/rate limiter govern every app request, CloneOne must run on
an origin controlled by the operator behind that edge. Streamlit uses WebSockets;
the proxy must support them. Cloudflare documents that WAF/rate-limit inspection
applies to the initial WebSocket upgrade request, not to messages after the
connection is established. Do not deploy an improvised reverse proxy in front of
Community Cloud and claim full protection without provider approval and testing.

For the current no-cost Community Cloud beta, use:

- CloneOne's pre-parse upload limits and process-local workload gates.
- Streamlit's managed platform perimeter and HTTPS endpoint.
- GitHub scheduled health checks and security workflows.
- Supabase RLS plus database-level comment burst/queue limits when comments are on.

## Privacy-safe operational visibility

CloneOne emits only allowlisted operational events: event/outcome labels, tool
name, input-size bucket and duration bucket. It emits one session-start event per
Streamlit session. It does not add names, emails, filenames, comment text,
sequence content, cookies or IP addresses.

Download cloud logs from Streamlit and summarize only CloneOne events:

    cloneone --summarize-security-log downloaded-log.txt

The JSON output contains aggregate sessions, tool outcomes and size/duration
buckets. It does not reproduce other log lines. Provider logs and analytics remain
subject to the provider's own processing and access controls.

## Deployment identity and checks

Set these non-secret values in each deployment:

- **CLONEONE_DEPLOYMENT_ROLE**: public or admin
- **CLONEONE_EXPECTED_VERSION**: intended package version
- **CLONEONE_DEPLOYMENT_SHA**: full 40-character deployed Git commit SHA
- **CLONEONE_PUBLIC_APP_URL**: final Streamlit HTTPS URL
- **CLONEONE_PUBLIC_SITE_BASE_URL**: canonical HTTPS website base
- **CLONEONE_PUBLIC_APP_BASE_URL**: direct-tool application HTTPS base

The scheduled check uses GitHub repository variables independently of the
app environment. Set the final direct HTTPS URL. Redirects fail the check.
With both identity variables absent, the check warns and tests availability
only. A partial configuration fails. The verifier defaults to strict mode.

For strict verification, serve the following build output as `/release.json`
on the same origin as the running release. Generate it from the clean deployed
checkout during packaging and publish it together with the app.

    python -c "import json, subprocess, cloneone; print(json.dumps(dict(version=cloneone.__version__, sha=subprocess.check_output(['git','rev-parse','HEAD'], text=True).strip())))" > release.json

Alternatively, the hosting layer can supply both fields alongside boolean
`ok` in the health JSON. Plain Streamlit health reports availability only.
Never generate live metadata from the monitor's expected values. If the
host cannot serve metadata, keep the warning and verify the release in the
provider dashboard before promotion.

The website/application route split and the sixteen canonical tool paths are defined
in `docs/WEB_DISCOVERABILITY.md`. Do not enable cross-origin iframe settings in
the 1.1.0 deployment.

Run:

    cloneone --deployment-check

The public check fails if administrator credentials or a service-role key are
present. It never prints secret values. The admin check requires password and
TOTP configuration but comments remain optional.

## Backups

Git tags plus release-evidence artifacts are the code recovery source. Scientific
inputs have no backup because they are intentionally not persisted. Supabase
backup availability depends on the selected plan; provider documentation says
Free Plan database backups are not downloadable, while paid options can provide
managed backup/PITR. Define comment retention and recovery requirements before
claiming that comments are backed up, and perform a real restore test.

## Authoritative deployment references

- [Streamlit Community Cloud app management and resource limits](https://docs.streamlit.io/deploy/streamlit-community-cloud/manage-your-app)
- [Streamlit Community Cloud app analytics](https://docs.streamlit.io/deploy/streamlit-community-cloud/manage-your-app/app-analytics)
- [Streamlit documented health endpoint](https://docs.streamlit.io/deploy/tutorials/docker)
- [Cloudflare WebSocket inspection boundary](https://developers.cloudflare.com/network/websockets/)
- [Cloudflare rate-limiting rules](https://developers.cloudflare.com/waf/rate-limiting-rules/)
- [Supabase database backup options](https://supabase.com/docs/guides/platform/backups)
- [Supabase production checklist](https://supabase.com/docs/guides/deployment/going-into-prod)
