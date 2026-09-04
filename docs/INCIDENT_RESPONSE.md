# CloneOne incident-response runbook

Use this runbook for suspected compromise, leaked credentials, abusive traffic,
unexpected external requests, data exposure or loss of administrator control.
Do not place biological sequences, comment text, passwords, tokens or raw IP
addresses in tickets or routine logs.

## 1. Triage and contain

1. Record the UTC time, deployed commit SHA, affected app and coarse symptoms.
2. Put the public or admin Streamlit app into private/paused state if compromise
   or data exposure is plausible. Availability is less important than containment.
3. Revoke the comments anon key if public writes are being abused. Revoke and
   replace the Supabase service-role key, administrator password hash and TOTP
   secret if the admin deployment may be affected.
4. Revoke unknown GitHub sessions, deploy keys and personal access tokens.
5. Preserve platform security/audit logs with restricted access. Do not copy
   sequence inputs into the incident record.

## 2. Determine scope

- Compare the deployed SHA with the reviewed release tag.
- Review GitHub branch protection, recent commits, Actions runs and secret changes.
- Review Supabase authentication/audit events, schema, RLS policies and unexpected
  comment updates. The sequence-analysis app has no intended persistent user store.
- Review coarse CloneOne security events for blocked capacity, failed comment
  service operations and admin authentication outcomes.
- Treat an unexplained external request, new dependency, changed deployment
  secret or disabled RLS policy as a compromise until investigated.

## 3. Recover

1. Create a clean deployment from a known-good signed/reviewed tag; do not repair
   an untrusted running instance in place.
2. Rotate every possibly exposed secret before reconnecting the service.
3. Reapply **deployment/supabase_comments.sql** and verify the public role cannot
   update, approve or delete comments.
4. Run tests, CodeQL, dependency audit and the deployment smoke checklist.
5. Restore only moderated comment data from a known-good provider backup. CloneOne
   deliberately has no sequence-input backup to restore.
6. Reopen the admin app first, then the public app, and monitor error/capacity events.

## 4. Notify and learn

The operator decides whether users, the hosting provider, the database provider,
insurers or authorities must be notified under applicable law. Record the cause,
impact, timeline, rotated credentials, recovery SHA and preventive actions. Update
Privacy, Terms and this runbook when the processing model changes.

## Escalation boundary

CloneOne 2.19.1 supplies application safeguards, scheduled health checks and
privacy-safe aggregate log summaries, not a managed security operations centre,
DDoS protection or guaranteed failover. Edge controls apply only when all app
traffic actually passes through the configured edge; cloneone.de cannot protect
direct streamlit.app traffic.
