"""Check Streamlit availability and, by default, the deployed release."""

import argparse
import json
import os
import re
import sys
import urllib.error
import urllib.parse
import urllib.request

# What Community Cloud's status endpoint reports for an app it has put to sleep.
# The endpoint is undocumented. On 1 January 2027, of 22 public apps, the 14
# reporting 12 all answered /~/+/_stcore/health with HTTP 400 and the 8
# reporting 5 all answered 200.
ASLEEP = 12


class HTTPStatusError(RuntimeError):
    def __init__(self, code):
        super().__init__(f"Unexpected HTTP status {code}")
        self.code = code


class NoRedirects(urllib.request.HTTPRedirectHandler):
    def redirect_request(self, *args, **kwargs):
        return None


def fetch(url):
    request = urllib.request.Request(url, headers={"Cache-Control": "no-cache"})
    try:
        with urllib.request.build_opener(NoRedirects).open(request, timeout=20) as response:
            if response.status != 200:
                raise HTTPStatusError(response.status)
            return response.read(65536).decode("utf-8", errors="replace").strip()
    except urllib.error.HTTPError as exc:
        raise HTTPStatusError(exc.code) from exc
    except OSError as exc:
        raise RuntimeError("Deployment request failed") from exc


def parse_object(text):
    try:
        obj = json.loads(text)
    except ValueError:
        return {}
    return obj if isinstance(obj, dict) else {}


def on_community_cloud(base):
    host = (urllib.parse.urlsplit(base).hostname or "").rstrip(".")
    return host.endswith(".streamlit.app")


def app_root(base):
    """Return the URL the app itself answers on.

    Community Cloud serves a wrapper page at the public address: it redirects a
    visitor without cookies, and answers any path, /_stcore/health included, with
    the wrapper's HTML. The app's own server is below /~/+.
    """
    return base + "/~/+" if on_community_cloud(base) else base


def is_asleep(base):
    """Whether Community Cloud says it has put this app to sleep.

    It does so after 12 hours without visitors, and the app then answers 400
    until somebody opens it. Anything but a clear yes counts as no, so a change
    to the status endpoint brings the failure back rather than hiding one.
    """
    if not on_community_cloud(base):
        return False
    try:
        return parse_object(fetch(base + "/api/v2/app/status")).get("status") == ASLEEP
    except RuntimeError:
        return False


def verify(env, *, availability_only=False):
    base = env.get("CLONEONE_PUBLIC_APP_URL", "").strip().rstrip("/")
    parts = urllib.parse.urlsplit(base)
    if (parts.scheme != "https" or not parts.hostname or parts.username is not None
            or parts.query or parts.fragment):
        raise RuntimeError("Set CLONEONE_PUBLIC_APP_URL to the final HTTPS base URL.")
    root = app_root(base)
    try:
        raw = fetch(root + "/_stcore/health")
    except HTTPStatusError as exc:
        if exc.code != 400 or not is_asleep(base):
            raise
        if not availability_only:
            raise RuntimeError(
                "The app is asleep, so its release cannot be verified. Open it and run this again."
            ) from exc
        print("::warning::The app is asleep after 12 hours without visitors. "
              "Its health was not checked; opening it wakes it.")
        return
    health = parse_object(raw)
    if raw != "ok" and health.get("ok") is not True:
        raise RuntimeError("Streamlit did not report a healthy status.")
    if not fetch(root + "/"):
        raise RuntimeError("Empty public route.")
    print("Streamlit health and public route passed.")
    if availability_only:
        print("Release identity was not checked.")
        return

    version = env.get("CLONEONE_EXPECTED_VERSION", "").strip()
    sha = env.get("CLONEONE_DEPLOYMENT_SHA", "").strip().lower()
    if not version or not re.fullmatch("[0-9a-f]{40}", sha):
        raise RuntimeError("Set the expected version and full 40-character deployment SHA.")
    live = health if "version" in health or "sha" in health else parse_object(fetch(root + "/release.json"))
    if live.get("version") != version or live.get("sha") != sha:
        raise RuntimeError("Live release metadata is missing or differs from the intended release.")
    print(f"Verified release {version} at {sha}.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--availability-only", action="store_true")
    args = parser.parse_args()
    try:
        verify(os.environ, availability_only=args.availability_only)
    except (RuntimeError, ValueError) as exc:
        sys.exit(f"Deployment check failed: {exc}")
