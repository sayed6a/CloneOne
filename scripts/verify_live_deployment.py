#!/usr/bin/env python3
"""Verify that a public CloneOne deployment exposes expected HTTP health signals."""

from __future__ import annotations

import json
import os
import ssl
import sys
import urllib.error
import urllib.request
from typing import Any


def _require_env(name: str) -> str:
    value = str(os.environ.get(name, "") or "").strip()
    if not value:
        raise RuntimeError(f"Missing required environment variable: {name}")
    return value


def _fetch_json(url: str) -> tuple[int, dict[str, Any], str]:
    request = urllib.request.Request(
        url,
        headers={
            "User-Agent": "CloneOne-live-deployment-check/1.0",
            "Accept": "application/json, text/plain, */*",
        },
    )
    context = ssl.create_default_context()
    try:
        with urllib.request.urlopen(request, timeout=20, context=context) as response:
            payload = response.read(65536)
            text = payload.decode("utf-8", errors="replace")
            if response.headers.get_content_type() == "application/json":
                try:
                    data = json.loads(text)
                except json.JSONDecodeError:
                    data = {"raw": text}
            else:
                data = {"raw": text}
            return int(response.status), data, text
    except urllib.error.HTTPError as exc:  # pragma: no cover - explicit failure path
        text = exc.read(65536).decode("utf-8", errors="replace")
        return int(exc.code), {"error": text}, text
    except urllib.error.URLError as exc:  # pragma: no cover - explicit failure path
        raise RuntimeError(f"Unable to reach deployment URL: {url} :: {exc}") from exc


def main() -> int:
    base_url = _require_env("CLONEONE_PUBLIC_APP_URL").rstrip("/")
    expected_version = _require_env("CLONEONE_EXPECTED_VERSION")
    expected_sha = _require_env("CLONEONE_DEPLOYMENT_SHA")

    if not base_url.startswith("https://"):
        raise RuntimeError("CLONEONE_PUBLIC_APP_URL must use HTTPS.")

    health_url = f"{base_url}/_stcore/health"
    status, health_json, _ = _fetch_json(health_url)
    if status != 200:
        raise RuntimeError(f"Health endpoint failed: {status} :: {health_json}")

    health_payload = health_json if isinstance(health_json, dict) else {}
    if str(health_payload.get("ok", "")).lower() != "true":
        raise RuntimeError(f"Health endpoint did not report ok=true: {health_payload}")

    root_status, root_json, _ = _fetch_json(base_url)
    if root_status != 200:
        raise RuntimeError(f"Root page failed: {root_status} :: {root_json}")

    result = {
        "deployment_url": base_url,
        "expected_version": expected_version,
        "expected_sha": expected_sha,
        "health": {"url": health_url, "status": status, "ok": health_payload.get("ok")},
        "root": {"url": base_url, "status": root_status},
    }
    print(json.dumps(result, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    try:
        raise SystemExit(main())
    except RuntimeError as exc:
        print(f"LIVE_DEPLOYMENT_CHECK_FAILED: {exc}", file=sys.stderr)
        raise SystemExit(1)
