"""Validate the static upload tree without importing or starting CloneOne."""

import argparse
import json
import re
import subprocess
import xml.etree.ElementTree as ET
from concurrent.futures import ThreadPoolExecutor
from html.parser import HTMLParser
from pathlib import Path
from urllib.parse import urljoin, urlsplit

ROOT = Path(__file__).resolve().parent / "public"
SITE = "https://cloneone.de"


class Document(HTMLParser):
    def __init__(self, path):
        super().__init__()
        self.ids = set()
        self.urls = []
        self.canonical = []
        self.meta = {}
        self.h1 = 0
        self.feed(path.read_text(encoding="utf-8"))
        self.close()

    def handle_starttag(self, tag, attrs):
        values = dict(attrs)
        if "id" in values:
            if values["id"] in self.ids:
                raise ValueError(f"Duplicate ID: {values['id']}")
            self.ids.add(values["id"])
        if tag == "h1":
            self.h1 += 1
        if tag == "meta":
            self.meta[values.get("name") or values.get("property")] = values.get("content")
        if tag == "link" and values.get("rel") == "canonical":
            self.canonical.append(values["href"])
        elif tag in ("link", "a", "img", "script"):
            field = "href" if tag in ("link", "a") else "src"
            if field in values:
                self.urls.append(values[field])


def check_site():
    files = set()
    pages = {}
    external = set()
    checked = 0
    for path in ROOT.rglob("*"):
        rel = path.relative_to(ROOT).as_posix()
        if path.is_symlink() or not re.fullmatch(
            r"[a-z0-9][a-z0-9.-]*(/[a-z0-9][a-z0-9.-]*)*", rel
        ):
            raise ValueError(f"Unsafe upload path: {rel}")
        if path.is_dir():
            continue
        if path.suffix not in {
            ".html",
            ".css",
            ".js",
            ".jpg",
            ".png",
            ".svg",
            ".webp",
            ".xml",
            ".txt",
        }:
            raise ValueError(f"Unexpected file: {rel}")
        files.add("/" + rel)
        if path.name == "index.html":
            route = "/" + rel.removesuffix("index.html")
            doc = Document(path)
            pages[route] = doc
            if (
                doc.h1 != 1
                or doc.canonical != [SITE + route]
                or doc.meta.get("og:url") != SITE + route
            ):
                raise ValueError(f"Heading or canonical URL failed for {route}")
            for key in [
                "description",
                "og:image",
                "og:title",
                "og:description",
                "twitter:card",
                "twitter:image",
            ]:
                if not doc.meta.get(key):
                    raise ValueError(f"Missing {key} on {route}")
            if route.startswith("/tools/") and route != "/tools/":
                content = path.read_text(encoding="utf-8")
                schema = json.loads(
                    re.search(r'<script type="application/ld\+json">(.*?)</script>', content)[1]
                )
                target = "https://cloneone.streamlit.app/" + path.parent.name
                if schema["url"] != SITE + route or target not in doc.urls:
                    raise ValueError(f"Tool link or schema failed for {route}")
    locs = [
        n.text
        for n in ET.parse(ROOT / "sitemap.xml").iterfind(
            ".//{http://www.sitemaps.org/schemas/sitemap/0.9}loc"
        )
    ]
    if sorted(locs) != sorted(SITE + p for p in pages) or "/" not in pages:
        raise ValueError("Sitemap and pages differ")
    if "Sitemap: " + SITE + "/sitemap.xml" not in (ROOT / "robots.txt").read_text():
        raise ValueError("robots.txt does not announce the sitemap")
    pending = ["/"]
    visited = set()
    assets = set()
    while pending:
        route = pending.pop()
        if route in visited:
            continue
        visited.add(route)
        doc = pages[route]
        for href in [*doc.urls, doc.meta["og:image"], doc.meta["twitter:image"]]:
            checked += 1
            url = urlsplit(urljoin(SITE + route, href))
            if url.scheme == "mailto" and re.fullmatch(r"[a-z]+@cloneone\.de", url.path):
                continue
            if (
                not href
                or url.scheme != "https"
                or not url.hostname
                or url.username
                or url.password
            ):
                raise ValueError(f"Invalid link {href} on {route}")
            if url.netloc != "cloneone.de":
                external.add(href)
            elif url.path in pages:
                if url.fragment and url.fragment not in pages[url.path].ids:
                    raise ValueError(f"Invalid fragment {href} on {route}")
                pending.append(url.path)
            elif url.path in files:
                assets.add(url.path)
            else:
                raise ValueError(f"Missing {href} on {route}")
    if visited != set(pages):
        raise ValueError(f"Unreachable pages: {set(pages) - visited}")
    unreferenced = (
        files - assets - {p + "index.html" for p in pages} - {"/robots.txt", "/sitemap.xml"}
    )
    if unreferenced:
        raise ValueError(f"Unreferenced files in upload: {unreferenced}")
    print(
        f"{len(visited)} pages, {len(files)} files, {checked} link and asset references, {len(external)} external URLs"
    )
    return external


def check_url(url):
    result = subprocess.run(
        [
            "curl",
            "--silent",
            "--location",
            "--proto",
            "=https",
            "--cookie",
            "",
            "--max-time",
            "30",
            "--output",
            "/dev/null",
            "--write-out",
            "%{http_code}",
            url,
        ],
        capture_output=True,
        check=False,
        text=True,
    )
    return url, result.stdout if not result.returncode else "request failed"


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--external", action="store_true", help="Also request public URLs with curl"
    )
    args = parser.parse_args()
    links = check_site()
    if args.external:
        failures = []
        with ThreadPoolExecutor(5) as pool:
            for url, status in pool.map(check_url, sorted(links)):
                print(status, url)
                if not status.startswith("2"):
                    failures.append(url)
        if failures:
            raise SystemExit(f"Review {len(failures)} external URLs")
