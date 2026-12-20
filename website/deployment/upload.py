"""Upload only the verified website to an existing Checkdomain directory over explicit FTPS."""

import os
import ssl
from ftplib import FTP_TLS, error_perm
from pathlib import Path, PurePosixPath

PUBLIC = Path(__file__).resolve().parents[1] / "public"


def required(name):
    value = os.environ.get("CHECKDOMAIN_" + name)
    if not value or any(c in value for c in "\r\n\0"):
        raise ValueError(f"Missing or invalid CHECKDOMAIN_{name}")
    return value


def upload(client, folder, root):
    """Update files, leaving other remote files alone. Transfer each index last."""
    for entry in sorted(folder.iterdir(), key=lambda p: (p.name == "index.html", p.name)):
        if entry.is_symlink() or entry.name.startswith("."):
            raise ValueError("Unexpected entry in the public directory")
        if entry.is_dir():
            try:
                client.cwd(entry.name)
            except error_perm:
                client.mkd(entry.name)
                client.cwd(entry.name)
            upload(client, entry, root)
            client.cwd("..")
        else:
            print("Uploading", entry.relative_to(root))
            with entry.open("rb") as stream:
                client.storbinary("STOR " + entry.name, stream)


def main():
    if (
        os.environ.get("GITHUB_ACTIONS") != "true"
        or os.environ.get("GITHUB_REF") != "refs/heads/main"
    ):
        raise SystemExit("Deployment is only available to GitHub Actions on main.")
    for page in ("privacy", "impressum"):
        if "Legal draft" in (PUBLIC / page / "index.html").read_text(encoding="utf-8"):
            raise SystemExit("Approve and replace both legal drafts before deploying.")
    target = PurePosixPath(required("DIRECTORY"))
    if not target.is_absolute() or ".." in target.parts:
        raise ValueError("Use the existing absolute path as seen by this FTP account.")
    host, port = required("HOST"), int(required("PORT"))
    user, password = required("USER"), required("PASSWORD")
    with FTP_TLS(context=ssl.create_default_context(), timeout=45) as client:
        client.connect(host, port)
        client.auth()
        client.login(user, password)
        client.prot_p()
        client.cwd(str(target))
        upload(client, PUBLIC, PUBLIC)


if __name__ == "__main__":
    main()
