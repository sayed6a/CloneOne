# Deploy cloneone.de to Checkdomain

The website and the scientific application have separate hosts. Keep the existing Streamlit service running. All launch buttons use ordinary HTTPS links. No DNS change, Streamlit redeployment, backend or database is part of this upload.

## Before the first public upload

1. Have the operator approve the website privacy policy and Impressum. Replace all bracketed fields, draft descriptions and both `Legal draft` labels in `website/build.py`. Confirm hosting logs, retention, legal details and the public mailboxes. The drafts do not establish legal compliance.
2. Review the scientific release notes and outstanding reviews in the repository README and VALIDATION_STATUS.md. Check the citation and release number. Test the tutorial and app download panel. If installers are ready, verify the release URLs, signatures and hashes before linking them. The site currently forwards visitors to CloneOne Home for desktop availability.
3. Rebuild and check locally as described in [README.md](README.md). Review the generated files. Keep a dated local backup of the current remote site, including any hidden configuration files.
4. Sign in to the Checkdomain customer area and confirm the webhosting package assigned to **cloneone.de**. Check the document root for this domain. [Checkdomain's upload instructions](https://www.checkdomain.de/support/webhosting-und-homepage/ftp-programme/filezilla-nutzung/) describe the common `/htdocs` location. Multiple domains or restricted accounts can show different paths. Use the actual destination visible to the chosen account. Stop if it is unclear which domain a folder serves.

## Upload the static files

Under **Webhosting → FTP- & SSH-Zugänge**, read the server name, username, available ports and protocols. [Checkdomain explains where to find these settings](https://www.checkdomain.de/support/webhosting-und-homepage/allgemeine-fragen-hosting-hp-ftp/wo-finde-ich-meine-ftp-zugangsdaten/). Use an account restricted to the website directory when available. Keep the password in a password manager.

In FileZilla, open **File → Site Manager → New site** and select one supported connection.

- **SFTP** uses the SSH server and port listed for the package, normally 22. Checkdomain limits SSH availability by package and user. Verify the host key fingerprint against a trusted provider record before accepting it. See [SSH and SFTP availability](https://www.checkdomain.de/support/login-und-passwort/zugangsdaten/ssh-zugang-aktivieren/).
- **FTP with explicit TLS (FTPS)** uses the FTP server and port shown by Checkdomain, often 21. Choose FTP and **Require explicit FTP over TLS**. Check the certificate matches the server name. Avoid unencrypted FTP and do not accept a mismatched certificate. See [Checkdomain's FileZilla setup](https://www.checkdomain.de/support/webhosting-und-homepage/ftp-programme/filezilla-einrichtung/).

Connect and open the verified domain root on the remote side. On the local side open `CloneOne/website/public/`. Transfer **everything inside public/** directly to that root, preserving names and subdirectories. Keep the repository, Python files, deployment files, credentials, application data and installers off the webspace. A typical resulting layout looks like this.

```text
<document root for cloneone.de>/
├── index.html
├── robots.txt
├── sitemap.xml
├── assets/                 CSS, JavaScript, logo, screenshots and previews
├── molecular-cloning/index.html
├── protein-expression/index.html
├── tools/
│   ├── index.html
│   ├── primer-design/index.html
│   └── …                   one directory for each other public tool
├── downloads/
│   ├── index.html
│   ├── macos/index.html
│   └── windows/index.html
├── docs/index.html
├── research/index.html
├── releases/index.html
├── citation/index.html
├── contact/index.html
├── privacy/index.html
└── impressum/index.html
```

The homepage must resolve at `https://cloneone.de/`. A nested `/website/public/` on the server would break root-relative links. Transfer assets and subdirectories first and the homepage last. Check the failed transfers queue. If an old default page still appears, check the selected folder and the host's default index order. Back up and review any competing index.php, index.htm or redirect rules before replacing anything. Preserve unrelated files and provider configuration.

## Enable HTTPS

1. In **SSL-Zertifikate**, check for a certificate covering cloneone.de. If absent, use the included option when available following [Checkdomain's SSL Basisschutz instructions](https://www.checkdomain.de/support/ssl-zertifikate/serverwebhosting-bei-checkdomain/wie-aktiviere-ich-den-ssl-basisschutz/). Verify the scope and price before ordering anything. Include www only if already in use and covered.
2. Wait for successful installation and test `https://cloneone.de/` directly for a valid certificate and loaded assets.
3. Under **Webhosting → Einstellungen**, select cloneone.de, enable **Umleitung auf HTTPS** and save. Use one redirect mechanism to avoid loops. [Checkdomain documents this sequence](https://www.checkdomain.de/support/webhosting-und-homepage/erweiterte-einstellungen/https-erzwingen/).
4. Confirm HTTP redirects to HTTPS and preserves nested paths. In a private window, test the homepage, menu, theme, search, a tool route, both download guides, video, legal pages, sitemap and robots file. Confirm that Launch CloneOne still opens Streamlit. The following commands are for after an approved upload.

```bash
curl -IL http://cloneone.de/tools/primer-design/
curl -fsSI https://cloneone.de/
curl -fsSI https://cloneone.de/robots.txt
curl -fsSI https://cloneone.de/sitemap.xml
```

If the domain does not reach the purchased webspace, ask Checkdomain to confirm the existing package assignment before considering any DNS change.

## Optional automatic deployment — inactive

The template is stored at `website/deployment/checkdomain.yml.example`. GitHub does not load it here. It uses explicit FTPS and the standard Python library on the runner. The template checks local links, permits only main, uses a read-only repository token and gives deployment secrets only to the upload step. The uploader requires an existing remote root and refuses the current legal drafts. Each run overwrites matching website files, creates missing subdirectories and leaves other remote files in place. It does not remove obsolete pages. Transfers are not atomic.

**After explicit owner approval only**, follow these steps.

1. Confirm that explicit FTPS works manually with the selected account. Create a GitHub environment named `checkdomain-production` in the repository settings, restrict deployments to `main` and consider a required reviewer. Protect changes to the deployment files and the main branch. A required reviewer will pause each run for approval.
2. Add the following **environment secrets** through GitHub Settings → Environments → checkdomain-production. Follow [GitHub's Actions secrets instructions](https://docs.github.com/en/actions/how-tos/write-workflows/choose-what-workflows-do/use-secrets). Keep values out of the workflow, issue reports and commit history.

| GitHub Actions secret | Value |
| --- | --- |
| `CHECKDOMAIN_HOST` | FTP server hostname from the panel, without a scheme |
| `CHECKDOMAIN_PORT` | Explicit FTPS port as digits |
| `CHECKDOMAIN_USER` | FTP account username |
| `CHECKDOMAIN_PASSWORD` | That account's password |
| `CHECKDOMAIN_DIRECTORY` | Existing absolute document root as that FTP user sees it, for example `/htdocs` only if verified |

3. Review the workflow, then copy the template to `.github/workflows/checkdomain.yml` at the repository root through an approved change. A push to `main` that changes `website/public/**` will trigger deployment. Source-only edits require a rebuild and inclusion of the refreshed public files. A manual run on main is also available through Actions → Publish CloneOne website → Run workflow.
4. Inspect the first run, verify the live URLs above and compare the delivered files with the approved version. The template is for explicit FTPS. For an SFTP-only account use the manual instructions instead.

To roll back, disable the workflow in Actions, restore the previous backup to the same directory and verify HTTPS and links again. Review stale files individually. Never mirror-delete the webspace. Rotate deployment secrets if exposed.
