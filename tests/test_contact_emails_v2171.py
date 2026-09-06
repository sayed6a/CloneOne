from pathlib import Path

from cloneone.legal import ADMIN_EMAIL, CONTACT_EMAIL, PRIVACY_EMAIL, SUPPORT_EMAIL


ROOT = Path(__file__).resolve().parents[1]


def test_public_contact_addresses_are_distinct_role_accounts():
    addresses = {ADMIN_EMAIL, CONTACT_EMAIL, PRIVACY_EMAIL, SUPPORT_EMAIL}
    assert addresses == {
        "admin@cloneone.de",
        "contact@cloneone.de",
        "privacy@cloneone.de",
        "support@cloneone.de",
    }


def test_public_interfaces_link_every_contact_address():
    source = "\n".join(
        (ROOT / path).read_text(encoding="utf-8")
        for path in ("cloneone/ui/showcase.py", "cloneone/ui/workbench.py")
    )
    for address in (ADMIN_EMAIL, CONTACT_EMAIL, PRIVACY_EMAIL, SUPPORT_EMAIL):
        assert f"mailto:{{{address.split('@', 1)[0].upper()}_EMAIL}}" in source


def test_policy_documents_route_each_contact_purpose():
    privacy = (ROOT / "PRIVACY.md").read_text(encoding="utf-8")
    security = (ROOT / "SECURITY.md").read_text(encoding="utf-8")
    terms = (ROOT / "TERMS.md").read_text(encoding="utf-8")

    assert f"Privacy contact: {PRIVACY_EMAIL}" in privacy
    assert f"**{SUPPORT_EMAIL}**" in security
    assert f"General contact: {CONTACT_EMAIL}" in terms
    assert f"Operator administration: {ADMIN_EMAIL}" in terms


def test_public_mailboxes_do_not_hardcode_admin_authentication():
    admin_source = (ROOT / "admin_app.py").read_text(encoding="utf-8")
    assert ADMIN_EMAIL not in admin_source
    assert "CLONEONE_ADMIN_EMAIL" in admin_source
