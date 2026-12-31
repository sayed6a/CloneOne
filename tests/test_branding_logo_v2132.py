from pathlib import Path

from cloneone.legacy.branding import cloneone_logo_svg


def test_cloneone_logo_asset_exists_and_is_used():
    asset = Path("cloneone/assets/cloneone_logo.png")
    assert asset.is_file()
    html = cloneone_logo_svg()
    assert "data:image/png;base64," in html
    assert "CloneOne logo" in html
