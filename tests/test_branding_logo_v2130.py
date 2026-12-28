from importlib.resources import files

from cloneone.legacy.branding import cloneone_logo_svg


def test_official_logo_is_packaged_and_rendered_as_png_data_uri():
    payload=files('cloneone').joinpath('assets/cloneone_logo.png').read_bytes()
    assert payload.startswith(b'\x89PNG\r\n\x1a\n')
    html=cloneone_logo_svg(width=420)
    assert 'data:image/png;base64,' in html
    assert 'CloneOne logo' in html
    assert 'width="420"' in html
