from cloneone.platform.capabilities import capability_report


def test_capability_report():
    r=capability_report()
    assert "os" in r and "python" in r and "optional_tools" in r
