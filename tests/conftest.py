import os


def pytest_configure():
    # UI tests exercise the workbench without contacting an identity provider.
    # Production remains login-required because this setting exists only in the
    # test process.
    os.environ.setdefault("CLONEONE_AUTH_MODE","development")
