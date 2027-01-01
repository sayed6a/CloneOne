import pytest

from scripts import verify_live_deployment as monitor

URL = "https://example.invalid"
ENV = dict(CLONEONE_PUBLIC_APP_URL=URL, CLONEONE_EXPECTED_VERSION="2.0",
           CLONEONE_DEPLOYMENT_SHA="a" * 40)


@pytest.fixture
def routes(monkeypatch):
    responses = {URL + "/": "<html/>", URL + "/_stcore/health": "ok",
                 URL + "/release.json": '{"version":"2.0","sha":"' + "a"*40 + '"}'}
    monkeypatch.setattr(monitor, "fetch", responses.__getitem__)
    return responses


@pytest.mark.parametrize("body", ["ok", '{"ok":true}'])
def test_live_release(routes, body):
    routes[URL + "/_stcore/health"] = body
    monitor.verify(ENV)


@pytest.mark.parametrize("body", ["", "error", '{"ok":false}', '{"ok":"true"}', "<html/>"])
def test_unhealthy(routes, body):
    routes[URL + "/_stcore/health"] = body
    with pytest.raises(RuntimeError, match="healthy"):
        monitor.verify(ENV)


@pytest.mark.parametrize("version,sha", [("1.0", "a"*40), ("2.0", "b"*40), ("2.0", "")])
def test_identity_mismatch(routes, version, sha):
    routes[URL + "/_stcore/health"] = monitor.json.dumps(dict(ok=True, version=version, sha=sha))
    with pytest.raises(RuntimeError, match="metadata"):
        monitor.verify(ENV)


def test_no_metadata(routes):
    routes[URL + "/release.json"] = "<html/>"
    with pytest.raises(RuntimeError, match="metadata"):
        monitor.verify(ENV)
    env = dict(CLONEONE_PUBLIC_APP_URL=URL)
    monitor.verify(env, availability_only=True)
    with pytest.raises(RuntimeError, match="expected version"):
        monitor.verify(env)
    with pytest.raises(RuntimeError, match="expected version"):
        monitor.verify(dict(ENV, CLONEONE_EXPECTED_VERSION=""))


@pytest.mark.parametrize("base,root", [
    ("https://cloneone.streamlit.app", "https://cloneone.streamlit.app/~/+"),
    ("https://app.example.invalid", "https://app.example.invalid"),
    ("https://streamlit.app.example.invalid", "https://streamlit.app.example.invalid"),
])
def test_app_root(base, root):
    assert monitor.app_root(base) == root


def test_community_cloud_wrapper_is_not_mistaken_for_the_app(monkeypatch):
    base = "https://cloneone.streamlit.app"
    responses = {base + "/": "<html/>", base + "/_stcore/health": "ok",
                 base + "/~/+/": "<html/>", base + "/~/+/_stcore/health": "error"}
    monkeypatch.setattr(monitor, "fetch", responses.__getitem__)
    env = dict(CLONEONE_PUBLIC_APP_URL=base)
    with pytest.raises(RuntimeError, match="healthy"):
        monitor.verify(env, availability_only=True)
    responses[base + "/~/+/_stcore/health"] = "ok"
    monitor.verify(env, availability_only=True)


CLOUD = "https://cloneone.streamlit.app"
HEALTH = CLOUD + "/~/+/_stcore/health"
STATUS = CLOUD + "/api/v2/app/status"


def _answers(monkeypatch, responses):
    """Serve each URL its text, or raise the exception given in its place."""
    def fetch(url):
        answer = responses[url]
        if isinstance(answer, Exception):
            raise answer
        return answer
    monkeypatch.setattr(monitor, "fetch", fetch)


def test_a_sleeping_app_is_a_warning_not_an_outage(monkeypatch, capsys):
    _answers(monkeypatch, {HEALTH: monitor.HTTPStatusError(400), STATUS: '{"status":12}'})
    monitor.verify({"CLONEONE_PUBLIC_APP_URL": CLOUD}, availability_only=True)
    out = capsys.readouterr().out
    assert out.startswith("::warning::The app is asleep")
    assert "passed" not in out


def test_a_sleeping_app_cannot_pass_release_verification(monkeypatch):
    _answers(monkeypatch, {HEALTH: monitor.HTTPStatusError(400), STATUS: '{"status":12}'})
    with pytest.raises(RuntimeError, match="asleep"):
        monitor.verify({**ENV, "CLONEONE_PUBLIC_APP_URL": CLOUD})


@pytest.mark.parametrize("status", [
    '{"status":5}', '{"status":13}', '{"status":"12"}', "{}", "<html/>", "",
    monitor.HTTPStatusError(404), RuntimeError("Deployment request failed"),
])
def test_a_400_without_a_clear_sleeping_status_still_fails(monkeypatch, status):
    _answers(monkeypatch, {HEALTH: monitor.HTTPStatusError(400), STATUS: status})
    with pytest.raises(RuntimeError, match="Unexpected HTTP status 400"):
        monitor.verify({"CLONEONE_PUBLIC_APP_URL": CLOUD}, availability_only=True)


@pytest.mark.parametrize("code", [303, 404, 500, 503])
def test_other_errors_fail_whatever_the_status_says(monkeypatch, code):
    _answers(monkeypatch, {HEALTH: monitor.HTTPStatusError(code), STATUS: '{"status":12}'})
    with pytest.raises(RuntimeError, match=f"Unexpected HTTP status {code}"):
        monitor.verify({"CLONEONE_PUBLIC_APP_URL": CLOUD}, availability_only=True)


def test_sleep_is_only_considered_on_community_cloud(monkeypatch):
    _answers(monkeypatch, {URL + "/_stcore/health": monitor.HTTPStatusError(400),
                           URL + "/api/v2/app/status": '{"status":12}'})
    with pytest.raises(RuntimeError, match="Unexpected HTTP status 400"):
        monitor.verify({"CLONEONE_PUBLIC_APP_URL": URL}, availability_only=True)
