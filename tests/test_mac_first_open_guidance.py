"""What Home tells a Mac user about the first time CloneOne is blocked.

CloneOne is not notarised yet, so macOS stops the first open and the person has
to allow it by hand. Two details decide whether they get through:

* Control-click ▸ Open has not bypassed Gatekeeper since macOS Sequoia. The only
  route left is System Settings ▸ Privacy & Security ▸ Open Anyway.
* That button is there for only about an hour after the app was stopped, and it
  appears only once the app has been tried. Someone who reads the steps first,
  or comes back the next day, finds no button and concludes the download is
  broken.

Apple: https://support.apple.com/en-us/102445
"""

from __future__ import annotations

import pytest


class _Recorder:
    """Stands in for Streamlit and keeps whatever text is written."""

    def __init__(self) -> None:
        self.text: list[str] = []

    def markdown(self, body: str = "", **_: object) -> None:
        self.text.append(str(body))

    def caption(self, body: str = "", **_: object) -> None:
        self.text.append(str(body))

    def info(self, body: str = "", **_: object) -> None:
        self.text.append(str(body))

    def link_button(self, label: str = "", url: str = "", **_: object) -> None:
        self.text.append(f"{label} {url}")

    def button(self, label: str = "", **_: object) -> bool:
        self.text.append(str(label))
        return False

    def __getattr__(self, name: str):
        return lambda *args, **kwargs: None


@pytest.fixture
def mac_instructions(monkeypatch) -> str:
    from cloneone.distribution import configured_downloads
    from cloneone.ui import showcase

    recorder = _Recorder()
    monkeypatch.setattr(showcase, "st", recorder)
    # The real row, so the steps are read from the real screen.
    showcase._render_mac_download(configured_downloads()["mac"])
    return "\n".join(recorder.text)


def test_the_only_working_route_is_the_one_given(mac_instructions):
    assert "System Settings" in mac_instructions
    assert "Privacy & Security" in mac_instructions
    assert "Open Anyway" in mac_instructions


def test_control_click_is_not_offered(mac_instructions):
    """It stopped working in macOS Sequoia; offering it strands the reader."""

    lowered = mac_instructions.lower()
    assert "right-click" not in lowered
    assert "control-click" not in lowered
    assert "ctrl-click" not in lowered


def test_the_hour_the_button_lasts_is_stated(mac_instructions):
    assert "hour" in mac_instructions, (
        "the Open Anyway button lasts about an hour; a reader who does not know "
        "that will think the download is broken"
    )


def test_the_reader_is_told_what_to_do_when_the_button_is_gone(mac_instructions):
    """The button only appears after the app has been tried, so say so."""

    assert "again" in mac_instructions.lower()
