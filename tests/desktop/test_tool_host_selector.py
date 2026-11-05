"""Choosing the expression host in a native tool screen."""

import pytest

from cloneone.desktop.tools.host_selector import CUSTOM, HostSelector
from cloneone.services.expression_hosts import host_choices


@pytest.fixture
def selector(qtbot):
    widget = HostSelector()
    qtbot.addWidget(widget)
    return widget


def test_it_offers_the_catalogue_for_the_chosen_system(selector):
    assert selector.system() == "prokaryotic"
    listed = [selector.host_box.itemText(i) for i in range(selector.host_box.count())]
    assert listed == host_choices("prokaryotic") + [CUSTOM]
    selector.eukaryotic.setChecked(True)
    listed = [selector.host_box.itemText(i) for i in range(selector.host_box.count())]
    assert listed == host_choices("eukaryotic") + [CUSTOM]


def test_a_catalogue_host_resolves_with_its_explanation(selector):
    selector.host_box.setCurrentIndex(0)
    recipient = selector.recipient()
    assert recipient["status"] == "resolved"
    assert recipient["name"] == selector.host_box.currentText()
    # The web page shows the explanation and its note as two captions.
    expected = recipient["explanation"]
    if recipient.get("note"):
        expected = f"{expected}\n{recipient['note']}"
    assert selector.explanation.text() == expected


def test_a_custom_host_stays_unresolved_until_it_is_validated(selector, qtbot):
    selector.host_box.setCurrentIndex(selector.host_box.count() - 1)
    assert selector.host_box.currentText() == CUSTOM
    assert selector.custom_box.isVisibleTo(selector)
    recipient = selector.recipient()
    assert recipient["status"] == "unresolved"
    assert "Validate this custom host" in selector.explanation.text()


def test_a_custom_host_that_is_a_known_alias_resolves_without_the_network(selector):
    selector.host_box.setCurrentIndex(selector.host_box.count() - 1)
    selector.custom_name.setText("BL21(DE3)")
    selector.validate_button.click()
    recipient = selector.recipient()
    assert recipient["status"] == "resolved"
    assert recipient["identity_method"] == "Curated host/alias catalogue"


def test_an_empty_custom_name_is_refused_in_plain_words(selector):
    selector.host_box.setCurrentIndex(selector.host_box.count() - 1)
    selector.validate_button.click()
    assert selector.explanation.text() == "Enter the custom strain or cell-line name."
    assert selector.recipient()["status"] == "unresolved"


def test_switching_system_clears_a_validated_custom_host(selector):
    selector.host_box.setCurrentIndex(selector.host_box.count() - 1)
    selector.custom_name.setText("BL21(DE3)")
    selector.validate_button.click()
    assert selector.recipient()["status"] == "resolved"
    selector.eukaryotic.setChecked(True)
    assert selector.host_box.currentIndex() == 0
    assert selector.recipient()["system"] == "eukaryotic"
