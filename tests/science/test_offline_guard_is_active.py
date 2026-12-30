"""The offline block in this directory's conftest is actually in force.

``tests/science/conftest.py`` blocks the network for every test here. A
conftest that stopped applying -- renamed, moved, or made conditional by a
later edit -- would take the guarantee with it and nothing else would notice,
because every other test in this directory passes either way. This file is the
one that would fail.
"""

from __future__ import annotations

import socket

import pytest

from tests.network.guard import NetworkReached


def test_name_resolution_is_blocked_in_this_directory():
    with pytest.raises(NetworkReached):
        socket.getaddrinfo("example.invalid", 80)


def test_outbound_connections_are_blocked_in_this_directory():
    with pytest.raises(NetworkReached):
        socket.socket(socket.AF_INET, socket.SOCK_STREAM).connect(("example.invalid", 80))


def test_naming_this_machine_is_still_allowed():
    # Local, not a lookup; the desktop library lock depends on it.
    assert isinstance(socket.gethostname(), str)


def test_a_test_can_opt_out_visibly(network_allowed):
    # Declaring the fixture is the only way out, and it shows in the signature.
    assert network_allowed is True
    assert socket.getaddrinfo("localhost", 80)
