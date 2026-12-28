"""Every scientific test runs with the network taken away.

CloneOne's position is that its scientific results are computed on the
person's own machine and that nothing is sent anywhere to produce them. The
register (``docs/audit/MASTER_AUDIT_REGISTER.md``) enumerates the whole of
CloneOne's outbound traffic as four paths, **none of them a scientific one**:
an organism name sent to NCBI Taxonomy on an explicit action, support comments
and route analytics which are both off unless deliberately configured, and AI
review, which makes no network call at all.

Listing representative calls and checking them individually --
``tests/network/test_science_runs_offline.py`` does that -- only covers the
calls somebody remembered to list. Putting the block here instead means the
guarantee extends to every scientific test in this directory, including the
ones not written yet. A new science test that quietly depends on a lookup
fails the moment it is added, which is the point: the claim is maintained by
the suite rather than by anybody's vigilance.

Named outbound sockets and name resolution only. Local operations are left
alone, ``socket.gethostname`` among them, because naming your own machine is
not a network round trip. Binding is not blocked either: ``urllib3`` binds an
ephemeral loopback socket at import time to ask whether the machine has IPv6,
which is a question to the kernel and not a port --
``tests/network/test_desktop_opens_no_port.py`` covers that distinction and
holds it to the specifics.

If a scientific test ever genuinely needs the network -- a ground-truth check
against a live database, say -- it should say so out loud by asking for the
``network_allowed`` fixture below, so that the exception is visible in the
test rather than hidden in a conftest.
"""

from __future__ import annotations

import pytest

from tests.network.guard import no_network


@pytest.fixture(autouse=True)
def _science_runs_offline(request):
    """Block the network for the duration of every test in ``tests/science/``."""
    if "network_allowed" in request.fixturenames:
        yield
        return
    with no_network():
        yield


@pytest.fixture
def network_allowed():
    """Opt a single scientific test out of the offline block, visibly.

    Nothing uses this today. It exists so that the way to make an exception is
    to declare one in the test's own signature, rather than to weaken the
    block for everything.
    """
    return True
