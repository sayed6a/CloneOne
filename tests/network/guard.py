"""Tools for holding CloneOne's offline claims to a test.

Two different questions are asked of the same machinery, and they want
opposite behaviour from it:

*Did anything reach out?* -- answered by :func:`recorded_socket_operations`,
which watches and interferes with nothing. A guard that raises can be caught
by the code under test and swallowed, and then the test passes while the
program quietly carried on; a recording says what was attempted whether or not
anybody handled the failure.

*Does this still work with the network gone?* -- answered by
:func:`no_network`, which makes every outbound operation raise. Here raising
is the point: the science must not merely survive the absence of a network, it
must never have been asking.

Both patch ``socket.socket`` at the class level rather than patching
``requests`` or ``urllib`` by name. Those libraries end up at a Python socket
object whatever route they take, so the class is the one place a check cannot
be walked around by importing something differently -- the same reasoning that
made ``tests/performance/workloads.py`` count calls on ``Bio.Seq.Seq`` instead
of on a module attribute.
"""

from __future__ import annotations

import socket
from collections.abc import Iterator
from contextlib import contextmanager
from dataclasses import dataclass, field

#: Socket methods that mean "talk to something that is not this process".
_OUTBOUND = ("connect", "connect_ex")
#: Socket methods that mean "be reachable from somewhere else".
_SERVER = ("bind", "listen", "accept")
#: Name resolution is a network round trip even when no socket follows it.
_RESOLVERS = ("getaddrinfo", "gethostbyname", "gethostbyname_ex", "create_connection")


class NetworkReached(AssertionError):
    """Raised when guarded code attempts to use the network.

    An ``AssertionError`` on purpose: reaching the network inside
    :func:`no_network` is a failed claim about the program, not a fault in the
    environment the test is running on.
    """


@dataclass
class SocketOperations:
    """What a stretch of code did with sockets."""

    calls: list[tuple[str, str, tuple]] = field(default_factory=list)

    def names(self) -> list[str]:
        return [name for name, _family, _args in self.calls]

    def of(self, name: str) -> list[tuple[str, str, tuple]]:
        return [call for call in self.calls if call[0] == name]

    @property
    def listened(self) -> bool:
        """Did anything make itself reachable -- a server, in other words."""
        return any(name in {"listen", "accept"} for name in self.names())

    @property
    def reached_out(self) -> bool:
        return any(name in set(_OUTBOUND) for name in self.names())


@contextmanager
def recorded_socket_operations() -> Iterator[SocketOperations]:
    """Record socket use without preventing any of it."""
    record = SocketOperations()
    originals = {name: getattr(socket.socket, name) for name in (*_OUTBOUND, *_SERVER)}

    def watcher(name, original):
        def watch(self, *args, **kwargs):
            record.calls.append((name, str(getattr(self, "family", "?")), args[:1]))
            return original(self, *args, **kwargs)

        return watch

    for name, original in originals.items():
        setattr(socket.socket, name, watcher(name, original))
    try:
        yield record
    finally:
        for name, original in originals.items():
            setattr(socket.socket, name, original)


@contextmanager
def no_network() -> Iterator[None]:
    """Every outbound socket operation and name lookup raises.

    Local operations are deliberately left alone. ``socket.gethostname`` in
    particular has to keep working: the library lock writes the machine's name
    into its lock file, and that is a local question, not a lookup.
    """
    originals = {name: getattr(socket.socket, name) for name in _OUTBOUND}
    module_originals = {name: getattr(socket, name) for name in _RESOLVERS}

    def refuse(what):
        def blocked(*args, **kwargs):
            raise NetworkReached(
                f"{what} was called inside no_network(). "
                "Something in the path under test wants the network."
            )

        return blocked

    for name in _OUTBOUND:
        setattr(socket.socket, name, refuse(f"socket.{name}"))
    for name in _RESOLVERS:
        setattr(socket, name, refuse(f"socket.{name}"))
    try:
        yield
    finally:
        for name, original in originals.items():
            setattr(socket.socket, name, original)
        for name, original in module_originals.items():
            setattr(socket, name, original)
