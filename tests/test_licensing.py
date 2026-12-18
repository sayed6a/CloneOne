"""The trial key: its signature, its terms, the records kept for it, and the clock."""

from __future__ import annotations

import os
from datetime import UTC, date, datetime, timedelta
from pathlib import Path

import pytest

from cloneone.licensing import ed25519
from cloneone.licensing.keys import (
    KeyRejected,
    TrialTerms,
    load_public_key,
    make_key,
    read_key,
)
from cloneone.licensing.records import (
    DefaultsStore,
    JsonFileStore,
    KeychainStore,
    Record,
    RecordBook,
    StoreUnavailable,
    slot_for,
)
from cloneone.licensing.trial import CLOCK_SLACK, State, Trial

# RFC 8032, section 7.1: (private key, public key, message, signature).
RFC_VECTORS = [
    (
        "9d61b19deffd5a60ba844af492ec2cc44449c5697b326919703bac031cae7f60",
        "d75a980182b10ab7d54bfed3c964073a0ee172f3daa62325af021a68f707511a",
        "",
        (
            "e5564300c360ac729086e2cc806e828a84877f1eb8e5d974d873e06522490155"
            "5fb8821590a33bacc61e39701cf9b46bd25bf5f0595bbe24655141438e7a100b"
        ),
    ),
    (
        "4ccd089b28ff96da9db6c346ec114e0f5b8a319f35aba624da8cf6ed4fb8a6fb",
        "3d4017c3e843895a92b70aa74d1b7ebc9c982ccf2ec4968cc0cd55f12af4660c",
        "72",
        (
            "92a009a9f0d4cab8720e820b5f642540a2b27b5416503f8fb3762223ebdb69da"
            "085ac1e43e15996e458f3613d0f11d8c387b2eaeb4302aeeb00d291612bb0c00"
        ),
    ),
    (
        "c5aa8df43f9f837bedb7442f31dcb7b166d38535076f094b85ce3a2e0b4458f7",
        "fc51cd8e6218a1a38da47ed00230f0580816ed13ba3303ac5deb911548908025",
        "af82",
        (
            "6291d657deec24024827e69c3abe01a30ce548a284743a445e3680d7db5ac3ac"
            "18ff9b538d16f290ae67f760984dc6594a7c15e9716ed28dc027beceea1ec40a"
        ),
    ),
]

SEED = bytes.fromhex(RFC_VECTORS[0][0])
PUBLIC = ed25519.public_key(SEED)
OTHER_SEED = bytes.fromhex(RFC_VECTORS[1][0])
ISSUED = date(2027, 1, 10)
START = datetime(2027, 1, 12, 9, 0, tzinfo=UTC)


def _terms(**changes) -> TrialTerms:
    values = {
        "key_id": "a1b2c3d4e5f60718",
        "issued": ISSUED,
        "activate_by": ISSUED + timedelta(days=30),
        "hard_end": ISSUED + timedelta(days=30 + 365),
        "days": 365,
        "name": "Dr. Jane Doe",
    }
    values.update(changes)
    return TrialTerms(**values)


KEY = make_key(SEED, _terms())


# -- the signature ------------------------------------------------------------


@pytest.mark.parametrize(("seed", "public", "message", "signature"), RFC_VECTORS)
def test_ed25519_matches_rfc_8032(seed, public, message, signature):
    seed, public, message, signature = map(bytes.fromhex, (seed, public, message, signature))
    assert ed25519.public_key(seed) == public
    assert ed25519.sign(seed, message) == signature
    assert ed25519.verify(public, message, signature)
    assert not ed25519.verify(public, message + b"!", signature)


def test_ed25519_rejects_a_non_canonical_or_malformed_signature():
    message = b"CloneOne"
    signature = ed25519.sign(SEED, message)
    s = int.from_bytes(signature[32:], "little")
    stretched = signature[:32] + (s + ed25519._L).to_bytes(32, "little")
    assert ed25519.verify(PUBLIC, message, signature)
    assert not ed25519.verify(PUBLIC, message, stretched)
    assert not ed25519.verify(PUBLIC, message, signature[:63])
    assert not ed25519.verify(PUBLIC[:31], message, signature)


# -- the key ------------------------------------------------------------------


def test_a_key_reads_back_its_terms():
    key_text, terms = read_key(KEY, PUBLIC)
    assert key_text == KEY
    assert terms == _terms()


def test_a_key_wrapped_by_an_email_still_reads():
    wrapped = (
        "Here is your key:\n\n"
        + "\n".join(KEY[i : i + 60] for i in range(0, len(KEY), 60))
        + "\n\nThanks"
    )
    assert read_key("  " + wrapped.replace("\n", " \n"), PUBLIC)[0] == KEY


def test_an_edited_key_is_refused():
    payload, signature = KEY[len("CLONEONE-TRIAL-") :].split(".")
    edited = (
        "CLONEONE-TRIAL-"
        + payload[:-2]
        + ("A" if payload[-2] != "A" else "B")
        + payload[-1]
        + "."
        + signature
    )
    with pytest.raises(KeyRejected, match="not valid"):
        read_key(edited, PUBLIC)


def test_a_key_someone_else_signed_is_refused():
    with pytest.raises(KeyRejected, match="not valid"):
        read_key(make_key(OTHER_SEED, _terms()), PUBLIC)


def test_text_without_a_key_is_refused():
    with pytest.raises(KeyRejected, match="No CloneOne trial key"):
        read_key("hello", PUBLIC)


def test_a_key_of_another_format_version_is_refused():
    class Future(TrialTerms):
        def to_payload(self):
            return super().to_payload().replace(b'"v":1', b'"v":9')

    with pytest.raises(KeyRejected, match="different version"):
        read_key(make_key(SEED, Future(**_terms().__dict__)), PUBLIC)


def test_the_public_key_file(tmp_path):
    path = tmp_path / "trial_public_key.json"
    assert load_public_key(path) is None
    path.write_text('{"ed25519": "zz"}', encoding="utf-8")
    assert load_public_key(path) is None
    path.write_text(f'{{"ed25519": "{PUBLIC.hex()}"}}', encoding="utf-8")
    assert load_public_key(path) == PUBLIC


# -- the places records are kept ------------------------------------------------


class MemoryStore:
    def __init__(self):
        self.data: dict[str, str] = {}
        self.broken = False

    def read(self, slot):
        if self.broken:
            raise StoreUnavailable("broken")
        text = self.data.get(slot)
        return Record.from_text(text) if text else None

    def write(self, slot, record):
        if self.broken:
            raise StoreUnavailable("broken")
        self.data[slot] = record.to_text()


def test_the_earliest_first_opening_and_the_latest_time_win():
    a, b = MemoryStore(), MemoryStore()
    early, late = START, START + timedelta(days=40)
    a.write("s", Record(early, early))
    b.write("s", Record(late, late + timedelta(days=1)))
    book = RecordBook([a, b])
    assert book.read("s") == Record(early, late + timedelta(days=1))


def test_writing_restores_a_place_that_was_emptied_and_skips_a_broken_one():
    a, b, c = MemoryStore(), MemoryStore(), MemoryStore()
    a.write("s", Record(START, START))
    c.broken = True
    RecordBook([a, b, c]).write("s", Record(None, START + timedelta(hours=1)))
    assert b.read("s") == Record(START, START + timedelta(hours=1))


def test_a_json_file_store_replaces_a_damaged_file(tmp_path):
    store = JsonFileStore(tmp_path / "sub" / "trial.json")
    assert store.read("s") is None
    store.write("s", Record(START, START))
    assert store.read("s") == Record(START, START)
    store.path.write_text("{not json", encoding="utf-8")
    with pytest.raises(StoreUnavailable):
        store.read("s")
    store.write("s", Record(START, START))
    assert store.read("s") == Record(START, START)


def test_an_edited_record_counts_as_missing():
    assert Record.from_text("garbage") is None
    assert Record.from_text('{"first_open": "2027-01-01T00:00:00"}') is None  # no zone


def test_the_keychain_store_uses_the_security_tool():
    calls = []
    answers = {"find-generic-password": (44, "")}

    def run(args):
        calls.append(args)
        return answers.get(args[1], (0, ""))

    store = KeychainStore("svc", run=run)
    assert store.read("slot") is None
    store.write("slot", Record(START, START))
    assert calls[1][:2] == ["security", "add-generic-password"]
    assert calls[1][calls[1].index("-a") + 1] == "slot"
    answers["find-generic-password"] = (0, Record(START, START).to_text() + "\n")
    assert store.read("slot") == Record(START, START)
    answers["find-generic-password"] = (51, "")
    with pytest.raises(StoreUnavailable):
        store.read("slot")


def test_the_defaults_store_uses_the_defaults_tool():
    calls = []

    def run(args):
        calls.append(args)
        return (1, "") if args[1] == "read" else (0, "")

    store = DefaultsStore("dom", run=run)
    assert store.read("slot") is None
    store.write("slot", Record(START, START))
    assert calls[1] == [
        "defaults",
        "write",
        "dom",
        "slot",
        "-string",
        Record(START, START).to_text(),
    ]


# -- the trial ------------------------------------------------------------------


class Clock:
    def __init__(self, moment: datetime):
        self.moment = moment
        self.mono = 1000.0

    def __call__(self) -> datetime:
        return self.moment

    def monotonic(self) -> float:
        return self.mono

    def advance(self, **delta) -> None:
        step = timedelta(**delta)
        self.moment += step
        self.mono += step.total_seconds()


@pytest.fixture
def mac(tmp_path):
    """One Mac: a clock, four places for records, and a key file."""

    class Mac:
        def __init__(self):
            self.clock = Clock(START)
            self.stores = [MemoryStore() for _ in range(4)]
            self.key_path = tmp_path / "Trial Key.cloneonekey"
            self.breadcrumb = tmp_path / "library.sqlite"

        def trial(self, **changes) -> Trial:
            values = {
                "public_key": PUBLIC,
                "key_path": self.key_path,
                "book": RecordBook(self.stores),
                "breadcrumbs": [self.breadcrumb],
                "now": self.clock,
                "monotonic": self.clock.monotonic,
            }
            values.update(changes)
            return Trial(**values)

        def wipe(self) -> None:
            for store in self.stores:
                store.data.clear()
            self.key_path.unlink(missing_ok=True)

    return Mac()


def test_without_a_key_the_tools_wait(mac):
    status = mac.trial().status()
    assert status.state is State.NO_KEY
    assert not status.tools_allowed
    assert status.short_text() == "Enter trial key"


def test_a_key_starts_a_year_from_its_first_opening(mac):
    status = mac.trial().activate(KEY)
    assert status.state is State.ACTIVE and status.tools_allowed
    assert status.ends == START + timedelta(days=365)
    assert status.short_text() == "Trial · Dr. Jane Doe · 365 days left"
    assert status.level == "quiet"
    assert mac.key_path.read_text(encoding="utf-8").strip() == KEY
    assert all(store.read(slot_for("a1b2c3d4e5f60718")).first_open == START for store in mac.stores)


def test_the_countdown_grows_louder_and_then_the_trial_ends(mac):
    mac.trial().activate(KEY)
    mac.clock.advance(days=340)
    assert (mac.trial().status().days_left, mac.trial().status().level) == (25, "warn")
    mac.clock.advance(days=20)
    assert mac.trial().status().level == "urgent"
    mac.clock.advance(days=4, hours=12)
    assert mac.trial().status().short_text().endswith("12 hours left")
    mac.clock.advance(hours=12)
    status = mac.trial().status()
    assert status.state is State.EXPIRED and not status.tools_allowed
    assert "untouched" in status.message
    assert status.short_text() == "Trial ended"


def test_reinstalling_does_not_start_the_year_again(mac):
    mac.trial().activate(KEY)
    mac.clock.advance(days=200)
    mac.key_path.unlink()  # the app and its settings folder removed and installed again
    mac.stores[0].data.clear()
    status = mac.trial().activate(KEY)
    assert status.ends == START + timedelta(days=365)
    assert mac.stores[0].read(slot_for("a1b2c3d4e5f60718")).first_open == START


def test_an_edited_record_does_not_move_the_start_later(mac):
    mac.trial().activate(KEY)
    slot = slot_for("a1b2c3d4e5f60718")
    later = START + timedelta(days=100)
    for store in mac.stores[:3]:
        store.data[slot] = Record(later, later).to_text()
    mac.clock.advance(days=101)
    assert mac.trial().status().ends == START + timedelta(days=365)


def test_once_every_record_is_gone_the_key_cannot_start_again_after_its_window(mac):
    mac.trial().activate(KEY)
    mac.clock.advance(days=60)
    mac.wipe()
    with pytest.raises(KeyRejected, match="had to be used for the first time by"):
        mac.trial().activate(KEY)


def test_a_key_never_opened_in_its_window_is_refused(mac):
    mac.clock.moment = datetime(2027, 2, 10, 0, 0, tzinfo=UTC)  # the day after activate-by
    with pytest.raises(KeyRejected, match="Ask for a new key"):
        mac.trial().activate(KEY)


def test_records_lost_with_the_key_kept_restart_only_inside_the_window(mac):
    mac.trial().activate(KEY)
    for store in mac.stores:
        store.data.clear()
    mac.clock.advance(days=5)
    assert mac.trial().status().ends == START + timedelta(days=5 + 365)
    for store in mac.stores:
        store.data.clear()
    mac.clock.advance(days=60)
    assert mac.trial().status().state is State.TOO_LATE


def test_the_hard_end_caps_the_year(mac):
    key = make_key(SEED, _terms(key_id="cap", hard_end=ISSUED + timedelta(days=100)))
    status = mac.trial().activate(key)
    assert status.ends == datetime(2027, 4, 21, tzinfo=UTC)


def test_a_used_up_key_is_refused_when_entered_again(mac):
    mac.trial().activate(KEY)
    mac.clock.advance(days=366)
    with pytest.raises(KeyRejected, match="already been used"):
        mac.trial().activate(KEY)


def test_turning_the_clock_back_is_noticed(mac):
    trial = mac.trial()
    trial.activate(KEY)
    mac.clock.advance(days=100)
    trial.touch()
    mac.clock.moment -= timedelta(days=50)
    status = mac.trial().status()
    assert status.state is State.CLOCK_WRONG and not status.tools_allowed
    with pytest.raises(KeyRejected, match="clock"):
        mac.trial().activate(KEY)


def test_a_small_correction_of_the_clock_is_not_a_problem(mac):
    trial = mac.trial()
    trial.activate(KEY)
    trial.touch()
    mac.clock.moment -= CLOCK_SLACK / 2
    assert mac.trial().status().state is State.ACTIVE


def test_time_the_app_is_open_counts_even_if_the_clock_is_held_back(mac):
    trial = mac.trial()
    trial.activate(KEY)
    mac.clock.mono += timedelta(days=5).total_seconds()  # five days pass; the clock stands still
    trial.touch()
    assert mac.trial().status().state is State.CLOCK_WRONG


def test_a_library_written_in_the_future_means_the_clock_went_back(mac):
    mac.trial().activate(KEY)
    mac.breadcrumb.write_text("index", encoding="utf-8")
    future = (START + timedelta(days=3)).timestamp()
    os.utime(mac.breadcrumb, (future, future))
    assert mac.trial().status().state is State.CLOCK_WRONG


def test_a_clock_before_the_key_was_made_is_wrong(mac):
    mac.clock.moment = datetime(2026, 6, 1, tzinfo=UTC)
    with pytest.raises(KeyRejected, match="clock"):
        mac.trial().activate(KEY)


def test_a_key_file_that_was_edited_is_reported(mac):
    mac.trial().activate(KEY)
    mac.key_path.write_text(KEY[:-4] + "AAAA", encoding="utf-8")
    status = mac.trial().status()
    assert status.state is State.INVALID and "not valid" in status.message


def test_no_public_key_turns_the_trial_off_unless_the_app_was_built(mac):
    assert mac.trial(public_key=None).status().state is State.OFF
    assert mac.trial(public_key=None).status().tools_allowed
    damaged = mac.trial(public_key=None, damaged=True).status()
    assert damaged.state is State.DAMAGED and not damaged.tools_allowed


def test_the_countdown_moves_on_without_asking_the_records(mac):
    status = mac.trial().activate(KEY)
    later = status.as_of(START + timedelta(days=100))
    assert later.days_left == 265
    assert status.as_of(START + timedelta(days=365)) is None


def test_records_hold_no_key_and_no_name(mac):
    mac.trial().activate(KEY)
    text = repr([store.data for store in mac.stores])
    assert "Jane" not in text and "a1b2c3d4e5f60718" not in text and "CLONEONE" not in text


def test_the_owner_key_tool_round_trip(tmp_path):
    import importlib.util

    root = Path(__file__).resolve().parents[1]
    spec = importlib.util.spec_from_file_location("trial_keys", root / "tools" / "trial_keys.py")
    tool = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(tool)

    public_file = tmp_path / "public.json"
    with pytest.raises(tool.ToolError, match="inside the project"):
        tool.init(root / "secret.key", public_file=public_file)
    private = tmp_path / "signing" / "trial-private.key"
    public = tool.init(private, public_file=public_file, root=root)
    if os.name != "nt":  # Windows keeps no Unix permission bits
        assert oct(private.stat().st_mode & 0o777) == "0o600"
    assert load_public_key(public_file) == public
    with pytest.raises(tool.ToolError, match="already has a public key"):
        tool.init(tmp_path / "second.key", public_file=public_file, root=root)

    key_text, terms = tool.make(
        private, name="Dr. Jane Doe", issued=date(2027, 1, 10), public_file=public_file
    )
    assert read_key(key_text, public)[1] == terms
    assert (terms.activate_by, terms.hard_end) == (date(2027, 2, 9), date(2028, 2, 9))
    tool.make(private, public_file=public_file)
    ledger = tool.ledger_path(private).read_text(encoding="utf-8").splitlines()
    assert len(ledger) == 3 and "Dr. Jane Doe" in ledger[1]

    other = tmp_path / "other.key"
    other.write_text(OTHER_SEED.hex(), encoding="utf-8")
    with pytest.raises(tool.ToolError, match="does not belong"):
        tool.make(other, public_file=public_file)


# -- short codes ----------------------------------------------------------------


def test_a_code_reads_the_same_however_it_is_typed():
    from cloneone.licensing.keys import normalize_code

    assert normalize_code("TEST-1234-ABCD-5678") == "TEST1234ABCD5678"
    assert normalize_code(" test 1234 abcd 5678\n") == "TEST1234ABCD5678"
    assert normalize_code("SHORT-1") is None
    assert normalize_code("TÉST-1234-ABCD-5678") is None
    assert normalize_code(KEY) is None


def _codes(code: str, key: str) -> dict[str, str]:
    from cloneone.licensing.keys import code_hash, normalize_code

    return {code_hash(normalize_code(code)): key}


def test_a_short_code_starts_the_trial_it_stands_for(mac):
    trial = mac.trial(codes=_codes("TEST-1234-ABCD-5678", KEY))
    status = trial.activate("test 1234 abcd 5678")
    assert status.state is State.ACTIVE and status.ends == START + timedelta(days=365)
    assert mac.key_path.read_text(encoding="utf-8").strip() == KEY  # the signed key is kept, not the code
    # A later app without the code still knows the trial.
    assert mac.trial().status().state is State.ACTIVE


def test_an_unknown_code_is_refused(mac):
    trial = mac.trial(codes=_codes("TEST-1234-ABCD-5678", KEY))
    with pytest.raises(KeyRejected, match="not recognised"):
        trial.activate("TEST-1234-ABCD-5679")


def test_a_code_standing_for_a_key_signed_by_someone_else_is_refused(mac):
    trial = mac.trial(codes=_codes("TEST-1234-ABCD-5678", make_key(OTHER_SEED, _terms())))
    with pytest.raises(KeyRejected, match="not valid"):
        trial.activate("TEST-1234-ABCD-5678")


def test_the_owner_files_a_code_without_writing_it_down(tmp_path):
    import importlib.util

    from cloneone.licensing.keys import load_codes

    root = Path(__file__).resolve().parents[1]
    spec = importlib.util.spec_from_file_location("trial_keys", root / "tools" / "trial_keys.py")
    tool = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(tool)
    public_file, codes_file = tmp_path / "public.json", tmp_path / "codes.json"
    private = tmp_path / "signing" / "trial-private.key"
    public = tool.init(private, public_file=public_file, root=root)

    with pytest.raises(tool.ToolError, match="12 to 32"):
        tool.add_code(private, "AB-12", public_file=public_file, codes_file=codes_file)
    terms = tool.add_code(
        private,
        "TEST-1234-ABCD-5678",
        issued=date(2027, 1, 10),
        public_file=public_file,
        codes_file=codes_file,
    )
    text = codes_file.read_text(encoding="utf-8")
    assert "TEST" not in text and "1234ABCD" not in text
    codes = load_codes(codes_file)
    assert len(codes) == 1
    trial = Trial(
        public_key=public,
        key_path=tmp_path / "key",
        book=RecordBook([MemoryStore()]),
        codes=codes,
        now=lambda: START,
    )
    assert trial.activate("TEST-1234-ABCD-5678").terms == terms
    assert "code ending 5678" in tool.ledger_path(private).read_text(encoding="utf-8")
    # Filing the same code again replaces its key rather than adding a second.
    tool.add_code(private, "test1234abcd5678", public_file=public_file, codes_file=codes_file)
    assert len(load_codes(codes_file)) == 1
