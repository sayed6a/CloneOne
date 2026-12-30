"""Session-local dependency identities; no global cache of user sequences."""
import hashlib
import json
from dataclasses import asdict, is_dataclass
from enum import Enum


def _plain(value):
    if isinstance(value, bytes):
        return {'bytes_sha256':hashlib.sha256(value).hexdigest(),'length':len(value)}
    if hasattr(value, 'to_dict'):
        return value.to_dict()
    if is_dataclass(value):
        return asdict(value)
    if isinstance(value, Enum):
        return value.value
    raise TypeError(f'Unsupported fingerprint value: {type(value).__name__}')


def fingerprint(*values) -> str:
    return hashlib.sha256(json.dumps(values, default=_plain, sort_keys=True,
                                    separators=(',', ':'), ensure_ascii=True).encode()).hexdigest()


def sequence_sha256(sequence: str) -> str:
    return hashlib.sha256(sequence.upper().encode('ascii')).hexdigest()


def invalidate_changed(state, key: str, identity: str, *, exact=(), prefixes=()) -> bool:
    changed = state.get(key) != identity
    if changed:
        for name in list(state):
            if name != key and (name in exact or any(name.startswith(p) for p in prefixes)):
                del state[name]
        state[key] = identity
    return changed
