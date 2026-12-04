"""The CloneOne trial: a signed key, checked on this Mac without the internet.

A key is made on the owner's own Mac with ``tools/trial_keys.py`` and signed
with a private key that never leaves it. The app carries only the public half
(``cloneone/data/trial_public_key.json``), so it can tell a real key from an
edited one but cannot make one.

The year starts the first time a key is opened, and never runs past the key's
hard end, however often the app is reinstalled.
"""
