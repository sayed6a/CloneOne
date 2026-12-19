import locale
import os


# Some Windows Python environments default to cp1252, which breaks reading
# UTF-8 source files that include scientific notation, arrows, and symbols.
# Force UTF-8 at process startup so all repo code and tests read source text
# consistently across platforms.
if locale.getpreferredencoding(False).lower() not in {"utf-8", "utf_8"}:
    os.environ.setdefault("PYTHONUTF8", "1")
    try:
        locale.getpreferredencoding = lambda do_setlocale=True: "UTF-8"
    except AttributeError:  # nosec B110 - optional locale workaround
        pass
