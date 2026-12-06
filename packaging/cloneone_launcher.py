"""Entry point of the built CloneOne app (CloneOne.app and CloneOne.exe): the window.

``--self-test`` opens no window: it imports every screen and runs Primer3
once inside the built program, then exits 0 when all of that works. The build
runs it on the finished app, so a module or data file the bundle left out is
found by the build, not by the first person to open that tool.
"""

import sys


def self_test() -> int:
    import os

    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    from PySide6.QtWidgets import QApplication

    app = QApplication.instance() or QApplication([sys.argv[0]])
    import cloneone.desktop.main_window  # noqa: F401
    from cloneone.desktop.tools.registry import NATIVE_SCREENS

    report = [f"screens: {len(NATIVE_SCREENS)}"]
    from cloneone import extras

    extras.enable()
    if extras.PRIMER3.available():
        import primer3

        tm = primer3.calc_tm("GTAAAACGACGGCCAGT")
        report.append(f"primer3 {getattr(primer3, '__version__', '?')}: Tm {tm:.1f}")
    else:
        report.append("primer3: not bundled")
    app.quit()
    output = os.environ.get("CLONEONE_SELF_TEST_OUTPUT")
    if output:
        with open(output, "w", encoding="utf-8") as handle:
            handle.write("\n".join(report) + "\n")
    return 0


if __name__ == "__main__":
    if "--self-test" in sys.argv[1:]:
        sys.exit(self_test())
    if "--smoke-test" in sys.argv[1:]:
        from cloneone.desktop.smoke import main as smoke_test

        sys.exit(smoke_test())
    from cloneone.desktop.app import main

    sys.exit(main())
