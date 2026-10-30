"""Entry point of CloneOne.app: the window, or the tool engine with --engine."""

import sys

from cloneone.desktop.app import main

if __name__ == "__main__":
    sys.exit(main())
