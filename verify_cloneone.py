#!/usr/bin/env python3
from __future__ import annotations

import json
from pathlib import Path

from cloneone.preflight import environment_report, format_environment_report, write_report


def main() -> None:
    report = environment_report()
    text = format_environment_report(report)
    print(text)
    write_report('CloneOne_environment_report.txt')
    Path('CloneOne_environment_report.json').write_text(json.dumps(report, indent=2), encoding='utf-8')


if __name__ == '__main__':
    main()
