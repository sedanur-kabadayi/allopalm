#!/usr/bin/env python3
"""Scaffold a config for a new viral family from the preset table.

    python scripts/new_family.py --family Flaviviridae
    python scripts/new_family.py --list

The logic lives in ``virus_allostery.scaffold``; this is the command-line entry.
"""

from __future__ import annotations

import sys
from pathlib import Path

SRC = Path(__file__).resolve().parent.parent / "src"
if SRC.is_dir() and str(SRC) not in sys.path:
    sys.path.insert(0, str(SRC))

from virus_allostery.errors import PipelineError                   # noqa: E402
from virus_allostery.scaffold import (PARTNER_BLOCK, TEMPLATE, main,  # noqa: E402,F401
                                      render)

if __name__ == "__main__":
    try:
        sys.exit(main())
    except PipelineError as err:
        print(f"\nerror: {err}\n", file=sys.stderr)
        sys.exit(1)
