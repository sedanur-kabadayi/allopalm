#!/usr/bin/env python3
"""Driver for the viral RdRp allosteric-pocket pipeline.

    python run_pipeline.py --config config/coronaviridae.yaml
    python run_pipeline.py --config config/coronaviridae.yaml --resume
    python run_pipeline.py --config config/coronaviridae.yaml --from 10 --to 13
    python run_pipeline.py --config config/coronaviridae.yaml --dry-run
    python run_pipeline.py --config config/coronaviridae.yaml --force 11

Works from a source checkout without installing: ``src/`` is put on the path.
"""

from __future__ import annotations

import sys
from pathlib import Path

SRC = Path(__file__).resolve().parent / "src"
if SRC.is_dir() and str(SRC) not in sys.path:
    sys.path.insert(0, str(SRC))

from virus_allostery.cli import main  # noqa: E402

if __name__ == "__main__":
    sys.exit(main())
