"""Put ``src/`` on the path so the tests run from a source checkout."""

from __future__ import annotations

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
SRC = ROOT / "src"
DATA = Path(__file__).resolve().parent / "data"

if str(SRC) not in sys.path:
    sys.path.insert(0, str(SRC))
