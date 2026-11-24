"""``python -m virus_allostery`` is the same as the ``virus-allostery`` command."""

import sys

from .cli import main

if __name__ == "__main__":
    sys.exit(main())
