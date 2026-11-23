"""Conserved, druggable, allosterically-coupled pockets on viral RdRps.

The pipeline is a sequence of numbered steps (see :mod:`virus_allostery.steps`).
Every step module exposes::

    run(config, paths) -> dict

returning a manifest fragment describing what it read and wrote, and is also
runnable on its own::

    python -m virus_allostery.s010_consensus --config config/coronaviridae.yaml
"""

from __future__ import annotations

__version__ = "0.2.0"

from .config import Config, load_config, validate  # noqa: F401
from .errors import ConfigError, PipelineError, PipelineStop, ValidationError  # noqa: F401
from .paths import RunPaths  # noqa: F401
from .steps import STEPS, StepSpec, step_by_number  # noqa: F401

__all__ = [
    "Config",
    "ConfigError",
    "PipelineError",
    "PipelineStop",
    "RunPaths",
    "STEPS",
    "StepSpec",
    "ValidationError",
    "__version__",
    "load_config",
    "step_by_number",
    "validate",
]
