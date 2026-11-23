"""The contract every step module implements.

A step module defines two functions::

    plan(config, paths) -> StepPlan     # what it will read/write, cheaply
    run(config, paths)  -> StepResult   # do the work

``plan`` exists so that ``--resume`` and ``--dry-run`` can decide whether a
step needs to run *without* running it.  It must not do real work.
"""

from __future__ import annotations

import argparse
import logging
import sys
from dataclasses import dataclass, field
from pathlib import Path
from typing import Callable, Dict, List, Optional, Sequence

from .config import load_config
from .errors import PipelineError, PipelineStop
from .paths import RunPaths
from .steps import StepSpec
from .util import configure_logging, get_logger, stable_hash, tool_versions


@dataclass
class StepPlan:
    """Declared inputs, outputs and parameters, used for cache decisions."""

    inputs: List[Path] = field(default_factory=list)
    outputs: List[Path] = field(default_factory=list)
    parameters: Dict = field(default_factory=dict)
    tools: List[str] = field(default_factory=list)

    def params_hash(self) -> str:
        return stable_hash(self.parameters)


@dataclass
class StepResult:
    """What a step actually did."""

    inputs: List[Path] = field(default_factory=list)
    outputs: List[Path] = field(default_factory=list)
    parameters: Dict = field(default_factory=dict)
    counts: Dict = field(default_factory=dict)
    tool_versions: Dict = field(default_factory=dict)
    message: Optional[str] = None

    def to_dict(self) -> Dict:
        return {
            "inputs": [str(p) for p in self.inputs],
            "outputs": [str(p) for p in self.outputs],
            "parameters": self.parameters,
            "counts": self.counts,
            "tool_versions": self.tool_versions,
            "message": self.message,
        }


def as_result(value) -> StepResult:
    """Accept either a StepResult or a plain dict from ``run``."""
    if isinstance(value, StepResult):
        return value
    if isinstance(value, dict):
        return StepResult(
            inputs=[Path(p) for p in value.get("inputs", [])],
            outputs=[Path(p) for p in value.get("outputs", [])],
            parameters=value.get("parameters", {}),
            counts=value.get("counts", {}),
            tool_versions=value.get("tool_versions", {}),
            message=value.get("message"),
        )
    raise PipelineError(f"step returned {type(value).__name__}, expected StepResult or dict")


def collect_tool_versions(plan: StepPlan) -> Dict[str, Optional[str]]:
    return tool_versions(plan.tools) if plan.tools else {}


def find_project_root(start: Path) -> Path:
    """Walk up from ``start`` looking for a project marker."""
    start = Path(start).resolve()
    for candidate in [start, *start.parents]:
        if (candidate / "pyproject.toml").exists() or (candidate / ".git").exists():
            return candidate
    return start if start.is_dir() else start.parent


def paths_for(config, *, project_root: Optional[Path] = None) -> RunPaths:
    root = project_root
    if root is None:
        source = config.source or Path.cwd()
        root = find_project_root(Path(source).parent)
    return RunPaths(root, config.run_name, config.get("results_root", "results"))


def step_cli(spec: StepSpec, run_fn: Callable, argv: Optional[Sequence[str]] = None) -> int:
    """Standalone entry point: ``python -m virus_allostery.sNNN_name --config ...``."""
    parser = argparse.ArgumentParser(
        prog=f"python -m virus_allostery.{spec.module}",
        description=f"s{spec.number:03d} - {spec.title}",
    )
    parser.add_argument("--config", required=True, type=Path, help="pipeline config YAML")
    parser.add_argument("--run-name", default=None,
                        help="override run_name from the config")
    parser.add_argument("--project-root", default=None, type=Path,
                        help="root that relative config paths resolve against")
    parser.add_argument("-v", "--verbose", action="store_true")
    args = parser.parse_args(argv)

    overrides = {"run_name": args.run_name} if args.run_name else None
    config = load_config(args.config, overrides=overrides)
    paths = paths_for(config, project_root=args.project_root)
    configure_logging(logging.DEBUG if args.verbose else logging.INFO, paths.log_path)
    log = get_logger(spec.module)

    try:
        result = as_result(run_fn(config, paths))
    except PipelineStop as stop:
        print()
        print(stop.render())
        return 3
    except PipelineError as err:
        log.error("%s", err)
        return 1

    log.info("s%03d done", spec.number)
    for key, value in (result.counts or {}).items():
        log.info("  %s: %s", key, value)
    for out in result.outputs:
        log.info("  wrote %s", out)
    return 0


def main_for(spec: StepSpec, run_fn: Callable) -> Callable[[], None]:
    """Build a ``__main__`` hook for a step module."""

    def _main() -> None:
        sys.exit(step_cli(spec, run_fn))

    return _main
