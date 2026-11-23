"""Where everything lives for one run.

Layout::

    <project_root>/
        config/coronaviridae.yaml
        data/...                       <- inputs you provide
        results/<run_name>/
            manifest.json
            pipeline.log
            s001_palmcore/
            s002_rdrp/
            ...
"""

from __future__ import annotations

from pathlib import Path
from typing import Optional

from .steps import StepSpec, step_by_number
from .util import ensure_dir


class RunPaths:
    def __init__(self, project_root, run_name: str, results_root: Optional[str] = None):
        self.project_root = Path(project_root).resolve()
        self.run_name = run_name
        rr = Path(results_root) if results_root else Path("results")
        if not rr.is_absolute():
            rr = self.project_root / rr
        self.results_root = rr

    # -- directories -------------------------------------------------------

    @property
    def run_dir(self) -> Path:
        return self.results_root / self.run_name

    def step_dir(self, number: int, *, create: bool = True) -> Path:
        spec: StepSpec = step_by_number(number)
        path = self.run_dir / spec.dirname
        return ensure_dir(path) if create else path

    @property
    def manifest_path(self) -> Path:
        return self.run_dir / "manifest.json"

    @property
    def log_path(self) -> Path:
        return self.run_dir / "pipeline.log"

    # -- resolution --------------------------------------------------------

    def resolve(self, path) -> Path:
        """Resolve a config-supplied path against the project root."""
        p = Path(path).expanduser()
        return p if p.is_absolute() else (self.project_root / p)

    def rel(self, path) -> str:
        """Render a path relative to the project root where possible."""
        p = Path(path)
        try:
            return str(p.resolve().relative_to(self.project_root))
        except (ValueError, OSError):
            return str(p)

    def __repr__(self) -> str:  # pragma: no cover - debugging aid
        return f"RunPaths(run={self.run_name!r}, dir={self.run_dir})"
