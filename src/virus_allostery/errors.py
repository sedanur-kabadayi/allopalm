"""Exception types used across the pipeline.

The distinction that matters to the driver is between ``PipelineError``
(something is wrong, stop with a non-zero exit) and ``PipelineStop``
(nothing is wrong, but the pipeline cannot continue on this machine right
now -- typically because an external tool runs elsewhere).  ``--resume``
picks up from a ``PipelineStop``; it does not silently retry a
``PipelineError``.
"""

from __future__ import annotations

from typing import List, Optional


class PipelineError(Exception):
    """An error that should abort the run."""


class ConfigError(PipelineError):
    """The configuration file is missing a field or holds an impossible value."""


class ValidationError(PipelineError):
    """Data failed a correctness check (frame, coverage, cross-reference)."""


class PipelineStop(Exception):
    """A clean, expected stop.

    Raised when a step has written everything it can and the next move is the
    user's: run ColabFold on the GPU box, point ``import`` mode at a results
    directory, and re-run with ``--resume``.
    """

    def __init__(
        self,
        message: str,
        *,
        step: Optional[int] = None,
        instructions: Optional[List[str]] = None,
        outputs: Optional[List[str]] = None,
    ) -> None:
        super().__init__(message)
        self.message = message
        self.step = step
        self.instructions = instructions or []
        self.outputs = outputs or []

    def render(self) -> str:
        lines = [self.message]
        if self.outputs:
            lines.append("")
            lines.append("Inputs written:")
            lines.extend(f"  {p}" for p in self.outputs)
        if self.instructions:
            lines.append("")
            lines.append("Next:")
            lines.extend(f"  {i}" for i in self.instructions)
        return "\n".join(lines)
