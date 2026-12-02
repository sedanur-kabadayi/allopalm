"""The external-tool boundary.

ColabFold, fpocket and P2Rank may not live on the machine running the driver.
Each is configured with one of three modes:

``run``
    invoke it locally and keep the results under the step directory.

``submit``
    write the inputs and a job script, then stop cleanly.  The step records
    ``status: stopped`` in the manifest, the driver exits 0 with instructions,
    and ``--resume`` picks up here once results are in place.

``import``
    read results from a directory the user points at.

``remote``
    run it on another machine over SSH: copy the inputs there, run the tool
    detached, wait, and copy the results back (see :mod:`remote`). The GPU
    machine needs no copy of this pipeline.

This module owns the mode dispatch, the job script and the completeness check.
It does not know how to invoke any particular tool -- each step passes its own
``local_runner``, because fpocket's per-structure loop has nothing in common
with a ColabFold batch.
"""

from __future__ import annotations

import csv
import fnmatch
import os
import stat
from dataclasses import dataclass, field
from pathlib import Path
from typing import Callable, Iterable, List, Optional, Sequence

from .errors import PipelineError, PipelineStop
from .util import ensure_dir, get_logger

log = get_logger("external")


@dataclass
class ExternalRequest:
    """Everything the boundary needs to obtain one tool's results."""

    tool: str
    step: int
    step_dir: Path
    #: directory this step has already filled with the tool's inputs
    input_dir: Path
    #: name of the directory results land in (under step_dir, in run/submit modes)
    out_dirname: str
    #: returns (ok, reason) -- is this results directory usable?
    is_complete: Callable[[Path], "tuple[bool, str]"]
    #: performs the local invocation; only called in run mode
    local_runner: Optional[Callable[[Path, Path], None]] = None
    #: shell body written into the job script for submit mode
    job_script_body: str = ""
    #: extra lines shown to the user when stopping
    instructions: List[str] = field(default_factory=list)
    #: shell body for remote mode, with ``{inputs}`` and ``{results}`` standing
    #: for directories relative to the remote working directory
    remote_body: str = ""

    #: work that runs once before the per-worker body (e.g. building MSAs)
    setup_body: str = ""


def _write_job_script(req: ExternalRequest, results_hint: Path) -> Path:
    submit_dir = ensure_dir(req.step_dir / "submit")
    script = submit_dir / f"run_{req.tool}.sh"
    # the single-machine script has no working directory of its own, so
    # the placeholders resolve to absolute paths here
    setup = req.setup_body.format(inputs=req.input_dir,
                                  results=results_hint).strip()
    body = req.job_script_body.strip() or (
        f"# No command template configured for {req.tool}.\n"
        f"# Run {req.tool} over the inputs in: {req.input_dir}\n"
    )
    script.write_text(
        "#!/usr/bin/env bash\n"
        "set -euo pipefail\n\n"
        f"# {req.tool} job for step s{req.step:03d}\n"
        f"# Inputs : {req.input_dir}\n"
        f"# Results: {results_hint}\n\n"
        + (f"{setup}\n\n" if setup else "")
        + f"{body}\n"
    )
    script.chmod(script.stat().st_mode | stat.S_IXUSR | stat.S_IXGRP)

    readme = submit_dir / "README.txt"
    readme.write_text(
        f"{req.tool} runs outside this pipeline.\n\n"
        f"1. Copy {req.input_dir} to the machine that has {req.tool}.\n"
        f"2. Run {script.name} there (or the equivalent for your scheduler).\n"
        f"3. Put the results in:\n       {results_hint}\n"
        f"   or point external.{req.tool}.results_dir at wherever they landed\n"
        f"   and set external.{req.tool}.mode to 'import'.\n"
        f"4. Re-run the driver with --resume.\n"
    )
    return script


def obtain_results(config, paths, req: ExternalRequest) -> Path:
    """Return a directory holding this tool's results, or stop cleanly.

    Raises ``PipelineStop`` in submit mode, and whenever import mode points at
    a directory that is missing or incomplete.
    """
    mode = config.tool_mode(req.tool)
    default_out = req.step_dir / req.out_dirname

    if mode == "import":
        configured = config.get(f"external.{req.tool}.results_dir", None)
        if not configured:
            raise PipelineError(
                f"external.{req.tool}.mode is 'import' but no results_dir is set"
            )
        results_dir = paths.resolve(configured)
        if not results_dir.exists():
            raise PipelineStop(
                f"s{req.step:03d}: {req.tool} results directory does not exist yet: "
                f"{results_dir}",
                step=req.step,
                instructions=[
                    f"Put {req.tool} results in {results_dir}, then re-run with --resume.",
                    *req.instructions,
                ],
            )
        ok, reason = req.is_complete(results_dir)
        if not ok:
            raise PipelineStop(
                f"s{req.step:03d}: {req.tool} results at {results_dir} are not usable: {reason}",
                step=req.step,
                instructions=[
                    f"Complete the {req.tool} run, then re-run with --resume.",
                    *req.instructions,
                ],
            )
        log.info("s%03d: imported %s results from %s", req.step, req.tool, results_dir)
        return results_dir

    if mode == "run":
        ok, _ = req.is_complete(default_out)
        if ok:
            log.info("s%03d: %s results already present at %s", req.step, req.tool, default_out)
            return default_out
        if req.local_runner is None:
            raise PipelineError(
                f"external.{req.tool}.mode is 'run' but this step has no local runner"
            )
        ensure_dir(default_out)
        log.info("s%03d: running %s locally -> %s", req.step, req.tool, default_out)
        req.local_runner(req.input_dir, default_out)
        ok, reason = req.is_complete(default_out)
        if not ok:
            raise PipelineError(
                f"s{req.step:03d}: {req.tool} finished but its output is not usable: {reason}"
            )
        return default_out

    if mode == "remote":
        ok, _ = req.is_complete(default_out)
        if ok:
            log.info("s%03d: %s results already present at %s", req.step, req.tool, default_out)
            return default_out
        if not req.remote_body:
            raise PipelineError(f"s{req.step:03d} has no remote command for {req.tool}")
        from .remote import RemoteSettings, run_remote
        return run_remote(
            RemoteSettings.from_config(config, req.tool), tool=req.tool, step=req.step,
            input_dir=req.input_dir, out_dir=default_out,
            body=req.remote_body.format(inputs="inputs", results="results"),
            setup_body=req.setup_body.format(inputs="inputs", results="results"),
            is_complete=req.is_complete)

    if mode == "submit":
        ok, _ = req.is_complete(default_out)
        if ok:
            log.info("s%03d: %s results found at %s; continuing", req.step, req.tool, default_out)
            return default_out
        script = _write_job_script(req, default_out)
        raise PipelineStop(
            f"s{req.step:03d}: {req.tool} runs elsewhere. Inputs are ready; "
            f"stopping here as configured (external.{req.tool}.mode: submit).",
            step=req.step,
            outputs=[str(req.input_dir), str(script)],
            instructions=[
                f"Run: {script}",
                f"Put the results in {default_out}",
                "Then: python run_pipeline.py --config <config> --resume",
                *req.instructions,
            ],
        )

    raise PipelineError(f"unknown mode {mode!r} for external.{req.tool}")


# --------------------------------------------------------------------------
# small completeness predicates steps can reuse
# --------------------------------------------------------------------------


def has_files(pattern: str, minimum: int = 1) -> Callable[[Path], "tuple[bool, str]"]:
    """Completeness check: at least ``minimum`` files match ``pattern``."""

    def check(directory: Path) -> "tuple[bool, str]":
        if not directory.exists():
            return False, f"{directory} does not exist"
        found = list(directory.rglob(pattern))
        if len(found) < minimum:
            return False, (f"found {len(found)} file(s) matching {pattern!r}, "
                           f"need at least {minimum}")
        return True, ""

    return check


def covers(expected: Iterable[str], templates: Sequence[str], *,
           directories: bool = False, label: str = "prediction") -> Callable[[Path], "tuple[bool, str]"]:
    """Completeness check: every expected id has an output of its own.

    ``has_files(..., minimum=1)`` asks only whether the tool produced
    *anything*, so an interrupted run looks finished and ``--resume`` walks
    straight past it into the analysis steps with a partial set.  This asks the
    question that actually matters -- is every input accounted for -- and names
    what is missing when it is not.

    An id is covered when some entry matches any of ``templates`` with ``{id}``
    filled in.  Several templates are allowed because a tool's own marker file
    (ColabFold's ``.done.txt``) may be absent from results imported from
    elsewhere, where only the models themselves survive.
    """
    wanted = sorted({str(e) for e in expected})

    def check(directory: Path) -> "tuple[bool, str]":
        if not directory.exists():
            return False, f"{directory} does not exist"
        names = [p.name for p in directory.rglob("*")
                 if (p.is_dir() if directories else p.is_file())]
        missing = [
            item for item in wanted
            if not any(fnmatch.fnmatch(name, template.format(id=item))
                       for template in templates
                       for name in names)
        ]
        if missing:
            shown = ", ".join(missing[:3])
            more = f", and {len(missing) - 3} more" if len(missing) > 3 else ""
            return False, (f"{len(missing)} of {len(wanted)} {label}(s) missing "
                           f"({shown}{more})")
        return True, ""

    return check


def table_covers(expected: Iterable[str], filename: str, *, column: str = "id",
                 label: str = "sequence") -> Callable[[Path], "tuple[bool, str]"]:
    """Completeness check for a tool that writes one table for all its inputs.

    :func:`covers` counts files, which says nothing about a tool whose whole
    output is a single CSV: the file exists from the moment the first row is
    written, so an interrupted run leaves a table that looks finished and is
    short.  This reads it and asks which inputs actually have rows.
    """
    wanted = sorted({str(e) for e in expected})

    def check(directory: Path) -> "tuple[bool, str]":
        if not directory.exists():
            return False, f"{directory} does not exist"
        path = directory / filename
        if not path.exists():
            return False, f"{filename} is missing from {directory}"
        try:
            with open(path, newline="") as handle:
                seen = {(row.get(column) or "").strip()
                        for row in csv.DictReader(handle)}
        except (OSError, csv.Error) as exc:
            return False, f"{filename} cannot be read: {exc}"
        missing = [item for item in wanted if item not in seen]
        if missing:
            shown = ", ".join(missing[:3])
            more = f", and {len(missing) - 3} more" if len(missing) > 3 else ""
            return False, (f"{filename} has no rows for {len(missing)} of "
                           f"{len(wanted)} {label}(s) ({shown}{more})")
        return True, ""

    return check


def has_dirs(suffix: str, minimum: int = 1) -> Callable[[Path], "tuple[bool, str]"]:
    """Completeness check: at least ``minimum`` sub-directories end with ``suffix``."""

    def check(directory: Path) -> "tuple[bool, str]":
        if not directory.exists():
            return False, f"{directory} does not exist"
        found = [p for p in directory.iterdir() if p.is_dir() and p.name.endswith(suffix)]
        if len(found) < minimum:
            return False, (f"found {len(found)} director(ies) ending in {suffix!r}, "
                           f"need at least {minimum}")
        return True, ""

    return check
