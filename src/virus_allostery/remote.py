"""Run an external tool on another machine over SSH.

``external.<tool>.mode: remote`` makes the pipeline do what would otherwise be
done by hand in ``submit`` mode: copy the inputs to a GPU machine, run the tool
there, wait, and copy the results back. Nothing is installed on the remote
machine beyond the tool itself.

The job is started detached (``setsid nohup``) and records its state in a status
file next to its inputs, so closing the laptop or pressing Ctrl-C does not stop
it, and ``--resume`` finds it again instead of starting a second one. A tool
that skips work already done (``colabfold_batch`` does) therefore also resumes
after a crash on the far side.

Transport is plain ``ssh`` and ``rsync`` with ``BatchMode=yes``: the host is
whatever ``~/.ssh/config`` says it is, and a host that needs a password fails
at once instead of hanging a long run.
"""

from __future__ import annotations

import shlex
import subprocess
import time
from dataclasses import dataclass, field
from pathlib import Path
from typing import Callable, List, Optional

from .errors import PipelineError, PipelineStop
from .util import ensure_dir, get_logger

log = get_logger("remote")

RUNNING, DONE, NONE = "running", "done", "none"


@dataclass
class RemoteSettings:
    host: str
    remote_dir: str
    #: shell lines run before the tool, e.g. activating a conda environment
    setup: List[str] = field(default_factory=list)
    #: GPUs the job may use; the least-loaded of them is chosen. None: any
    gpus: Optional[List[int]] = None
    poll_seconds: float = 60.0
    timeout_hours: float = 72.0

    @classmethod
    def from_config(cls, config, tool: str) -> "RemoteSettings":
        base = f"external.{tool}"
        host = config.get(f"{base}.host", None)
        if not host:
            raise PipelineError(
                f"external.{tool}.mode is 'remote' but external.{tool}.host is not "
                "set. Give an SSH host, as named in ~/.ssh/config.")
        gpus = config.get(f"{base}.gpus", None)
        setup = config.get(f"{base}.setup", None) or []
        return cls(
            host=str(host),
            remote_dir=str(config.get(f"{base}.remote_dir",
                                      f"~/virus_allostery/{config.run_name}")),
            setup=[setup] if isinstance(setup, str) else [str(s) for s in setup],
            gpus=[int(g) for g in gpus] if gpus else None,
            poll_seconds=float(config.get(f"{base}.poll_seconds", 60)),
            timeout_hours=float(config.get(f"{base}.timeout_hours", 72)),
        )


def remote_path(path: str) -> str:
    """Quote a remote path but let a leading ``~/`` expand on the far side."""
    if path.startswith("~/"):
        return '"$HOME"/' + shlex.quote(path[2:])
    if path == "~":
        return '"$HOME"'
    return shlex.quote(path)


def gpu_selection(gpus: Optional[List[int]]) -> str:
    """Shell that points CUDA_VISIBLE_DEVICES at the least-loaded allowed GPU.

    Leaves the variable alone when ``nvidia-smi`` is missing or lists nothing,
    so a CPU-only test machine still runs the job.
    """
    allowed = ("," + ",".join(str(g) for g in gpus) + ",") if gpus else ""
    return (
        "if command -v nvidia-smi >/dev/null 2>&1; then\n"
        "  GPU=$(nvidia-smi --query-gpu=index,memory.used --format=csv,noheader,nounits"
        " | awk -F', *' -v allowed=\"" + allowed + "\""
        " '(allowed == \"\" || index(allowed, \",\" $1 \",\") > 0) {print $2, $1}'"
        " | sort -n | head -1 | awk '{print $2}')\n"
        "  if [ -n \"$GPU\" ]; then export CUDA_VISIBLE_DEVICES=\"$GPU\";"
        " echo \"using GPU $GPU\"; fi\n"
        "fi\n")


def job_script(tool: str, body: str, settings: RemoteSettings) -> str:
    """The script that runs on the remote machine.

    It records ``running``/``done``/``failed:<code>`` and its PID, so the driver
    can tell a finished job from one that was killed.
    """
    status = f".{tool}.status"
    lines = [
        "#!/usr/bin/env bash",
        'cd "$(dirname "$0")"',
        f"echo $$ > .{tool}.pid",
        f"echo running > {status}",
        f"trap 'rc=$?; if [ $rc -eq 0 ]; then echo done > {status}; "
        f"else echo failed:$rc > {status}; fi' EXIT",
        # no -u: conda's activate scripts read variables that are not set
        "set -eo pipefail",
        *settings.setup,
        gpu_selection(settings.gpus).rstrip(),
        body.strip(),
        "",
    ]
    return "\n".join(lines)


class Transport:
    """ssh and rsync. Replaceable in tests."""

    SSH = ["ssh", "-o", "BatchMode=yes", "-o", "ConnectTimeout=20"]

    def ssh(self, host: str, command: str) -> "subprocess.CompletedProcess":
        return subprocess.run([*self.SSH, host, command], capture_output=True, text=True)

    def push(self, local: Path, host: str, remote: str) -> None:
        self._rsync([f"{local}/", f"{host}:{remote}/"])

    def pull(self, host: str, remote: str, local: Path) -> None:
        self._rsync([f"{host}:{remote}/", f"{local}/"])

    def _rsync(self, args: List[str]) -> None:
        cmd = ["rsync", "-az", "--partial", "-e", " ".join(self.SSH), *args]
        result = subprocess.run(cmd, capture_output=True, text=True)
        if result.returncode != 0:
            raise PipelineError(f"rsync failed ({' '.join(args)}): {result.stderr.strip()}")


def _ssh(transport, settings: RemoteSettings, command: str, *, what: str, check=True):
    result = transport.ssh(settings.host, command)
    if check and result.returncode != 0:
        raise PipelineError(
            f"could not {what} on {settings.host}: {(result.stderr or result.stdout).strip()}\n"
            "  Check that `ssh " + settings.host + "` works without a password prompt.")
    return result


def remote_state(transport, settings: RemoteSettings, tool: str) -> str:
    """``none``, ``running``, ``done`` or ``failed:<code>`` -- and ``failed:lost``
    for a job whose process has gone without writing a final status."""
    rdir = remote_path(settings.remote_dir)
    result = _ssh(
        transport, settings,
        f"cd {rdir} 2>/dev/null && cat .{tool}.status 2>/dev/null || echo {NONE}",
        what="read the job status")
    state = (result.stdout or NONE).strip().splitlines()[-1] if result.stdout.strip() else NONE
    if state == RUNNING:
        alive = _ssh(
            transport, settings,
            f"cd {rdir} && if [ ! -f .{tool}.pid ]; then echo alive; "
            f"elif kill -0 $(cat .{tool}.pid) 2>/dev/null; then echo alive; else echo gone; fi",
            what="check the job process", check=False)
        if "gone" in (alive.stdout or ""):
            return "failed:lost"
    return state


def run_remote(settings: RemoteSettings, *, tool: str, step: int, input_dir: Path,
               out_dir: Path, body: str,
               is_complete: Callable[[Path], "tuple[bool, str]"],
               transport=None, sleep: Callable[[float], None] = time.sleep,
               clock: Callable[[], float] = time.monotonic) -> Path:
    """Push inputs, run ``body`` remotely, wait, pull the results into ``out_dir``."""
    transport = transport or Transport()
    rdir = remote_path(settings.remote_dir)
    state = remote_state(transport, settings, tool)

    if state == NONE or state.startswith("failed"):
        if state.startswith("failed"):
            log.warning("s%03d: the previous %s job on %s ended as %s; starting it again "
                        "(finished work is kept)", step, tool, settings.host, state)
        _ssh(transport, settings, f"mkdir -p {rdir}/inputs {rdir}/results",
             what="create the working directory")
        log.info("s%03d: copying inputs to %s:%s", step, settings.host, settings.remote_dir)
        transport.push(input_dir, settings.host, f"{settings.remote_dir}/inputs")
        script = job_script(tool, body, settings)
        _ssh(transport, settings,
             f"cat > {rdir}/run_{tool}.sh <<'__ALLOSTERY_JOB__'\n{script}\n__ALLOSTERY_JOB__",
             what="write the job script")
        _ssh(transport, settings,
             f"cd {rdir} && rm -f .{tool}.pid && echo running > .{tool}.status && "
             f"{{ setsid nohup bash run_{tool}.sh > {tool}.log 2>&1 < /dev/null & }} ; "
             "sleep 1; echo launched",
             what="start the job")
        log.info("s%03d: %s started on %s (detached; safe to close this window)",
                 step, tool, settings.host)
    elif state == RUNNING:
        log.info("s%03d: %s is already running on %s; waiting for it", step, tool, settings.host)
    else:
        log.info("s%03d: %s already finished on %s; fetching results", step, tool, settings.host)

    deadline = clock() + settings.timeout_hours * 3600
    try:
        while True:
            state = remote_state(transport, settings, tool)
            if state == DONE:
                break
            if state.startswith("failed"):
                tail = _ssh(transport, settings, f"tail -n 15 {rdir}/{tool}.log",
                            what="read the job log", check=False).stdout
                raise PipelineError(
                    f"s{step:03d}: {tool} failed on {settings.host} ({state}). "
                    f"Last log lines:\n{tail}\n  Full log: {settings.host}:"
                    f"{settings.remote_dir}/{tool}.log. Re-run with --resume to retry.")
            if clock() > deadline:
                raise PipelineStop(
                    f"s{step:03d}: {tool} still running on {settings.host} after "
                    f"{settings.timeout_hours:g} h; it keeps running.",
                    step=step,
                    instructions=["Re-run with --resume to keep waiting."])
            last = _ssh(transport, settings, f"tail -n 1 {rdir}/{tool}.log 2>/dev/null",
                        what="read the job log", check=False).stdout.strip()
            log.info("s%03d: %s running on %s%s", step, tool, settings.host,
                     f" -- {last[:100]}" if last else "")
            sleep(settings.poll_seconds)
    except KeyboardInterrupt:
        raise PipelineStop(
            f"s{step:03d}: stopped waiting; {tool} keeps running on {settings.host}.",
            step=step, instructions=["Re-run with --resume to pick it up."]) from None

    ensure_dir(out_dir)
    log.info("s%03d: copying results back from %s", step, settings.host)
    transport.pull(settings.host, f"{settings.remote_dir}/results", out_dir)
    ok, reason = is_complete(out_dir)
    if not ok:
        raise PipelineError(f"s{step:03d}: {tool} finished but its output is not usable: {reason}")
    return out_dir
