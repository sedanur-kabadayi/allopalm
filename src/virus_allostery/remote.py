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
    #: GPUs the job may use, e.g. [2, 3]. None: whichever are least loaded
    gpus: Optional[List[int]] = None
    #: how many predictions to run side by side, one per GPU. 0: one per listed
    #: GPU, or 1 when none is listed
    workers: int = 0
    poll_seconds: float = 60.0
    timeout_hours: float = 72.0

    @property
    def worker_count(self) -> int:
        """How many shards to split the work into: never more than the GPUs allowed."""
        if self.workers > 0:
            return min(self.workers, len(self.gpus)) if self.gpus else self.workers
        return len(self.gpus) if self.gpus else 1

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
            workers=int(config.get(f"{base}.workers", 0) or 0),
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


def gpu_assignment(gpus: Optional[List[int]], workers: int) -> str:
    """Shell that fills ``GPU_LIST`` with exactly ``workers`` entries.

    Listed GPUs are used in order. With none listed the least-loaded ones are
    read from ``nvidia-smi`` at run time. The array is then padded with empty
    strings, which mean "leave CUDA_VISIBLE_DEVICES alone", because a short list
    would silently leave shards unrun -- a missing GPU should slow the job down,
    not drop part of it.
    """
    lines = [f"WORKERS={workers}"]
    if gpus:
        lines.append("GPU_LIST=(" + " ".join(str(int(g)) for g in gpus[:workers]) + ")")
    else:
        lines += [
            "GPU_LIST=()",
            "if command -v nvidia-smi >/dev/null 2>&1; then",
            "  while read -r _g; do GPU_LIST+=(\"$_g\"); done < <(",
            "    nvidia-smi --query-gpu=index,memory.used --format=csv,noheader,nounits"
            " | sort -t, -k2 -n | head -n \"$WORKERS\" | awk -F', *' '{print $1}')",
            "fi",
        ]
    lines += [
        'while [ "${#GPU_LIST[@]}" -lt "$WORKERS" ]; do GPU_LIST+=(""); done',
        'echo "workers: $WORKERS, GPUs: ${GPU_LIST[*]:-default}"',
    ]
    return "\n".join(lines)


def job_script(tool: str, body: str, settings: RemoteSettings,
               setup_body: str = "") -> str:
    """The script that runs on the remote machine.

    It records ``running``/``done``/``failed:<code>`` and its PID, so the driver
    can tell a finished job from one that was killed. ``body`` is the work for
    one shard, with ``$n`` standing for the two-digit shard number; it is run
    once per worker, each pinned to its own GPU with ``CUDA_VISIBLE_DEVICES``
    and writing to its own log. The job fails if any worker does.

    ``setup_body`` runs once, before the workers start, for work that must not
    be repeated by each of them -- building the MSAs is the case this exists
    for: it is one serial pass over the whole family, and running it inside the
    worker loop would both duplicate it and open one connection to the MSA
    server per GPU.
    """
    status = f".{tool}.status"
    indented = "\n".join("    " + line if line.strip() else line
                          for line in body.strip().splitlines())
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
        gpu_assignment(settings.gpus, settings.worker_count),
        "mkdir -p logs",
        *([f"echo 'setup: {tool} setup phase, before the workers start'",
           "(", *("  " + line if line.strip() else line
                  for line in setup_body.strip().splitlines()),
           ") 2>&1 | tee logs/setup.log"] if setup_body.strip() else []),
        "pids=()",
        'for i in "${!GPU_LIST[@]}"; do',
        '  n=$(printf "%02d" "$i")',
        "  (",
        '    gpu="${GPU_LIST[$i]}"',
        '    if [ -n "$gpu" ]; then export CUDA_VISIBLE_DEVICES="$gpu"; fi',
        '    echo "worker $n on GPU ${gpu:-default}"',
        "    set -eo pipefail",
        indented,
        '  ) > "logs/worker.$n.log" 2>&1 &',
        "  pids+=($!)",
        "done",
        "rc=0",
        'for p in "${pids[@]}"; do wait "$p" || rc=1; done',
        '[ "$rc" -eq 0 ] || tail -n 25 logs/worker.*.log',
        'exit "$rc"',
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
               setup_body: str = "",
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
        script = job_script(tool, body, settings, setup_body=setup_body)
        _ssh(transport, settings,
             f"cat > {rdir}/run_{tool}.sh <<'__ALLOSTERY_JOB__'\n{script}\n__ALLOSTERY_JOB__",
             what="write the job script")
        _ssh(transport, settings,
             f"cd {rdir} && rm -f .{tool}.pid && echo running > .{tool}.status && "
             f"{{ setsid nohup bash run_{tool}.sh > {tool}.log 2>&1 < /dev/null & }} ; "
             "sleep 1; echo launched",
             what="start the job")
        log.info("s%03d: %s started on %s: %d worker(s)%s (detached; safe to close "
                 "this window)", step, tool, settings.host, settings.worker_count,
                 f" on GPU {settings.gpus[:settings.worker_count]}" if settings.gpus else "")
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
                tail = _ssh(transport, settings,
                            f"cd {rdir} && tail -n 15 {tool}.log logs/worker.*.log 2>/dev/null",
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
            last = _ssh(transport, settings,
                        f"cd {rdir} 2>/dev/null && {{ tail -qn 1 logs/worker.*.log "
                        f"2>/dev/null || tail -n 1 {tool}.log 2>/dev/null; }} | tail -n 1",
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
