"""The run manifest: what ran, from what, with which parameters and tools.

``--resume`` reads this file.  A step is considered fresh when its recorded
status is ``ok``, its parameter hash and input hash both match what the step
would use now, and every output it claims to have written still exists.
"""

from __future__ import annotations

import json
import platform
import sys
from dataclasses import asdict, dataclass, field
from datetime import datetime, timezone
from pathlib import Path
from typing import Dict, List, Optional

from .util import describe_file, get_logger, stable_hash

log = get_logger("manifest")

SCHEMA_VERSION = 1


def _now() -> str:
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


@dataclass
class StepRecord:
    step: int
    name: str
    status: str                       # ok | stopped | failed | skipped
    started_at: str = ""
    finished_at: str = ""
    params_hash: str = ""
    inputs_hash: str = ""
    inputs: List[Dict] = field(default_factory=list)
    outputs: List[Dict] = field(default_factory=list)
    parameters: Dict = field(default_factory=dict)
    tool_versions: Dict = field(default_factory=dict)
    counts: Dict = field(default_factory=dict)
    message: Optional[str] = None

    def to_json(self) -> Dict:
        return asdict(self)

    @classmethod
    def from_json(cls, data: Dict) -> "StepRecord":
        known = {f for f in cls.__dataclass_fields__}  # type: ignore[attr-defined]
        return cls(**{k: v for k, v in data.items() if k in known})


class Manifest:
    def __init__(self, path, run_name: str = "", config_fingerprint: str = ""):
        self.path = Path(path)
        self.run_name = run_name
        self.config_fingerprint = config_fingerprint
        self.steps: Dict[int, StepRecord] = {}
        self.history: List[Dict] = []

    # -- persistence -------------------------------------------------------

    @classmethod
    def load(cls, path, run_name: str = "", config_fingerprint: str = "") -> "Manifest":
        path = Path(path)
        man = cls(path, run_name, config_fingerprint)
        if not path.exists():
            return man
        try:
            data = json.loads(path.read_text())
        except json.JSONDecodeError as exc:
            log.warning("manifest at %s is unreadable (%s); starting a fresh one", path, exc)
            return man
        man.run_name = data.get("run_name", run_name)
        man.history = data.get("history", [])
        for rec in data.get("steps", []):
            try:
                record = StepRecord.from_json(rec)
            except TypeError:
                continue
            man.steps[record.step] = record
        prev_fp = data.get("config_fingerprint", "")
        if config_fingerprint and prev_fp and prev_fp != config_fingerprint:
            log.warning(
                "config has changed since the last run of %s "
                "(fingerprint %s -> %s); per-step parameter hashes still decide what reruns",
                man.run_name, prev_fp[:12], config_fingerprint[:12],
            )
        if config_fingerprint:
            man.config_fingerprint = config_fingerprint
        return man

    def save(self) -> Path:
        self.path.parent.mkdir(parents=True, exist_ok=True)
        payload = {
            "schema_version": SCHEMA_VERSION,
            "run_name": self.run_name,
            "config_fingerprint": self.config_fingerprint,
            "updated_at": _now(),
            "environment": {
                "python": sys.version.split()[0],
                "platform": platform.platform(),
            },
            "steps": [self.steps[k].to_json() for k in sorted(self.steps)],
            "history": self.history[-200:],
        }
        tmp = self.path.with_suffix(".json.tmp")
        tmp.write_text(json.dumps(payload, indent=2, sort_keys=False))
        tmp.replace(self.path)
        return self.path

    # -- recording ---------------------------------------------------------

    def record(self, record: StepRecord) -> None:
        self.steps[record.step] = record
        self.history.append({
            "at": record.finished_at or _now(),
            "step": record.step,
            "name": record.name,
            "status": record.status,
            "message": record.message,
        })
        self.save()

    def get(self, step: int) -> Optional[StepRecord]:
        return self.steps.get(step)

    # -- resume logic ------------------------------------------------------

    def is_fresh(self, step: int, params_hash: str, inputs_hash: str,
                 project_root: Optional[Path] = None) -> bool:
        rec = self.steps.get(step)
        if rec is None or rec.status != "ok":
            return False
        if rec.params_hash != params_hash or rec.inputs_hash != inputs_hash:
            return False
        for out in rec.outputs:
            p = Path(out.get("path", ""))
            if not p.is_absolute() and project_root is not None:
                p = Path(project_root) / p
            if not p.exists():
                log.info("step %s output missing (%s); will rerun", step, p)
                return False
        return True

    def reason_not_fresh(self, step: int, params_hash: str, inputs_hash: str) -> str:
        rec = self.steps.get(step)
        if rec is None:
            return "never run"
        if rec.status != "ok":
            return f"last status was {rec.status!r}"
        if rec.params_hash != params_hash:
            return "parameters changed"
        if rec.inputs_hash != inputs_hash:
            return "inputs changed"
        return "outputs missing"


def inputs_digest(input_paths, project_root: Optional[Path] = None) -> str:
    """The cache key for a step's inputs.

    Order-independent and keyed on (path relative to the project root, content
    hash), so the digest is the same whether it is computed from a step's
    declared inputs before it runs or from the inputs it reports afterwards.
    Computing it two slightly different ways is how a resume quietly stops
    working, so both callers go through this function.
    """
    described = [describe_file(p, project_root) for p in input_paths]
    pairs = sorted(([d["path"] or "", d["sha256"]] for d in described),
                   key=lambda pair: pair[0])
    return stable_hash(pairs)


def build_record(spec, *, status: str, started_at: str, inputs, outputs,
                 parameters: Dict, tool_versions: Dict, counts: Dict,
                 project_root: Optional[Path] = None,
                 message: Optional[str] = None,
                 params_hash: Optional[str] = None,
                 inputs_hash: Optional[str] = None) -> StepRecord:
    """Assemble a StepRecord, describing every input and output file.

    ``params_hash`` and ``inputs_hash`` are passed in by the driver, computed
    from the step's *plan* -- which is also what the next run compares against.
    They are not derived from ``parameters`` here, because a step may report
    parameters it only learned while running (a resolved reference accession, a
    database build date) and those must not change the cache key.
    """
    described_in = [describe_file(p, project_root) for p in inputs]
    described_out = [describe_file(p, project_root) for p in outputs]
    return StepRecord(
        step=spec.number,
        name=spec.dirname,
        status=status,
        started_at=started_at,
        finished_at=_now(),
        params_hash=params_hash if params_hash is not None else stable_hash(parameters),
        inputs_hash=(inputs_hash if inputs_hash is not None
                     else inputs_digest(inputs, project_root)),
        inputs=described_in,
        outputs=described_out,
        parameters=parameters,
        tool_versions=tool_versions,
        counts=counts,
        message=message,
    )
