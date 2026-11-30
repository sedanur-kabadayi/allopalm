"""Shared helpers: FASTA IO, hashing, subprocess, logging, tool versions."""

from __future__ import annotations

import csv
import hashlib
import json
import logging
import os
import shutil
import subprocess
import sys
from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, Iterable, List, Mapping, Optional, Sequence

from .errors import PipelineError

LOG_FORMAT = "%(levelname)-7s %(name)s | %(message)s"


# --------------------------------------------------------------------------
# logging
# --------------------------------------------------------------------------


def configure_logging(level: int = logging.INFO, logfile: Optional[Path] = None) -> None:
    root = logging.getLogger("virus_allostery")
    root.setLevel(level)
    for handler in list(root.handlers):
        root.removeHandler(handler)
        try:
            handler.close()
        except Exception:  # pragma: no cover - never fail on teardown
            pass
    stream = logging.StreamHandler(sys.stdout)
    stream.setFormatter(logging.Formatter(LOG_FORMAT))
    root.addHandler(stream)
    if logfile is not None:
        logfile.parent.mkdir(parents=True, exist_ok=True)
        fh = logging.FileHandler(logfile)
        fh.setFormatter(logging.Formatter("%(asctime)s " + LOG_FORMAT))
        root.addHandler(fh)
    root.propagate = False


def get_logger(name: str) -> logging.Logger:
    return logging.getLogger(f"virus_allostery.{name}")


# --------------------------------------------------------------------------
# FASTA
# --------------------------------------------------------------------------


@dataclass
class FastaRecord:
    id: str
    description: str = ""
    seq: str = ""

    @property
    def header(self) -> str:
        return f"{self.id} {self.description}".strip()


def read_fasta(path) -> List[FastaRecord]:
    """Read a FASTA file preserving record order.

    Sequence lines are concatenated with whitespace stripped; the header is
    split on the first run of whitespace into id and description.
    """
    path = Path(path)
    if not path.exists():
        raise PipelineError(f"FASTA not found: {path}")
    records: List[FastaRecord] = []
    cur_id: Optional[str] = None
    cur_desc = ""
    chunks: List[str] = []
    with open(path) as fh:
        for lineno, line in enumerate(fh, 1):
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if cur_id is not None:
                    records.append(FastaRecord(cur_id, cur_desc, "".join(chunks)))
                header = line[1:].strip()
                parts = header.split(None, 1)
                if not parts:
                    raise PipelineError(f"{path}:{lineno}: empty FASTA header")
                cur_id, cur_desc = parts[0], (parts[1] if len(parts) > 1 else "")
                chunks = []
            else:
                if cur_id is None:
                    raise PipelineError(f"{path}:{lineno}: sequence data before any header")
                chunks.append(line)
    if cur_id is not None:
        records.append(FastaRecord(cur_id, cur_desc, "".join(chunks)))
    return records


def fasta_dict(records: Iterable[FastaRecord], *, source: str = "") -> Dict[str, str]:
    """id -> sequence, refusing duplicate ids rather than silently keeping one."""
    out: Dict[str, str] = {}
    for rec in records:
        if rec.id in out:
            where = f" in {source}" if source else ""
            raise PipelineError(f"duplicate FASTA id {rec.id!r}{where}")
        out[rec.id] = rec.seq
    return out


def write_fasta(path, records: Iterable[FastaRecord], *, wrap: int = 0) -> Path:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w") as fh:
        for rec in records:
            fh.write(f">{rec.header}\n")
            seq = rec.seq
            if wrap and wrap > 0:
                for i in range(0, len(seq), wrap):
                    fh.write(seq[i : i + wrap] + "\n")
            else:
                fh.write(seq + "\n")
    return path


# --------------------------------------------------------------------------
# tabular IO
# --------------------------------------------------------------------------


def write_table(path, rows: Sequence[Mapping], fieldnames: Optional[Sequence[str]] = None,
                *, delimiter: Optional[str] = None) -> Path:
    """Write rows to CSV or TSV (chosen by suffix unless ``delimiter`` given).

    Writing an empty table still writes the header when ``fieldnames`` is
    supplied, so downstream readers see a well-formed empty file rather than a
    zero-byte one.
    """
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    if delimiter is None:
        delimiter = "\t" if path.suffix.lower() in {".tsv", ".tab"} else ","
    if fieldnames is None:
        if not rows:
            raise PipelineError(f"cannot write {path}: no rows and no fieldnames")
        fieldnames = list(rows[0].keys())
    with open(path, "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(fieldnames), delimiter=delimiter,
                                extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)
    return path


def read_table(path, *, delimiter: Optional[str] = None) -> List[Dict[str, str]]:
    path = Path(path)
    if not path.exists():
        raise PipelineError(f"table not found: {path}")
    if delimiter is None:
        delimiter = "\t" if path.suffix.lower() in {".tsv", ".tab"} else ","
    with open(path, newline="") as fh:
        return [dict(row) for row in csv.DictReader(fh, delimiter=delimiter)]


# --------------------------------------------------------------------------
# hashing
# --------------------------------------------------------------------------


def sha256_file(path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def sha256_text(text: str) -> str:
    return hashlib.sha256(text.encode()).hexdigest()


def stable_hash(obj) -> str:
    """Hash of any JSON-serialisable object, stable across runs."""
    return sha256_text(json.dumps(obj, sort_keys=True, default=str))


def describe_file(path, root: Optional[Path] = None) -> Dict[str, object]:
    path = Path(path)
    rel = str(path)
    if root is not None:
        try:
            rel = str(path.resolve().relative_to(Path(root).resolve()))
        except ValueError:
            rel = str(path)
    if not path.exists():
        return {"path": rel, "sha256": None, "bytes": None, "exists": False}
    if path.is_dir():
        # Directory inputs (tool output trees) are summarised by their file list.
        files = sorted(p for p in path.rglob("*") if p.is_file())
        digest = stable_hash([[p.name, p.stat().st_size] for p in files])
        total = sum(p.stat().st_size for p in files)
        return {"path": rel, "sha256": digest, "bytes": total, "exists": True,
                "is_dir": True, "n_files": len(files)}
    return {"path": rel, "sha256": sha256_file(path), "bytes": path.stat().st_size,
            "exists": True}


def hash_inputs(paths: Iterable, root: Optional[Path] = None) -> str:
    """A single digest over a set of input files.

    Keyed on (relative path, content hash) so that re-running after an upstream
    step rewrote a file busts the cache, but moving the project does not.
    """
    described = [describe_file(p, root) for p in sorted(map(str, paths))]
    return stable_hash([[d["path"], d["sha256"]] for d in described])


# --------------------------------------------------------------------------
# subprocess / external tools
# --------------------------------------------------------------------------

_VERSION_CMDS: Dict[str, List[str]] = {
    "mmseqs": ["mmseqs", "version"],
    "mafft": ["mafft", "--version"],
    "famsa": ["famsa"],
    "fpocket": ["fpocket", "--version"],
    "prank": ["prank"],
    "p2rank": ["prank"],
    "colabfold_batch": ["colabfold_batch", "--version"],
    "water": ["water", "-version"],
}


def which(tool: str) -> Optional[str]:
    return shutil.which(tool)


def tool_version(tool: str) -> Optional[str]:
    """Best-effort one-line version string, or None if the tool is absent."""
    cmd = _VERSION_CMDS.get(tool, [tool, "--version"])
    if shutil.which(cmd[0]) is None:
        return None
    try:
        proc = subprocess.run(cmd, capture_output=True, text=True, timeout=60)
    except Exception:
        return None
    text = (proc.stdout or "") + "\n" + (proc.stderr or "")
    for line in text.splitlines():
        line = line.strip()
        if line:
            return line[:200]
    return None


def tool_versions(tools: Iterable[str]) -> Dict[str, Optional[str]]:
    return {t: tool_version(t) for t in tools}


def run_cmd(cmd: Sequence[str], *, cwd=None, check: bool = True,
            logger: Optional[logging.Logger] = None,
            env: Optional[Mapping[str, str]] = None) -> subprocess.CompletedProcess:
    log = logger or get_logger("run")
    printable = " ".join(str(c) for c in cmd)
    log.info("$ %s", printable)
    merged = dict(os.environ)
    if env:
        merged.update(env)
    proc = subprocess.run([str(c) for c in cmd], cwd=cwd, capture_output=True,
                          text=True, env=merged)
    if proc.returncode != 0:
        tail = (proc.stderr or proc.stdout or "").strip().splitlines()[-20:]
        detail = "\n  ".join(tail)
        if check:
            raise PipelineError(
                f"command failed (exit {proc.returncode}): {printable}\n  {detail}"
            )
        log.warning("command failed (exit %s): %s\n  %s", proc.returncode, printable, detail)
    return proc


def require_tool(tool: str, *, why: str = "") -> str:
    path = shutil.which(tool)
    if path is None:
        suffix = f" ({why})" if why else ""
        raise PipelineError(f"required external tool not found on PATH: {tool}{suffix}")
    return path


# --------------------------------------------------------------------------
# misc
# --------------------------------------------------------------------------


def pct(numerator: float, denominator: float, ndigits: int = 1) -> float:
    """Percentage with an explicit zero-denominator rule (returns 0.0)."""
    if not denominator:
        return 0.0
    return round(numerator / denominator * 100.0, ndigits)


def ensure_dir(path) -> Path:
    path = Path(path)
    path.mkdir(parents=True, exist_ok=True)
    return path


def balanced_shards(records: Sequence["FastaRecord"], n: int) -> List[List["FastaRecord"]]:
    """Split records into ``n`` groups of roughly equal predicted folding cost.

    Folding time grows faster than length (attention is quadratic in it), so a
    shard of ten 2,000 aa complexes is not the same work as ten 400 aa
    palmcores. Longest first into whichever shard is lightest so far, with
    length squared as the cost proxy. Empty shards are possible only when there
    are fewer records than shards, and are returned as empty lists so that
    shard *i* always exists.
    """
    if n < 1:
        raise ValueError(f"need at least one shard, got {n}")
    shards: List[List["FastaRecord"]] = [[] for _ in range(n)]
    cost = [0] * n
    for record in sorted(records, key=lambda r: -len(r.seq)):
        lightest = min(range(n), key=lambda i: (cost[i], i))
        shards[lightest].append(record)
        cost[lightest] += len(record.seq) ** 2
    return shards


def balanced_shards_by_set(records_by_set: Mapping[str, Sequence["FastaRecord"]],
                           n: int) -> Dict[str, List[List["FastaRecord"]]]:
    """Split several model sets over ``n`` workers, balancing their TOTAL cost.

    Balancing each set on its own leaves the totals lopsided.  A worker that
    drew two 2,200 aa complexes still receives a full share of the 380 aa
    palmcores, so it runs long after the others have finished and their GPUs
    stand idle -- shards are static, so nobody takes over its queue.  Summing
    the cost across sets gives every worker the same total work, whichever set
    it comes from, while keeping the sets in separate files: they are folded
    into separate output trees and carry different chain maps.

    Returns ``{set name: [shard 0, shard 1, ...]}``; shard *i* of every set
    belongs to worker *i*, and a shard may be empty when the work does not
    divide that far.
    """
    if n < 1:
        raise ValueError(f"need at least one shard, got {n}")
    shards: Dict[str, List[List["FastaRecord"]]] = {
        name: [[] for _ in range(n)] for name in records_by_set
    }
    cost = [0] * n
    tagged = [(name, record)
              for name, records in records_by_set.items()
              for record in records]
    for name, record in sorted(tagged, key=lambda pair: -len(pair[1].seq)):
        lightest = min(range(n), key=lambda i: (cost[i], i))
        shards[name][lightest].append(record)
        cost[lightest] += len(record.seq) ** 2
    return shards
