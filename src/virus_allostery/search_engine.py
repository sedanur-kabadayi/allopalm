"""Homology search, one place.

Steps 002, 004 and 006 all search protein sequences against a target set.  They
share this module so the engine, the output columns and the hit record shape
are defined once.

MMseqs2 is the default: the database is downloaded and indexed once by
``scripts/build_database.py`` and searched many times, which removes the
network dependency, the rate limit and the non-determinism of a remote service
that updates underneath you.
"""

from __future__ import annotations

import csv
import shutil
from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Sequence, Tuple

from .errors import PipelineError
from .reference import is_refseq, organism_of
from .util import ensure_dir, get_logger, require_tool, run_cmd

log = get_logger("search")

#: Columns requested from the search engine, in order.
#: ``theader`` carries the annotation and organism; ``tseq`` the full target
#: sequence, so no follow-up fetch is needed.
HIT_COLUMNS: List[str] = [
    "query", "target", "pident", "alnlen", "qstart", "qend",
    "tstart", "tend", "evalue", "bits", "qlen", "tlen", "theader", "tseq",
]

#: BLAST+ equivalents, same order minus what BLAST cannot emit directly.
BLAST_COLUMNS: List[str] = [
    "qseqid", "sseqid", "pident", "length", "qstart", "qend",
    "sstart", "send", "evalue", "bitscore", "qlen", "slen", "stitle", "sseq",
]


@dataclass
class SearchSpec:
    engine: str = "mmseqs2"
    database: Optional[Path] = None
    sensitivity: float = 7.5
    max_seqs: int = 1000
    evalue: float = 1e-10
    threads: Optional[int] = None

    @classmethod
    def from_config(cls, config, paths, *, prefix: str = "search") -> "SearchSpec":
        database = config.get(f"{prefix}.database", None)
        return cls(
            engine=str(config.get(f"{prefix}.engine", "mmseqs2")),
            database=paths.resolve(database) if database else None,
            sensitivity=float(config.get(f"{prefix}.sensitivity", 7.5)),
            max_seqs=int(config.get(f"{prefix}.max_seqs", 1000)),
            evalue=float(config.get(f"{prefix}.evalue", 1e-10)),
            threads=config.get(f"{prefix}.threads", None),
        )

    def as_parameters(self) -> Dict:
        return {
            "engine": self.engine,
            "database": str(self.database) if self.database else None,
            "sensitivity": self.sensitivity,
            "max_seqs": self.max_seqs,
            "evalue": self.evalue,
        }


@dataclass
class Hit:
    """One search hit, engine-independent."""

    query: str
    target: str
    pident: float
    alnlen: int
    qstart: int
    qend: int
    tstart: int
    tend: int
    evalue: float
    bits: float
    qlen: int
    tlen: int
    theader: str = ""
    tseq: str = ""
    extra: Dict = field(default_factory=dict)

    @property
    def query_coverage_pct(self) -> float:
        if not self.qlen:
            return 0.0
        return round((self.qend - self.qstart + 1) / self.qlen * 100.0, 2)

    @property
    def target_span(self) -> Tuple[int, int]:
        """1-based inclusive (start, end) of the aligned region of the target.

        MMseqs2 reports forward coordinates for protein searches, but sorting
        the pair keeps this right for an engine that reports a reversed one.
        """
        lo, hi = sorted((int(self.tstart), int(self.tend)))
        return lo, hi

    def has_span(self) -> bool:
        lo, hi = self.target_span
        return lo >= 1 and hi >= lo

    def region_bounds(self, margin: int = 0) -> Tuple[int, int]:
        """The aligned span widened by ``margin`` each side and clipped to the
        target. Falls back to the whole target when no span was reported."""
        if not self.has_span():
            return 1, max(int(self.tlen), 1)
        lo, hi = self.target_span
        lo = max(1, lo - int(margin))
        hi = hi + int(margin)
        if self.tlen:
            hi = min(hi, int(self.tlen))
        return lo, hi

    def region_length(self, margin: int = 0) -> int:
        """Length of the aligned region -- what a mature protein inside a
        polyprotein measures, as opposed to ``tlen``, the whole record."""
        lo, hi = self.region_bounds(margin)
        return hi - lo + 1

    def region_sequence(self, margin: int = 0) -> str:
        """The aligned region of the target, cut out of its full sequence."""
        lo, hi = self.region_bounds(margin)
        return (self.tseq or "")[lo - 1:hi]

    @property
    def annotation(self) -> str:
        """Target description with the accession and organism stripped off."""
        header = (self.theader or "").strip()
        if not header:
            return ""
        parts = header.split(None, 1)
        desc = parts[1] if len(parts) > 1 else ""
        organism = organism_of(desc)
        if organism:
            desc = desc[: desc.rfind("[")].strip()
        return desc

    @property
    def organism(self) -> Optional[str]:
        return organism_of(self.theader or "")

    @property
    def taxid(self) -> Optional[str]:
        value = self.extra.get("taxid")
        return str(value) if value not in (None, "", "0") else None

    @property
    def is_refseq(self) -> bool:
        return is_refseq(self.target)

    def to_row(self) -> Dict:
        return {
            "query": self.query,
            "target": self.target,
            "pident": self.pident,
            "alnlen": self.alnlen,
            "qstart": self.qstart,
            "qend": self.qend,
            "tstart": self.tstart,
            "tend": self.tend,
            "evalue": self.evalue,
            "bits": self.bits,
            "qlen": self.qlen,
            "tlen": self.tlen,
            "query_coverage_pct": self.query_coverage_pct,
            "region_start": self.region_bounds()[0],
            "region_end": self.region_bounds()[1],
            "region_length": self.region_length(),
            "organism": self.organism or "",
            "taxid": self.taxid or "",
            "is_refseq": int(self.is_refseq),
            "annotation": self.annotation,
            "theader": self.theader,
        }


def _num(value, cast, default=0):
    try:
        return cast(value)
    except (TypeError, ValueError):
        return default


def hits_from_tsv(path, columns: Sequence[str] = HIT_COLUMNS) -> List[Hit]:
    """Read an engine output TSV into Hit records."""
    path = Path(path)
    if not path.exists():
        raise PipelineError(f"search output not found: {path}")
    canonical = {
        "qseqid": "query", "sseqid": "target", "length": "alnlen",
        "sstart": "tstart", "send": "tend", "bitscore": "bits",
        "slen": "tlen", "stitle": "theader", "sseq": "tseq",
    }
    names = [canonical.get(c, c) for c in columns]
    hits: List[Hit] = []
    with open(path, newline="") as fh:
        for row in csv.reader(fh, delimiter="\t"):
            if not row or row[0].startswith("#"):
                continue
            record = dict(zip(names, row))
            extra = {k: v for k, v in record.items()
                     if k not in Hit.__dataclass_fields__}  # type: ignore[attr-defined]
            hits.append(Hit(
                query=record.get("query", ""),
                target=record.get("target", ""),
                pident=_num(record.get("pident"), float),
                alnlen=_num(record.get("alnlen"), int),
                qstart=_num(record.get("qstart"), int),
                qend=_num(record.get("qend"), int),
                tstart=_num(record.get("tstart"), int),
                tend=_num(record.get("tend"), int),
                evalue=_num(record.get("evalue"), float, 0.0),
                bits=_num(record.get("bits"), float),
                qlen=_num(record.get("qlen"), int),
                tlen=_num(record.get("tlen"), int),
                theader=record.get("theader", ""),
                tseq=record.get("tseq", ""),
                extra=extra,
            ))
    return hits


def _is_mmseqs_db(path: Path) -> bool:
    return Path(str(path) + ".dbtype").exists()


def run_search(query_fasta, target, out_tsv, *, spec: SearchSpec, workdir,
               columns: Sequence[str] = HIT_COLUMNS) -> Path:
    """Run the configured engine and write a TSV of ``columns``."""
    query_fasta = Path(query_fasta)
    out_tsv = Path(out_tsv)
    workdir = ensure_dir(workdir)
    ensure_dir(out_tsv.parent)

    if spec.engine == "mmseqs2":
        return _run_mmseqs(query_fasta, target, out_tsv, spec, workdir, columns)
    if spec.engine == "blastp":
        return _run_blastp(query_fasta, target, out_tsv, spec, columns)
    raise PipelineError(f"unknown search engine: {spec.engine}")


def _run_mmseqs(query_fasta: Path, target, out_tsv: Path, spec: SearchSpec,
                workdir: Path, columns: Sequence[str]) -> Path:
    require_tool("mmseqs", why="search.engine is mmseqs2")
    target = Path(target)
    if not (target.exists() or _is_mmseqs_db(target)):
        raise PipelineError(
            f"search target not found: {target}\n"
            "  Build it once with: python scripts/build_database.py --config <config>"
        )
    tmp = ensure_dir(workdir / "mmseqs_tmp")
    cmd = [
        "mmseqs", "easy-search",
        str(query_fasta), str(target), str(out_tsv), str(tmp),
        "-s", str(spec.sensitivity),
        "--max-seqs", str(spec.max_seqs),
        "-e", str(spec.evalue),
        "--format-output", ",".join(columns),
    ]
    if spec.threads:
        cmd += ["--threads", str(spec.threads)]
    run_cmd(cmd, logger=log)
    shutil.rmtree(tmp, ignore_errors=True)
    return out_tsv


def _run_blastp(query_fasta: Path, target, out_tsv: Path, spec: SearchSpec,
                columns: Sequence[str]) -> Path:
    require_tool("blastp", why="search.engine is blastp")
    blast_cols = BLAST_COLUMNS if list(columns) == HIT_COLUMNS else list(columns)
    cmd = [
        "blastp",
        "-query", str(query_fasta),
        "-db", str(target),
        "-out", str(out_tsv),
        "-evalue", str(spec.evalue),
        "-max_target_seqs", str(spec.max_seqs),
        "-outfmt", "6 " + " ".join(blast_cols),
    ]
    if spec.threads:
        cmd += ["-num_threads", str(spec.threads)]
    run_cmd(cmd, logger=log)
    return out_tsv


def best_hit_per_query(hits: Iterable[Hit]) -> Dict[str, Hit]:
    """Highest-bitscore hit per query; ties broken by lower e-value then target id
    so the result does not depend on file order."""
    best: Dict[str, Hit] = {}
    for hit in hits:
        current = best.get(hit.query)
        if current is None:
            best[hit.query] = hit
            continue
        key_new = (-hit.bits, hit.evalue, hit.target)
        key_old = (-current.bits, current.evalue, current.target)
        if key_new < key_old:
            best[hit.query] = hit
    return best
