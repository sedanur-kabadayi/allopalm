"""Building the reference set from annotated polyproteins.

Step 002 matches each palmcore to a full-length polymerase.  For a family whose
polymerase is mostly deposited inside an uncleaved polyprotein, the records
deposited as the mature protein are few (Hepeviridae: 4).  This adds the
polymerases that can be cut out of the polyproteins using their own annotation
(see :mod:`virus_allostery.genpept`).

Everything here is pure -- text in, records and an audit out -- so it is tested
on real GenPept without a network.  ``scripts/build_database.py`` does the
fetching.

Three decisions are made explicitly rather than silently:

``prefer``    which annotation defines "the polymerase": the CDD catalytic
              core domain, the mature chain, or the mature chain with the
              domain as a fallback.  These are different lengths, so mixing
              them is reported.
``combine``   ``add`` keeps the records deposited as the mature protein
              alongside the extracted ones; ``only`` uses the extracted ones
              alone.  ``only`` is right where the two are incompatible --
              Flaviviridae NS5 deposited whole includes the methyltransferase,
              the extracted RdRp domain does not.
``length_range``  drops fragments.  Partial polyproteins give truncated
              domains (20-90 aa) that are not polymerases.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Dict, List, Optional, Sequence

from .errors import ConfigError
from .genpept import (Extraction, PolyproteinRecord, PREFER, extract_all,
                      parse_genpept, summarise, to_fasta_records)
from .util import FastaRecord, get_logger

log = get_logger("reference_build")

COMBINE = ("add", "only")
DEFAULT_MAX_RECORDS = 5000

AUDIT_FIELDS = ["accession", "organism", "polyprotein_length", "status",
                "source_type", "label", "start", "end", "length", "domain_start", "domain_end", "n_candidates",
                "motifs_inside", "motifs_total", "warnings", "decision"]

KEPT = "kept"
OUTSIDE = "outside_length_range"
DUPLICATE = "duplicate_sequence"
NOT_EXTRACTED = "not_extracted"
FEW_MOTIFS = "too_few_motifs"


@dataclass
class ExtractionSettings:
    query: str
    prefer: str = "core"
    mature_names: List[str] = field(default_factory=list)
    length_range: Optional[List[int]] = None
    #: keep only regions containing at least this many annotated polymerase
    #: motif sites (A, B, C). A truncated domain loses motif sites, so this is a
    #: better completeness test than a length bound -- some complete cores are
    #: simply defined shorter by a different CDD model (316-356 aa against 459)
    min_motifs: int = 0
    #: (N-terminal, C-terminal) residues added around a domain cut so the
    #: region can hold a palmcore; see genpept.extract_polymerase
    margin: List[int] = field(default_factory=lambda: [0, 0])
    combine: str = "add"
    max_records: int = DEFAULT_MAX_RECORDS

    @classmethod
    def from_config(cls, config) -> Optional["ExtractionSettings"]:
        block = config.get("taxon.polyprotein_extraction", None)
        if not block:
            return None
        settings = cls(
            query=" ".join(str(block.get("query", "")).split()),
            prefer=str(block.get("prefer", "core")),
            mature_names=list(block.get("mature_names") or []),
            length_range=(list(block["length_range"])
                          if block.get("length_range") else None),
            min_motifs=int(block.get("min_motifs", 0) or 0),
            margin=list(block.get("margin") or [0, 0]),
            combine=str(block.get("combine", "add")),
            max_records=int(block.get("max_records", DEFAULT_MAX_RECORDS)),
        )
        settings.validate()
        return settings

    def validate(self) -> None:
        if not (self.query or "").strip():
            raise ConfigError(
                "taxon.polyprotein_extraction.query is required: it selects the "
                "polyprotein records to cut the polymerase out of")
        if self.prefer not in PREFER:
            raise ConfigError(
                f"taxon.polyprotein_extraction.prefer {self.prefer!r} must be "
                f"one of {list(PREFER)}")
        if self.prefer != "core" and not self.mature_names:
            raise ConfigError(
                f"prefer={self.prefer!r} needs taxon.polyprotein_extraction."
                "mature_names, the mat_peptide products that count as the "
                "polymerase")
        if self.combine not in COMBINE:
            raise ConfigError(
                f"taxon.polyprotein_extraction.combine {self.combine!r} must be "
                f"one of {list(COMBINE)}")
        if self.max_records < 1:
            raise ConfigError("taxon.polyprotein_extraction.max_records must be positive")
        if self.min_motifs < 0:
            raise ConfigError("taxon.polyprotein_extraction.min_motifs must not be negative")
        if (len(self.margin) != 2
                or not all(isinstance(m, int) and not isinstance(m, bool) and m >= 0
                           for m in self.margin)):
            raise ConfigError(
                "taxon.polyprotein_extraction.margin must be [n_terminal, c_terminal], "
                f"two non-negative integers (got {self.margin!r})")


@dataclass
class ExtractionResult:
    extractions: List[Extraction]
    kept: List[FastaRecord]
    audit_rows: List[Dict]
    summary: Dict[str, object]
    notes: List[str] = field(default_factory=list)

    def summary_lines(self) -> List[str]:
        s = self.summary
        lines = [
            f"polyprotein records parsed : {s['records']}",
            f"polymerase located         : {s['extracted']}",
            f"kept in the reference set  : {s['kept']}",
        ]
        for decision, n in sorted(s["by_decision"].items()):
            if decision != KEPT:
                lines.append(f"  {decision:<24} {n}")
        for status, n in sorted(s["by_status"].items()):
            if status != "ok":
                lines.append(f"  {status:<24} {n}")
        if s["by_source"]:
            lines.append("source of the extracted region: "
                         + ", ".join(f"{k} {v}" for k, v in sorted(s["by_source"].items())))
        lengths = s["kept_lengths"]
        if lengths:
            mid = lengths[len(lengths) // 2]
            lines.append(f"kept length: {lengths[0]}-{lengths[-1]} aa (median {mid})")
        for note in self.notes:
            lines.append(f"NOTE: {note}")
        return lines


def process_genpept(text: str, settings: ExtractionSettings) -> ExtractionResult:
    """GenPept text in; kept records, a per-record audit and a summary out."""
    records = parse_genpept(text)
    return process_records(records, settings)


def process_records(records: Sequence[PolyproteinRecord],
                    settings: ExtractionSettings) -> ExtractionResult:
    extractions = extract_all(records, prefer=settings.prefer,
                              mature_names=settings.mature_names,
                              margin=settings.margin)
    lo, hi = (settings.length_range[:2] if settings.length_range else (None, None))

    decisions: List[str] = []
    seen_sequences = set()
    kept_extractions: List[Extraction] = []
    for e in extractions:
        if not e.ok:
            decisions.append(NOT_EXTRACTED)
        elif lo is not None and not (lo <= e.length <= hi):
            decisions.append(OUTSIDE)
        elif e.motifs_inside < settings.min_motifs:
            decisions.append(FEW_MOTIFS)
        elif e.sequence in seen_sequences:
            decisions.append(DUPLICATE)
        else:
            seen_sequences.add(e.sequence)
            decisions.append(KEPT)
            kept_extractions.append(e)

    rows = [{**e.to_row(), "decision": d} for e, d in zip(extractions, decisions)]
    kept = to_fasta_records(kept_extractions)

    summary = summarise(extractions)
    by_decision: Dict[str, int] = {}
    for d in decisions:
        by_decision[d] = by_decision.get(d, 0) + 1
    kept_sources: Dict[str, int] = {}
    for e in kept_extractions:
        kept_sources[e.source_type] = kept_sources.get(e.source_type, 0) + 1
    summary.update({
        "kept": len(kept),
        "by_decision": by_decision,
        "by_source": kept_sources,
        "kept_lengths": sorted(e.length for e in kept_extractions),
    })

    notes: List[str] = []
    if len(kept_sources) > 1:
        notes.append(
            "the kept set mixes two definitions of the polymerase ("
            + ", ".join(f"{k}: {v}" for k, v in sorted(kept_sources.items()))
            + "); a mature chain and a catalytic domain differ in length. "
            "Use prefer: core for one uniform definition.")
    if records and not kept:
        notes.append(
            "nothing was kept. Either the polyproteins carry no polymerase "
            "annotation of the kind requested, or length_range excludes "
            f"everything (statuses: {summary['by_status']}).")
    elif records and len(kept) < 0.25 * len(records):
        notes.append(
            f"only {len(kept)} of {len(records)} records yielded a polymerase. "
            "Many of the rest are partial polyproteins with no polymerase in "
            "them, but a family can also simply lack the domain annotation: "
            "the annotated subset is not a random sample.")
    return ExtractionResult(extractions=extractions, kept=kept, audit_rows=rows,
                            summary=summary, notes=notes)


def merge_reference(standalone: Sequence[FastaRecord],
                    extracted: Sequence[FastaRecord],
                    combine: str = "add") -> List[FastaRecord]:
    """The final reference set.

    ``add`` keeps every record deposited as the mature protein, then appends
    extracted ones whose sequence is not already present. ``only`` returns the
    extracted records alone.
    """
    if combine not in COMBINE:
        raise ConfigError(f"combine {combine!r} must be one of {list(COMBINE)}")
    if combine == "only":
        return list(extracted)
    seen = {r.seq for r in standalone}
    merged = list(standalone)
    for record in extracted:
        if record.seq not in seen:
            seen.add(record.seq)
            merged.append(record)
    return merged


def is_extracted_id(identifier: str) -> bool:
    """True for an id made by :func:`genpept.region_id` (``ACC_start-end``)."""
    import re
    return re.search(r"_\d+-\d+$", identifier or "") is not None


def coverage_report(records: Sequence[PolyproteinRecord],
                    settings: ExtractionSettings, *,
                    full_length_aa: int) -> Dict[str, object]:
    """How well the annotation covers a sample, split by record completeness.

    A fragment of a genome has no polymerase to find, so coverage over *all*
    records understates the annotation. Splitting at ``full_length_aa`` separates
    "the family lacks the annotation" from "this record is a fragment".
    """
    extractions = extract_all(records, prefer=settings.prefer,
                              mature_names=settings.mature_names,
                              margin=settings.margin)

    def stats(rows):
        ok = [e for _, e in rows if e.ok and e.motifs_inside >= settings.min_motifs]
        lengths = sorted(e.length for e in ok)
        return {"records": len(rows), "extracted": len(ok),
                "coverage": (len(ok) / len(rows)) if rows else None,
                "lengths": lengths}

    pairs = list(zip(records, extractions))
    full = stats([(r, e) for r, e in pairs if len(r.sequence) >= full_length_aa])
    short = stats([(r, e) for r, e in pairs if len(r.sequence) < full_length_aa])

    suggested = None
    if full["lengths"]:
        lo, hi = full["lengths"][0], full["lengths"][-1]
        # Loose on purpose. A percentile would have excluded 17% of valid
        # Picornaviridae cores, which are simply defined shorter by another CDD
        # model; min_motifs is the completeness guard, this is a sanity range.
        suggested = [int(lo * 0.9) // 10 * 10, -(-int(hi * 1.05) // 10) * 10]
    return {"full_length_aa": full_length_aa, "full_length": full,
            "shorter": short, "suggested_length_range": suggested}
