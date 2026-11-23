"""Cutting a polymerase out of an annotated polyprotein.

Many viral polymerases are deposited at NCBI only as part of an uncleaved
polyprotein.  Aligning to find the boundary would be guesswork; the records
already say where it is.  Two kinds of annotation locate the polymerase, and
they are **not the same thing**:

``mat_peptide``
    The mature chain, as the depositor or RefSeq curators cut it
    (picornavirus ``3D``, 459 aa in rabovirus A1).  Present on some records
    only; none of the Hepeviridae, Astroviridae, Flaviviridae or Caliciviridae
    records inspected had one.

``Region`` (CDD)
    NCBI's conserved-domain annotation: "catalytic core domain of
    RNA-dependent RNA polymerase (RdRp)".  Present across all five families
    inspected, with family-specific names (``Hepeviridae_RdRp``,
    ``Flavivirus_RdRp``, ``ps-ssRNAv_RdRp-like``...).  This is the polymerase
    *domain*, shorter than the mature protein: 274 aa for Hepeviridae, 239 for
    Astroviridae, 566 for Flavivirus NS5 (whose mature chain is 900+ with the
    methyltransferase).

So the extracted sequence is only as comparable across records as the source
that supplied it, and every extraction records which source that was.  Mixing
the two inside one reference set is allowed but loud.

``Site`` features marking "conserved polymerase motif A/B/C" give an
independent check: the motifs must fall inside the region that was cut out.
"""

from __future__ import annotations

import io
import re
from dataclasses import dataclass, field
from typing import Dict, Iterable, List, Optional, Sequence

from .errors import ConfigError, ValidationError
from .util import FastaRecord, get_logger

log = get_logger("genpept")

PREFER = ("core", "mature", "mature_then_core")

#: The CDD wording for the polymerase catalytic domain.  Matched against a
#: Region's name and note.  Deliberately narrower than "polymerase": a Region
#: such as "DNA polymerase III, delta prime subunit" must not match.
CORE_RE = re.compile(
    r"RNA[- ](?:dependent|directed) RNA polymerase|RdRp|RdRP", re.IGNORECASE)

MOTIF_RE = re.compile(r"polymerase motif", re.IGNORECASE)


@dataclass
class Feature:
    type: str
    start: int            # 1-based inclusive
    end: int
    label: str            # product / region_name / note joined, for matching
    product: str = ""

    @property
    def length(self) -> int:
        return self.end - self.start + 1


@dataclass
class PolyproteinRecord:
    accession: str
    organism: str
    description: str
    sequence: str
    features: List[Feature] = field(default_factory=list)


@dataclass
class Extraction:
    accession: str
    organism: str
    polyprotein_length: int
    status: str                       # "ok" or the reason nothing was extracted
    source_type: str = ""             # "mat_peptide" or "Region"
    label: str = ""
    start: int = 0
    end: int = 0
    n_candidates: int = 0
    #: the annotated domain before any margin was added (equal to start/end
    #: when no margin applied); kept so the audit shows what was widened
    domain_start: int = 0
    domain_end: int = 0
    motifs_inside: int = 0
    motifs_total: int = 0
    warnings: List[str] = field(default_factory=list)
    sequence: str = ""

    @property
    def ok(self) -> bool:
        return self.status == "ok"

    @property
    def length(self) -> int:
        return self.end - self.start + 1 if self.ok else 0

    def to_row(self) -> Dict:
        return {
            "accession": self.accession, "organism": self.organism,
            "polyprotein_length": self.polyprotein_length, "status": self.status,
            "source_type": self.source_type, "label": self.label,
            "start": self.start or "", "end": self.end or "",
            "length": self.length or "", "domain_start": self.domain_start or "",
            "domain_end": self.domain_end or "", "n_candidates": self.n_candidates,
            "motifs_inside": self.motifs_inside, "motifs_total": self.motifs_total,
            "warnings": "; ".join(self.warnings),
        }



def region_id(accession: str, start: int, end: int) -> str:
    """An id safe to use as a filename and a ColabFold job name.

    Not ``acc/start-end``: that slash would make a subdirectory wherever an id
    becomes a path, and step 007 hands ids to ColabFold as job names.
    """
    return f"{accession}_{start}-{end}"


# --------------------------------------------------------------------------
# parsing
# --------------------------------------------------------------------------


def _label(qualifiers: Dict[str, List[str]]) -> str:
    parts = []
    for key in ("product", "region_name", "note", "name", "standard_name"):
        for value in qualifiers.get(key, []) or []:
            parts.append(" ".join(str(value).split()))
    return " | ".join(parts)


def parse_genpept(text: str) -> List[PolyproteinRecord]:
    """Records from NCBI GenPept (``efetch ... rettype=gp``) text."""
    from Bio import SeqIO

    records: List[PolyproteinRecord] = []
    for entry in SeqIO.parse(io.StringIO(text), "genbank"):
        features: List[Feature] = []
        for feat in entry.features:
            if feat.type in ("source", "CDS", "gene", "Protein"):
                continue
            try:
                start = int(feat.location.start) + 1
                end = int(feat.location.end)
            except (TypeError, ValueError):
                continue
            if end < start:
                continue
            features.append(Feature(
                type=feat.type, start=start, end=end,
                label=_label(feat.qualifiers),
                product=" ".join(feat.qualifiers.get("product", []) or [])))
        records.append(PolyproteinRecord(
            accession=entry.id,
            organism=str(entry.annotations.get("organism", "")).strip(),
            description=str(entry.description).strip(),
            sequence=str(entry.seq).upper(),
            features=features))
    return records


# --------------------------------------------------------------------------
# extraction
# --------------------------------------------------------------------------


def _has_token(text: str, name: str) -> bool:
    """``name`` as a whole token, case-insensitively.

    ``NS5`` must not match ``NS5A``, and ``3D`` must not match ``3DPol`` by
    accident of containing it; list both spellings when both are wanted.
    """
    pattern = rf"(?<![A-Za-z0-9]){re.escape(name)}(?![A-Za-z0-9])"
    return re.search(pattern, text, re.IGNORECASE) is not None


def _mature_candidates(record: PolyproteinRecord,
                       names: Sequence[str]) -> List[Feature]:
    """mat_peptide features naming the polymerase, best name first."""
    for name in names:
        hits = [f for f in record.features
                if f.type == "mat_peptide" and _has_token(f.label, name)]
        if hits:
            return hits
    return []


def _core_candidates(record: PolyproteinRecord) -> List[Feature]:
    return [f for f in record.features
            if f.type == "Region" and CORE_RE.search(f.label)]


def _motif_sites(record: PolyproteinRecord) -> List[Feature]:
    return [f for f in record.features
            if f.type == "Site" and MOTIF_RE.search(f.label)]


def _choose(candidates: List[Feature]) -> Feature:
    """The longest, earliest on a tie.

    Longest because a record can carry nested domains (a 396-aa RdRP_2 Region
    around a 160-aa catalytic core); the outer one is the polymerase and the
    inner one is a part of it.
    """
    return sorted(candidates, key=lambda f: (-f.length, f.start))[0]


def extract_polymerase(record: PolyproteinRecord, *, prefer: str = "core",
                       mature_names: Sequence[str] = (),
                       margin: Sequence[int] = (0, 0)) -> Extraction:
    """Locate and cut the polymerase out of one record.

    ``prefer``:
      ``core``              the CDD catalytic-domain Region, uniform across
                            families (default)
      ``mature``            a mat_peptide whose name is in ``mature_names``
      ``mature_then_core``  the mature chain where annotated, else the domain.
                            Mixes two different definitions of "the polymerase"
                            in one set; the audit records which each came from.

    ``margin`` is ``(n_terminal, c_terminal)`` residues added around a *domain*
    (``Region``) cut, clamped to the polyprotein. A CDD domain is shorter than
    the palmcore step 002 searches with, so an unwidened cut leaves the end of
    the palmcore with nothing to align to. A mature chain is already the whole
    protein and is never widened.
    """
    if prefer not in PREFER:
        raise ConfigError(f"prefer {prefer!r} must be one of {list(PREFER)}")
    if prefer in ("mature", "mature_then_core") and not mature_names:
        raise ConfigError(
            f"prefer={prefer!r} needs mature_names: which mat_peptide products "
            "count as the polymerase (e.g. ['3D', '3Dpol'])")

    result = Extraction(accession=record.accession, organism=record.organism,
                        polyprotein_length=len(record.sequence), status="")

    chosen: Optional[Feature] = None
    candidates: List[Feature] = []
    if prefer in ("mature", "mature_then_core"):
        candidates = _mature_candidates(record, mature_names)
        if candidates:
            chosen = _choose(candidates)
    if chosen is None and prefer in ("core", "mature_then_core"):
        candidates = _core_candidates(record)
        if candidates:
            chosen = _choose(candidates)

    if chosen is None:
        result.status = {
            "core": "no_core_region",
            "mature": "no_mature_peptide",
            "mature_then_core": "no_mature_peptide_or_core_region",
        }[prefer]
        return result

    if chosen.end > len(record.sequence):
        result.status = "feature_outside_sequence"
        result.warnings.append(
            f"{chosen.type} {chosen.start}-{chosen.end} runs past the "
            f"{len(record.sequence)}-aa sequence")
        return result

    margin_n, margin_c = (int(margin[0]), int(margin[1])) if margin else (0, 0)
    start, end = chosen.start, chosen.end
    if chosen.type == "Region" and (margin_n or margin_c):
        start = max(1, chosen.start - margin_n)
        end = min(len(record.sequence), chosen.end + margin_c)
        if (chosen.start - start, end - chosen.end) != (margin_n, margin_c):
            result.warnings.append(
                f"margin clamped by the polyprotein ends: widened by "
                f"{chosen.start - start} / {end - chosen.end} aa instead of "
                f"{margin_n} / {margin_c}")

    result.status = "ok"
    result.source_type = chosen.type
    result.label = chosen.label
    result.start, result.end = start, end
    result.domain_start, result.domain_end = chosen.start, chosen.end
    result.n_candidates = len(candidates)
    result.sequence = record.sequence[start - 1:end]

    sites = _motif_sites(record)
    result.motifs_total = len(sites)
    result.motifs_inside = sum(1 for s in sites
                               if s.start >= start and s.end <= end)
    if sites and result.motifs_inside < len(sites):
        outside = len(sites) - result.motifs_inside
        result.warnings.append(
            f"{outside} of {len(sites)} polymerase-motif sites fall outside the "
            "extracted region")
    if len(candidates) > 1:
        result.warnings.append(
            f"{len(candidates)} candidate features; took the longest")
    return result


def extract_all(records: Iterable[PolyproteinRecord], *, prefer: str = "core",
                mature_names: Sequence[str] = (),
                margin: Sequence[int] = (0, 0)) -> List[Extraction]:
    return [extract_polymerase(r, prefer=prefer, mature_names=mature_names,
                               margin=margin)
            for r in records]


def to_fasta_records(extractions: Iterable[Extraction]) -> List[FastaRecord]:
    """FASTA records for the successful extractions.

    The organism is kept as a trailing ``[bracket]``, which is what the
    reference-selection code reads.
    """
    out = []
    for e in extractions:
        if not e.ok:
            continue
        label = (e.label.split(" | ")[0] or e.source_type)[:60]
        description = f"{label} [{e.organism}]" if e.organism else label
        out.append(FastaRecord(id=region_id(e.accession, e.start, e.end),
                               description=description, seq=e.sequence))
    return out


def summarise(extractions: Sequence[Extraction]) -> Dict[str, object]:
    """Counts for reporting: how many, from which source, how long."""
    ok = [e for e in extractions if e.ok]
    by_status: Dict[str, int] = {}
    for e in extractions:
        by_status[e.status] = by_status.get(e.status, 0) + 1
    by_source: Dict[str, int] = {}
    for e in ok:
        by_source[e.source_type] = by_source.get(e.source_type, 0) + 1
    lengths = sorted(e.length for e in ok)
    return {
        "records": len(extractions),
        "extracted": len(ok),
        "by_status": by_status,
        "by_source": by_source,
        "lengths": lengths,
        "with_all_motifs_inside": sum(
            1 for e in ok if e.motifs_total and e.motifs_inside == e.motifs_total),
        "with_motifs_annotated": sum(1 for e in ok if e.motifs_total),
        "mixed_sources": len(by_source) > 1,
    }
