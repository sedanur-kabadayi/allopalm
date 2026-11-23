"""Cross-check a curated sOTU list against PalmDB's taxonomy labels.

PalmDB ships ``u_tax.tsv``: one row per unique palmprint with its phylum,
class, order, family, genus and species.  That is **not** a way to *select*
sOTUs.  The labels are partial -- for Serratus-derived palmprints they are
predicted from a 40%-identity consensus rather than taken from NCBI -- and the
file only covers the sOTUs that existed in its release, so a family filter
cannot see ones added since.  (Mind the units: ``u_tax.tsv`` labels unique
palmprints, which are not the same thing as the sOTU representatives a list
holds.)

It is a good way to *check* a list.  Each id lands in one of four buckets:

``agree``
    PalmDB labels it with the expected taxon.
``conflict``
    PalmDB labels it with a *different* taxon.  This is the one that matters:
    a mistyped id, or a list built for the wrong family.
``unlabelled``
    PalmDB knows the id but has no label at that rank (``.``).  Common for
    environmental palmprints; not evidence of a problem.
``not_found``
    The id is not in this taxonomy file at all.  Usually a release mismatch
    between the taxonomy file and the one the ids came from; the check cannot
    say anything about these.

Only ``conflict`` is a finding.  The other two are reported so a high count is
visible, not hidden.
"""

from __future__ import annotations

import csv
from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, Iterable, List, Optional

from .errors import ConfigError, PipelineError, ValidationError
from .util import get_logger

log = get_logger("palmdb_taxonomy")

RANKS = ("phylum", "class", "order", "family", "genus", "species")
LABEL_COLUMN = "Label"
UNASSIGNED = {"", "."}

AGREE, CONFLICT, UNLABELLED, NOT_FOUND = "agree", "conflict", "unlabelled", "not_found"
STATUSES = (AGREE, CONFLICT, UNLABELLED, NOT_FOUND)


CHECK_MODES = ("warn", "error", "off")


def normalise_mode(value) -> str:
    """The check mode as a string, tolerating YAML's boolean coercion.

    YAML 1.1 reads an unquoted ``off`` / ``no`` as False and ``on`` / ``yes`` as
    True, so ``taxonomy_check: off`` arrives here as the boolean False.  Treat
    False as "off" and True as "warn" rather than rejecting what the user
    plainly meant.
    """
    if value is False:
        return "off"
    if value is True:
        return "warn"
    return str(value)


def load_taxonomy(path, *, rank: str = "family") -> Dict[str, str]:
    """``{palmprint label: taxon at <rank>}`` from a PalmDB ``u_tax.tsv``."""
    if rank not in RANKS:
        raise ConfigError(f"rank {rank!r} must be one of {list(RANKS)}")
    path = Path(path)
    if not path.exists():
        raise PipelineError(f"PalmDB taxonomy file not found: {path}")

    with open(path, newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        header = [(name or "").strip() for name in (reader.fieldnames or [])]
        missing = [c for c in (LABEL_COLUMN, rank) if c not in header]
        if missing:
            raise ValidationError(
                f"{path} is missing column(s) {missing}; found {header}. "
                "Expected PalmDB's u_tax.tsv (Label, phylum, class, order, "
                "family, genus, species)."
            )
        taxonomy = {(row[LABEL_COLUMN] or "").strip(): (row[rank] or "").strip()
                    for row in reader}

    if not taxonomy:
        raise ValidationError(f"{path} contains no rows")
    return taxonomy


@dataclass
class TaxonomyCheck:
    expected: str
    rank: str
    status: Dict[str, str] = field(default_factory=dict)      # id -> bucket
    observed: Dict[str, str] = field(default_factory=dict)    # id -> label seen
    n_labels: int = 0                                          # size of the taxonomy

    def ids(self, bucket: str) -> List[str]:
        return [i for i, s in self.status.items() if s == bucket]

    @property
    def conflicts(self) -> List[str]:
        return self.ids(CONFLICT)

    def counts(self) -> Dict[str, int]:
        return {b: len(self.ids(b)) for b in STATUSES}

    def summary_lines(self) -> List[str]:
        counts = self.counts()
        total = len(self.status)
        lines = [f"{total} ids checked against PalmDB {self.rank} labels "
                 f"(expected {self.expected!r}; taxonomy has {self.n_labels:,} labels)"]
        for bucket in STATUSES:
            lines.append(f"  {bucket:<11} {counts[bucket]:>5}")
        if counts[CONFLICT]:
            lines.append("conflicts:")
            for sid in self.conflicts:
                lines.append(f"  {sid:<12} labelled {self.observed[sid]!r}")
        if counts[NOT_FOUND] and counts[NOT_FOUND] >= 0.5 * max(total, 1):
            lines.append(
                "NOTE: most ids are not in this taxonomy file, so the check says "
                "almost nothing. That usually means the file is from a different "
                "PalmDB release than the ids."
            )
        return lines

    def rows(self) -> List[Dict]:
        return [{"id": i, "status": self.status[i],
                 f"palmdb_{self.rank}": self.observed.get(i, "")}
                for i in self.status]


def check_ids(ids: Iterable[str], taxonomy: Dict[str, str], *, expected: str,
              rank: str = "family") -> TaxonomyCheck:
    """Classify every id.  Pure: no IO, no state."""
    want = (expected or "").strip().lower()
    if not want:
        raise ConfigError("an expected taxon is required to check against")

    result = TaxonomyCheck(expected=expected, rank=rank, n_labels=len(taxonomy))
    for raw in ids:
        sid = raw.strip()
        if not sid or sid in result.status:
            continue
        if sid not in taxonomy:
            result.status[sid] = NOT_FOUND
            continue
        label = taxonomy[sid]
        result.observed[sid] = label
        if label in UNASSIGNED:
            result.status[sid] = UNLABELLED
        elif label.lower() == want:
            result.status[sid] = AGREE
        else:
            result.status[sid] = CONFLICT
    return result
