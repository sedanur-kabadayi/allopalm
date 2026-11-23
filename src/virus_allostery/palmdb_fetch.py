"""Pulling one family's palmcores out of the PalmDB release tarball.

PalmDB publishes palmcore sequences only inside ``palmdb.current.tar.gz``
(4.94 GB), as ``<release>/palmcore/<source>.palmcore.faa`` -- 11 million
sequences, of which a family needs a few hundred.  Unpacking and concatenating
them (what the original step 001 did) needs tens of GB of disk and then a
FASTA nobody can open.  This reads the tarball as a stream and keeps only the
wanted ids, so the full archive is downloaded once and never stored.

Which ids are wanted is decided by step 001's own rule (the first source id per
sOTU in ``label_sotu.tsv``), reused from :mod:`s001_palmcore`, so the file this
writes is exactly what step 001 would have picked from the full FASTA.
"""

from __future__ import annotations

import re
import tarfile
from typing import Callable, Dict, Iterable, List, Optional, Set, Tuple

from .errors import ValidationError
from .util import get_logger

log = get_logger("palmdb_fetch")

PALMCORE_MEMBER = re.compile(r"(?:^|/)palmcore/[^/]+\.palmcore\.faa$")


class CountingReader:
    """File-like wrapper that counts bytes read, for a progress line."""

    def __init__(self, raw, callback: Optional[Callable[[int], None]] = None,
                 every: int = 64 << 20):
        self.raw, self.callback, self.every = raw, callback, every
        self.count = 0
        self._next = every

    def read(self, size: int = -1) -> bytes:
        data = self.raw.read(size)
        self.count += len(data)
        if self.callback and self.count >= self._next:
            self.callback(self.count)
            self._next = self.count + self.every
        return data


def _scan_fasta(handle, wanted: Set[str], found: Dict[str, str]) -> None:
    """Add the wanted records of one FASTA stream to ``found``.

    Only the sequence lines of wanted records are kept; everything else is read
    and dropped, so memory stays flat across gigabytes of input.
    """
    current: Optional[str] = None
    parts: List[bytes] = []

    def flush():
        if current is not None:
            found.setdefault(current, b"".join(parts).decode("ascii", "replace"))

    for raw in handle:
        if raw.startswith(b">"):
            flush()
            tokens = raw[1:].split(None, 1)
            identifier = tokens[0].decode("ascii", "replace") if tokens else ""
            current = identifier if identifier in wanted and identifier not in found else None
            parts = []
        elif current is not None:
            parts.append(raw.strip())
    flush()


def stream_palmcores(fileobj, wanted: Iterable[str], *,
                     progress: Optional[Callable[[str, int, int], None]] = None
                     ) -> Tuple[Dict[str, str], List[str]]:
    """Read a ``.tar.gz`` stream; return ``({id: sequence}, members_scanned)``.

    Stops as soon as every wanted id has been found, which can save most of the
    download when the sequences sit in an early member.
    """
    wanted_set = set(wanted)
    if not wanted_set:
        raise ValidationError("no palmcore ids were requested")
    found: Dict[str, str] = {}
    scanned: List[str] = []
    with tarfile.open(fileobj=fileobj, mode="r|gz") as tar:
        for member in tar:
            if not member.isfile() or not PALMCORE_MEMBER.search(member.name):
                continue
            scanned.append(member.name)
            before = len(found)
            handle = tar.extractfile(member)
            if handle is not None:
                _scan_fasta(handle, wanted_set, found)
            if progress:
                progress(member.name, len(found) - before, len(found))
            if len(found) == len(wanted_set):
                break
    return found, scanned


def wanted_accessions(config, paths) -> Tuple[Dict[str, str], List[str]]:
    """``({sotu: source id}, sOTUs absent from label_sotu.tsv)`` by step 001's rule."""
    from .s001_palmcore import first_occurrence, listed_sotus
    label = paths.resolve(config.require("taxon.palmdb_filter.label_sotu_tsv"))
    if not label.exists():
        raise ValidationError(
            f"{label} does not exist; fetch it first: python scripts/fetch_palmdb.py")
    targets = set(listed_sotus(config, paths))
    representatives = first_occurrence(label, targets)
    return representatives, sorted(targets - set(representatives))
