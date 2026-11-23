"""Alignment helpers shared by steps 011 and 013.

The rule that matters here, and the one the frustration step depends on:
**a gap is missing data, not a deletion.**  Every per-column statistic is
computed over the sequences that actually *cover* the column, and the coverage
is carried alongside the statistic so a 52-of-72 column is never read as
72-of-72.
"""

from __future__ import annotations

from collections import Counter
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

from .errors import ValidationError
from .util import read_fasta

GAP_CHARS = set("-.")


@dataclass
class ColumnStats:
    index: int                 # 0-based alignment column
    consensus: str             # most common residue among covering sequences
    identity_pct: float        # % of covering sequences carrying it
    coverage: int              # sequences with a residue here
    n_sequences: int           # sequences in the alignment
    counts: Counter

    @property
    def coverage_pct(self) -> float:
        if not self.n_sequences:
            return 0.0
        return round(self.coverage / self.n_sequences * 100, 1)

    @property
    def is_invariant(self) -> bool:
        """Every covering sequence carries the same residue."""
        return self.coverage > 0 and self.identity_pct >= 100.0


class Alignment:
    def __init__(self, ids: Sequence[str], seqs: Dict[str, str]):
        self.ids = list(ids)
        self.seqs = dict(seqs)
        lengths = {len(s) for s in self.seqs.values()}
        if len(lengths) > 1:
            raise ValidationError(
                f"not an alignment: {len(lengths)} different sequence lengths "
                f"({sorted(lengths)[:5]})"
            )
        self.ncols = lengths.pop() if lengths else 0

    def __len__(self) -> int:
        return len(self.ids)

    @classmethod
    def load(cls, path) -> "Alignment":
        records = read_fasta(path)
        if not records:
            raise ValidationError(f"{path} contains no sequences")
        seqs: Dict[str, str] = {}
        for record in records:
            if record.id in seqs:
                raise ValidationError(f"{path}: duplicate sequence id {record.id!r}")
            seqs[record.id] = record.seq.upper()
        return cls([r.id for r in records], seqs)

    def covering(self, index: int) -> List[Tuple[str, str]]:
        """(id, residue) for every sequence with a residue at this column."""
        out = []
        for seq_id in self.ids:
            char = self.seqs[seq_id][index]
            if char not in GAP_CHARS:
                out.append((seq_id, char))
        return out

    def column_stats(self, index: int) -> ColumnStats:
        covering = self.covering(index)
        counts = Counter(aa for _, aa in covering)
        if counts:
            consensus, top = counts.most_common(1)[0]
            identity = round(top / len(covering) * 100, 1)
        else:
            consensus, identity = "-", 0.0
        return ColumnStats(
            index=index,
            consensus=consensus,
            identity_pct=identity,
            coverage=len(covering),
            n_sequences=len(self.ids),
            counts=counts,
        )

    def all_column_stats(self) -> List[ColumnStats]:
        return [self.column_stats(i) for i in range(self.ncols)]

    def ungapped(self, seq_id: str) -> str:
        return "".join(c for c in self.seqs[seq_id] if c not in GAP_CHARS)

    def position_to_column(self, seq_id: str) -> Dict[int, int]:
        """1-based position within the ungapped sequence -> 0-based column."""
        if seq_id not in self.seqs:
            raise ValidationError(
                f"sequence {seq_id!r} is not in this alignment "
                f"({len(self.ids)} sequences; first few: {self.ids[:5]})"
            )
        mapping: Dict[int, int] = {}
        position = 0
        for index, char in enumerate(self.seqs[seq_id]):
            if char not in GAP_CHARS:
                position += 1
                mapping[position] = index
        return mapping

    def column_to_position(self, seq_id: str) -> Dict[int, int]:
        return {column: position
                for position, column in self.position_to_column(seq_id).items()}

    def resnum_to_column(self, seq_id: str, frame) -> Dict[int, int]:
        """Residue number (via a NumberingFrame) -> 0-based column."""
        position_map = self.position_to_column(seq_id)
        return {frame.resnum(position - 1): column
                for position, column in position_map.items()}


def information_content(stats: ColumnStats, *, alphabet_size: int = 20) -> float:
    """Shannon information of a column, over covering sequences only.

    No pseudocount: logomaker's default adds a count to every amino acid, so an
    invariant column still shows phantom letters.  An invariant column here
    scores the full log2(20).
    """
    import math

    if not stats.coverage:
        return 0.0
    entropy = 0.0
    for count in stats.counts.values():
        p = count / stats.coverage
        if p > 0:
            entropy -= p * math.log2(p)
    return max(0.0, math.log2(alphabet_size) - entropy)
