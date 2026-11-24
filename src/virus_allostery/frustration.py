"""Loading and validating a FrustrAI-Seq per-residue table.

Two things are checked on load, because both failures are silent and both make
every number downstream wrong:

1.  **The class mapping.**  ``frustration_class`` is documented as
    0 = highly frustrated, 1 = neutral, 2 = minimally frustrated.  That is
    checked against the frustration index itself rather than trusted: under the
    usual convention a more negative index is more frustrated, so the mean
    index must increase from class 0 to class 2.  If the ordering disagrees,
    the labels are probably inverted and the step aborts.

2.  **The residue mapping.**  Concatenating the ``residue`` column for one id
    must reproduce that sequence exactly.  If it does not, the per-residue
    mapping is off by an unknown amount.
"""

from __future__ import annotations

import csv
from collections import defaultdict
from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, List, Mapping, Optional, Sequence

from .errors import PipelineError, ValidationError
from .util import get_logger

log = get_logger("frustration")

REQUIRED_COLUMNS = {"id", "residue", "frustration_index", "frustration_class"}

HIGHLY, NEUTRAL, MINIMALLY = 0, 1, 2


@dataclass
class ResidueFrustration:
    id: str
    position: int          # 1-based position within that sequence
    residue: str
    index: float
    frustration_class: int
    surprisal: Optional[float] = None

    @property
    def is_highly_frustrated(self) -> bool:
        return self.frustration_class == HIGHLY


@dataclass
class FrustrationTable:
    by_id: Dict[str, List[ResidueFrustration]] = field(default_factory=dict)
    source: Optional[Path] = None

    def __len__(self) -> int:
        return sum(len(v) for v in self.by_id.values())

    @property
    def ids(self) -> List[str]:
        return list(self.by_id)

    def sequence_of(self, seq_id: str) -> str:
        return "".join(r.residue for r in self.by_id.get(seq_id, []))

    def at(self, seq_id: str, position: int) -> Optional[ResidueFrustration]:
        residues = self.by_id.get(seq_id)
        if not residues or not 1 <= position <= len(residues):
            return None
        return residues[position - 1]


def load_frustration_csv(path, *, lower_is_more_frustrated: bool = True) -> FrustrationTable:
    path = Path(path)
    if not path.exists():
        raise PipelineError(
            f"frustration CSV not found: {path}\n"
            "  Set frustration.csv to the FrustrAI-Seq per-residue output "
            "(id,residue,frustration_index,frustration_class,surprisal)."
        )

    with open(path, newline="") as fh:
        reader = csv.DictReader(fh)
        if reader.fieldnames is None:
            raise ValidationError(f"{path} has no header row")
        header = {(name or "").strip() for name in reader.fieldnames}
        missing = REQUIRED_COLUMNS - header
        if missing:
            raise ValidationError(
                f"{path} is missing required column(s): {sorted(missing)}. "
                f"Found: {sorted(header)}"
            )
        rows = [{(k or "").strip(): (v or "").strip() for k, v in row.items()}
                for row in reader]

    if not rows:
        raise ValidationError(f"{path} contains no data rows")

    by_id: Dict[str, List[ResidueFrustration]] = defaultdict(list)
    for lineno, row in enumerate(rows, start=2):
        seq_id = row.get("id", "")
        if not seq_id:
            continue
        try:
            index = float(row["frustration_index"])
            frustration_class = int(float(row["frustration_class"]))
        except (KeyError, TypeError, ValueError) as exc:
            raise ValidationError(
                f"{path}:{lineno}: cannot read frustration_index / "
                f"frustration_class ({exc})"
            ) from None
        surprisal = None
        if row.get("surprisal"):
            try:
                surprisal = float(row["surprisal"])
            except ValueError:
                surprisal = None
        residue = (row.get("residue") or "").strip().upper()
        if len(residue) != 1:
            raise ValidationError(
                f"{path}:{lineno}: residue {residue!r} is not a single "
                "one-letter amino acid code"
            )
        position = len(by_id[seq_id]) + 1
        by_id[seq_id].append(ResidueFrustration(
            id=seq_id, position=position, residue=residue, index=index,
            frustration_class=frustration_class, surprisal=surprisal,
        ))

    table = FrustrationTable(by_id=dict(by_id), source=path)
    log.info("frustration: %d residues across %d sequences from %s",
             len(table), len(table.by_id), path.name)
    verify_class_mapping(table, lower_is_more_frustrated=lower_is_more_frustrated)
    return table


def verify_class_mapping(table: FrustrationTable, *,
                         lower_is_more_frustrated: bool = True) -> Dict[int, float]:
    """Check the documented class labels against the index distribution."""
    sums: Dict[int, float] = defaultdict(float)
    counts: Dict[int, int] = defaultdict(int)
    for residues in table.by_id.values():
        for residue in residues:
            sums[residue.frustration_class] += residue.index
            counts[residue.frustration_class] += 1

    unexpected = sorted(set(counts) - {HIGHLY, NEUTRAL, MINIMALLY})
    if unexpected:
        raise ValidationError(
            f"frustration_class holds unexpected value(s) {unexpected}; "
            "expected 0 (highly), 1 (neutral), 2 (minimally)"
        )

    means = {cls: sums[cls] / counts[cls] for cls in counts}
    log.info("frustration index by class: %s",
             ", ".join(f"{cls}={means[cls]:.3f} (n={counts[cls]})"
                       for cls in sorted(means)))

    present = sorted(means)
    if len(present) < 2:
        log.warning("only class %s is present; cannot verify the class mapping",
                    present)
        return means

    ordered = [means[cls] for cls in present]
    ascending = all(a < b for a, b in zip(ordered, ordered[1:]))
    descending = all(a > b for a, b in zip(ordered, ordered[1:]))

    expected_ascending = lower_is_more_frustrated
    if expected_ascending and ascending:
        return means
    if (not expected_ascending) and descending:
        return means

    direction = ("more negative" if lower_is_more_frustrated else "more positive")
    raise ValidationError(
        "the frustration class labels do not agree with the frustration index.\n"
        f"  Mean index per class: "
        f"{', '.join(f'{c}={means[c]:.3f}' for c in present)}\n"
        f"  With 0 = highly frustrated and a {direction} index meaning more "
        "frustrated, the means should be ordered "
        f"{'increasing' if expected_ascending else 'decreasing'} from class 0.\n"
        "  Either the classes are inverted in this file, or set "
        "frustration.index_direction to the other value. Refusing to continue: "
        "every per-column percentage would be inverted."
    )


def validate_against_sequences(table: FrustrationTable,
                               sequences: Mapping[str, str],
                               *, require_all: bool = False) -> List[str]:
    """Concatenated residues must reproduce each sequence exactly.

    Returns the ids present in both.  Raises on any mismatch.
    """
    shared = [seq_id for seq_id in table.ids if seq_id in sequences]
    if not shared:
        raise ValidationError(
            "no id in the frustration table matches a sequence in the alignment.\n"
            f"  frustration ids (first 5): {table.ids[:5]}\n"
            f"  alignment ids (first 5):   {list(sequences)[:5]}"
        )

    problems: List[str] = []
    for seq_id in shared:
        expected = sequences[seq_id].upper()
        found = table.sequence_of(seq_id)
        if found == expected:
            continue
        if len(found) != len(expected):
            problems.append(
                f"{seq_id}: frustration table has {len(found)} residues, "
                f"the sequence has {len(expected)}"
            )
            continue
        first = next(i for i, (a, b) in enumerate(zip(found, expected)) if a != b)
        problems.append(
            f"{seq_id}: first mismatch at position {first + 1} "
            f"(table {found[first]!r}, sequence {expected[first]!r})"
        )

    if problems:
        shown = "\n    ".join(problems[:8])
        more = "" if len(problems) <= 8 else f"\n    ... and {len(problems) - 8} more"
        raise ValidationError(
            f"the frustration table does not reproduce {len(problems)} of "
            f"{len(shared)} sequence(s):\n    {shown}{more}\n"
            "  The per-residue mapping is off by an unknown amount, so every "
            "number downstream would be wrong."
        )

    missing = [seq_id for seq_id in sequences if seq_id not in table.by_id]
    if missing:
        message = (f"{len(missing)} of {len(sequences)} aligned sequences have no "
                   f"frustration data (e.g. {missing[:5]})")
        if require_all:
            raise ValidationError(message)
        log.warning("%s; percentages are over the sequences that have it", message)

    log.info("frustration table validated against %d sequence(s)", len(shared))
    return shared
