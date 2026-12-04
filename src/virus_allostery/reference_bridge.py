"""The bridge between the palmcore and the polymerase numbering spaces.

A palmcore model and a complex model are two different proteins.  The palmcore
is a domain cut out of the polymerase, and the cut is not a constant shift.
Steps 010, 011 and 013 each carried their own copy of

    polymerase_resnum = rdrp_start + (core_resnum - core_start)

which is exact only when the pairwise alignment between the two is a single
ungapped block.  Measured on the 2026-11 Caliciviridae run, **102 of 199 pairs
(51%) are not**: they carry up to 23 blocks, and the shift then misnumbers
25,703 of the 68,058 palmcore residues in the aligned span (37.8%) -- median
displacement 2, maximum 50 -- while inventing a number for a further 1,452
(2.1%) that the aligner matched to nothing at all.  Because step 011 intersected the
two sets in that fabricated residue-number space, the residues it reported as
"pocket-lining in both model sets" were in general not the same residues.

Nothing is projected any more.

Every pocket residue is counted in the column space of the MSA that its own
model belongs to -- which costs nothing, because a model's residue number *is*
its 1-based position in the sequence the MSA holds for it (verified against
fpocket's own RESNAME on every pocket residue of a run; see
``tests/test_reference_bridge.py``).  The two column spaces are joined through
one explicit bridge, built from the reference pair's own Smith-Waterman blocks,
which step 009 now records in ``pairwise_blocks.csv``:

    palmcore model residue
      --(that model's row in the palmcore MSA)-->   palm column
      --(reference palmcore's row)-->               reference palmcore position
      --(step 009 blocks for the reference pair)--> reference polymerase position
      --(reference polymerase's row)-->             rdrp column
                                                        ^
    complex model residue --(that model's row in the rdrp MSA)--+

Residue *numbers* are produced only at the very end, from the reference
polymerase's numbering frame.  A number in the output therefore always names a
residue of the reference polymerase and never a position in some other protein
that happened to share an integer with it.

One pair, not a consensus of all pairs.  Averaging the 199 pairwise block maps
into a consensus bridge was measured and rejected: the pairs disagree about
where the palmcore starts often enough that the consensus is not monotonic,
and a non-monotonic bridge maps two palm columns onto one rdrp column, which
silently merges unrelated residues.  The reference pair is the one pair the
rest of the pipeline already treats as authoritative for numbering.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Sequence, Tuple

from .errors import ValidationError
from .util import get_logger, read_table

log = get_logger(__name__)

BLOCK_FIELDS = ["sotu_id", "matched_id", "block",
                "core_start", "core_end", "rdrp_start", "rdrp_end"]


@dataclass(frozen=True)
class Block:
    """One ungapped run of the pairwise alignment, 1-based and inclusive."""

    core_start: int
    core_end: int
    rdrp_start: int
    rdrp_end: int

    def __post_init__(self) -> None:
        if self.core_end - self.core_start != self.rdrp_end - self.rdrp_start:
            raise ValidationError(
                f"block {self.core_start}-{self.core_end} / "
                f"{self.rdrp_start}-{self.rdrp_end} is not ungapped: the two "
                "sides have different lengths"
            )

    @property
    def length(self) -> int:
        return self.core_end - self.core_start + 1


def blocks_from_aligned(query_blocks, target_blocks) -> List[Block]:
    """Biopython's 0-based half-open ``Alignment.aligned`` -> 1-based Blocks."""
    out: List[Block] = []
    for (q_start, q_end), (t_start, t_end) in zip(query_blocks, target_blocks):
        out.append(Block(core_start=int(q_start) + 1, core_end=int(q_end),
                         rdrp_start=int(t_start) + 1, rdrp_end=int(t_end)))
    return out


def blocks_to_rows(sotu_id: str, matched_id: str,
                   blocks: Sequence[Block]) -> List[Dict]:
    return [{"sotu_id": sotu_id, "matched_id": matched_id, "block": i + 1,
             "core_start": b.core_start, "core_end": b.core_end,
             "rdrp_start": b.rdrp_start, "rdrp_end": b.rdrp_end}
            for i, b in enumerate(blocks)]


def load_blocks(path: Path) -> Dict[Tuple[str, str], List[Block]]:
    """``pairwise_blocks.csv`` -> (sotu_id, matched_id) -> blocks, in order."""
    out: Dict[Tuple[str, str], List[Block]] = {}
    for row in read_table(path):
        key = ((row.get("sotu_id") or "").strip(),
               (row.get("matched_id") or "").strip())
        if not key[0] or not key[1]:
            continue
        try:
            block = Block(core_start=int(row["core_start"]),
                          core_end=int(row["core_end"]),
                          rdrp_start=int(row["rdrp_start"]),
                          rdrp_end=int(row["rdrp_end"]))
        except (KeyError, TypeError, ValueError) as exc:
            raise ValidationError(
                f"{path.name} has a malformed block for {key[0]} vs {key[1]}: {exc}"
            ) from exc
        out.setdefault(key, []).append(block)
    for key, blocks in out.items():
        blocks.sort(key=lambda b: b.core_start)
        for earlier, later in zip(blocks, blocks[1:]):
            if later.core_start <= earlier.core_end or later.rdrp_start <= earlier.rdrp_end:
                raise ValidationError(
                    f"{path.name}: the blocks for {key[0]} vs {key[1]} overlap or "
                    "run backwards; a pairwise alignment's blocks must be strictly "
                    "increasing on both sides"
                )
    return out


def core_to_rdrp_positions(blocks: Iterable[Block]) -> Dict[int, int]:
    """Palmcore position -> polymerase position, for the aligned residues only.

    A palmcore residue that the alignment did not place has no entry.  That is
    the point: the affine formula gave every residue an answer, including the
    ones the aligner refused to match.
    """
    out: Dict[int, int] = {}
    for block in blocks:
        for k in range(block.length):
            out[block.core_start + k] = block.rdrp_start + k
    return out


class ReferenceBridge:
    """Palm MSA column <-> rdrp MSA column, through the reference pair.

    ``palm_to_rdrp`` is partial in both directions by construction: a palm
    column whose reference residue is a gap, or whose reference residue the
    pairwise alignment left unmatched, has no polymerase counterpart at all.
    Such a column is reported, never guessed at.
    """

    def __init__(self, *, palm_to_rdrp: Dict[int, int],
                 rdrp_column_to_position: Dict[int, int],
                 palm_reference_id: str, rdrp_reference_id: str,
                 n_reference_core_positions: int, n_bridged: int):
        self.palm_to_rdrp = dict(palm_to_rdrp)
        self.rdrp_to_palm = {v: k for k, v in self.palm_to_rdrp.items()}
        self.rdrp_column_to_position = dict(rdrp_column_to_position)
        self.palm_reference_id = palm_reference_id
        self.rdrp_reference_id = rdrp_reference_id
        self.n_reference_core_positions = n_reference_core_positions
        self.n_bridged = n_bridged
        self._check_monotonic()

    def _check_monotonic(self) -> None:
        """A bridge that is not strictly increasing merges unrelated residues."""
        pairs = sorted(self.palm_to_rdrp.items())
        for (_, earlier), (palm, later) in zip(pairs, pairs[1:]):
            if later <= earlier:
                raise ValidationError(
                    "the reference bridge is not monotonic: palm column "
                    f"{palm} maps to rdrp column {later}, which is not after "
                    f"{earlier}. Two palmcore residues would be counted as one "
                    "polymerase residue."
                )
        if len(set(self.palm_to_rdrp.values())) != len(self.palm_to_rdrp):
            raise ValidationError(
                "the reference bridge maps two palm columns onto one rdrp column"
            )

    def rdrp_column_for_palm(self, palm_column: int) -> Optional[int]:
        return self.palm_to_rdrp.get(palm_column)

    def describe(self) -> str:
        return (f"{self.palm_reference_id} -> {self.rdrp_reference_id}: "
                f"{self.n_bridged} of {self.n_reference_core_positions} reference "
                "palmcore positions reach the polymerase")


def build_bridge(*, palm_alignment, rdrp_alignment, blocks_path: Path,
                 palm_reference_id: str, rdrp_reference_id: str) -> ReferenceBridge:
    """Compose the four maps into one palm-column -> rdrp-column bridge."""
    blocks = load_blocks(blocks_path)
    key = (palm_reference_id, rdrp_reference_id)
    pair_blocks = blocks.get(key)
    if not pair_blocks:
        available = sorted({k[0] for k in blocks})[:5]
        raise ValidationError(
            f"{blocks_path.name} has no pairwise alignment for the reference pair "
            f"{palm_reference_id} vs {rdrp_reference_id}. Step 009 aligns each "
            "palmcore to the polymerase step 002 matched it to; the reference "
            "palmcore and the reference polymerase must be such a pair. "
            f"Palmcores present: {available}..."
        )

    core_to_rdrp = core_to_rdrp_positions(pair_blocks)
    palm_position_to_column = palm_alignment.position_to_column(palm_reference_id)
    rdrp_position_to_column = rdrp_alignment.position_to_column(rdrp_reference_id)

    palm_to_rdrp: Dict[int, int] = {}
    for core_position, palm_column in palm_position_to_column.items():
        rdrp_position = core_to_rdrp.get(core_position)
        if rdrp_position is None:
            continue
        rdrp_column = rdrp_position_to_column.get(rdrp_position)
        if rdrp_column is None:
            continue
        palm_to_rdrp[palm_column] = rdrp_column

    if not palm_to_rdrp:
        raise ValidationError(
            f"the reference bridge is empty: none of the {len(core_to_rdrp)} "
            f"aligned positions of {palm_reference_id} reaches a column of "
            f"{rdrp_reference_id}. The MSAs and {blocks_path.name} disagree "
            "about the reference sequences."
        )

    bridge = ReferenceBridge(
        palm_to_rdrp=palm_to_rdrp,
        rdrp_column_to_position={c: p for p, c in rdrp_position_to_column.items()},
        palm_reference_id=palm_reference_id,
        rdrp_reference_id=rdrp_reference_id,
        n_reference_core_positions=len(palm_position_to_column),
        n_bridged=len(palm_to_rdrp),
    )
    log.info("reference bridge: %s", bridge.describe())
    return bridge
