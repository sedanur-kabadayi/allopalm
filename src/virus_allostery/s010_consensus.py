"""s010 - Consensus pockets (fpocket n P2Rank).

Ported from ``010. Consensus Pockets``.  Same rule: keep a P2Rank pocket when
its probability clears ``pockets.min_probability`` and at least
``pockets.consensus_min_overlap`` of its residues also appear in some fpocket
pocket on the same structure.

Two constants became data:

* ``parts[0] == "D"`` (complex) and ``parts[0] == "A"`` (palmcore) were the
  chain letters the polymerase happened to occupy.  The chain now comes from
  ``chain_map.tsv``, which step 007 derives from the configured chain order --
  so ``partners: []`` producing a single chain A needs no code change.
* The palmcore-to-polymerase offset was ``resnum + rdrp_start - 1``, then
  ``rdrp_start + (resnum - core_start)``.  **Both were wrong**, and this step
  no longer projects anything.  An affine shift is exact only when the
  palmcore aligns to its polymerase in one ungapped block; 102 of 199
  Caliciviridae pairs do not, misnumbering 37.8% of the residues in the
  aligned span by a median of 2 and up to 50.  Each
  model's residues are now written in that model's own numbering, which is its
  1-based position in the sequence the MSA holds for it, and step 011 joins
  the two sets through the reference bridge instead.  See
  ``reference_bridge`` for why one bridge replaced three copies of a formula.

The ``space`` column says which numbering each row is in, so a table written
by this step can never be read as if it were in polymerase numbering.
"""

from __future__ import annotations

from collections import defaultdict
from typing import Dict, List, Optional, Set

from .errors import PipelineError, ValidationError
from .stepbase import StepPlan, StepResult, main_for
from .steps import step_by_number
from .util import get_logger, read_table, write_table

SPEC = step_by_number(10)
log = get_logger(SPEC.module)

IN_FPOCKET = "fpocket_residues.csv"
IN_P2RANK = "p2rank_residues.csv"
IN_CHAINMAP = "chain_map.tsv"

OUT_CONSENSUS = "consensus_pockets.csv"

FIELDS = ["model_set", "model_id", "space", "pdb", "pocket", "probability",
          "score", "fpocket_overlap", "n_residues", "residues"]

# Which sequence a row's residue numbers index into. Both are "the model's own
# numbering"; they are named apart because the two sets live in different MSAs.
SPACE = {"palmcore": "palmcore_model", "complex": "polymerase_model"}


def plan(config, paths) -> StepPlan:
    step_dir = paths.step_dir(SPEC.number, create=False)
    return StepPlan(
        inputs=[paths.step_dir(8, create=False) / IN_FPOCKET,
                paths.step_dir(8, create=False) / IN_P2RANK,
                paths.step_dir(7, create=False) / IN_CHAINMAP],
        outputs=[step_dir / OUT_CONSENSUS],
        parameters={
            "min_probability": config.get("pockets.min_probability", 0.3),
            "consensus_min_overlap": config.get("pockets.consensus_min_overlap", 0.3),
            # Bumped when the meaning of the `residues` column changes. Without
            # it --resume would call a table written by the affine version
            # fresh, because the inputs and outputs are the same files.
            "counting_space": "model_local_v2",
        },
    )


def parse_residues(text: str, chain: str) -> Set[int]:
    """Residue numbers on ``chain`` from a residue string.

    Accepts both ``CHAIN_RESNUM`` (P2Rank) and ``CHAIN_RESNUM_RESNAME``
    (fpocket).
    """
    out: Set[int] = set()
    for token in (text or "").split():
        parts = token.split("_")
        if len(parts) >= 2 and parts[0] == chain:
            try:
                out.add(int(parts[1]))
            except ValueError:
                continue
    return out


def _core_chain(chain_map: Dict[str, Dict[str, str]], model_id: str,
                default: str) -> str:
    row = chain_map.get(model_id)
    if row and row.get("core_chain"):
        return row["core_chain"]
    return default


def run(config, paths) -> StepResult:
    step_dir = paths.step_dir(SPEC.number)
    fpocket_path = paths.step_dir(8, create=False) / IN_FPOCKET
    p2rank_path = paths.step_dir(8, create=False) / IN_P2RANK
    chainmap_path = paths.step_dir(7, create=False) / IN_CHAINMAP
    for path in (fpocket_path, p2rank_path, chainmap_path):
        if not path.exists():
            raise PipelineError(f"s010 needs an earlier step's output: {path}")

    chain_map = {row["model_id"]: row for row in read_table(chainmap_path)}

    min_probability = float(config.get("pockets.min_probability", 0.3))
    min_overlap_pct = float(config.get("pockets.consensus_min_overlap", 0.3)) * 100.0
    default_complex_chain = str(config.get("complex.core_chain_complex", "D"))
    default_palm_chain = str(config.get("complex.core_chain_palmcore", "A"))

    # -- fpocket residues per (model_set, model_id, pocket) ----------------
    fpocket: Dict[str, Dict[str, Dict[str, Set[int]]]] = defaultdict(lambda: defaultdict(dict))
    for row in read_table(fpocket_path):
        model_set = row.get("model_set", "")
        model_id = row.get("model_id", "")
        if not model_id:
            continue
        default = default_palm_chain if model_set == "palmcore" else default_complex_chain
        chain = _core_chain(chain_map, model_id, default)
        residues = parse_residues(row.get("residues", ""), chain)
        if residues:
            fpocket[model_set][model_id][row.get("pocket", "")] = residues

    # -- P2Rank pockets ----------------------------------------------------
    rows_out: List[Dict] = []
    considered = 0
    below_probability = 0
    below_overlap = 0

    for row in read_table(p2rank_path):
        model_set = row.get("model_set", "")
        model_id = row.get("model_id", "")
        if not model_id:
            continue
        considered += 1
        try:
            probability = float(row.get("probability") or 0.0)
            score = float(row.get("score") or 0.0)
        except ValueError:
            continue
        if probability < min_probability:
            below_probability += 1
            continue

        default = default_palm_chain if model_set == "palmcore" else default_complex_chain
        chain = _core_chain(chain_map, model_id, default)
        residues = parse_residues(row.get("residues", ""), chain)
        if not residues:
            continue

        overlap = max(
            (len(residues & other) / max(len(residues), 1) * 100.0
             for other in fpocket[model_set].get(model_id, {}).values()),
            default=0.0,
        )
        if overlap < min_overlap_pct:
            below_overlap += 1
            continue

        rows_out.append({
            "model_set": model_set,
            "model_id": model_id,
            "space": SPACE.get(model_set, "model"),
            "pdb": row.get("pdb", ""),
            "pocket": row.get("pocket", ""),
            "probability": probability,
            "score": score,
            "fpocket_overlap": round(overlap, 1),
            "n_residues": len(residues),
            "residues": " ".join(str(r) for r in sorted(residues)),
        })

    if not rows_out:
        raise ValidationError(
            f"no consensus pockets from {considered} P2Rank pocket(s): "
            f"{below_probability} below probability {min_probability}, "
            f"{below_overlap} below overlap {min_overlap_pct:g}%. "
            "Lower pockets.min_probability or pockets.consensus_min_overlap, "
            "or check that both detectors ran on the same structures."
        )

    out_path = write_table(step_dir / OUT_CONSENSUS, rows_out, fieldnames=FIELDS)

    per_set = defaultdict(set)
    for row in rows_out:
        per_set[row["model_set"]].add(row["model_id"])
    for model_set, models in sorted(per_set.items()):
        n_pockets = sum(1 for r in rows_out if r["model_set"] == model_set)
        log.info("%s: %d consensus pockets across %d structures",
                 model_set, n_pockets, len(models))

    return StepResult(
        inputs=[fpocket_path, p2rank_path, chainmap_path],
        outputs=[out_path],
        parameters={"min_probability": min_probability,
                    "consensus_min_overlap_pct": min_overlap_pct,
                    "counting_space": "model_local_v2"},
        counts={
            "p2rank_pockets_considered": considered,
            "rejected_probability": below_probability,
            "rejected_overlap": below_overlap,
            "consensus_pockets": len(rows_out),
            **{f"structures_{k}": len(v) for k, v in sorted(per_set.items())},
        },
        message=f"{len(rows_out)} consensus pockets",
    )


main = main_for(SPEC, run)

if __name__ == "__main__":  # pragma: no cover
    main()
