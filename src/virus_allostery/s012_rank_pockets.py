"""s012 - Final filtering and ranking of pocket regions.

Ported from ``012. Final filtering and ranking of pockets``.  Same three
operations: keep residues that are pocket-lining often enough and conserved
enough, cluster neighbouring residues into regions, score and rank them.

The thresholds, the clustering gap and the scoring weights all come from the
config now.  The weighted score is the same arithmetic the original did with
``PALM_WEIGHT``::

    combined = sum(weight_i * value_i) / sum(weight_i)
"""

from __future__ import annotations

from pathlib import Path
from typing import Dict, List

from .errors import PipelineError, ValidationError
from .stepbase import StepPlan, StepResult, main_for
from .steps import step_by_number
from .util import get_logger, read_table, write_table

SPEC = step_by_number(12)
log = get_logger(SPEC.module)

IN_CSV = "consensus_pocket_residues.csv"
OUT_CSV = "pocket_region_ranking.csv"

FIELDS = ["rank", "residue_range", "n_residues", "avg_rdrp_pct", "avg_palm_pct",
          "avg_cons", "pct_100_cons", "combined_score", "residues", "amino_acids"]


def plan(config, paths) -> StepPlan:
    step_dir = paths.step_dir(SPEC.number, create=False)
    return StepPlan(
        inputs=[paths.step_dir(11, create=False) / IN_CSV],
        outputs=[step_dir / OUT_CSV],
        parameters={
            "min_rdrp_pct": config.get("ranking.min_rdrp_pct", 30),
            "min_palm_pct": config.get("ranking.min_palm_pct", 12),
            "min_avg_conservation": config.get("ranking.min_avg_conservation", 80),
            "max_gap": config.get("ranking.max_gap", 8),
            "weights": config.get("ranking.weights", {}),
        },
    )


def _mean(values: List[float]) -> float:
    return sum(values) / len(values) if values else 0.0


def filter_residues(rows: List[Dict], *, min_rdrp_pct: float, min_palm_pct: float,
                    min_avg_conservation: float) -> List[Dict]:
    """A residue qualifies on *either* pocket frequency, and on conservation."""
    kept = []
    for row in rows:
        try:
            rdrp_pct = float(row["rdrp_pocket_pct"])
            palm_pct = float(row["palmcore_pocket_pct"])
            conservation = float(row["avg_seq_conservation"])
        except (KeyError, TypeError, ValueError):
            continue
        if (rdrp_pct >= min_rdrp_pct or palm_pct >= min_palm_pct) \
                and conservation >= min_avg_conservation:
            kept.append(row)
    return kept


def cluster_residues(rows: List[Dict], max_gap: int) -> List[List[Dict]]:
    """Residues within ``max_gap`` of each other belong to the same region."""
    if not rows:
        return []
    ordered = sorted(rows, key=lambda r: int(r["resnum"]))
    clusters: List[List[Dict]] = []
    current = [ordered[0]]
    for row in ordered[1:]:
        if int(row["resnum"]) - int(current[-1]["resnum"]) <= max_gap:
            current.append(row)
        else:
            clusters.append(current)
            current = [row]
    clusters.append(current)
    return clusters


def score_cluster(cluster: List[Dict], weights: Dict[str, float]) -> Dict:
    resnums = [int(r["resnum"]) for r in cluster]
    values = {
        "avg_rdrp": _mean([float(r["rdrp_pocket_pct"]) for r in cluster]),
        "avg_palm": _mean([float(r["palmcore_pocket_pct"]) for r in cluster]),
        "avg_cons": _mean([float(r["avg_seq_conservation"]) for r in cluster]),
    }
    total_weight = sum(float(w) for w in weights.values()) or 1.0
    combined = sum(float(weights.get(key, 0)) * value
                   for key, value in values.items()) / total_weight
    fully_conserved = sum(1 for r in cluster
                          if float(r["avg_seq_conservation"]) == 100)
    return {
        "residue_range": f"D_{min(resnums)}-D_{max(resnums)}",
        "n_residues": len(cluster),
        "avg_rdrp_pct": round(values["avg_rdrp"], 1),
        "avg_palm_pct": round(values["avg_palm"], 1),
        "avg_cons": round(values["avg_cons"], 1),
        "pct_100_cons": round(fully_conserved / len(cluster) * 100, 1),
        "combined_score": round(combined, 1),
        "residues": " ".join(r["rdrp_residue"] for r in cluster),
        "amino_acids": "".join(r["amino_acid"] for r in cluster),
    }


def rank_regions(rows: List[Dict], config) -> List[Dict]:
    filtered = filter_residues(
        rows,
        min_rdrp_pct=float(config.get("ranking.min_rdrp_pct", 30)),
        min_palm_pct=float(config.get("ranking.min_palm_pct", 12)),
        min_avg_conservation=float(config.get("ranking.min_avg_conservation", 80)),
    )
    if not filtered:
        raise ValidationError(
            f"no residue passed the ranking filters out of {len(rows)}. "
            "Lower ranking.min_rdrp_pct / min_palm_pct / min_avg_conservation, "
            "or check conservation.coverage_denominator -- the pocket percentages "
            "depend on it."
        )

    weights = dict(config.get("ranking.weights", {}) or {})
    clusters = cluster_residues(filtered, int(config.get("ranking.max_gap", 8)))
    scored = [score_cluster(cluster, weights) for cluster in clusters]
    scored.sort(key=lambda c: (-c["combined_score"], c["residue_range"]))
    for index, region in enumerate(scored, 1):
        region["rank"] = index
    return scored


def run(config, paths) -> StepResult:
    step_dir = paths.step_dir(SPEC.number)
    input_path = paths.step_dir(11, create=False) / IN_CSV
    if not input_path.exists():
        raise PipelineError(f"s012 needs s011 output: {input_path}")

    rows = read_table(input_path)
    if not rows:
        raise ValidationError(f"{input_path} is empty")

    regions = rank_regions(rows, config)
    out_path = write_table(step_dir / OUT_CSV, regions, fieldnames=FIELDS)

    log.info("%d residues -> %d ranked pocket regions", len(rows), len(regions))
    for region in regions[:10]:
        log.info("  #%d %-18s n=%-3d score=%.1f  %s", region["rank"],
                 region["residue_range"], region["n_residues"],
                 region["combined_score"], region["amino_acids"])

    return StepResult(
        inputs=[input_path],
        outputs=[out_path],
        parameters={"weights": dict(config.get("ranking.weights", {}) or {})},
        counts={
            "residues_in": len(rows),
            "regions": len(regions),
        },
        message=f"{len(regions)} ranked pocket regions",
    )


main = main_for(SPEC, run)

if __name__ == "__main__":  # pragma: no cover
    main()
