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

import re
from pathlib import Path
from typing import Dict, List

import numpy as np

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


PERCENTILE_RE = re.compile(r"^p(\d{1,3}(?:\.\d+)?)$", re.IGNORECASE)


def resolve_threshold(value, observed: List[float], *, label: str = "") -> float:
    """A number passes through; ``p85`` becomes the 85th percentile of the data.

    An absolute threshold means different things to different families: 30% of
    39 complex structures is about 12 of them, but 30% of Filoviridae's 12 is
    3.6, so a couple of structures would clear a bar meant to mean consensus.
    A percentile is at least comparable across families.

    It is not the default. Percentiles always keep a fixed *fraction* of the
    input, so they cannot tell a family with many good pockets from one with
    none -- which is exactly what an absolute threshold does say.
    """
    if isinstance(value, str):
        match = PERCENTILE_RE.match(value.strip())
        if not match:
            raise ValidationError(
                f"ranking threshold {label or ''} {value!r} must be a number or "
                "a percentile like 'p85'")
        percentile = float(match.group(1))
        if not 0 <= percentile <= 100:
            raise ValidationError(
                f"ranking threshold {label or ''} {value!r}: a percentile must "
                "be between p0 and p100")
        if not observed:
            raise ValidationError(
                f"cannot resolve {value!r} for {label}: no values to take a "
                "percentile of")
        resolved = float(np.percentile(np.asarray(observed, dtype=float), percentile))
        log.info("  %s: %s -> %.2f (%d values)", label or "threshold", value,
                 resolved, len(observed))
        return resolved
    return float(value)


def _mean(values: List[float]):
    """Mean as a numpy float, deliberately.

    This is not gratuitous. ``round()`` on a numpy float64 and on a Python
    float disagree on exact .X5 boundaries: both hold the same bits, but
    Python rounds the true decimal value (94.5499999... -> 94.5) while numpy
    multiplies by ten, rounds half-to-even and divides (-> 94.6). The original
    step 012 used ``np.mean``, and one cell of the coronavirus result sits on
    such a boundary -- avg_cons for D_574-D_588. Keeping np.mean keeps that
    cell at the value the published run has.

    Python's answer is arguably the more correct one. Changing it is a
    decision about the data, not a refactor, so it is not made here.
    """
    return np.mean(values) if values else np.float64(0.0)


def _resnum(row: Dict) -> int:
    """Residue number, from the column or from the ``D_683`` label.

    Tables written before step 011 carried an explicit ``resnum`` only have
    the label, and the regression fixture is one of them.
    """
    if row.get("resnum") not in (None, ""):
        return int(row["resnum"])
    label = str(row.get("rdrp_residue", ""))
    tail = label.split("_")[-1]
    if not tail.lstrip("-").isdigit():
        raise ValidationError(
            f"cannot read a residue number from {label!r}; expected a column "
            "'resnum' or a label like 'D_683'"
        )
    return int(tail)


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
    ordered = sorted(rows, key=_resnum)
    clusters: List[List[Dict]] = []
    current = [ordered[0]]
    for row in ordered[1:]:
        if _resnum(row) - _resnum(current[-1]) <= max_gap:
            current.append(row)
        else:
            clusters.append(current)
            current = [row]
    clusters.append(current)
    return clusters


def residue_chain(rows: List[Dict], default: str = "A") -> str:
    """The chain letter step 011 used in its residue labels.

    Hard-coding ``D`` here named the chain nsp12 occupies in the coronavirus
    complex; a monomeric family's polymerase is chain A, and the range in the
    output then disagreed with the residue list beside it.
    """
    for row in rows:
        label = str(row.get("rdrp_residue", ""))
        if "_" in label:
            return label.rsplit("_", 1)[0]
    return default


def score_cluster(cluster: List[Dict], weights: Dict[str, float]) -> Dict:
    resnums = [_resnum(r) for r in cluster]
    chain = residue_chain(cluster)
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
        "residue_range": f"{chain}_{min(resnums)}-{chain}_{max(resnums)}",
        "n_residues": len(cluster),
        "avg_rdrp_pct": round(values["avg_rdrp"], 1),
        "avg_palm_pct": round(values["avg_palm"], 1),
        "avg_cons": round(values["avg_cons"], 1),
        "pct_100_cons": round(fully_conserved / len(cluster) * 100, 1),
        "combined_score": round(combined, 1),
        "residues": " ".join(r["rdrp_residue"] for r in cluster),
        # Space-separated so each letter lines up with its residue in the
        # column above. The committed `012. Final filtering and ranking of
        # pockets` used "".join, but the published results file is spaced and
        # that is the form being matched.
        "amino_acids": " ".join(r["amino_acid"] for r in cluster),
    }


def _column(rows: List[Dict], key: str) -> List[float]:
    out = []
    for row in rows:
        try:
            out.append(float(row[key]))
        except (KeyError, TypeError, ValueError):
            continue
    return out


def rank_regions(rows: List[Dict], config) -> List[Dict]:
    thresholds = {
        "min_rdrp_pct": (config.get("ranking.min_rdrp_pct", 30), "rdrp_pocket_pct"),
        "min_palm_pct": (config.get("ranking.min_palm_pct", 12), "palmcore_pocket_pct"),
        "min_avg_conservation": (config.get("ranking.min_avg_conservation", 80),
                                 "avg_seq_conservation"),
    }
    resolved = {
        name: resolve_threshold(value, _column(rows, column), label=name)
        for name, (value, column) in thresholds.items()
    }
    filtered = filter_residues(
        rows,
        min_rdrp_pct=resolved["min_rdrp_pct"],
        min_palm_pct=resolved["min_palm_pct"],
        min_avg_conservation=resolved["min_avg_conservation"],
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
