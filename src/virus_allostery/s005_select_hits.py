"""s005 - Deterministic hit selection with an auditable rejection log.

Replaces ``005. Interactive BLAST hits selection``.

The interactive prompt is gone.  Selection is the pure function in
:mod:`virus_allostery.selection`; this module is the IO around it.  You still
see what was chosen and why -- afterwards, from a file:

* ``s005_hits_all.tsv``       every hit with its statistics
* ``s005_hits_selected.tsv``  what survived
* ``s005_selection_log.tsv``  one row per rejected hit with the criterion that
                              rejected it

``scripts/review_selection.py`` renders the log as a readable table.
"""

from __future__ import annotations

import shutil
from pathlib import Path
from typing import Dict, List, Mapping, Sequence

from .errors import PipelineError, ValidationError
from .genpept import region_id
from .search_engine import Hit, hits_from_tsv
from .selection import SelectionCriteria, select_hits
from .stepbase import StepPlan, StepResult, main_for
from .steps import step_by_number
from .util import (FastaRecord, ensure_dir, get_logger, require_tool, run_cmd,
                   write_fasta, write_table)

SPEC = step_by_number(5)
log = get_logger(SPEC.module)

IN_HITS = "hits_raw.tsv"
OUT_ALL = "s005_hits_all.tsv"
OUT_SELECTED = "s005_hits_selected.tsv"
OUT_LOG = "s005_selection_log.tsv"
OUT_FASTA = "selected_sources.faa"
OUT_REGIONS = "selected_regions.faa"

HIT_FIELDS = [
    "query", "target", "pident", "alnlen", "qstart", "qend", "tstart", "tend",
    "evalue", "bits", "qlen", "tlen", "query_coverage_pct",
    "region_start", "region_end", "region_length", "organism",
    "taxid", "is_refseq", "annotation", "theader",
]
LOG_FIELDS = ["query", "target", "organism", "criterion", "detail"]


def plan(config, paths) -> StepPlan:
    step_dir = paths.step_dir(SPEC.number, create=False)
    criteria = SelectionCriteria.from_config(config)
    return StepPlan(
        inputs=[paths.step_dir(4, create=False) / IN_HITS],
        outputs=[step_dir / OUT_ALL, step_dir / OUT_SELECTED,
                 step_dir / OUT_LOG, step_dir / OUT_FASTA]
        + ([step_dir / OUT_REGIONS] if criteria.extract_aligned_region else []),
        parameters={"hit_selection": criteria.as_parameters()},
        tools=["mmseqs"] if criteria.dedupe_by == "identity" else [],
    )


def make_clusterer(workdir: Path):
    """Cluster hits by sequence identity with ``mmseqs easy-cluster``.

    Returns ``{target: representative}``.  Injected into ``select_hits`` so the
    selector itself stays pure.
    """

    def cluster(hits: Sequence[Hit], threshold: float) -> Mapping[str, str]:
        if not hits:
            return {}
        require_tool("mmseqs", why="hit_selection.dedupe.by is 'identity'")
        work = ensure_dir(workdir / "cluster")
        fasta = write_fasta(
            work / "hits.faa",
            [FastaRecord(id=h.target, seq=h.tseq) for h in hits if h.tseq],
        )
        prefix = work / "clustered"
        tmp = ensure_dir(work / "tmp")
        run_cmd(["mmseqs", "easy-cluster", str(fasta), str(prefix), str(tmp),
                 "--min-seq-id", str(threshold), "-c", "0.8", "--cov-mode", "0"],
                logger=log)
        tsv = Path(str(prefix) + "_cluster.tsv")
        if not tsv.exists():
            log.warning("mmseqs easy-cluster produced no %s; skipping identity "
                        "deduplication", tsv.name)
            return {}
        assignment: Dict[str, str] = {}
        with open(tsv) as fh:
            for line in fh:
                parts = line.rstrip("\n").split("\t")
                if len(parts) >= 2:
                    assignment[parts[1]] = parts[0]
        shutil.rmtree(tmp, ignore_errors=True)
        return assignment

    return cluster


def run(config, paths) -> StepResult:
    step_dir = paths.step_dir(SPEC.number)
    hits_path = paths.step_dir(4, create=False) / IN_HITS
    if not hits_path.exists():
        raise PipelineError(f"s005 needs s004 output: {hits_path}")

    hits = hits_from_tsv(hits_path)
    criteria = SelectionCriteria.from_config(config)

    cluster_fn = make_clusterer(step_dir) if criteria.dedupe_by == "identity" else None
    result = select_hits(hits, criteria, cluster_fn=cluster_fn)

    all_path = write_table(step_dir / OUT_ALL, [h.to_row() for h in hits],
                           fieldnames=HIT_FIELDS)
    selected_path = write_table(step_dir / OUT_SELECTED,
                                [h.to_row() for h in result.selected],
                                fieldnames=HIT_FIELDS)
    log_path = write_table(step_dir / OUT_LOG,
                           [r.to_row() for r in result.rejections],
                           fieldnames=LOG_FIELDS)

    # the summary goes to stdout as well as the log file
    print()
    print(f"--- s005 hit selection ({config.get('taxon.name')}) ---")
    for line in result.summary_lines():
        print(line)
    print(f"--- review with: python scripts/review_selection.py "
          f"{paths.rel(log_path)} ---")
    print()

    for note in result.notes:
        log.info("%s", note)
    for warning in result.warnings:
        log.warning("%s", warning)

    _check_plausible(result, criteria, log_path)

    records = [FastaRecord(id=h.target, description=h.annotation, seq=h.tseq)
               for h in result.selected if h.tseq]
    if not records:
        raise ValidationError(
            "selection kept hits but none carried a sequence; the search output "
            "is missing the tseq/sseq column"
        )
    fasta_path = write_fasta(step_dir / OUT_FASTA, records)

    # Whole records stay in selected_sources.faa: step 006 needs the polyprotein
    # to find partners inside it. The polymerase itself, cut out at the aligned
    # span, goes to its own file so the two are never confused.
    extra_outputs = []
    if criteria.extract_aligned_region:
        regions = []
        for hit in result.selected:
            if not hit.tseq:
                continue
            lo, hi = hit.region_bounds(criteria.region_margin)
            regions.append(FastaRecord(
                id=region_id(hit.target, lo, hi),
                description=f"{hit.annotation} [aligned region of {hit.tlen} aa record]",
                seq=hit.region_sequence(criteria.region_margin)))
        extra_outputs.append(write_fasta(step_dir / OUT_REGIONS, regions))
        sizes = sorted(len(r.seq) for r in regions)
        log.info("extracted %d aligned region(s), %d-%d aa, from records of up to %d aa",
                 len(regions), sizes[0], sizes[-1],
                 max(h.tlen for h in result.selected))

    return StepResult(
        inputs=[hits_path],
        outputs=[all_path, selected_path, log_path, fasta_path, *extra_outputs],
        parameters={"hit_selection": criteria.as_parameters(),
                    "notes": result.notes},
        counts={
            "hits_in": result.n_input,
            "hits_selected": result.n_selected,
            "hits_rejected": len(result.rejections),
            **{f"rejected_{k}": v for k, v in sorted(result.counts.items())},
        },
        message=f"{result.n_selected} of {result.n_input} hits selected",
    )


def _check_plausible(result, criteria: SelectionCriteria, log_path: Path) -> None:
    """An empty or absurd selection must stop here, not flow downstream."""
    summary = "\n  ".join(result.summary_lines())

    if result.n_selected == 0:
        raise ValidationError(
            "hit selection returned nothing. An empty set downstream produces an "
            f"alignment of nothing, so this is where it stops.\n  {summary}\n"
            f"  Full rejection log: {log_path}"
        )

    if criteria.min_selected and result.n_selected < criteria.min_selected:
        raise ValidationError(
            f"hit selection kept {result.n_selected}, fewer than the configured "
            f"minimum of {criteria.min_selected}.\n  {summary}\n"
            f"  Full rejection log: {log_path}"
        )

    if criteria.max_selected and result.n_selected > criteria.max_selected:
        raise ValidationError(
            f"hit selection kept {result.n_selected}, more than the configured "
            f"maximum of {criteria.max_selected}. A large number of supposedly "
            "unique organisms usually means deduplication is not working -- "
            "check whether taxids are present, or switch dedupe.by to "
            f"'identity'.\n  {summary}\n  Full rejection log: {log_path}"
        )


main = main_for(SPEC, run)

if __name__ == "__main__":  # pragma: no cover
    main()
