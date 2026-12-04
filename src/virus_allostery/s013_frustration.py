"""s013 - Frustration x conservation.

Projects per-residue frustration onto the palmcore alignment columns and then
does the thing that actually matters: **splits frustration by residue
identity**.  Among the sequences carrying the consensus residue at a column,
what fraction are highly frustrated; among those carrying something else, what
fraction.  If frustration is present only in the sequences with the consensus
residue, the frustration belongs to that residue rather than to the position --
a far stronger claim than a column average.

Three things this step refuses to get wrong:

* **Gaps are missing data.**  Every percentage is over the sequences that cover
  the column *and* have frustration data, and both denominators are carried in
  the output.  A 52-of-72 column is never reported as 72-of-72.
* **The frustration table is validated against the alignment** before anything
  is computed (see :mod:`virus_allostery.frustration`).
* **No pseudocount.**  The information content reported per column counts only
  the residues that are there, so an invariant column shows one letter.

The palmcore column -> polymerase residue number map is **read from step 011**
(``reference_bridge.csv``) rather than recomputed.  This step used to carry its
own copy of the affine offset ``rdrp_start + (position - core_start)``, the
third of three; it is exact only for a palmcore that aligns to its polymerase
in one ungapped block, which half of the Caliciviridae pairs do not.

Outputs ``s013_columns.csv`` (every column), ``s013_hits.csv`` (columns passing
the configured thresholds, ranked) and a copy of the step 012 ranking with the
frustration annotation merged in.
"""

from __future__ import annotations

from collections import Counter
from pathlib import Path
from typing import Dict, List, Optional, Sequence

from .errors import PipelineError, ValidationError
from .external import ExternalRequest, obtain_results, table_covers
from .frustration import (HIGHLY, MINIMALLY, NEUTRAL, FrustrationTable,
                          load_frustration_csv, validate_against_sequences)
from .msa import Alignment, information_content
from .stepbase import StepPlan, StepResult, main_for
from .steps import step_by_number
from .util import (FastaRecord, ensure_dir, get_logger, pct, read_table,
                   require_tool, run_cmd, write_fasta, write_table)

SPEC = step_by_number(13)
log = get_logger(SPEC.module)

IN_PALM_MSA = "palmcore_msa.fasta"
IN_BRIDGE = "reference_bridge.csv"
IN_CONSERVED = "consensus_pocket_residues.csv"
IN_RANKING = "pocket_region_ranking.csv"

IN_PALMCORE_SEQS = "palmcore_msa.fasta"
#: where frustraiseq's input and output live under the step directory
FRUSTRAI_INPUT = "frustraiseq_input"
FRUSTRAI_RESULTS = "frustraiseq_out"
FRUSTRAI_CSV = "frustration.csv"

OUT_COLUMNS = "s013_columns.csv"
OUT_HITS = "s013_hits.csv"
OUT_RANKING = "pocket_region_ranking_frustration.csv"

COLUMN_FIELDS = [
    "column", "resnum", "consensus", "identity_pct",
    "coverage", "coverage_pct", "n_sequences",
    "frustration_coverage", "frustration_coverage_pct",
    "pct_highly_frustrated", "pct_neutral", "pct_minimally_frustrated",
    "mean_frustration_index",
    "n_consensus", "n_consensus_highly", "pct_consensus_highly",
    "n_other", "n_other_highly", "pct_other_highly",
    "frustration_tracks_identity", "invariant", "universal",
    "information_bits", "passes_thresholds", "in_conserved_pockets",
]

RANKING_EXTRA = [
    "n_frustrated_conserved", "frustrated_conserved_residues",
    "max_pct_highly_frustrated", "mean_pct_highly_frustrated",
    "min_frustration_index", "tracks_identity_at", "has_universal_residue",
    "candidate_class",
]


def plan(config, paths) -> StepPlan:
    step_dir = paths.step_dir(SPEC.number, create=False)
    return StepPlan(
        inputs=[paths.step_dir(9, create=False) / IN_PALM_MSA,
                paths.step_dir(11, create=False) / IN_BRIDGE,
                paths.step_dir(11, create=False) / IN_CONSERVED,
                paths.step_dir(12, create=False) / IN_RANKING,
                paths.resolve(config.require("frustration.csv"))],
        outputs=[step_dir / OUT_COLUMNS, step_dir / OUT_HITS, step_dir / OUT_RANKING],
        parameters={
            "min_identity_pct": config.get("frustration.min_identity_pct", 90),
            "min_highly_frustrated_pct": config.get(
                "frustration.min_highly_frustrated_pct", 50),
            "min_coverage_pct": config.get("frustration.min_coverage_pct", 50),
            "flag_universal": config.get("frustration.flag_universal", True),
            "index_direction": config.get("frustration.index_direction",
                                          "lower_is_more_frustrated"),
        },
    )


# --------------------------------------------------------------------------
# per-column projection
# --------------------------------------------------------------------------


def column_frustration(alignment: Alignment, table: FrustrationTable,
                       index: int, position_maps: Dict[str, Dict[int, int]]) -> Dict:
    """Project frustration onto one alignment column.

    ``position_maps[seq_id]`` maps 0-based column -> 1-based sequence position,
    so a gap simply has no entry and contributes to nothing.
    """
    stats = alignment.column_stats(index)
    covering = alignment.covering(index)

    class_counts: Counter = Counter()
    indices: List[float] = []
    consensus_total = consensus_highly = 0
    other_total = other_highly = 0

    for seq_id, residue in covering:
        position = position_maps.get(seq_id, {}).get(index)
        if position is None:
            continue
        record = table.at(seq_id, position)
        if record is None:
            continue
        class_counts[record.frustration_class] += 1
        indices.append(record.index)
        if residue == stats.consensus:
            consensus_total += 1
            consensus_highly += int(record.is_highly_frustrated)
        else:
            other_total += 1
            other_highly += int(record.is_highly_frustrated)

    with_data = sum(class_counts.values())
    pct_consensus_highly = pct(consensus_highly, consensus_total)
    pct_other_highly = pct(other_highly, other_total)

    invariant = stats.is_invariant
    # Frustration belongs to the residue, not the position, when the sequences
    # carrying something else are not frustrated.
    tracks_identity = (
        consensus_total > 0 and other_total > 0
        and consensus_highly > 0 and other_highly == 0
    )
    universal = (
        invariant and with_data > 0
        and class_counts.get(HIGHLY, 0) == with_data
    )

    return {
        "column": index + 1,
        "consensus": stats.consensus,
        "identity_pct": stats.identity_pct,
        "coverage": stats.coverage,
        "coverage_pct": stats.coverage_pct,
        "n_sequences": stats.n_sequences,
        "frustration_coverage": with_data,
        "frustration_coverage_pct": pct(with_data, stats.n_sequences),
        "pct_highly_frustrated": pct(class_counts.get(HIGHLY, 0), with_data),
        "pct_neutral": pct(class_counts.get(NEUTRAL, 0), with_data),
        "pct_minimally_frustrated": pct(class_counts.get(MINIMALLY, 0), with_data),
        "mean_frustration_index": (round(sum(indices) / len(indices), 4)
                                   if indices else ""),
        "n_consensus": consensus_total,
        "n_consensus_highly": consensus_highly,
        "pct_consensus_highly": pct_consensus_highly,
        "n_other": other_total,
        "n_other_highly": other_highly,
        "pct_other_highly": pct_other_highly,
        "frustration_tracks_identity": int(tracks_identity),
        "invariant": int(invariant),
        "universal": int(universal),
        "information_bits": round(information_content(stats), 3),
    }


def passes(row: Dict, config) -> bool:
    return (
        float(row["identity_pct"]) >= float(config.get("frustration.min_identity_pct", 90))
        and float(row["pct_highly_frustrated"]) >= float(
            config.get("frustration.min_highly_frustrated_pct", 50))
        and float(row["coverage_pct"]) >= float(
            config.get("frustration.min_coverage_pct", 50))
    )


# --------------------------------------------------------------------------
# merge into the ranked pockets
# --------------------------------------------------------------------------


def annotate_regions(regions: List[Dict], by_resnum: Dict[int, Dict],
                     config) -> List[Dict]:
    flag_universal = bool(config.get("frustration.flag_universal", True))
    annotated: List[Dict] = []

    for region in regions:
        resnums = []
        for token in (region.get("residues") or "").split():
            tail = token.split("_")[-1]
            if tail.lstrip("-").isdigit():
                resnums.append(int(tail))

        hits = [by_resnum[r] for r in resnums if r in by_resnum]
        qualifying = [row for row in hits if row["_passes"]]
        universal = [row for row in hits if row["universal"]]
        tracking = [row for row in hits if row["frustration_tracks_identity"]]

        percentages = [float(row["pct_highly_frustrated"]) for row in hits]
        indices = [float(row["mean_frustration_index"]) for row in hits
                   if row["mean_frustration_index"] != ""]

        if flag_universal and universal:
            candidate_class = "universal"
        elif qualifying:
            candidate_class = "frustrated"
        else:
            candidate_class = ""

        annotated.append({
            **region,
            "n_frustrated_conserved": len(qualifying),
            "frustrated_conserved_residues": " ".join(
                f"{row['consensus']}{row['resnum']}" for row in qualifying
                if row["resnum"] != ""),
            "max_pct_highly_frustrated": round(max(percentages), 1) if percentages else "",
            "mean_pct_highly_frustrated": (round(sum(percentages) / len(percentages), 1)
                                           if percentages else ""),
            "min_frustration_index": round(min(indices), 4) if indices else "",
            "tracks_identity_at": " ".join(
                f"{row['consensus']}{row['resnum']}" for row in tracking
                if row["resnum"] != ""),
            "has_universal_residue": int(bool(universal)),
            "candidate_class": candidate_class,
        })

    return annotated


def _frustraiseq_args(config) -> List[str]:
    return [str(a) for a in (config.get("external.frustraiseq.args", []) or [])]


def _frustraiseq_runner(config):
    def run_frustraiseq(input_dir: Path, out_dir: Path) -> None:
        require_tool("frustraiseq", why="external.frustraiseq.mode is 'run'")
        fasta = input_dir / "palmcore.faa"
        run_cmd(["frustraiseq", "predict", "-i", str(fasta),
                 "-o", str(out_dir / FRUSTRAI_CSV), *_frustraiseq_args(config)],
                logger=log)
    return run_frustraiseq


def obtain_frustration_csv(config, paths, step_dir: Path,
                           sequences: Dict[str, str]) -> Path:
    """The per-residue frustration table, predicted from the palmcore sequences.

    The sequences handed to FrustrAI-Seq are the *ungapped palmcore alignment*
    rows, so the ids and residues it returns are by construction the ones
    :func:`validate_against_sequences` is about to check -- feeding it step 001's
    FASTA instead would include palmcores that never reached the alignment.

    The result is copied to ``frustration.csv`` so a later run reuses it rather
    than paying for the GPU again.
    """
    configured = paths.resolve(config.require("frustration.csv"))
    if configured.exists():
        return configured

    input_dir = ensure_dir(step_dir / FRUSTRAI_INPUT)
    write_fasta(input_dir / "palmcore.faa",
                [FastaRecord(id=i, seq=s) for i, s in sorted(sequences.items())])
    log.info("no frustration table at %s; predicting one for %d palmcore(s) "
             "with FrustrAI-Seq", paths.rel(configured), len(sequences))

    results_dir = obtain_results(config, paths, ExternalRequest(
        tool="frustraiseq",
        step=SPEC.number,
        step_dir=step_dir,
        input_dir=input_dir,
        out_dirname=FRUSTRAI_RESULTS,
        is_complete=table_covers(sequences, FRUSTRAI_CSV,
                                 label="palmcore"),
        local_runner=_frustraiseq_runner(config),
        job_script_body=(
            f"frustraiseq predict -i {input_dir}/palmcore.faa "
            f"-o {step_dir / FRUSTRAI_RESULTS}/{FRUSTRAI_CSV} --accelerator cuda\n"),
        remote_body=("frustraiseq predict -i {inputs}/palmcore.faa "
                     "-o {results}/" + FRUSTRAI_CSV + " --accelerator cuda "
                     + " ".join(_frustraiseq_args(config)) + "\n"),
        instructions=[
            "FrustrAI-Seq predicts per-residue frustration from sequence alone "
            "(no structure): https://github.com/leuschjanphilipp/FrustrAI-Seq",
        ],
    ))

    produced = Path(results_dir) / FRUSTRAI_CSV
    if not produced.exists():
        found = sorted(Path(results_dir).rglob("*.csv"))
        if not found:
            raise PipelineError(f"FrustrAI-Seq wrote no CSV under {results_dir}")
        produced = found[0]
    ensure_dir(configured.parent)
    configured.write_bytes(produced.read_bytes())
    log.info("frustration table written to %s", paths.rel(configured))
    return configured


def run(config, paths) -> StepResult:
    step_dir = paths.step_dir(SPEC.number)
    msa_path = paths.step_dir(9, create=False) / IN_PALM_MSA
    bridge_path = paths.step_dir(11, create=False) / IN_BRIDGE
    conserved_path = paths.step_dir(11, create=False) / IN_CONSERVED
    ranking_path = paths.step_dir(12, create=False) / IN_RANKING

    for path in (msa_path, bridge_path, conserved_path, ranking_path):
        if not path.exists():
            raise PipelineError(f"s013 needs an earlier step's output: {path}")

    alignment = Alignment.load(msa_path)
    log.info("palmcore alignment: %d sequences x %d columns",
             len(alignment), alignment.ncols)

    ungapped = {seq_id: alignment.ungapped(seq_id) for seq_id in alignment.ids}
    frustration_path = obtain_frustration_csv(config, paths, step_dir, ungapped)

    direction = str(config.get("frustration.index_direction",
                               "lower_is_more_frustrated"))
    table = load_frustration_csv(
        frustration_path,
        lower_is_more_frustrated=(direction == "lower_is_more_frustrated"),
    )

    validate_against_sequences(table, ungapped)

    position_maps = {seq_id: alignment.column_to_position(seq_id)
                     for seq_id in alignment.ids}

    # -- polymerase numbering for each column ------------------------------
    # Read, not recomputed. See the module docstring.
    column_to_resnum: Dict[int, int] = {}
    for row in read_table(bridge_path):
        try:
            column, resnum = int(row["palm_column"]), int(row["resnum"])
        except (KeyError, TypeError, ValueError):
            continue
        column_to_resnum[column] = resnum
    if not column_to_resnum:
        log.warning("%s carries no palmcore column with a polymerase residue "
                    "number; columns will not be named", bridge_path.name)
    else:
        log.info("%d of %d alignment columns carry a polymerase residue number",
                 len(column_to_resnum), alignment.ncols)

    conserved_resnums = set()
    for row in read_table(conserved_path):
        try:
            conserved_resnums.add(int(row["resnum"]))
        except (KeyError, TypeError, ValueError):
            continue

    # -- every column ------------------------------------------------------
    rows: List[Dict] = []
    for index in range(alignment.ncols):
        row = column_frustration(alignment, table, index, position_maps)
        resnum = column_to_resnum.get(index)
        row["resnum"] = resnum if resnum is not None else ""
        row["in_conserved_pockets"] = int(resnum in conserved_resnums
                                          if resnum is not None else False)
        row["_passes"] = passes(row, config)
        row["passes_thresholds"] = int(row["_passes"])
        rows.append(row)

    columns_path = write_table(step_dir / OUT_COLUMNS, rows, fieldnames=COLUMN_FIELDS)

    hits = [row for row in rows if row["_passes"]]
    hits.sort(key=lambda r: (-float(r["pct_highly_frustrated"]),
                             -float(r["identity_pct"]),
                             -int(r["coverage"]), int(r["column"])))
    hits_path = write_table(step_dir / OUT_HITS, hits, fieldnames=COLUMN_FIELDS)

    universal = [row for row in rows if row["universal"]]
    tracking = [row for row in hits if row["frustration_tracks_identity"]]

    log.info("%d of %d columns pass the thresholds", len(hits), len(rows))
    log.info("%d column(s) are invariant and highly frustrated in every covering "
             "sequence", len(universal))
    for row in universal:
        log.info("  universal: column %s%s coverage %s/%s",
                 row["consensus"],
                 row["resnum"] if row["resnum"] != "" else f"@col{row['column']}",
                 row["coverage"], row["n_sequences"])
    if tracking:
        log.info("%d passing column(s) where frustration tracks residue identity "
                 "(frustrated only in sequences carrying the consensus residue)",
                 len(tracking))

    # -- merge into the ranked pockets -------------------------------------
    by_resnum = {int(row["resnum"]): row for row in rows if row["resnum"] != ""}
    regions = read_table(ranking_path)
    annotated = annotate_regions(regions, by_resnum, config)
    ranking_fields = list(regions[0].keys()) + RANKING_EXTRA if regions else RANKING_EXTRA
    ranking_out = write_table(step_dir / OUT_RANKING, annotated,
                              fieldnames=ranking_fields)

    strongest = [r for r in annotated if r.get("candidate_class") == "universal"]
    if strongest:
        log.info("%d pocket region(s) carry a universal residue:", len(strongest))
        for region in strongest:
            log.info("  rank %s %s  %s", region.get("rank"),
                     region.get("residue_range"),
                     region.get("frustrated_conserved_residues"))
    else:
        log.info("no pocket region carries an invariant, universally frustrated "
                 "residue at the configured thresholds")

    return StepResult(
        inputs=[msa_path, bridge_path, conserved_path, ranking_path,
                frustration_path],
        outputs=[columns_path, hits_path, ranking_out],
        parameters={
            "frustration_csv": paths.rel(frustration_path),
            "index_direction": direction,
            "sequences_with_frustration": len(table.by_id),
        },
        counts={
            "alignment_columns": alignment.ncols,
            "alignment_sequences": len(alignment),
            "columns_passing": len(hits),
            "columns_universal": len(universal),
            "columns_tracking_identity": len(tracking),
            "regions_annotated": len(annotated),
            "regions_with_universal_residue": len(strongest),
        },
        message=f"{len(hits)} columns pass, {len(universal)} universal, "
                f"{len(strongest)} pocket region(s) flagged",
    )


main = main_for(SPEC, run)

if __name__ == "__main__":  # pragma: no cover
    main()
