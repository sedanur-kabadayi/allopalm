"""s009 - Align palmcore to its full-length polymerase, and build the MSAs.

Ported from ``009. Sequence alignment of RdRP and Palmcore``.

The original shelled out to EMBOSS ``water`` and then recovered the alignment
coordinates by regex over the printed output, matching ``mid[:10]`` against
every line.  Accessions sharing a ten-character prefix collide, and the
end-coordinate regex took the last match anywhere in the file.  Since
``rdrp_start`` sets the palmcore-to-polymerase offset used by step 010, a
misparse there shifts every residue number downstream.

Here the same algorithm (Smith-Waterman, BLOSUM62, gap open 10, extend 0.5)
runs through Biopython and the coordinates come from the alignment object, so
there is nothing to parse.  Set ``conservation.pairwise_aligner: water`` to go
back to EMBOSS.

One correction, logged rather than silent: the mapping records the palmcore
start as well as the polymerase start.  The old offset assumed the palmcore
aligned from its own residue 1; where it does not, step 010 would shift that
structure's residues.  The count of affected pairs is reported.

This step also builds the two MSAs that step 011 reads, which used to be two
``mafft`` commands in a comment.

It also writes ``pairwise_blocks.csv``: the per-residue block correspondence
the Smith-Waterman alignment produces.  That correspondence was computed here
all along -- ``best.aligned`` on line 100 -- and then thrown away in favour of
four endpoints, which left the downstream steps to re-derive it with a single
affine shift.  Half the Caliciviridae pairs are multi-block, so that shift
misnumbered 37.8% of all palmcore residues; see ``reference_bridge`` for the
measurement.
"""

from __future__ import annotations

from pathlib import Path
from typing import Dict, List, Optional, Tuple

from .errors import PipelineError, ValidationError
from .reference_bridge import BLOCK_FIELDS, blocks_from_aligned, blocks_to_rows
from .stepbase import StepPlan, StepResult, main_for
from .steps import step_by_number
from .util import (FastaRecord, ensure_dir, get_logger, read_fasta, read_table,
                   require_tool, run_cmd, write_fasta, write_table)

SPEC = step_by_number(9)
log = get_logger(SPEC.module)

IN_MAPPING = "palmcore_rdrp_mapping.csv"
IN_PALMCORE = "palmcore.faa"
IN_RDRP = "rdrp_unique.faa"

OUT_MAPPING = "residue_mapping.csv"
OUT_RDRP_MSA = "rdrp_msa.fasta"
OUT_PALM_MSA = "palmcore_msa.fasta"
OUT_BLOCKS = "pairwise_blocks.csv"

MAPPING_FIELDS = [
    "sotu_id", "matched_id", "alignment_length", "identity_pct", "score",
    "core_start", "core_end", "rdrp_start", "rdrp_end",
]


def plan(config, paths) -> StepPlan:
    step_dir = paths.step_dir(SPEC.number, create=False)
    aligner = config.get("conservation.aligner", "mafft")
    return StepPlan(
        inputs=[paths.step_dir(2, create=False) / IN_MAPPING,
                paths.step_dir(1, create=False) / IN_PALMCORE,
                paths.step_dir(2, create=False) / IN_RDRP],
        outputs=[step_dir / OUT_MAPPING, step_dir / OUT_RDRP_MSA,
                 step_dir / OUT_PALM_MSA, step_dir / OUT_BLOCKS],
        parameters={
            "pairwise_aligner": config.get("conservation.pairwise_aligner", "biopython"),
            "gap_open": config.get("conservation.gap_open", 10.0),
            "gap_extend": config.get("conservation.gap_extend", 0.5),
            "matrix": config.get("conservation.matrix", "BLOSUM62"),
            "msa_aligner": aligner,
            "msa_args": config.get("conservation.mafft_args", "--auto"),
        },
        tools=[aligner],
    )


# --------------------------------------------------------------------------
# pairwise alignment
# --------------------------------------------------------------------------


class _Aligner:
    """Smith-Waterman with the parameters EMBOSS ``water`` was called with."""

    def __init__(self, config):
        from Bio.Align import PairwiseAligner, substitution_matrices

        self.aligner = PairwiseAligner()
        self.aligner.mode = "local"
        matrix = str(config.get("conservation.matrix", "BLOSUM62"))
        self.aligner.substitution_matrix = substitution_matrices.load(matrix)
        self.aligner.open_gap_score = -float(config.get("conservation.gap_open", 10.0))
        self.aligner.extend_gap_score = -float(config.get("conservation.gap_extend", 0.5))

    def align(self, query: str, target: str) -> Optional[Dict]:
        try:
            alignments = self.aligner.align(query, target)
            best = alignments[0]
        except (ValueError, IndexError):
            return None

        query_blocks, target_blocks = best.aligned
        if len(query_blocks) == 0:
            return None

        columns = 0
        matches = 0
        prev_q = prev_t = None
        for (q_start, q_end), (t_start, t_end) in zip(query_blocks, target_blocks):
            if prev_q is not None:
                columns += (q_start - prev_q) + (t_start - prev_t)
            columns += q_end - q_start
            for offset in range(q_end - q_start):
                if query[q_start + offset] == target[t_start + offset]:
                    matches += 1
            prev_q, prev_t = q_end, t_end

        return {
            "blocks": blocks_from_aligned(query_blocks, target_blocks),
            "core_start": int(query_blocks[0][0]) + 1,
            "core_end": int(query_blocks[-1][1]),
            "rdrp_start": int(target_blocks[0][0]) + 1,
            "rdrp_end": int(target_blocks[-1][1]),
            "alignment_length": columns,
            "identity_pct": round(matches / columns * 100, 1) if columns else 0.0,
            "score": round(float(best.score), 1),
        }


def _align_with_water(config, paths, step_dir: Path, sotu: str, core_seq: str,
                      mid: str, rdrp_seq: str) -> Optional[Dict]:
    """EMBOSS path, kept for comparison with the original implementation."""
    import re

    require_tool("water", why="conservation.pairwise_aligner is 'water'")
    work = ensure_dir(step_dir / "water")
    core_path = write_fasta(work / f"{sotu}_core.fasta", [FastaRecord(id=sotu, seq=core_seq)])
    rdrp_path = write_fasta(work / f"{mid}_rdrp.fasta", [FastaRecord(id=mid, seq=rdrp_seq)])
    out_path = work / f"{sotu}_vs_{mid}.water"
    run_cmd(["water", str(core_path), str(rdrp_path), str(out_path),
             "-gapopen", str(config.get("conservation.gap_open", 10.0)),
             "-gapextend", str(config.get("conservation.gap_extend", 0.5)),
             "-aformat3", "pair"], logger=log)
    content = out_path.read_text()
    identity = re.search(r"Identity:\s+\d+/\d+\s+\((.+?)%\)", content)
    length = re.search(r"Length:\s+(\d+)", content)
    return {
        "blocks": [],
        "core_start": 1,
        "core_end": len(core_seq),
        "rdrp_start": None,
        "rdrp_end": None,
        "alignment_length": int(length.group(1)) if length else 0,
        "identity_pct": float(identity.group(1)) if identity else 0.0,
        "score": "",
    }


# --------------------------------------------------------------------------
# multiple alignment
# --------------------------------------------------------------------------


def build_msa(config, source: Path, destination: Path) -> Path:
    aligner = str(config.get("conservation.aligner", "mafft"))
    records = read_fasta(source)
    if len(records) < 2:
        log.warning("%s has %d sequence(s); writing it through unaligned",
                    source.name, len(records))
        write_fasta(destination, records)
        return destination

    if aligner == "mafft":
        require_tool("mafft", why="conservation.aligner is 'mafft'")
        args = str(config.get("conservation.mafft_args", "--auto")).split()
        proc = run_cmd(["mafft", *args, str(source)], logger=log)
        destination.write_text(proc.stdout)
    elif aligner == "famsa":
        require_tool("famsa", why="conservation.aligner is 'famsa'")
        run_cmd(["famsa", str(source), str(destination)], logger=log)
    else:
        raise PipelineError(f"unknown conservation.aligner: {aligner}")

    aligned = read_fasta(destination)
    lengths = {len(r.seq) for r in aligned}
    if len(lengths) != 1:
        raise ValidationError(
            f"{destination.name} is not a valid alignment: sequences have "
            f"{len(lengths)} different lengths"
        )
    log.info("%s: %d sequences x %d columns", destination.name,
             len(aligned), lengths.pop())
    return destination


def run(config, paths) -> StepResult:
    step_dir = paths.step_dir(SPEC.number)
    mapping_path = paths.step_dir(2, create=False) / IN_MAPPING
    palmcore_path = paths.step_dir(1, create=False) / IN_PALMCORE
    rdrp_path = paths.step_dir(2, create=False) / IN_RDRP
    for path in (mapping_path, palmcore_path, rdrp_path):
        if not path.exists():
            raise PipelineError(f"s009 needs an earlier step's output: {path}")

    rows = read_table(mapping_path)
    method = str(config.get("conservation.pairwise_aligner", "biopython"))
    aligner = _Aligner(config) if method == "biopython" else None

    results: List[Dict] = []
    block_rows: List[Dict] = []
    failures: List[str] = []
    multi_block = 0
    seen: set = set()

    for row in rows:
        sotu = (row.get("sotu_id") or "").strip()
        mid = (row.get("matched_id") or "").strip()
        core_seq = (row.get("core_domain_seq") or "").strip()
        rdrp_seq = (row.get("full_rdrp_seq") or "").strip()
        if not (sotu and mid and core_seq and rdrp_seq):
            continue
        if (sotu, mid) in seen:
            continue
        seen.add((sotu, mid))

        if aligner is not None:
            alignment = aligner.align(core_seq, rdrp_seq)
        else:
            alignment = _align_with_water(config, paths, step_dir, sotu,
                                          core_seq, mid, rdrp_seq)

        if not alignment or alignment.get("rdrp_start") is None:
            failures.append(f"{sotu} vs {mid}")
            continue

        blocks = alignment.pop("blocks", [])
        if not blocks:
            failures.append(f"{sotu} vs {mid} (no block map)")
            continue
        block_rows.extend(blocks_to_rows(sotu, mid, blocks))
        multi_block += 1 if len(blocks) > 1 else 0
        results.append({"sotu_id": sotu, "matched_id": mid, **alignment})

    if not results:
        raise ValidationError(
            "no palmcore/polymerase pair could be aligned; "
            f"{len(failures)} attempt(s) failed"
        )
    if failures:
        log.warning("%d pair(s) failed to align: %s", len(failures),
                    ", ".join(failures[:6]))

    offset_shifted = [r for r in results if int(r["core_start"]) != 1]
    if offset_shifted:
        log.warning(
            "%d of %d palmcore sequences do not align from their own residue 1 "
            "(core_start > 1). The original pipeline assumed they all did; "
            "step 010 uses core_start, so those structures' residue numbers "
            "differ from the previous implementation by core_start-1.",
            len(offset_shifted), len(results),
        )
        for row in offset_shifted[:5]:
            log.warning("  %s vs %s: core_start=%s", row["sotu_id"],
                        row["matched_id"], row["core_start"])

    mapping_out = write_table(step_dir / OUT_MAPPING, results, fieldnames=MAPPING_FIELDS)
    blocks_out = write_table(step_dir / OUT_BLOCKS, block_rows, fieldnames=BLOCK_FIELDS)
    log.info("%d of %d pairs align in more than one block (%d blocks in all); "
             "an affine palmcore-to-polymerase offset is exact only for the rest",
             multi_block, len(results), len(block_rows))

    rdrp_msa = build_msa(config, rdrp_path, step_dir / OUT_RDRP_MSA)
    palm_msa = build_msa(config, palmcore_path, step_dir / OUT_PALM_MSA)

    identities = [float(r["identity_pct"]) for r in results]
    log.info("%d pairwise alignments, identity %.1f-%.1f%% (median %.1f%%)",
             len(results), min(identities), max(identities),
             sorted(identities)[len(identities) // 2])

    return StepResult(
        inputs=[mapping_path, palmcore_path, rdrp_path],
        outputs=[mapping_out, rdrp_msa, palm_msa, blocks_out],
        parameters={"pairwise_aligner": method,
                    "msa_aligner": config.get("conservation.aligner")},
        counts={
            "pairs_aligned": len(results),
            "pairs_failed": len(failures),
            "pairs_with_core_start_gt_1": len(offset_shifted),
            "pairs_multi_block": multi_block,
            "alignment_blocks": len(block_rows),
        },
        message=f"{len(results)} pairwise alignments; MSAs built",
    )


main = main_for(SPEC, run)

if __name__ == "__main__":  # pragma: no cover
    main()
