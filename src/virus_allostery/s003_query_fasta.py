"""s003 - Per-accession query FASTA for the homology search.

Ported from ``003. Generating fasta for BLAST``.  Same output shape: one FASTA
per distinct full-length polymerase accession.  It reads the mapping CSV from
s002 rather than the spreadsheet, and it reports how many palmcore rows share
each accession instead of letting the repeated writes pass unnoticed.
"""

from __future__ import annotations

from collections import Counter
from pathlib import Path
from typing import Dict

from .errors import PipelineError, ValidationError
from .stepbase import StepPlan, StepResult, main_for
from .steps import step_by_number
from .util import FastaRecord, get_logger, read_table, write_fasta, write_table

SPEC = step_by_number(3)
log = get_logger(SPEC.module)

IN_MAPPING = "palmcore_rdrp_mapping.csv"
OUT_DIR = "queries"
OUT_INDEX = "query_index.tsv"


def plan(config, paths) -> StepPlan:
    step_dir = paths.step_dir(SPEC.number, create=False)
    return StepPlan(
        inputs=[paths.step_dir(2, create=False) / IN_MAPPING],
        outputs=[step_dir / OUT_INDEX, step_dir / OUT_DIR],
        parameters={"one_fasta_per": "matched_id"},
    )


def run(config, paths) -> StepResult:
    step_dir = paths.step_dir(SPEC.number)
    mapping_path = paths.step_dir(2, create=False) / IN_MAPPING
    if not mapping_path.exists():
        raise PipelineError(f"s003 needs s002 output: {mapping_path}")

    rows = read_table(mapping_path)
    out_dir = step_dir / OUT_DIR
    out_dir.mkdir(parents=True, exist_ok=True)

    sequences: Dict[str, str] = {}
    share_count: Counter = Counter()
    conflicts = []

    for row in rows:
        accession = (row.get("matched_id") or "").strip()
        sequence = (row.get("full_rdrp_seq") or "").strip()
        if not accession or not sequence:
            continue
        share_count[accession] += 1
        existing = sequences.get(accession)
        if existing is None:
            sequences[accession] = sequence
        elif existing != sequence:
            conflicts.append(accession)

    if conflicts:
        raise ValidationError(
            f"{len(conflicts)} accession(s) carry different sequences in different "
            f"rows of {mapping_path.name} (e.g. {sorted(set(conflicts))[:3]}). "
            "The mapping is inconsistent; refusing to pick one arbitrarily."
        )
    if not sequences:
        raise ValidationError(f"{mapping_path.name} yielded no usable accession/sequence pairs")

    written = []
    for accession, sequence in sorted(sequences.items()):
        path = out_dir / f"{accession}.fasta"
        write_fasta(path, [FastaRecord(id=accession, seq=sequence)])
        written.append(path)

    index_path = write_table(
        step_dir / OUT_INDEX,
        [{"accession": accession,
          "length": len(sequences[accession]),
          "palmcore_rows": share_count[accession],
          "fasta": paths.rel(out_dir / f"{accession}.fasta")}
         for accession in sorted(sequences)],
        fieldnames=["accession", "length", "palmcore_rows", "fasta"],
    )

    shared = {a: n for a, n in share_count.items() if n > 1}
    if shared:
        log.info("%d accession(s) are the best hit for more than one palmcore "
                 "(max %d); one query FASTA each",
                 len(shared), max(shared.values()))

    log.info("wrote %d query FASTA files to %s", len(written), out_dir)

    return StepResult(
        inputs=[mapping_path],
        outputs=[index_path, out_dir],
        parameters={"one_fasta_per": "matched_id"},
        counts={
            "mapping_rows": len(rows),
            "query_fastas": len(written),
            "accessions_shared_by_multiple_palmcore": len(shared),
        },
        message=f"{len(written)} query FASTA files",
    )


main = main_for(SPEC, run)

if __name__ == "__main__":  # pragma: no cover
    main()
