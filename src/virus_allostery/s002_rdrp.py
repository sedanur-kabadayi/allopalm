"""s002 - Full-length polymerase sequences matched to each palmcore.

Ported from ``002. RdRp``.  Same method: MMseqs2 search of the palmcore
sequences against a reference set of full-length polymerases, best hit per
query by bitscore, one FASTA record per distinct target.

Two changes, both recorded in the manifest rather than silent:

* The canonical mapping is written as CSV.  The coloured spreadsheet is still
  produced when ``openpyxl`` is installed, but no step reads it -- an
  interchange format between pipeline steps should not need a spreadsheet
  library to parse.
* The genus keyword table moved into the config (``taxon.genus_patterns``).
  It was a coronavirus-only list; it is now optional and family-supplied.
"""

from __future__ import annotations

from pathlib import Path
from typing import Dict, List, Optional

from .errors import PipelineError, ValidationError
from .search_engine import (HIT_COLUMNS, SearchSpec, best_hit_per_query,
                            hits_from_tsv, run_search)
from .stepbase import StepPlan, StepResult, main_for
from .steps import step_by_number
from .util import (FastaRecord, get_logger, read_fasta, write_fasta, write_table)

SPEC = step_by_number(2)
log = get_logger(SPEC.module)

IN_PALMCORE = "palmcore.faa"
OUT_HITS = "search_hits.tsv"
OUT_FASTA = "rdrp_unique.faa"
OUT_MAPPING = "palmcore_rdrp_mapping.csv"
OUT_XLSX = "palmcore_rdrp_mapping.xlsx"

MAPPING_FIELDS = [
    "sotu_id", "matched_id", "genus", "pident", "evalue", "bits",
    "core_length", "rdrp_length", "organism", "annotation",
    "core_domain_seq", "full_rdrp_seq",
]


def _reference_fasta(config, paths) -> Path:
    return paths.resolve(config.require("taxon.reference_fasta"))


def plan(config, paths) -> StepPlan:
    step_dir = paths.step_dir(SPEC.number, create=False)
    spec = SearchSpec.from_config(config, paths)
    return StepPlan(
        inputs=[paths.step_dir(1, create=False) / IN_PALMCORE, _reference_fasta(config, paths)],
        outputs=[step_dir / OUT_HITS, step_dir / OUT_FASTA, step_dir / OUT_MAPPING],
        parameters={
            "search": spec.as_parameters(),
            "length_range": config.get("taxon.length_range", None),
            "best_hit_rule": "max bitscore, ties by lower e-value then target id",
        },
        tools=["mmseqs"] if spec.engine == "mmseqs2" else ["blastp"],
    )


def classify_genus(description: str, patterns: Optional[Dict[str, List[str]]]) -> str:
    """Label a sequence by keyword, using the config's table.

    Returns "" when no table is configured -- genus labelling is a convenience
    for the human-facing spreadsheet, not something the pipeline depends on.
    """
    if not patterns:
        return ""
    text = (description or "").lower()
    for genus, keywords in patterns.items():
        for keyword in keywords or []:
            if str(keyword).lower() in text:
                return genus
    return patterns.get("_default", "Unknown") if isinstance(patterns, dict) else "Unknown"


def _write_xlsx(path: Path, rows: List[Dict], colours: Optional[Dict[str, str]]) -> Optional[Path]:
    try:
        from openpyxl import Workbook
        from openpyxl.styles import Font, PatternFill
    except ImportError:
        log.info("openpyxl not installed; skipping %s (the CSV is the canonical "
                 "mapping, nothing downstream reads the spreadsheet)", path.name)
        return None

    workbook = Workbook()
    sheet = workbook.active
    sheet.append(MAPPING_FIELDS)
    for cell in sheet[1]:
        cell.font = Font(bold=True)
    for row in rows:
        sheet.append([row.get(field, "") for field in MAPPING_FIELDS])
        colour = (colours or {}).get(row.get("genus", ""), None)
        if colour:
            fill = PatternFill(start_color=colour, end_color=colour, fill_type="solid")
            for cell in sheet[sheet.max_row]:
                cell.fill = fill
    workbook.save(path)
    return path


def run(config, paths) -> StepResult:
    step_dir = paths.step_dir(SPEC.number)
    palmcore_path = paths.step_dir(1, create=False) / IN_PALMCORE
    reference_path = _reference_fasta(config, paths)

    if not palmcore_path.exists():
        raise PipelineError(f"s002 needs s001 output: {palmcore_path}")
    if not reference_path.exists():
        raise PipelineError(
            f"reference polymerase FASTA not found: {reference_path}\n"
            f"  Fetch it with: python scripts/build_database.py --config "
            f"{config.source} --fasta-only"
        )

    palmcore = read_fasta(palmcore_path)
    reference = read_fasta(reference_path)
    log.info("%d palmcore queries vs %d reference polymerases",
             len(palmcore), len(reference))

    length_range = config.get("taxon.length_range", None)
    if length_range:
        lo, hi = length_range
        kept = [r for r in reference if lo <= len(r.seq) <= hi]
        if not kept:
            raise ValidationError(
                f"taxon.length_range {length_range} excluded all {len(reference)} "
                f"reference sequences (lengths "
                f"{min(len(r.seq) for r in reference)}-"
                f"{max(len(r.seq) for r in reference)} aa)"
            )
        if len(kept) != len(reference):
            log.info("length filter %s: %d of %d reference sequences kept",
                     length_range, len(kept), len(reference))
            reference_path = write_fasta(step_dir / "reference_filtered.faa", kept)
        reference = kept

    spec = SearchSpec.from_config(config, paths)
    hits_tsv = run_search(palmcore_path, reference_path, step_dir / OUT_HITS,
                          spec=spec, workdir=step_dir, columns=HIT_COLUMNS)
    hits = hits_from_tsv(hits_tsv)
    if not hits:
        raise ValidationError(
            f"the search returned no hits for {len(palmcore)} palmcore queries. "
            "Check search.sensitivity and search.evalue, and that the reference "
            "set really is this taxon's polymerases."
        )
    log.info("%d hits, %d queries with at least one", len(hits),
             len({h.query for h in hits}))

    best = best_hit_per_query(hits)
    unmatched = [r.id for r in palmcore if r.id not in best]
    if unmatched:
        log.warning("%d palmcore quer%s produced no hit: %s", len(unmatched),
                    "y" if len(unmatched) == 1 else "ies", ", ".join(unmatched[:8]))

    # one FASTA record per distinct target; all palmcores keep their row below
    unique: Dict[str, str] = {}
    for sotu in sorted(best):
        hit = best[sotu]
        unique.setdefault(hit.target, hit.tseq)
    if not unique:
        raise ValidationError("no full-length polymerase sequences were recovered")

    missing_seq = [t for t, s in unique.items() if not s]
    if missing_seq:
        raise ValidationError(
            f"{len(missing_seq)} target(s) came back without a sequence "
            f"(e.g. {missing_seq[:3]}); the search output is missing the tseq column"
        )

    fasta_path = write_fasta(
        step_dir / OUT_FASTA,
        [FastaRecord(id=target, seq=seq) for target, seq in sorted(unique.items())],
    )

    genus_patterns = config.get("taxon.genus_patterns", None)
    rows: List[Dict] = []
    for record in palmcore:
        hit = best.get(record.id)
        rows.append({
            "sotu_id": record.id,
            "matched_id": hit.target if hit else "",
            "genus": classify_genus(hit.theader if hit else "", genus_patterns),
            "pident": hit.pident if hit else "",
            "evalue": hit.evalue if hit else "",
            "bits": hit.bits if hit else "",
            "core_length": len(record.seq),
            "rdrp_length": len(hit.tseq) if hit else "",
            "organism": (hit.organism or "") if hit else "",
            "annotation": hit.annotation if hit else "",
            "core_domain_seq": record.seq,
            "full_rdrp_seq": hit.tseq if hit else "",
        })
    rows.sort(key=lambda r: (r["matched_id"], r["sotu_id"]))

    mapping_path = write_table(step_dir / OUT_MAPPING, rows, fieldnames=MAPPING_FIELDS)
    outputs = [hits_tsv, fasta_path, mapping_path]

    xlsx = _write_xlsx(step_dir / OUT_XLSX, rows, config.get("taxon.genus_colours", None))
    if xlsx:
        outputs.append(xlsx)

    log.info("%d palmcore -> %d distinct full-length polymerases",
             len(best), len(unique))

    return StepResult(
        inputs=[palmcore_path, reference_path],
        outputs=outputs,
        parameters={"search": spec.as_parameters()},
        counts={
            "palmcore_queries": len(palmcore),
            "reference_sequences": len(reference),
            "queries_matched": len(best),
            "queries_unmatched": len(unmatched),
            "unique_polymerases": len(unique),
        },
        message=f"{len(best)}/{len(palmcore)} palmcore matched, "
                f"{len(unique)} distinct polymerases",
    )


main = main_for(SPEC, run)

if __name__ == "__main__":  # pragma: no cover
    main()
