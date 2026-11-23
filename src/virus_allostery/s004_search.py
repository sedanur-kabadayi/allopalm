"""s004 - Homology search against the pinned local database.

Replaces ``004. BLAST submit for interactive selection``.

The web BLAST submission is gone: no RIDs, no polling, no rate limit, and no
remote database that updates underneath you between runs.  The database is
built once by ``scripts/build_database.py`` and searched many times, and its
build date and accession count are recorded in the manifest -- a search is only
reproducible if the thing being searched is pinned.
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Dict, List

from .errors import PipelineError, ValidationError
from .search_engine import HIT_COLUMNS, SearchSpec, hits_from_tsv, run_search
from .stepbase import StepPlan, StepResult, main_for
from .steps import step_by_number
from .util import FastaRecord, get_logger, read_fasta, read_table, write_fasta

SPEC = step_by_number(4)
log = get_logger(SPEC.module)

IN_INDEX = "query_index.tsv"
OUT_QUERIES = "queries_combined.faa"
OUT_HITS = "hits_raw.tsv"
OUT_PROVENANCE = "database_provenance.json"


def _database(config, paths) -> Path:
    return paths.resolve(config.require("search.database"))


def plan(config, paths) -> StepPlan:
    step_dir = paths.step_dir(SPEC.number, create=False)
    spec = SearchSpec.from_config(config, paths)
    return StepPlan(
        inputs=[paths.step_dir(3, create=False) / IN_INDEX],
        outputs=[step_dir / OUT_HITS, step_dir / OUT_PROVENANCE],
        parameters={"search": spec.as_parameters()},
        tools=["mmseqs"] if spec.engine == "mmseqs2" else ["blastp"],
    )


def read_provenance(database: Path) -> Dict:
    """Database build metadata written by scripts/build_database.py."""
    for candidate in (Path(str(database) + ".provenance.json"),
                      database.parent / "provenance.json"):
        if candidate.exists():
            try:
                return json.loads(candidate.read_text())
            except json.JSONDecodeError:
                log.warning("database provenance at %s is not valid JSON", candidate)
    return {}


def run(config, paths) -> StepResult:
    step_dir = paths.step_dir(SPEC.number)
    index_path = paths.step_dir(3, create=False) / IN_INDEX
    if not index_path.exists():
        raise PipelineError(f"s004 needs s003 output: {index_path}")

    database = _database(config, paths)
    spec = SearchSpec.from_config(config, paths)

    provenance = read_provenance(database)
    if provenance:
        log.info("database: %s (built %s, %s source accessions)",
                 database.name, provenance.get("built_at", "?"),
                 provenance.get("n_sequences", "?"))
    else:
        log.warning(
            "no provenance file beside %s. The search is only reproducible if the "
            "database is pinned -- rebuild it with scripts/build_database.py so "
            "its build date and accession count are recorded.", database
        )

    # one combined query file: a single search is both faster and more
    # reproducible than one invocation per accession
    rows = read_table(index_path)
    records: List[FastaRecord] = []
    for row in rows:
        fasta = paths.resolve(row["fasta"])
        if not fasta.exists():
            raise PipelineError(f"query FASTA listed in the index is missing: {fasta}")
        records.extend(read_fasta(fasta))
    if not records:
        raise ValidationError(f"{index_path} listed no usable query sequences")

    queries_path = write_fasta(step_dir / OUT_QUERIES, records)
    log.info("searching %d quer%s against %s", len(records),
             "y" if len(records) == 1 else "ies", database)

    hits_path = run_search(queries_path, database, step_dir / OUT_HITS,
                           spec=spec, workdir=step_dir, columns=HIT_COLUMNS)
    hits = hits_from_tsv(hits_path)

    queries_with_hits = {h.query for h in hits}
    missing = [r.id for r in records if r.id not in queries_with_hits]
    if missing:
        log.warning("%d quer%s returned no hit at all: %s", len(missing),
                    "y" if len(missing) == 1 else "ies", ", ".join(missing[:8]))
    if not hits:
        raise ValidationError(
            f"the search returned no hits for any of the {len(records)} queries.\n"
            f"  database: {database}\n"
            f"  evalue:   {spec.evalue}\n"
            "  Either the database does not contain this family, or the "
            "thresholds are wrong for it."
        )

    provenance_path = step_dir / OUT_PROVENANCE
    provenance_path.write_text(json.dumps({
        "database": str(database),
        "engine": spec.engine,
        "search": spec.as_parameters(),
        "database_provenance": provenance,
        "n_queries": len(records),
        "n_hits": len(hits),
        "queries_without_hits": missing,
    }, indent=2))

    log.info("%d hits for %d/%d queries", len(hits), len(queries_with_hits), len(records))

    return StepResult(
        inputs=[index_path, database],
        outputs=[queries_path, hits_path, provenance_path],
        parameters={"search": spec.as_parameters(),
                    "database_built_at": provenance.get("built_at"),
                    "database_n_sequences": provenance.get("n_sequences")},
        counts={
            "queries": len(records),
            "queries_with_hits": len(queries_with_hits),
            "queries_without_hits": len(missing),
            "hits": len(hits),
        },
        message=f"{len(hits)} hits for {len(queries_with_hits)}/{len(records)} queries",
    )


main = main_for(SPEC, run)

if __name__ == "__main__":  # pragma: no cover
    main()
