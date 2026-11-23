#!/usr/bin/env python3
"""Fetch a taxon's protein sequences from NCBI and build the MMseqs2 index.

A new family is one command away::

    python scripts/build_database.py --config config/flaviviridae.yaml \\
        --email you@example.org

The build date and the source accession count are written to
``<database>.provenance.json`` and copied into the run manifest by step 004.
A search is only reproducible if the thing being searched is pinned.

NCBI asks automated clients to identify themselves.  Pass ``--email`` or set
``NCBI_EMAIL``; nothing is read from your environment otherwise.

    --fasta-only   download the sequences, skip the MMseqs2 index
    --force        re-download even if the FASTA is already there
"""

from __future__ import annotations

import argparse
from dataclasses import dataclass
import json
import os
import sys
import time
from datetime import datetime, timezone
from pathlib import Path
from typing import List, Optional

SRC = Path(__file__).resolve().parent.parent / "src"
if SRC.is_dir() and str(SRC) not in sys.path:
    sys.path.insert(0, str(SRC))

from virus_allostery.config import load_config                      # noqa: E402
from virus_allostery.errors import PipelineError                    # noqa: E402
from virus_allostery.ncbi import fetch_protein_fasta                # noqa: E402
from virus_allostery.stepbase import paths_for                      # noqa: E402
from virus_allostery.util import (configure_logging, ensure_dir,    # noqa: E402
                                  get_logger, read_fasta, require_tool,
                                  run_cmd, sha256_file, tool_version)

log = get_logger("build_database")

def build_index(fasta: Path, database: Path) -> None:
    require_tool("mmseqs", why="building the search database")
    ensure_dir(database.parent)
    run_cmd(["mmseqs", "createdb", str(fasta), str(database)], logger=log)
    run_cmd(["mmseqs", "createindex", str(database),
             str(ensure_dir(database.parent / "tmp"))], logger=log, check=False)


@dataclass
class BuildJob:
    """One NCBI fetch, and optionally the MMseqs2 index built from it."""

    role: str                  # "reference" or "source"
    query: str
    fasta: Path
    index: Optional[Path] = None


def plan_jobs(config, paths) -> List[BuildJob]:
    """What to fetch and build, decided from the config alone (no network).

    Two different record sets are in play, and conflating them was a bug:

    reference  the polymerase itself, as deposited as a mature protein. Step 002
               matches each palmcore to one of these.
    source     the records that *contain* the polymerase, which for a
               same_polyprotein family means the polyprotein. Step 006 looks for
               partners inside them. Built only when ``search.ncbi_query`` is
               set; otherwise the search database is built from the reference
               set, which is right when nothing lives in a polyprotein.

    A monomeric family needs no search database at all: steps 003-005 feed only
    partner retrieval and are skipped without partners.
    """
    reference = BuildJob(
        role="reference",
        query=config.require("taxon.ncbi_query"),
        fasta=paths.resolve(config.require("taxon.reference_fasta")),
    )
    database = config.get("search.database", None)
    database = paths.resolve(database) if database else None
    source_query = config.get("search.ncbi_query", None)

    jobs = [reference]
    if database is None:
        return jobs
    if source_query:
        jobs.append(BuildJob(role="source", query=" ".join(str(source_query).split()),
                             fasta=Path(str(database) + ".source.faa"), index=database))
    else:
        reference.index = database
    return jobs


def main(argv: Optional[List[str]] = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--config", required=True, type=Path)
    parser.add_argument("--email", default=os.environ.get("NCBI_EMAIL"),
                        help="contact address for NCBI (or set NCBI_EMAIL)")
    parser.add_argument("--api-key", default=os.environ.get("NCBI_API_KEY"),
                        help="optional NCBI API key, raises the rate limit")
    parser.add_argument("--fasta-only", action="store_true",
                        help="download sequences but do not build the index")
    parser.add_argument("--force", action="store_true",
                        help="re-download even if the FASTA already exists")
    parser.add_argument("--max-records", type=int, default=5000,
                        help="refuse a source query matching more records than this "
                             "(default 5000); the reference set is not capped")
    parser.add_argument("--dry-run", action="store_true",
                        help="print what would be fetched and built, then stop")
    parser.add_argument("-v", "--verbose", action="store_true")
    args = parser.parse_args(argv)

    import logging
    configure_logging(logging.DEBUG if args.verbose else logging.INFO)

    config = load_config(args.config)
    paths = paths_for(config)
    jobs = plan_jobs(config, paths)

    print()
    for job in jobs:
        print(f"  {job.role:<10} {job.fasta}")
        print(f"  {'':<10} query: {job.query}")
        if job.index:
            print(f"  {'':<10} -> MMseqs2 index {job.index}")
    if len(jobs) == 1 and jobs[0].index is None:
        print("\n  No search database: steps 003-005 feed only partner retrieval and "
              "are skipped for a family without partners.")
    print()
    if args.dry_run:
        print("--dry-run: nothing fetched.")
        return 0

    if not args.email:
        parser.error(
            "NCBI asks automated clients to identify themselves. "
            "Pass --email or set NCBI_EMAIL."
        )

    records = []
    for job in jobs:
        if job.fasta.exists() and not args.force:
            n = len(read_fasta(job.fasta))
            log.info("%s already exists (%d sequences); use --force to re-download",
                     job.fasta, n)
        else:
            info = fetch_protein_fasta(
                job.query, args.email, job.fasta, api_key=args.api_key,
                max_records=args.max_records if job.role == "source" else None)
            n = int(info["n_written"])
            log.info("wrote %d sequences to %s", n, job.fasta)
        records.append({"role": job.role, "ncbi_query": job.query,
                        "n_sequences": n, "fasta": str(job.fasta),
                        "fasta_sha256": sha256_file(job.fasta)})

    indexed = next((r for j, r in zip(jobs, records) if j.index), records[0])
    provenance = {
        "built_at": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "taxon": config.get("taxon.name"),
        # the indexed set, which is what a search actually runs against
        "ncbi_query": indexed["ncbi_query"],
        "n_sequences": indexed["n_sequences"],
        "fasta": indexed["fasta"],
        "fasta_sha256": indexed["fasta_sha256"],
        "jobs": records,
        "mmseqs_version": tool_version("mmseqs"),
    }

    anchor = None
    for job in jobs:
        if job.index:
            anchor = job.index
            if args.fasta_only:
                log.info("--fasta-only: skipping the MMseqs2 index")
            else:
                build_index(job.fasta, job.index)
                provenance["database"] = str(job.index)
    out_base = anchor if anchor is not None else jobs[0].fasta
    provenance_path = Path(str(out_base) + ".provenance.json")
    ensure_dir(provenance_path.parent)
    provenance_path.write_text(json.dumps(provenance, indent=2))
    log.info("provenance written to %s", provenance_path)
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except PipelineError as err:
        print(f"\nerror: {err}\n", file=sys.stderr)
        sys.exit(1)
