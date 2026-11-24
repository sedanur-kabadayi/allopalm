#!/usr/bin/env python3
"""Fetch a taxon's protein sequences from NCBI and build the MMseqs2 index.

A new family is one command away::

    python scripts/build_database.py --config config/flaviviridae.yaml \\
        --email you@example.org

The build date and the source accession count are written to
``<database>.provenance.json`` and copied into the run manifest by step 004.
A search is only reproducible if the thing being searched is pinned.

NCBI asks automated clients to identify themselves.  Pass ``--email``, set
``NCBI_EMAIL``, or run in a terminal and you will be asked (the answer is used
for that run only and is never saved).  Nothing else is read from your environment.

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
from virus_allostery.errors import ConfigError, PipelineError       # noqa: E402
from virus_allostery.ncbi import (build_query, fetch_protein_records,  # noqa: E402
                                  resolve_email)
from virus_allostery.reference_build import (AUDIT_FIELDS,          # noqa: E402
                                             ExtractionSettings,
                                             merge_reference, process_genpept)
from virus_allostery.stepbase import paths_for                      # noqa: E402
from virus_allostery.util import (configure_logging, ensure_dir,    # noqa: E402
                                  get_logger, read_fasta, require_tool,
                                  run_cmd, sha256_file, tool_version,
                                  write_fasta, write_table)

log = get_logger("build_database")

def build_index(fasta: Path, database: Path) -> None:
    require_tool("mmseqs", why="building the search database")
    ensure_dir(database.parent)
    run_cmd(["mmseqs", "createdb", str(fasta), str(database)], logger=log)
    run_cmd(["mmseqs", "createindex", str(database),
             str(ensure_dir(database.parent / "tmp"))], logger=log, check=False)


@dataclass
class BuildJob:
    """One step of building the reference and search sets."""

    role: str                  # standalone | polyproteins | reference | source
    query: str
    fasta: Path
    index: Optional[Path] = None
    rettype: str = "fasta"     # "gp" for GenPept, which carries the annotation
    max_records: Optional[int] = None
    derived: bool = False      # produced from other jobs rather than fetched


#: records one fetch may hold before it is sampled by genus instead
DEFAULT_BUDGET = 5000
#: layouts whose partners are separate records, not parts of one polyprotein
PAIRED_LAYOUTS = {"segmented", "separate_genes"}


def reference_query(config) -> str:
    """``taxon.ncbi_query``, or -- when it is ``auto`` or absent -- one built here.

    Built from the taxon, the polymerase names the config already lists under
    ``hit_selection.require_annotation_any`` and the length range, so a family
    needs no hand-written Entrez query. The name is matched in the protein-name
    field or the title (see ``ncbi.name_clause``).
    """
    given = config.get("taxon.ncbi_query", None)
    if given and str(given).strip().lower() != "auto":
        return str(given)
    taxon = config.require("taxon.name")
    names = list(config.get("hit_selection.require_annotation_any", None) or [])
    if not names:
        raise ConfigError(
            "taxon.ncbi_query is 'auto' but hit_selection.require_annotation_any "
            "lists no polymerase names to search for. Name them there, or write "
            "taxon.ncbi_query yourself.")
    length_range = (config.get("taxon.length_range", None)
                    or config.get("hit_selection.length_range", None))
    return build_query(taxon, names, length_range)


def plan_jobs(config, paths) -> List[BuildJob]:
    """What to fetch and build, decided from the config alone (no network).

    Two different record sets are in play, and conflating them was a bug:

    reference  the polymerase itself. Step 002 matches each palmcore to one of
               these. It is what was deposited as the mature protein, plus --
               when ``taxon.polyprotein_extraction`` is set -- polymerases cut
               out of annotated polyproteins using their own annotation.
    source     the records that *contain* the polymerase, which for a
               same_polyprotein family means the polyprotein. Step 006 looks for
               partners inside them. Built only when ``search.ncbi_query`` is
               set; otherwise the search database is built from the reference
               set, which is right when nothing lives in a polyprotein.

    A monomeric family needs no search database at all: steps 003-005 feed only
    partner retrieval and are skipped without partners.
    """
    ref_query = reference_query(config)
    ref_fasta = paths.resolve(config.require("taxon.reference_fasta"))
    settings = ExtractionSettings.from_config(config)

    database = config.get("search.database", None)
    database = paths.resolve(database) if database else None
    source_query = config.get("search.ncbi_query", None)

    jobs: List[BuildJob] = []
    if settings is None:
        jobs.append(BuildJob(role="reference", query=ref_query, fasta=ref_fasta))
    else:
        if settings.combine == "add":
            jobs.append(BuildJob(role="standalone", query=ref_query,
                                 fasta=Path(str(ref_fasta) + ".standalone.faa")))
        jobs.append(BuildJob(role="polyproteins", query=settings.query,
                             fasta=Path(str(ref_fasta) + ".polyproteins.gp"),
                             rettype="gp", max_records=settings.max_records))
        jobs.append(BuildJob(
            role="reference", derived=True, fasta=ref_fasta,
            query=("merge of the standalone records and the polymerases cut from "
                   "the polyproteins" if settings.combine == "add"
                   else "the polymerases cut from the polyproteins only")))
    reference = next(j for j in jobs if j.role == "reference")

    if database is None:
        return jobs
    partners = list(config.get("complex.partners", None) or [])
    layout = config.get("complex.layout", "same_polyprotein")
    if not source_query and partners and layout in PAIRED_LAYOUTS:
        # The partners live on their own accessions, so a database of the
        # polymerase alone has nothing for step 006 to find. Fetch each partner
        # with its own names and length range (each sampled by genus, as the
        # polymerase is) and index the three together.
        taxon = str(config.require("taxon.name"))
        for partner in partners:
            names = list(partner.get("require_annotation_any") or [partner["name"]])
            jobs.append(BuildJob(
                role=f"partner:{partner['name']}",
                query=build_query(taxon, names, partner.get("length_range")),
                fasta=Path(str(database) + f".partner_{partner['name']}.faa")))
        jobs.append(BuildJob(
            role="source", derived=True, index=database,
            fasta=Path(str(database) + ".source.faa"),
            query="the polymerase and every partner subunit, each fetched by "
                  "its own query"))
        return jobs
    if source_query:
        jobs.append(BuildJob(role="source", query=" ".join(str(source_query).split()),
                             fasta=Path(str(database) + ".source.faa"), index=database,
                             max_records=5000))
    else:
        reference.index = database
    return jobs


def merge_source(jobs: List[BuildJob]) -> int:
    """Write the combined source FASTA from the polymerase and partner sets.

    Sequences are de-duplicated by record id (the same record can match two
    queries); returns how many records the combined file holds.
    """
    source = next((j for j in jobs if j.role == "source" and j.derived), None)
    if source is None:
        return 0
    parts = [next(j for j in jobs if j.role == "reference")] + [
        j for j in jobs if j.role.startswith("partner:")]
    seen, merged = set(), []
    for job in parts:
        for record in read_fasta(job.fasta):
            if record.id not in seen:
                seen.add(record.id)
                merged.append(record)
    write_fasta(source.fasta, merged)
    log.info("source database FASTA: %d record(s) from %s", len(merged),
             ", ".join(j.role for j in parts))
    return len(merged)


def extract_and_merge(config, paths, jobs: List[BuildJob],
                      settings: ExtractionSettings) -> dict:
    """Cut polymerases out of the fetched polyproteins and merge the set.

    Writes the extracted FASTA and a per-record audit beside the reference set,
    prints what happened, and returns the numbers for the provenance file.
    """
    by_role = {j.role: j for j in jobs}
    gp = by_role["polyproteins"].fasta
    final = by_role["reference"].fasta

    result = process_genpept(gp.read_text(), settings)
    extracted_path = write_fasta(Path(str(final) + ".extracted.faa"), result.kept)
    audit_path = write_table(Path(str(final) + ".extraction.tsv"), result.audit_rows,
                             fieldnames=AUDIT_FIELDS)

    print()
    print("  polymerase extraction from annotated polyproteins")
    for line in result.summary_lines():
        print("    " + line)
    print(f"    audit: {audit_path}")
    print()

    standalone = []
    if "standalone" in by_role:
        standalone = read_fasta(by_role["standalone"].fasta)
    merged = merge_reference(standalone, result.kept, settings.combine)
    if not merged:
        raise PipelineError(
            "the reference set is empty after extraction. See the audit for why "
            f"every polyprotein was rejected: {audit_path}")
    write_fasta(final, merged)
    log.info("reference set: %d record(s) = %d standalone + %d extracted "
             "(combine: %s) -> %s", len(merged), len(standalone),
             len(result.kept), settings.combine, final)
    return {
        "settings": {"prefer": settings.prefer, "combine": settings.combine,
                     "length_range": settings.length_range,
                     "mature_names": settings.mature_names},
        "records_parsed": result.summary["records"],
        "extracted": result.summary["extracted"],
        "kept": result.summary["kept"],
        "by_decision": result.summary["by_decision"],
        "by_source": result.summary["by_source"],
        "standalone_records": len(standalone),
        "reference_records": len(merged),
        "audit": str(audit_path),
        "extracted_fasta": str(extracted_path),
    }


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
                        help="re-download even if the files already exist")
    parser.add_argument("--max-records", type=int, default=None,
                        help="override the record budget for the source and "
                             "polyprotein queries (default 5000)")
    parser.add_argument("--dry-run", action="store_true",
                        help="print what would be fetched and built, then stop")
    parser.add_argument("-v", "--verbose", action="store_true")
    args = parser.parse_args(argv)

    import logging
    configure_logging(logging.DEBUG if args.verbose else logging.INFO)

    config = load_config(args.config)
    paths = paths_for(config)
    jobs = plan_jobs(config, paths)
    settings = ExtractionSettings.from_config(config)

    print()
    for job in jobs:
        kind = " (derived)" if job.derived else ""
        print(f"  {job.role + kind:<22} {job.fasta}")
        print(f"  {'':<22} {'' if job.derived else 'query: '}{job.query}")
        if job.index:
            print(f"  {'':<22} -> MMseqs2 index {job.index}")
    if not any(j.index for j in jobs):
        print("\n  No search database: steps 003-005 feed only partner retrieval and "
              "are skipped for a family without partners.")
    print()
    if args.dry_run:
        print("--dry-run: nothing fetched.")
        return 0

    needs_fetch = [j for j in jobs if not j.derived and (not j.fasta.exists() or args.force)]
    if needs_fetch:
        args.email = resolve_email(args.email)
        if not args.email:
            parser.error(
                "NCBI asks automated clients to identify themselves. "
                "Pass --email, set NCBI_EMAIL, or run in a terminal to be asked."
            )

    records = []
    for job in (j for j in jobs if not j.derived):
        info: dict = {}
        if job.fasta.exists() and not args.force:
            from virus_allostery.ncbi import count_records
            n = count_records(job.fasta, job.rettype)
            log.info("%s already exists (%d records); use --force to re-download",
                     job.fasta, n)
        else:
            budget = args.max_records or job.max_records or DEFAULT_BUDGET
            info = fetch_protein_records(
                job.query, args.email, job.fasta, rettype=job.rettype,
                api_key=args.api_key, max_records=budget,
                taxon=str(config.require("taxon.name")))
            n = int(info["n_written"])
            log.info("wrote %d records to %s", n, job.fasta)
        entry = {"role": job.role, "ncbi_query": job.query,
                 "n_records": n, "file": str(job.fasta),
                 "sha256": sha256_file(job.fasta)}
        if info.get("sampled_by"):
            entry.update(sampled_by=info["sampled_by"], per_genus=info["per_genus"],
                         strata=info["strata"])
        records.append(entry)

    extraction = None
    if settings is not None:
        extraction = extract_and_merge(config, paths, jobs, settings)
    merge_source(jobs)
    for job in jobs:
        if job.derived and job.fasta.exists():
            records.append({"role": job.role, "ncbi_query": job.query,
                            "n_records": len(read_fasta(job.fasta)),
                            "file": str(job.fasta), "sha256": sha256_file(job.fasta)})

    indexed_job = next((j for j in jobs if j.index), None)
    indexed = next((r for r in records if indexed_job and r["file"] == str(indexed_job.fasta)),
                   records[-1])
    provenance = {
        "built_at": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "taxon": config.get("taxon.name"),
        # the indexed set, which is what a search actually runs against
        "ncbi_query": indexed["ncbi_query"],
        "n_sequences": indexed["n_records"],
        "fasta": indexed["file"],
        "fasta_sha256": indexed["sha256"],
        "jobs": records,
        "polyprotein_extraction": extraction,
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
    out_base = anchor if anchor is not None else next(
        j for j in jobs if j.role == "reference").fasta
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
