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
    parser.add_argument("-v", "--verbose", action="store_true")
    args = parser.parse_args(argv)

    import logging
    configure_logging(logging.DEBUG if args.verbose else logging.INFO)

    config = load_config(args.config)
    paths = paths_for(config)

    if not args.email:
        parser.error(
            "NCBI asks automated clients to identify themselves. "
            "Pass --email or set NCBI_EMAIL."
        )

    query = config.require("taxon.ncbi_query")
    fasta = paths.resolve(config.require("taxon.reference_fasta"))
    database = paths.resolve(config.require("search.database"))

    if fasta.exists() and not args.force:
        n_sequences = len(read_fasta(fasta))
        log.info("%s already exists (%d sequences); use --force to re-download",
                 fasta, n_sequences)
    else:
        info = fetch_protein_fasta(query, args.email, fasta, api_key=args.api_key)
        n_sequences = int(info["n_written"])
        log.info("wrote %d sequences to %s", n_sequences, fasta)

    provenance = {
        "built_at": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "taxon": config.get("taxon.name"),
        "ncbi_query": query,
        "n_sequences": n_sequences,
        "fasta": str(fasta),
        "fasta_sha256": sha256_file(fasta),
        "mmseqs_version": tool_version("mmseqs"),
    }

    if args.fasta_only:
        log.info("--fasta-only: skipping the MMseqs2 index")
    else:
        build_index(fasta, database)
        provenance["database"] = str(database)

    provenance_path = Path(str(database) + ".provenance.json")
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
