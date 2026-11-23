#!/usr/bin/env python3
"""Fetch a query FASTA for each partner subunit a config declares.

    python scripts/fetch_partner_queries.py --config config/coronaviridae.yaml \\
        --email you@example.org

Step 006 searches each partner's own query sequences against the source
records, so every entry in ``complex.partners`` needs a ``query_fasta``. This
builds them from NCBI, using the partner's ``require_annotation_any`` as the
protein names and its ``length_range`` as a bound.

    --dry-run        print the queries without contacting NCBI
    --partner NAME   just that one
    --max-sequences  cap per partner (default 200; a query set, not a database)
    --force          overwrite files that already exist

A config with ``partners: []`` has nothing to do and the script says so.

Written alongside each FASTA is a ``.provenance.json`` recording the exact
Entrez query, what NCBI reported, and what survived the length filter -- the
query set is only reproducible if the query is written down.
"""

from __future__ import annotations

import argparse
import json
import os
import sys
from pathlib import Path
from typing import List, Optional

SRC = Path(__file__).resolve().parent.parent / "src"
if SRC.is_dir() and str(SRC) not in sys.path:
    sys.path.insert(0, str(SRC))

from virus_allostery.config import load_config                      # noqa: E402
from virus_allostery.errors import PipelineError, ValidationError   # noqa: E402
from virus_allostery.ncbi import (build_query, fetch_protein_fasta,  # noqa: E402
                                  filter_by_length, resolve_email)
from virus_allostery.stepbase import paths_for                      # noqa: E402
from virus_allostery.util import configure_logging, get_logger      # noqa: E402

log = get_logger("fetch_partners")


def main(argv: Optional[List[str]] = None) -> int:
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--config", required=True, type=Path)
    parser.add_argument("--email", default=os.environ.get("NCBI_EMAIL"),
                        help="contact address for NCBI (or set NCBI_EMAIL)")
    parser.add_argument("--api-key", default=os.environ.get("NCBI_API_KEY"))
    parser.add_argument("--partner", help="fetch only this partner")
    parser.add_argument("--max-sequences", type=int, default=200)
    parser.add_argument("--dry-run", action="store_true",
                        help="print the Entrez queries and stop")
    parser.add_argument("--force", action="store_true")
    parser.add_argument("-v", "--verbose", action="store_true")
    args = parser.parse_args(argv)

    import logging
    configure_logging(logging.DEBUG if args.verbose else logging.INFO)

    config = load_config(args.config)
    paths = paths_for(config)
    taxon = config.require("taxon.name")
    partners = config.partners

    if not partners:
        print(f"{config.run_name}: complex.partners is empty -- this family's "
              "polymerase is modelled as a monomer, so there is nothing to fetch.")
        return 0

    if args.partner:
        partners = [p for p in partners if p.get("name") == args.partner]
        if not partners:
            names = [p.get("name") for p in config.partners]
            print(f"no partner named {args.partner!r}; the config declares {names}",
                  file=sys.stderr)
            return 1

    if not args.dry_run:
        args.email = resolve_email(args.email)
    if not args.email and not args.dry_run:
        parser.error("NCBI asks automated clients to identify themselves. "
                     "Pass --email, set NCBI_EMAIL, or run in a terminal to be asked.")

    planned = []
    for partner in partners:
        name = partner["name"]
        keywords = list(partner.get("require_annotation_any") or [name])
        length_range = partner.get("length_range")
        target = partner.get("query_fasta")
        if not target:
            raise ValidationError(
                f"partner {name!r} has no query_fasta path in the config")
        planned.append({
            "name": name,
            "path": paths.resolve(target),
            "length_range": length_range,
            "query": build_query(taxon, keywords, length_range),
        })

    print()
    for item in planned:
        print(f"  {item['name']:<10} -> {item['path']}")
        print(f"  {'':<10}    {item['query']}")
    print()

    if args.dry_run:
        print("--dry-run: nothing fetched.")
        return 0

    results = []
    for item in planned:
        path = item["path"]
        if path.exists() and not args.force:
            log.info("%s already exists; use --force to refetch", path)
            results.append({"name": item["name"], "skipped": True})
            continue
        log.info("fetching %s", item["name"])
        provenance = fetch_protein_fasta(
            item["query"], args.email, path,
            api_key=args.api_key, max_sequences=args.max_sequences)
        counts = filter_by_length(path, item["length_range"])
        provenance.update({
            "partner": item["name"], "taxon": taxon,
            "length_range": item["length_range"],
            "n_after_length_filter": counts["after"],
            "n_dropped_by_length": counts["dropped"],
            "max_sequences": args.max_sequences,
        })
        Path(str(path) + ".provenance.json").write_text(
            json.dumps(provenance, indent=2))
        results.append({"name": item["name"], **counts})
        log.info("%s: %d sequences written to %s",
                 item["name"], counts["after"], path)

    print("\nsummary")
    for r in results:
        if r.get("skipped"):
            print(f"  {r['name']:<10} skipped (already present)")
        else:
            print(f"  {r['name']:<10} {r['after']:>4} sequences "
                  f"({r['dropped']} dropped by length)")
    print("\nThese are preset keyword and length values and are NOT verified. "
          "Check a few records before relying on them.")
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except PipelineError as err:
        print(f"\nerror: {err}\n", file=sys.stderr)
        sys.exit(1)
