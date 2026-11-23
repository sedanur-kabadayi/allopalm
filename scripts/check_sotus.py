#!/usr/bin/env python3
"""Check a curated sOTU id list against PalmDB's taxonomy labels.

    python scripts/check_sotus.py --ids serratus_81_ids.txt \\
        --taxonomy u_tax.tsv --expected Coronaviridae

    # ids in a column of a CSV/TSV
    python scripts/check_sotus.py --ids serratus_81_summary_1.csv \\
        --column palmdb_sotu_id --taxonomy u_tax.tsv --expected Coronaviridae

    # take --expected and the paths from the pipeline config
    python scripts/check_sotus.py --config config/coronaviridae.yaml

Each id is classified ``agree`` / ``conflict`` / ``unlabelled`` / ``not_found``.
Only ``conflict`` is a finding: PalmDB labels the id with a different taxon, so
the id is mistyped or the list was built for another family. The exit status is
1 when there is at least one conflict.

This is a check, not a selector. A family label gives a pool roughly an order of
magnitude larger than a phylogeny-based list, and for Serratus-derived
palmprints the label is predicted from a 40%-identity consensus.
"""

from __future__ import annotations

import argparse
import csv
import sys
from pathlib import Path
from typing import List, Optional

SRC = Path(__file__).resolve().parent.parent / "src"
if SRC.is_dir() and str(SRC) not in sys.path:
    sys.path.insert(0, str(SRC))

from virus_allostery.config import load_config                    # noqa: E402
from virus_allostery.errors import PipelineError                  # noqa: E402
from virus_allostery.palmdb_taxonomy import (RANKS, check_ids,    # noqa: E402
                                             load_taxonomy)
from virus_allostery.stepbase import paths_for                    # noqa: E402
from virus_allostery.util import write_table                      # noqa: E402


def read_ids(path: Path, column: Optional[str]) -> List[str]:
    if not path.exists():
        raise PipelineError(f"id list not found: {path}")
    if column:
        delimiter = "\t" if path.suffix.lower() in {".tsv", ".tab"} else ","
        with open(path, newline="") as fh:
            reader = csv.DictReader(fh, delimiter=delimiter)
            if column not in (reader.fieldnames or []):
                raise PipelineError(
                    f"{path} has no column {column!r}; found {reader.fieldnames}")
            return [row[column].strip() for row in reader if row[column].strip()]
    return [line.strip() for line in path.read_text().splitlines()
            if line.strip() and not line.startswith("#")]


def main(argv: Optional[List[str]] = None) -> int:
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--config", type=Path,
                        help="take ids, taxonomy and expected taxon from this config")
    parser.add_argument("--ids", type=Path, help="id list, one per line")
    parser.add_argument("--column", help="read ids from this column of a CSV/TSV")
    parser.add_argument("--taxonomy", type=Path, help="PalmDB u_tax.tsv")
    parser.add_argument("--expected", help="expected taxon, e.g. Coronaviridae")
    parser.add_argument("--rank", choices=RANKS, help="rank to compare (default family)")
    parser.add_argument("--out", type=Path, help="write the per-id table here (TSV)")
    args = parser.parse_args(argv)

    ids_path, tax_path = args.ids, args.taxonomy
    expected, rank = args.expected, args.rank

    if args.config:
        config = load_config(args.config)
        paths = paths_for(config)
        ids_path = ids_path or paths.resolve(
            config.require("taxon.palmdb_filter.sotu_ids_file"))
        tsv = config.get("taxon.palmdb_filter.taxonomy_tsv", None)
        if tax_path is None and tsv:
            tax_path = paths.resolve(tsv)
        expected = expected or config.get("taxon.palmdb_filter.expected_taxon",
                                          config.get("taxon.name"))
        rank = rank or config.get("taxon.palmdb_filter.taxonomy_rank", "family")

    rank = rank or "family"
    missing = [name for name, value in (("--ids", ids_path), ("--taxonomy", tax_path),
                                        ("--expected", expected)) if not value]
    if missing:
        parser.error(f"need {', '.join(missing)} (or --config that supplies them)")

    try:
        ids = read_ids(Path(ids_path), args.column)
        check = check_ids(ids, load_taxonomy(tax_path, rank=rank),
                          expected=expected, rank=rank)
    except PipelineError as err:
        print(f"error: {err}", file=sys.stderr)
        return 2

    print()
    for line in check.summary_lines():
        print(line)
    print()

    if args.out:
        write_table(args.out, check.rows(),
                    fieldnames=["id", "status", f"palmdb_{rank}"])
        print(f"per-id table: {args.out}")

    return 1 if check.conflicts else 0


if __name__ == "__main__":
    sys.exit(main())
