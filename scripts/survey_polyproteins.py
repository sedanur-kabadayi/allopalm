#!/usr/bin/env python3
"""How well does annotation locate the polymerase in a family's polyproteins?

    python scripts/survey_polyproteins.py --config config/hepeviridae.yaml \\
        --full-length-aa 1500 --email you@example.org
    python scripts/survey_polyproteins.py --config config/hepeviridae.yaml \\
        --full-length-aa 1500 --dry-run

Takes the ``taxon.polyprotein_extraction`` block of a config, fetches a sample of
GenPept records spread across the result list, cuts the polymerase out of each
and reports how often that worked -- separately for near-full-length records and
for the rest, because a genome fragment has no polymerase to find and lumping
the two makes the annotation look worse than it is.

It also suggests a ``length_range``. The suggestion is deliberately loose: a
tight percentile bound would have discarded 17% of valid Picornaviridae cores,
which are simply defined shorter by a different CDD model. Completeness is
guarded by ``min_motifs``; the length range is only a sanity bound.

Nothing is written. Use it to choose values, then put them in the config.
"""

from __future__ import annotations

import argparse
import os
import statistics
import sys
from pathlib import Path
from typing import List, Optional

SRC = Path(__file__).resolve().parent.parent / "src"
if SRC.is_dir() and str(SRC) not in sys.path:
    sys.path.insert(0, str(SRC))

from virus_allostery.config import load_config                      # noqa: E402
from virus_allostery.errors import ConfigError, PipelineError        # noqa: E402
from virus_allostery.genpept import parse_genpept                    # noqa: E402
from virus_allostery.ncbi import resolve_email, sample_protein_records  # noqa: E402
from virus_allostery.reference_build import (ExtractionSettings,     # noqa: E402
                                             coverage_report)
from virus_allostery.util import configure_logging                   # noqa: E402


def format_report(report: dict, settings: ExtractionSettings) -> List[str]:
    full, short = report["full_length"], report["shorter"]
    lines = [f"prefer={settings.prefer}  min_motifs={settings.min_motifs}  "
             f"near-full-length means >= {report['full_length_aa']} aa", ""]
    for label, block in (("near-full-length", full), ("shorter", short)):
        if not block["records"]:
            lines.append(f"  {label:<18} no records in the sample")
            continue
        lines.append(f"  {label:<18} {block['records']:>4} records, "
                     f"{block['extracted']:>4} with a polymerase "
                     f"({block['coverage']:.0%})")
        lengths = block["lengths"]
        if lengths:
            p5 = lengths[min(int(len(lengths) * 0.05), len(lengths) - 1)]
            lines.append(f"  {'':<18} length min {lengths[0]}  p5 {p5}  "
                         f"median {statistics.median(lengths):.0f}  max {lengths[-1]}")
    lines.append("")
    if report["suggested_length_range"]:
        lines.append(f"  suggested length_range: {report['suggested_length_range']}  "
                     "(loose; min_motifs guards completeness)")
        lines.append("  It comes from this sample only. A lineage that is not in the "
                     "sample can be longer or shorter -- the Hepeviridae RefSeq set "
                     "has a 396-aa core where the sample tops out at 274 -- so widen "
                     "it if you are unsure, and check it against RefSeq.")
    else:
        lines.append("  no near-full-length record yielded a polymerase, so no "
                     "length range can be suggested")
    if full["records"] and full["coverage"] is not None and full["coverage"] < 0.5:
        lines.append("  NOTE: under half of the near-full-length records carry the "
                     "annotation. The annotated subset is not a random sample of "
                     "the family.")
    return lines


def main(argv: Optional[List[str]] = None) -> int:
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--config", required=True, type=Path)
    parser.add_argument("--full-length-aa", required=True, type=int,
                        help="length from which a record counts as near-full-length")
    parser.add_argument("--per-slice", type=int, default=100)
    parser.add_argument("--slices", type=int, default=3)
    parser.add_argument("--email", default=os.environ.get("NCBI_EMAIL"))
    parser.add_argument("--api-key", default=os.environ.get("NCBI_API_KEY"))
    parser.add_argument("--dry-run", action="store_true")
    args = parser.parse_args(argv)

    import logging
    configure_logging(logging.INFO)

    config = load_config(args.config, validate_config=False)
    settings = ExtractionSettings.from_config(config)
    if settings is None:
        raise ConfigError(
            f"{args.config} has no taxon.polyprotein_extraction block to survey")

    print(f"\n  query: {settings.query}")
    print(f"  sample: {args.slices} slices x {args.per_slice} records\n")
    if args.dry_run:
        print("--dry-run: nothing fetched.")
        return 0
    args.email = resolve_email(args.email)
    if not args.email:
        parser.error("NCBI asks automated clients to identify themselves. "
                     "Pass --email, set NCBI_EMAIL, or run in a terminal to be asked.")

    text, total = sample_protein_records(
        settings.query, args.email, rettype="gp", per_slice=args.per_slice,
        slices=args.slices, api_key=args.api_key)
    records = parse_genpept(text)
    print(f"  {total:,} records match; parsed {len(records)} from the sample\n")
    report = coverage_report(records, settings, full_length_aa=args.full_length_aa)
    for line in format_report(report, settings):
        print(line)
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except (PipelineError, ConfigError) as err:
        print(f"\nerror: {err}\n", file=sys.stderr)
        sys.exit(1)
