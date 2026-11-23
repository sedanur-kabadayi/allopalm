#!/usr/bin/env python3
"""Render a selection log as a readable table.

Checking a run after the fact, without opening a TSV by hand::

    python scripts/review_selection.py results/<run>/s005_select_hits/s005_selection_log.tsv
    python scripts/review_selection.py <log.tsv> --criterion min_identity_pct
    python scripts/review_selection.py <log.tsv> --query YP_009725307.1
    python scripts/review_selection.py <log.tsv> --summary-only

With a run directory instead of a file it finds the log itself.
"""

from __future__ import annotations

import argparse
import sys
from collections import Counter
from pathlib import Path
from typing import Dict, List, Optional

SRC = Path(__file__).resolve().parent.parent / "src"
if SRC.is_dir() and str(SRC) not in sys.path:
    sys.path.insert(0, str(SRC))

from virus_allostery.selection import CRITERION_ORDER      # noqa: E402
from virus_allostery.util import read_table                # noqa: E402

LOG_NAME = "s005_selection_log.tsv"
SELECTED_NAME = "s005_hits_selected.tsv"
ALL_NAME = "s005_hits_all.tsv"


def resolve_log(target: Path) -> Path:
    if target.is_file():
        return target
    if target.is_dir():
        found = sorted(target.rglob(LOG_NAME))
        if len(found) == 1:
            return found[0]
        if not found:
            raise SystemExit(f"no {LOG_NAME} under {target}")
        raise SystemExit(
            f"several selection logs under {target}; name one:\n  "
            + "\n  ".join(str(p) for p in found)
        )
    raise SystemExit(f"not found: {target}")


def render(rows: List[Dict], columns: List[str], limit: Optional[int]) -> None:
    if not rows:
        print("  (none)")
        return
    shown = rows[:limit] if limit else rows
    widths = {c: max(len(c), *(len(str(r.get(c, ""))) for r in shown)) for c in columns}
    widths = {c: min(w, 60) for c, w in widths.items()}
    print("  " + "  ".join(c.ljust(widths[c]) for c in columns))
    print("  " + "  ".join("-" * widths[c] for c in columns))
    for row in shown:
        cells = []
        for column in columns:
            text = str(row.get(column, ""))
            if len(text) > widths[column]:
                text = text[: widths[column] - 1] + "…"
            cells.append(text.ljust(widths[column]))
        print("  " + "  ".join(cells))
    if limit and len(rows) > limit:
        print(f"  ... and {len(rows) - limit} more (use --limit 0 for all)")


def main(argv: Optional[List[str]] = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("log", type=Path,
                        help="selection log TSV, or a run directory")
    parser.add_argument("--criterion", help="show only rows rejected by this criterion")
    parser.add_argument("--query", help="show only rows for this query")
    parser.add_argument("--limit", type=int, default=25,
                        help="rows to show per section (0 = all)")
    parser.add_argument("--summary-only", action="store_true")
    args = parser.parse_args(argv)

    log_path = resolve_log(args.log)
    rejected = read_table(log_path)
    step_dir = log_path.parent

    selected = read_table(step_dir / SELECTED_NAME) if (step_dir / SELECTED_NAME).exists() else []
    everything = read_table(step_dir / ALL_NAME) if (step_dir / ALL_NAME).exists() else []

    print()
    print(f"selection log: {log_path}")
    print("=" * 72)
    print(f"hits in       : {len(everything) if everything else '?'}")
    print(f"hits selected : {len(selected) if selected else '?'}")
    print(f"hits rejected : {len(rejected)}")
    print()

    counts = Counter(row.get("criterion", "?") for row in rejected)
    print("rejections by criterion")
    print("-" * 72)
    ordered = [c for c in CRITERION_ORDER if counts.get(c)]
    ordered += sorted(c for c in counts if c not in CRITERION_ORDER)
    total = len(rejected) or 1
    for criterion in ordered:
        count = counts[criterion]
        bar = "#" * int(round(count / total * 40))
        print(f"  {criterion:<26} {count:>6}  {bar}")
    print()

    if everything and counts:
        biggest, count = counts.most_common(1)[0]
        share = count / len(everything)
        if share > 0.5 and biggest not in {"not_best_for_query", "duplicate",
                                           "max_per_taxid"}:
            print(f"NOTE: {biggest} alone rejected {share:.0%} of all hits. "
                  "That usually means the threshold is wrong for this family.")
            print()

    if args.summary_only:
        return 0

    rows = rejected
    if args.criterion:
        rows = [r for r in rows if r.get("criterion") == args.criterion]
    if args.query:
        rows = [r for r in rows if r.get("query") == args.query]

    limit = None if args.limit == 0 else args.limit

    if selected and not (args.criterion or args.query):
        print("selected")
        print("-" * 72)
        columns = [c for c in ("query", "target", "organism", "pident",
                               "query_coverage_pct", "evalue", "tlen", "annotation")
                   if selected and c in selected[0]]
        render(selected, columns, limit)
        print()

    title = "rejected"
    if args.criterion:
        title += f" by {args.criterion}"
    if args.query:
        title += f" for {args.query}"
    print(title)
    print("-" * 72)
    render(rows, ["query", "target", "organism", "criterion", "detail"], limit)
    print()
    return 0


if __name__ == "__main__":
    sys.exit(main())
