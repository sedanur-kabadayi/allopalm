#!/usr/bin/env python3
"""Download the PalmDB files the pipeline reads, from PalmDB's public bucket.

    python scripts/fetch_palmdb.py --dry-run          # sizes only, downloads nothing
    python scripts/fetch_palmdb.py                    # label_sotu.tsv -> data/palmdb/

The PalmDB GitHub page (github.com/ababaian/palmdb) holds only a README; it
links the data on S3. Only ``label_sotu.tsv`` (~196 MB) is published as a
standalone file, so that is what this fetches. ``--palmprints`` adds
``sotus.palmprint.faa`` (~63 MB).

**Palmcore sequences are not published as a standalone file.** The README lists
palmprints, ``unique.palmprint.faa`` and ``label_sotu.tsv``, and ``raw/`` inside
the 4 GB release tarball. A guessed ``sotus.palmcore.faa`` returns 403. So
``taxon.palmdb_filter.palmcore_fasta`` (step 001) still has to come from
wherever the existing ``all_palmcore.faa`` was made.

Release note: these URLs are the 2023-04-24 files. The Serratus tree alignments
the sOTU ids come from date from 2021, so step 001 reports any id that is not
in this ``label_sotu.tsv``. Read that report before trusting the run.
"""

from __future__ import annotations

import argparse
import sys
import urllib.request
from pathlib import Path

BASE = "https://s3.amazonaws.com/palm.db/2023-04-24/final/"
FILES = {
    "label_sotu.tsv": "sOTU source labels",
    "sotus.palmprint.faa": "sOTU palmprint sequences (optional)",
}
DEFAULT_SET = ["label_sotu.tsv"]
CHUNK = 1 << 20


def remote_size(url: str) -> int:
    req = urllib.request.Request(url, method="HEAD")
    with urllib.request.urlopen(req, timeout=30) as resp:
        return int(resp.headers.get("Content-Length", 0))


def download(url: str, dest: Path) -> None:
    """Stream to ``dest.part`` and rename on success, so an interrupted
    download never leaves a truncated file that looks complete."""
    part = dest.with_suffix(dest.suffix + ".part")
    with urllib.request.urlopen(url, timeout=60) as resp, open(part, "wb") as out:
        total = int(resp.headers.get("Content-Length", 0))
        done = 0
        while True:
            block = resp.read(CHUNK)
            if not block:
                break
            out.write(block)
            done += len(block)
            if total:
                print(f"\r  {dest.name}: {done / 1e6:7.1f} / {total / 1e6:.1f} MB",
                      end="", file=sys.stderr)
    print(file=sys.stderr)
    if total and done != total:
        part.unlink(missing_ok=True)
        raise SystemExit(f"error: {dest.name} came back {done} of {total} bytes")
    part.replace(dest)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", type=Path, default=Path("data/palmdb"))
    ap.add_argument("--palmprints", action="store_true",
                    help="also fetch sotus.palmprint.faa")
    ap.add_argument("--force", action="store_true", help="re-download existing files")
    ap.add_argument("--dry-run", action="store_true", help="show sizes, download nothing")
    args = ap.parse_args(argv)

    names = DEFAULT_SET + (["sotus.palmprint.faa"] if args.palmprints else [])
    for name in names:
        url, dest = BASE + name, args.out / name
        size = remote_size(url)
        state = ("present, skipped" if dest.exists() and not args.force else
                 "would download" if args.dry_run else "downloading")
        print(f"{name:<22} {size / 1e6:8.1f} MB  {FILES[name]}  [{state}]")
        if args.dry_run or (dest.exists() and not args.force):
            continue
        args.out.mkdir(parents=True, exist_ok=True)
        download(url, dest)
    print("\nnot fetched: all_palmcore.faa -- PalmDB publishes no standalone palmcore file.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
