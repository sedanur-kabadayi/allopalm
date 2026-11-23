#!/usr/bin/env python3
"""Fetch the PalmDB files the pipeline reads.

    python scripts/fetch_palmdb.py --dry-run          # sizes only, downloads nothing
    python scripts/fetch_palmdb.py                    # label_sotu.tsv -> data/palmdb/
    python scripts/fetch_palmdb.py --palmcores --config config/caliciviridae.yaml

``label_sotu.tsv`` (~196 MB) is published as a standalone file.  Palmcore
sequences are **not**: PalmDB ships them only inside ``palmdb.current.tar.gz``
(4.94 GB), as ``2023-04-24/palmcore/*.palmcore.faa``, 11 million sequences.
``--palmcores`` streams that archive and keeps only the palmcores a family
needs, chosen by step 001's own rule (the first source id per sOTU in
``label_sotu.tsv``).  The archive is downloaded once and never stored, and the
file written is a few hundred sequences, not 11 million.

The output goes to ``taxon.palmdb_filter.palmcore_fasta``. An existing file is
never overwritten without ``--force``, so a full ``all_palmcore.faa`` you
already have is safe.

The stream cannot resume: if the connection drops, it starts again from byte 0.
"""

from __future__ import annotations

import argparse
import sys
import time
import urllib.request
from pathlib import Path

SRC = Path(__file__).resolve().parent.parent / "src"
if SRC.is_dir() and str(SRC) not in sys.path:
    sys.path.insert(0, str(SRC))

BASE = "https://s3.amazonaws.com/palm.db/2023-04-24/final/"
TARBALL = "https://s3.amazonaws.com/palm.db/palmdb.current.tar.gz"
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
        done = last = 0
        while True:
            block = resp.read(CHUNK)
            if not block:
                break
            out.write(block)
            done += len(block)
            if total and done - last >= 16 * CHUNK:
                last = done
                print(f"\r  {dest.name}: {done / 1e6:7.1f} / {total / 1e6:.1f} MB",
                      end="", file=sys.stderr)
    print(file=sys.stderr)
    if total and done != total:
        part.unlink(missing_ok=True)
        raise SystemExit(f"error: {dest.name} came back {done} of {total} bytes")
    part.replace(dest)


def fetch_palmcores(args) -> int:
    from virus_allostery.config import load_config
    from virus_allostery.errors import PipelineError
    from virus_allostery.palmdb_fetch import (CountingReader, stream_palmcores,
                                              wanted_accessions)
    from virus_allostery.stepbase import paths_for
    from virus_allostery.util import FastaRecord, write_fasta

    if not args.config:
        print("error: --palmcores needs --config (it decides which palmcores to keep)",
              file=sys.stderr)
        return 2
    config = load_config(args.config, validate_config=False)
    paths = paths_for(config)
    out = paths.resolve(config.require("taxon.palmdb_filter.palmcore_fasta"))
    representatives, absent = wanted_accessions(config, paths)

    print(f"\nfamily             {config.get('taxon.name')}")
    print(f"sOTUs listed       {len(representatives) + len(absent)}")
    print(f"  in label_sotu    {len(representatives)}")
    print(f"  absent           {len(absent)}" + (f"  ({', '.join(absent[:6])})" if absent else ""))
    print(f"palmcores wanted   {len(representatives)}")
    print(f"output             {out}")
    if out.exists() and not args.force:
        print("\nthe output already exists; not overwriting (use --force).")
        return 0
    size = remote_size(TARBALL)
    print(f"source             {TARBALL}  ({size / 1e9:.2f} GB, streamed, not stored)")
    if args.dry_run:
        print("\n--dry-run: nothing downloaded.")
        return 0

    started = time.time()
    wanted_ids = set(representatives.values())

    def on_bytes(count: int) -> None:
        rate = count / max(time.time() - started, 1e-9) / 1e6
        print(f"\r  read {count / 1e9:5.2f} / {size / 1e9:.2f} GB  ({rate:5.1f} MB/s)",
              end="", file=sys.stderr)

    def on_member(name: str, new: int, total: int) -> None:
        print(f"\n  {name.rsplit('/', 1)[-1]}: +{new} ({total}/{len(wanted_ids)} found)",
              file=sys.stderr)

    with urllib.request.urlopen(TARBALL, timeout=120) as resp:
        found, scanned = stream_palmcores(CountingReader(resp, on_bytes), wanted_ids,
                                          progress=on_member)
    print(file=sys.stderr)

    missing = sorted(sotu for sotu, acc in representatives.items() if acc not in found)
    records = [FastaRecord(id=acc, description="", seq=found[acc])
               for acc in sorted(found)]
    if not records:
        raise PipelineError(
            f"none of the {len(wanted_ids)} source ids was found in {len(scanned)} "
            "palmcore file(s); label_sotu.tsv and the palmcores may be from "
            "different releases")
    out.parent.mkdir(parents=True, exist_ok=True)
    write_fasta(out, records)
    print(f"\nwrote {len(records)} palmcores to {out}  ({time.time() - started:.0f} s)")
    if missing:
        print(f"{len(missing)} sOTU representative(s) had no palmcore in the archive: "
              + ", ".join(missing[:8]))
    return 0


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", type=Path, default=Path("data/palmdb"))
    ap.add_argument("--palmprints", action="store_true",
                    help="also fetch sotus.palmprint.faa")
    ap.add_argument("--palmcores", action="store_true",
                    help="stream the release tarball and keep a family's palmcores")
    ap.add_argument("--config", type=Path, help="family config (for --palmcores)")
    ap.add_argument("--force", action="store_true", help="re-download / overwrite")
    ap.add_argument("--dry-run", action="store_true", help="show sizes, download nothing")
    args = ap.parse_args(argv)

    if args.palmcores:
        return fetch_palmcores(args)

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
    return 0


if __name__ == "__main__":
    sys.exit(main())
