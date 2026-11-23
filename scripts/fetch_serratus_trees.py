#!/usr/bin/env python3
"""Download the Serratus per-clade trees and alignments, once.

    python scripts/fetch_serratus_trees.py
    python scripts/fetch_serratus_trees.py --list
    python scripts/fetch_serratus_trees.py --clade Flaviviridae

One 27 MB tarball holds a Clustal-omega alignment and a FastTree tree for 97
ribovirus families and orders, plus a master table mapping every clade to its
PalmDB ids. It unpacks to ``data/serratus/`` by default, which is where a
config's ``taxon.palmdb_filter.serratus_msa`` points.

The alignments hold palmprints (~150 aa), not palmcores. They supply the sOTU
id list; the sequences still come from PalmDB.

The release is dated 2021-07-01 and uses the ICTV names of that time, so some
modern family names are absent -- ``--list`` prints what is actually there, and
the preset table records the mapping.
"""

from __future__ import annotations

import argparse
import sys
import tarfile
from pathlib import Path
from typing import List, Optional

SRC = Path(__file__).resolve().parent.parent / "src"
if SRC.is_dir() and str(SRC) not in sys.path:
    sys.path.insert(0, str(SRC))

from virus_allostery.errors import PipelineError                     # noqa: E402
from virus_allostery.serratus import (MSA_DIR, RELEASE, TARBALL_URL,  # noqa: E402
                                      available_clades, clade_summary,
                                      msa_path, read_clade_ids)
from virus_allostery.util import (configure_logging, ensure_dir,      # noqa: E402
                                  get_logger, sha256_file)

log = get_logger("fetch_serratus")
DEFAULT_DEST = Path("data/serratus")


def download(url: str, destination: Path) -> Path:
    import urllib.request

    ensure_dir(destination.parent)
    log.info("downloading %s", url)
    log.info("  (27 MB; this is the only network fetch this script makes)")
    tmp = destination.with_suffix(destination.suffix + ".part")
    with urllib.request.urlopen(url, timeout=600) as response:
        total = int(response.headers.get("Content-Length") or 0)
        done = 0
        with open(tmp, "wb") as fh:
            while True:
                block = response.read(1 << 20)
                if not block:
                    break
                fh.write(block)
                done += len(block)
                if total:
                    log.info("  %.0f%%", done / total * 100)
    tmp.replace(destination)
    return destination


def safe_extract(tar_path: Path, dest: Path) -> None:
    """Unpack, refusing any member that would escape the destination."""
    dest = ensure_dir(dest).resolve()
    with tarfile.open(tar_path, "r:gz") as tar:
        members = []
        for member in tar.getmembers():
            target = (dest / member.name).resolve()
            if not str(target).startswith(str(dest)):
                raise PipelineError(
                    f"refusing to extract {member.name!r}: it escapes {dest}")
            if member.issym() or member.islnk():
                log.warning("skipping link member %s", member.name)
                continue
            members.append(member)
        tar.extractall(dest, members=members)
    log.info("extracted %d member(s) to %s", len(members), dest)


def main(argv: Optional[List[str]] = None) -> int:
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--dest", type=Path, default=DEFAULT_DEST,
                        help=f"where to unpack (default {DEFAULT_DEST})")
    parser.add_argument("--list", action="store_true",
                        help="list the clades that have an alignment, then exit")
    parser.add_argument("--clade", help="summarise one clade, then exit")
    parser.add_argument("--force", action="store_true", help="re-download")
    parser.add_argument("-v", "--verbose", action="store_true")
    args = parser.parse_args(argv)

    import logging
    configure_logging(logging.DEBUG if args.verbose else logging.INFO)

    dest = args.dest
    tarball = dest / "serratus_rank_trees.tar.gz"

    if args.force or not (dest / MSA_DIR).is_dir():
        if args.force or not tarball.exists():
            download(TARBALL_URL, tarball)
        else:
            log.info("using the tarball already at %s", tarball)
        log.info("sha256 %s", sha256_file(tarball))
        safe_extract(tarball, dest)
    else:
        log.info("%s already unpacked; use --force to refresh", dest / MSA_DIR)

    clades = available_clades(dest)
    log.info("Serratus release %s: %d clades with an alignment", RELEASE, len(clades))

    if args.list:
        for name in clades:
            n = len(read_clade_ids(msa_path(dest, name)))
            print(f"{name:<24}{n:>7} sOTUs")
        return 0

    if args.clade:
        if args.clade not in clades:
            close = [c for c in clades if args.clade.lower() in c.lower()]
            print(f"no alignment named {args.clade!r}."
                  + (f" Did you mean: {', '.join(close[:5])}?" if close else
                     " Run --list to see what is available."), file=sys.stderr)
            return 1
        summary = clade_summary(dest, args.clade)
        for key, value in summary.items():
            print(f"  {key:<16} {value}")
        print(f"  {'msa':<16} {msa_path(dest, args.clade)}")
        return 0

    print(f"\nready: {dest}")
    print(f"  {len(clades)} clade alignments under {dest / MSA_DIR}/")
    print("  point a config at one with:")
    print("    taxon:\n      palmdb_filter:\n"
          f"        serratus_msa: {dest}/msa/<Clade>.fasta")
    print("  or scaffold a whole config with: python scripts/new_family.py --family <Name>")
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except PipelineError as err:
        print(f"\nerror: {err}\n", file=sys.stderr)
        sys.exit(1)
