"""Reading the Serratus per-clade trees and alignments.

Serratus publishes one tarball holding a Clustal-omega alignment and a FastTree
tree for each of 97 ribovirus families and orders, plus a master table mapping
every clade to its PalmDB palmprint ids:

    https://serratus-public.s3.amazonaws.com/serratus_rank_trees/serratus_rank_trees.tar.gz

``scripts/fetch_serratus_trees.py`` downloads and unpacks it once.  The
alignment holds **palmprints** (~150 aa), not palmcores, so it supplies the
sOTU id list for step 001 -- the sequences themselves still come from PalmDB.

The release is dated 2021-07-01 and uses the ICTV names of that time, which is
why a preset carries ``serratus_clade`` separately from its modern name.
"""

from __future__ import annotations

import csv
from pathlib import Path
from typing import Dict, List, Optional, Set

from .errors import PipelineError, ValidationError
from .util import get_logger

log = get_logger("serratus")

TARBALL_URL = ("https://serratus-public.s3.amazonaws.com/"
               "serratus_rank_trees/serratus_rank_trees.tar.gz")
RELEASE = "2021-07-01"

MSA_DIR = "msa"
TREE_DIR = "tree"
MASTER_TABLE = "tsv/tree_master_table.tsv"


def msa_path(root, clade: str) -> Path:
    return Path(root) / MSA_DIR / f"{clade}.fasta"


def available_clades(root) -> List[str]:
    directory = Path(root) / MSA_DIR
    if not directory.is_dir():
        raise PipelineError(
            f"no {MSA_DIR}/ under {root}. Fetch it with: "
            "python scripts/fetch_serratus_trees.py"
        )
    return sorted(p.stem for p in directory.glob("*.fasta"))


def read_clade_ids(path) -> List[str]:
    """sOTU ids from a Serratus alignment, in file order.

    Headers look like ``>u944|Severe acute respiratory syndrome-related
    coronavirus`` or just ``>u16828``; the id is everything before the pipe.
    """
    path = Path(path)
    if not path.exists():
        raise PipelineError(f"Serratus alignment not found: {path}")

    ids: List[str] = []
    seen: Set[str] = set()
    duplicates: List[str] = []
    for line in path.read_text().splitlines():
        if not line.startswith(">"):
            continue
        sotu = line[1:].split("|")[0].strip()
        if not sotu:
            continue
        if sotu in seen:
            duplicates.append(sotu)
            continue
        seen.add(sotu)
        ids.append(sotu)

    if not ids:
        raise ValidationError(f"{path} contains no FASTA headers")
    if duplicates:
        log.warning("%s: %d duplicate id(s) ignored (e.g. %s)",
                    path.name, len(duplicates), ", ".join(duplicates[:5]))
    log.info("%s: %d sOTU ids", path.name, len(ids))
    return ids


def read_clade_names(path) -> Dict[str, str]:
    """sOTU id -> species name, for the subset of headers that carry one."""
    out: Dict[str, str] = {}
    for line in Path(path).read_text().splitlines():
        if line.startswith(">") and "|" in line:
            header = line[1:].strip()
            sotu, name = header.split("|", 1)
            if name.strip():
                out[sotu.strip()] = name.strip()
    return out


def read_master_table(root) -> List[Dict[str, str]]:
    """rank, clade, palmprint id, known/novel."""
    path = Path(root) / MASTER_TABLE
    if not path.exists():
        raise PipelineError(f"master table not found: {path}")
    rows = []
    with open(path, newline="") as fh:
        for row in csv.reader(fh, delimiter="\t"):
            if len(row) == 4:
                rows.append({"rank": row[0], "clade": row[1],
                             "id": row[2], "status": row[3]})
    return rows


def clade_summary(root, clade: str) -> Dict[str, object]:
    """Counts for one clade, for reporting before a run starts."""
    rows = [r for r in read_master_table(root) if r["clade"] == clade]
    known = sum(1 for r in rows if r["status"] == "known")
    return {
        "clade": clade,
        "rank": rows[0]["rank"] if rows else None,
        "n_ids": len(rows),
        "known": known,
        "novel": len(rows) - known,
        "has_alignment": msa_path(root, clade).exists(),
    }
