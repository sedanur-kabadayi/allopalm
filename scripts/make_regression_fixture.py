#!/usr/bin/env python3
"""Assemble the coronavirus regression fixture from an existing run.

``tests/test_regression_coronavirus.py`` runs in tiers, each activating as soon
as its inputs exist. This script fills in whichever tier you have files for.

TIER 1 -- the seven ranked regions. Two files:

    python scripts/make_regression_fixture.py \\
        --config config/coronaviridae.yaml \\
        --conserved consensus_pocket_residues.csv \\
        --expected  pocket_region_ranking_filtered.csv

TIER 2 -- the whole 010 -> 012 chain. Add:

        --fpocket fpocket_rdrp_residues.csv \\
        --fpocket-palmcore fpocket_palmcore_residues.csv \\
        --p2rank p2rank_rdrp_residues.csv \\
        --p2rank-palmcore p2rank_palmcore_residues.csv \\
        --mapping palmcore_rdrp_mapping.xlsx \\
        --residue-mapping residue_mapping.csv \\
        --pairwise-blocks pairwise_blocks.csv \\
        --rdrp-msa rdrp_39_msa.fasta \\
        --palmcore-msa palmcore_72_msa.fasta

TIER 3 -- the frustration step. Add:

        --frustration output_all_palmcore.csv

The detector CSVs from the original step 008 have no ``model_set`` or
``model_id`` column; this script adds them, which is the only transformation it
performs. Everything else is copied verbatim.

The fixture directory is gitignored: it holds unpublished results and this
repository is public.
"""

from __future__ import annotations

import argparse
import shutil
import sys
from pathlib import Path
from typing import Dict, List, Optional

SRC = Path(__file__).resolve().parent.parent / "src"
if SRC.is_dir() and str(SRC) not in sys.path:
    sys.path.insert(0, str(SRC))

from virus_allostery.config import load_config            # noqa: E402
from virus_allostery.util import read_table, write_table  # noqa: E402

FIXTURES = Path(__file__).resolve().parent.parent / "tests" / "data" / "coronavirus"

#: tier 2 needs all of these *in addition to* --mapping, which is useful on
#: its own (tier 1b: the numbering frame).
TIER2 = ("fpocket", "fpocket_palmcore", "p2rank", "p2rank_palmcore",
         "residue_mapping", "pairwise_blocks", "rdrp_msa", "palmcore_msa")


def strip_model_id(pdb: str) -> str:
    """ColabFold decorates names; the model id is what comes before."""
    for marker in ("_unrelaxed", "_relaxed", "_scores", "_predictions"):
        if marker in pdb:
            return pdb.split(marker)[0]
    return pdb


def tag(rows: List[Dict], model_set: str) -> List[Dict]:
    out = []
    for row in rows:
        row = dict(row)
        row["model_set"] = model_set
        row["model_id"] = row.get("model_id") or strip_model_id(row.get("pdb", ""))
        row.setdefault("n_residues", len(str(row.get("residues", "")).split()))
        out.append(row)
    return out


def read_any(path: Path) -> List[Dict]:
    """CSV, TSV or XLSX."""
    if path.suffix.lower() in {".xlsx", ".xlsm"}:
        try:
            import openpyxl
        except ImportError:
            raise SystemExit(
                f"{path} is a spreadsheet; install openpyxl "
                "(pip install -e '.[xlsx]') or export it to CSV first")
        book = openpyxl.load_workbook(path, data_only=True)
        sheet = book.active
        headers = [cell.value for cell in sheet[1]]
        return [dict(zip(headers, row))
                for row in sheet.iter_rows(min_row=2, values_only=True)]
    return read_table(path)


#: the original mapping table used different column names in different runs
MAPPING_ALIASES = {
    "sotu_id": ("sotu_id", "palmdb_sotu_id", "sOTU", "sotu"),
    "matched_id": ("matched_id", "matched_accession", "accession"),
    "core_domain_seq": ("core_domain_seq", "core_seq", "palmcore_seq"),
    "full_rdrp_seq": ("full_rdrp_seq", "rdrp_seq", "full_seq"),
    "organism": ("organism", "virus", "species"),
    "annotation": ("annotation", "matched_description", "description"),
}


def normalise_mapping(rows: List[Dict]) -> List[Dict]:
    """Rename whichever column spellings this run used to the canonical ones."""
    if not rows:
        raise SystemExit("the mapping table is empty")
    present = {k for k in rows[0]}
    resolved = {}
    for canonical, aliases in MAPPING_ALIASES.items():
        for alias in aliases:
            if alias in present:
                resolved[canonical] = alias
                break
    required = ("sotu_id", "matched_id", "core_domain_seq", "full_rdrp_seq")
    missing = [c for c in required if c not in resolved]
    if missing:
        raise SystemExit(
            f"the mapping table is missing column(s) {missing}.\n"
            f"  Columns found: {sorted(present)}\n"
            f"  Accepted spellings: "
            + "; ".join(f"{c} <- {MAPPING_ALIASES[c]}" for c in missing))
    for canonical, alias in resolved.items():
        if canonical != alias:
            print(f"  mapping column {alias!r} -> {canonical!r}")
    return [{canonical: row.get(alias, "") for canonical, alias in resolved.items()}
            for row in rows]


def main(argv: Optional[List[str]] = None) -> int:
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--config", required=True, type=Path)
    parser.add_argument("--out", type=Path, default=FIXTURES)

    tier1 = parser.add_argument_group("tier 1 (the seven ranked regions)")
    tier1.add_argument("--conserved", type=Path,
                       help="step 011 output: consensus_pocket_residues.csv")
    tier1.add_argument("--expected", type=Path,
                       help="step 012 output as it is today")

    tier1b = parser.add_argument_group("tier 1b (the numbering frame)")
    tier1b.add_argument("--mapping", type=Path,
                        help="step 002 output: the palmcore -> polymerase table. "
                             "Useful on its own; also required by tier 2.")

    tier2 = parser.add_argument_group("tier 2 (the full 010->012 chain)")
    tier2.add_argument("--fpocket", type=Path)
    tier2.add_argument("--fpocket-palmcore", type=Path)
    tier2.add_argument("--p2rank", type=Path)
    tier2.add_argument("--p2rank-palmcore", type=Path)
    tier2.add_argument("--residue-mapping", type=Path)
    tier2.add_argument("--pairwise-blocks", type=Path,
                       help="s009 pairwise_blocks.csv (the per-residue block map)")
    tier2.add_argument("--rdrp-msa", type=Path)
    tier2.add_argument("--palmcore-msa", type=Path)

    tier3 = parser.add_argument_group("tier 3 (frustration)")
    tier3.add_argument("--frustration", type=Path)

    args = parser.parse_args(argv)

    config = load_config(args.config)
    out = args.out
    out.mkdir(parents=True, exist_ok=True)
    shutil.copy2(args.config, out / "config.yaml")
    print(f"fixture: {out}")

    tiers = []

    # -- tier 1 -----------------------------------------------------------
    if args.conserved and args.expected:
        conserved = read_any(args.conserved)
        write_table(out / "consensus_pocket_residues.csv", conserved,
                    fieldnames=list(conserved[0].keys()))
        expected = read_any(args.expected)
        write_table(out / "expected_regions.csv", expected,
                    fieldnames=list(expected[0].keys()))
        print(f"tier 1: {len(conserved)} conserved residues, "
              f"{len(expected)} expected regions")
        tiers.append(1)
    elif args.conserved or args.expected:
        raise SystemExit("tier 1 needs both --conserved and --expected")
    else:
        print("tier 1: skipped (no --conserved / --expected)")

    # -- tier 1b: the mapping table, which carries the reference sequence ---
    run = out / "results" / config.run_name
    mapping = None
    if args.mapping:
        (run / "s002_rdrp").mkdir(parents=True, exist_ok=True)
        mapping = normalise_mapping(read_any(args.mapping))
        write_table(run / "s002_rdrp" / "palmcore_rdrp_mapping.csv", mapping,
                    fieldnames=list(mapping[0].keys()))
        accessions = {r["matched_id"] for r in mapping if r["matched_id"]}
        print(f"tier 1b: {len(mapping)} palmcore rows, "
              f"{len(accessions)} distinct polymerases")
        tiers.append("1b")
    else:
        print("tier 1b: skipped (no --mapping)")

    # -- tier 2 -----------------------------------------------------------
    given = [name for name in TIER2 if getattr(args, name) is not None]
    if given and len(given) < len(TIER2):
        raise SystemExit(
            "tier 2 needs all of: "
            + ", ".join("--" + n.replace("_", "-") for n in TIER2)
            + "\n  missing: "
            + ", ".join("--" + n.replace("_", "-")
                        for n in TIER2 if n not in given))
    if given and mapping is None:
        raise SystemExit("tier 2 also needs --mapping")
    if given:
        for sub in ("s007_complex_fasta", "s008_parse_pockets", "s009_align"):
            (run / sub).mkdir(parents=True, exist_ok=True)

        fpocket = (tag(read_any(args.fpocket), "complex")
                   + tag(read_any(args.fpocket_palmcore), "palmcore"))
        p2rank = (tag(read_any(args.p2rank), "complex")
                  + tag(read_any(args.p2rank_palmcore), "palmcore"))
        write_table(run / "s008_parse_pockets" / "fpocket_residues.csv", fpocket,
                    fieldnames=["model_set", "model_id", "pdb", "pocket",
                                "n_residues", "residues"])
        write_table(run / "s008_parse_pockets" / "p2rank_residues.csv", p2rank,
                    fieldnames=["model_set", "model_id", "pdb", "pocket", "score",
                                "probability", "n_residues", "residues"])

        complex_chain = str(config.get("complex.core_chain_complex", "D"))
        palm_chain = str(config.get("complex.core_chain_palmcore", "A"))
        n_chains = 1 + sum(int(p.get("copies", 1)) for p in config.partners)
        chain_rows = [
            {"model_set": "complex", "model_id": model_id, "n_chains": n_chains,
             "chain_order": "", "core_chain": complex_chain}
            for model_id in sorted({r["model_id"] for r in fpocket
                                    if r["model_set"] == "complex"})
        ] + [
            {"model_set": "palmcore", "model_id": model_id, "n_chains": 1,
             "chain_order": "A=palmcore", "core_chain": palm_chain}
            for model_id in sorted({r["sotu_id"] for r in mapping if r.get("sotu_id")})
        ]
        write_table(run / "s007_complex_fasta" / "chain_map.tsv", chain_rows,
                    fieldnames=["model_set", "model_id", "n_chains",
                                "chain_order", "core_chain"])

        residue_rows = read_any(args.residue_mapping)
        if "core_start" not in residue_rows[0]:
            print("  note: the residue mapping has no 'core_start'; assuming 1, "
                  "which is what the original pipeline assumed")
            for row in residue_rows:
                row["core_start"] = 1
        write_table(run / "s009_align" / "residue_mapping.csv", residue_rows,
                    fieldnames=list(residue_rows[0].keys()))
        shutil.copy2(args.pairwise_blocks, run / "s009_align" / "pairwise_blocks.csv")
        shutil.copy2(args.rdrp_msa, run / "s009_align" / "rdrp_msa.fasta")
        shutil.copy2(args.palmcore_msa, run / "s009_align" / "palmcore_msa.fasta")

        n_complex = sum(1 for r in chain_rows if r["model_set"] == "complex")
        n_palm = sum(1 for r in chain_rows if r["model_set"] == "palmcore")
        print(f"tier 2: {n_complex} complex + {n_palm} palmcore models, "
              f"{len(fpocket)} fpocket / {len(p2rank)} P2Rank pockets")
        tiers.append(2)
    else:
        print("tier 2: skipped (no detector CSVs / MSAs)")

    # -- tier 3 -----------------------------------------------------------
    if args.frustration:
        shutil.copy2(args.frustration, out / "frustration.csv")
        print("tier 3: frustration CSV copied")
        tiers.append(3)
    else:
        print("tier 3: skipped (no --frustration)")

    if not tiers:
        raise SystemExit("nothing to do: supply at least tier 1's two files")

    print(f"\nactive tier(s): {', '.join(str(x) for x in tiers)}")
    print("now run: python -m unittest tests.test_regression_coronavirus -v")
    return 0


if __name__ == "__main__":
    sys.exit(main())
