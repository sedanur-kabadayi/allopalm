#!/usr/bin/env python3
"""Assemble the coronavirus regression fixture from an existing run.

``tests/test_regression_coronavirus.py`` skips until the cached intermediates
are in place.  This script puts them there, from wherever your files currently
live::

    python scripts/make_regression_fixture.py \\
        --config config/coronaviridae.yaml \\
        --mapping   palmcore_rdrp_mapping.xlsx \\
        --fpocket   fpocket_rdrp_residues.csv \\
        --fpocket-palmcore fpocket_palmcore_residues.csv \\
        --p2rank    p2rank_rdrp_residues.csv \\
        --p2rank-palmcore  p2rank_palmcore_residues.csv \\
        --residue-mapping  residue_mapping.csv \\
        --rdrp-msa  rdrp_39_msa.fasta \\
        --palmcore-msa palmcore_72_msa.fasta \\
        --expected  pocket_region_ranking_filtered.csv \\
        --frustration output_all_palmcore.csv

The detector CSVs from the original step 008 have no ``model_set`` or
``model_id`` column -- this script adds them, which is the only transformation
it performs.  Everything else is copied verbatim.

``--expected`` is today's ranked table; the test asserts the refactor still
produces it.
"""

from __future__ import annotations

import argparse
import csv
import shutil
import sys
from pathlib import Path
from typing import Dict, List, Optional

SRC = Path(__file__).resolve().parent.parent / "src"
if SRC.is_dir() and str(SRC) not in sys.path:
    sys.path.insert(0, str(SRC))

from virus_allostery.config import load_config          # noqa: E402
from virus_allostery.util import read_table, write_table  # noqa: E402

FIXTURES = Path(__file__).resolve().parent.parent / "tests" / "data" / "coronavirus"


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
        row.setdefault("model_set", model_set)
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
                "(pip install 'virus-allostery[xlsx]') or export it to CSV first"
            )
        book = openpyxl.load_workbook(path, data_only=True)
        sheet = book.active
        headers = [cell.value for cell in sheet[1]]
        return [dict(zip(headers, row))
                for row in sheet.iter_rows(min_row=2, values_only=True)]
    return read_table(path)


def main(argv: Optional[List[str]] = None) -> int:
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--config", required=True, type=Path)
    parser.add_argument("--mapping", required=True, type=Path,
                        help="palmcore -> polymerase mapping (CSV or XLSX)")
    parser.add_argument("--fpocket", required=True, type=Path)
    parser.add_argument("--fpocket-palmcore", required=True, type=Path)
    parser.add_argument("--p2rank", required=True, type=Path)
    parser.add_argument("--p2rank-palmcore", required=True, type=Path)
    parser.add_argument("--residue-mapping", required=True, type=Path)
    parser.add_argument("--rdrp-msa", required=True, type=Path)
    parser.add_argument("--palmcore-msa", required=True, type=Path)
    parser.add_argument("--expected", required=True, type=Path,
                        help="today's ranked pocket table")
    parser.add_argument("--frustration", type=Path,
                        help="FrustraAI per-residue CSV (enables the s013 checks)")
    parser.add_argument("--out", type=Path, default=FIXTURES)
    args = parser.parse_args(argv)

    config = load_config(args.config)
    run = args.out / "results" / config.run_name
    for sub in ("s002_rdrp", "s007_complex_fasta", "s008_parse_pockets",
                "s009_align"):
        (run / sub).mkdir(parents=True, exist_ok=True)

    shutil.copy2(args.config, args.out / "config.yaml")

    # -- mapping ----------------------------------------------------------
    mapping = read_any(args.mapping)
    fields = ["sotu_id", "matched_id", "organism", "annotation",
              "core_domain_seq", "full_rdrp_seq"]
    missing = [f for f in ("sotu_id", "matched_id", "core_domain_seq",
                           "full_rdrp_seq") if f not in mapping[0]]
    if missing:
        raise SystemExit(f"{args.mapping} is missing column(s): {missing}")
    if "organism" not in mapping[0]:
        print("note: the mapping has no 'organism' column. Step 011 resolves the "
              "reference by reference.rdrp_accession, which is set in the "
              "coronavirus config, so this is fine.")
    write_table(run / "s002_rdrp" / "palmcore_rdrp_mapping.csv",
                mapping, fieldnames=[f for f in fields if f in mapping[0]])

    # -- detectors --------------------------------------------------------
    fpocket = tag(read_any(args.fpocket), "complex") + \
        tag(read_any(args.fpocket_palmcore), "palmcore")
    p2rank = tag(read_any(args.p2rank), "complex") + \
        tag(read_any(args.p2rank_palmcore), "palmcore")
    write_table(run / "s008_parse_pockets" / "fpocket_residues.csv", fpocket,
                fieldnames=["model_set", "model_id", "pdb", "pocket",
                            "n_residues", "residues"])
    write_table(run / "s008_parse_pockets" / "p2rank_residues.csv", p2rank,
                fieldnames=["model_set", "model_id", "pdb", "pocket", "score",
                            "probability", "n_residues", "residues"])

    # -- chain map --------------------------------------------------------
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
                fieldnames=["model_set", "model_id", "n_chains", "chain_order",
                            "core_chain"])
    print(f"chain map: {sum(1 for r in chain_rows if r['model_set'] == 'complex')} "
          f"complex + {sum(1 for r in chain_rows if r['model_set'] == 'palmcore')} "
          "palmcore models")

    # -- alignments -------------------------------------------------------
    residue_rows = read_any(args.residue_mapping)
    if "core_start" not in residue_rows[0]:
        print("note: the residue mapping has no 'core_start' column; assuming 1, "
              "which is what the original pipeline assumed.")
        for row in residue_rows:
            row["core_start"] = 1
    write_table(run / "s009_align" / "residue_mapping.csv", residue_rows,
                fieldnames=list(residue_rows[0].keys()))
    shutil.copy2(args.rdrp_msa, run / "s009_align" / "rdrp_msa.fasta")
    shutil.copy2(args.palmcore_msa, run / "s009_align" / "palmcore_msa.fasta")

    # -- expectations -----------------------------------------------------
    expected = read_any(args.expected)
    write_table(args.out / "expected_regions.csv", expected,
                fieldnames=list(expected[0].keys()))
    print(f"expected: {len(expected)} ranked region(s)")

    if args.frustration:
        shutil.copy2(args.frustration, args.out / "frustration.csv")
        print("frustration CSV copied; the s013 checks will run too")

    print(f"\nfixture written to {args.out}")
    print("now run: python -m unittest tests.test_regression_coronavirus")
    return 0


if __name__ == "__main__":
    sys.exit(main())
