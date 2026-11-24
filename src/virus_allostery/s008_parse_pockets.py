"""s008 - Parse pocket residues from fpocket and P2Rank.

Ported from ``008. Parse pocket residues from fpocket and p2rank``, which was
two snippets with ``path/to/...`` placeholders to edit by hand.  Here the
detectors go through the external-tool boundary (``run`` / ``submit`` /
``import``) and both model sets -- the complex and the palmcore-only models --
are parsed in one pass, tagged with which set they came from.

Residue strings keep the original shapes, because step 010 parses them:
``CHAIN_RESNUM_RESNAME`` for fpocket and ``CHAIN_RESNUM`` for P2Rank.
"""

from __future__ import annotations

import csv
import shutil
from pathlib import Path
from typing import Dict, List, Optional, Sequence

from .errors import PipelineError, ValidationError
from .external import ExternalRequest, has_dirs, has_files, obtain_results
from .stepbase import StepPlan, StepResult, main_for
from .steps import step_by_number
from .util import (ensure_dir, get_logger, read_table, require_tool, run_cmd,
                   write_table)

SPEC = step_by_number(8)
log = get_logger(SPEC.module)

IN_CHAINMAP = "chain_map.tsv"
STRUCTURES_DIRNAME = "colabfold_out"

OUT_FPOCKET = "fpocket_residues.csv"
OUT_P2RANK = "p2rank_residues.csv"

FPOCKET_FIELDS = ["model_set", "model_id", "pdb", "pocket", "n_residues", "residues"]
P2RANK_FIELDS = ["model_set", "model_id", "pdb", "pocket", "score", "probability",
                 "n_residues", "residues"]


def plan(config, paths) -> StepPlan:
    step_dir = paths.step_dir(SPEC.number, create=False)
    detectors = list(config.get("pockets.detectors", []))
    outputs = []
    if "fpocket" in detectors:
        outputs.append(step_dir / OUT_FPOCKET)
    if "p2rank" in detectors:
        outputs.append(step_dir / OUT_P2RANK)
    tools = []
    if "fpocket" in detectors and config.tool_mode("fpocket") == "run":
        tools.append("fpocket")
    if "p2rank" in detectors and config.tool_mode("p2rank") == "run":
        tools.append("prank")
    return StepPlan(
        inputs=[paths.step_dir(7, create=False) / IN_CHAINMAP],
        outputs=outputs,
        parameters={
            "detectors": detectors,
            "p2rank_model": config.get("pockets.p2rank_model", "alphafold"),
        },
        tools=tools,
    )


# --------------------------------------------------------------------------
# model identification
# --------------------------------------------------------------------------


def model_id_from_filename(name: str, known_ids: Sequence[str]) -> Optional[str]:
    """Longest known model id that the structure filename starts with.

    ColabFold decorates names (``u944_unrelaxed_rank_001_..._seed_000.pdb``);
    matching the longest known prefix is more robust than splitting on a
    particular decoration.

    Only a literal ``.pdb`` is stripped. ``Path.stem`` cannot be used here: it
    treats the version dot of an NCBI accession as a file extension, so
    ``BFF46955.1_unrelaxed_...`` became ``BFF46955`` and then matched no known
    id at all -- every complex model was silently left unattributed while
    palmcore ids, which carry no dot, went on working.
    """
    stem = name[:-4] if name.lower().endswith(".pdb") else name
    candidates = [i for i in known_ids if stem.startswith(i)]
    if not candidates:
        return None
    return max(candidates, key=len)


def load_chain_map(path: Path) -> Dict[str, Dict[str, str]]:
    rows = read_table(path)
    return {row["model_id"]: row for row in rows}


# --------------------------------------------------------------------------
# local runners
# --------------------------------------------------------------------------


def _fpocket_runner(config):
    def run_fpocket(input_dir: Path, out_dir: Path) -> None:
        require_tool("fpocket", why="external.fpocket.mode is 'run'")
        structures = sorted(input_dir.rglob("*.pdb"))
        if not structures:
            raise PipelineError(f"no .pdb files under {input_dir}")
        extra = [str(a) for a in (config.get("external.fpocket.args", []) or [])]
        for pdb in structures:
            local = out_dir / pdb.name
            if not local.exists():
                shutil.copy2(pdb, local)
            if (out_dir / f"{local.stem}_out").exists():
                continue
            run_cmd(["fpocket", "-f", str(local), *extra], logger=log)
    return run_fpocket


def _p2rank_runner(config):
    def run_p2rank(input_dir: Path, out_dir: Path) -> None:
        require_tool("prank", why="external.p2rank.mode is 'run'")
        structures = sorted(input_dir.rglob("*.pdb"))
        if not structures:
            raise PipelineError(f"no .pdb files under {input_dir}")
        model = str(config.get("pockets.p2rank_model", "alphafold"))
        extra = [str(a) for a in (config.get("external.p2rank.args", []) or [])]
        for pdb in structures:
            run_cmd(["prank", "predict", "-f", str(pdb), "-o", str(out_dir),
                     "-c", model, *extra], logger=log)
    return run_p2rank


# --------------------------------------------------------------------------
# parsers
# --------------------------------------------------------------------------


def parse_fpocket_dir(results_dir: Path, chain_map: Dict[str, Dict[str, str]]) -> List[Dict]:
    """One row per pocket, residues as ``CHAIN_RESNUM_RESNAME``."""
    rows: List[Dict] = []
    known = list(chain_map)
    for folder in sorted(p for p in results_dir.rglob("*_out") if p.is_dir()):
        pdb_name = folder.name[: -len("_out")]
        pockets_dir = folder / "pockets"
        if not pockets_dir.is_dir():
            continue
        model_id = model_id_from_filename(pdb_name, known)
        model_set = chain_map.get(model_id, {}).get("model_set", "") if model_id else ""
        index = 1
        while True:
            atm = pockets_dir / f"pocket{index}_atm.pdb"
            if not atm.exists():
                break
            residues = set()
            with open(atm) as fh:
                for line in fh:
                    if line.startswith("ATOM"):
                        chain = line[21]
                        resnum = line[22:26].strip()
                        resname = line[17:20].strip()
                        residues.add(f"{chain}_{resnum}_{resname}")
            rows.append({
                "model_set": model_set,
                "model_id": model_id or "",
                "pdb": pdb_name,
                "pocket": index,
                "n_residues": len(residues),
                "residues": " ".join(sorted(residues)),
            })
            index += 1
    return rows


def parse_p2rank_dir(results_dir: Path, chain_map: Dict[str, Dict[str, str]]) -> List[Dict]:
    """One row per predicted pocket, residues as ``CHAIN_RESNUM``."""
    rows: List[Dict] = []
    known = list(chain_map)
    for predictions in sorted(results_dir.rglob("*_predictions.csv")):
        pdb_name = predictions.name[: -len("_predictions.csv")]
        model_id = model_id_from_filename(pdb_name, known)
        model_set = chain_map.get(model_id, {}).get("model_set", "") if model_id else ""
        with open(predictions, newline="") as fh:
            for record in csv.DictReader(fh):
                record = {(k or "").strip(): (v or "").strip()
                          for k, v in record.items()}
                residues = record.get("residue_ids", "")
                rows.append({
                    "model_set": model_set,
                    "model_id": model_id or "",
                    "pdb": pdb_name,
                    "pocket": record.get("rank", record.get("name", "")),
                    "score": record.get("score", ""),
                    "probability": record.get("probability", ""),
                    "n_residues": len(residues.split()) if residues else 0,
                    "residues": residues,
                })
    return rows


def run(config, paths) -> StepResult:
    step_dir = paths.step_dir(SPEC.number)
    chainmap_path = paths.step_dir(7, create=False) / IN_CHAINMAP
    if not chainmap_path.exists():
        raise PipelineError(f"s008 needs s007 output: {chainmap_path}")
    chain_map = load_chain_map(chainmap_path)

    structures_dir = paths.step_dir(7, create=False) / STRUCTURES_DIRNAME
    if config.tool_mode("colabfold") == "import":
        configured = config.get("external.colabfold.results_dir", None)
        if configured:
            structures_dir = paths.resolve(configured)
    if not structures_dir.exists():
        raise PipelineError(
            f"predicted structures not found at {structures_dir}; run step 007 first"
        )

    detectors = list(config.get("pockets.detectors", []))
    outputs: List[Path] = []
    counts: Dict[str, int] = {}
    inputs: List[Path] = [chainmap_path, structures_dir]

    if "fpocket" in detectors:
        results = obtain_results(config, paths, ExternalRequest(
            tool="fpocket",
            step=SPEC.number,
            step_dir=step_dir,
            input_dir=structures_dir,
            out_dirname="fpocket_out",
            is_complete=has_dirs("_out", minimum=1),
            local_runner=_fpocket_runner(config),
            job_script_body=(
                f'for pdb in "{structures_dir}"/**/*.pdb; do\n'
                f'    fpocket -f "$pdb"\n'
                f'done\n'
            ),
        ))
        rows = parse_fpocket_dir(Path(results), chain_map)
        if not rows:
            raise ValidationError(
                f"fpocket results at {results} contained no pockets to parse"
            )
        outputs.append(write_table(step_dir / OUT_FPOCKET, rows,
                                   fieldnames=FPOCKET_FIELDS))
        counts["fpocket_pockets"] = len(rows)
        counts["fpocket_structures"] = len({r["pdb"] for r in rows})
        log.info("fpocket: %d pockets across %d structures",
                 len(rows), counts["fpocket_structures"])

    if "p2rank" in detectors:
        results = obtain_results(config, paths, ExternalRequest(
            tool="p2rank",
            step=SPEC.number,
            step_dir=step_dir,
            input_dir=structures_dir,
            out_dirname="p2rank_out",
            is_complete=has_files("*_predictions.csv", minimum=1),
            local_runner=_p2rank_runner(config),
            job_script_body=(
                f'prank predict -f "{structures_dir}" '
                f'-o "{step_dir / "p2rank_out"}" '
                f'-c {config.get("pockets.p2rank_model", "alphafold")}\n'
            ),
        ))
        rows = parse_p2rank_dir(Path(results), chain_map)
        if not rows:
            raise ValidationError(
                f"P2Rank results at {results} contained no predictions to parse"
            )
        outputs.append(write_table(step_dir / OUT_P2RANK, rows,
                                   fieldnames=P2RANK_FIELDS))
        counts["p2rank_pockets"] = len(rows)
        counts["p2rank_structures"] = len({r["pdb"] for r in rows})
        log.info("P2Rank: %d pockets across %d structures",
                 len(rows), counts["p2rank_structures"])

    unknown = [r for r in (rows or []) if not r.get("model_id")]
    if unknown:
        log.warning("%d pocket row(s) could not be matched to a model id from "
                    "%s; they will be ignored downstream",
                    len(unknown), chainmap_path.name)

    return StepResult(
        inputs=inputs,
        outputs=outputs,
        parameters={"detectors": detectors},
        counts=counts,
        message=", ".join(f"{k}={v}" for k, v in counts.items()),
    )


main = main_for(SPEC, run)

if __name__ == "__main__":  # pragma: no cover
    main()
