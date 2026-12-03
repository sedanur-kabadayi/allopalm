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

import re
import csv
import shutil
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Set

from .errors import PipelineError, ValidationError
from .external import ExternalRequest, covers, obtain_results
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
            "models": config.get("pockets.models", "rank_001"),
            "p2rank_model": config.get("pockets.p2rank_model", "alphafold"),
        },
        tools=tools,
    )


#: how many of ColabFold's models per sequence the detectors see
MODEL_CHOICES = ("rank_001", "all")
RANK_RE = re.compile(r"_rank_(\d+)")


def model_group(path: Path) -> str:
    """The sequence a predicted structure belongs to, from its filename.

    ``BFF46955.1_unrelaxed_rank_003_..._seed_000.pdb`` -> ``BFF46955.1``.

    A name with no ``_rank_`` must group with the ranked ones, which is why the
    relaxation tag is cut even when the rank split did not fire. ColabFold
    writes every model out as ``<id>_unrelaxed_<model>_seed_<n>.pdb`` while the
    sequence is still folding and only inserts ``_rank_NNN_`` when it finishes,
    so an unranked name is the residue of a fold that died mid-write. Splitting
    on ``_rank_`` alone left the whole filename as the group, so those leftovers
    formed groups of their own instead of competing with the completed fold:
    three abandoned models of ``u3067`` entered the run as three extra
    sequences, and step 011, which keys on ``model_id`` and unions residues,
    counted that one core with the union of four models' pockets.
    """
    head = path.name.split("_rank_")[0]
    for tag in ("_unrelaxed_", "_relaxed_"):
        if tag in head:
            head = head.split(tag)[0]
            break
    for tag in ("_unrelaxed", "_relaxed"):
        if head.endswith(tag):
            head = head[: -len(tag)]
    return head


def select_structures(pdbs: Sequence[Path], keep: str = "rank_001") -> List[Path]:
    """The structures the pocket detectors should see.

    ColabFold writes five models per sequence by default. The pocket
    percentages in step 011 are a share *of models*, and the ranking thresholds
    were fitted against one model per sequence, so taking all five silently
    changes what the thresholds mean. ``rank_001`` keeps the top-ranked model of
    each sequence -- preferring the Amber-relaxed copy when ``--amber`` produced
    one, so the pair is never counted twice.

    A model whose name carries no ``_rank_`` label sorts *after* every ranked
    one.  ColabFold writes each model under an unranked name while the fold is
    still running and renames it to ``_rank_NNN_`` only when the sequence
    finishes, so an unranked file is what a fold that died mid-write leaves
    behind.  Treating a missing rank as ``0`` put it ahead of rank 1: an
    interrupted fold of ``u3067`` left in one shard directory was chosen over
    the completed fold of the same core in another, and the real top-ranked
    model never reached the detectors.
    """
    if keep not in MODEL_CHOICES:
        raise ValidationError(
            f"pockets.models {keep!r} must be one of {list(MODEL_CHOICES)}")
    if keep == "all":
        return sorted(pdbs)

    def sort_key(path: Path):
        match = RANK_RE.search(path.name)
        return (0 if match else 1,
                int(match.group(1)) if match else 0,
                0 if "_relaxed_" in path.name else 1,
                path.name)

    best: Dict[str, Path] = {}
    for path in sorted(pdbs):
        group = model_group(path)
        if group not in best or sort_key(path) < sort_key(best[group]):
            best[group] = path

    interrupted = sorted(
        path.name for path in pdbs
        if not RANK_RE.search(path.name)
        and RANK_RE.search(best[model_group(path)].name))
    if interrupted:
        shown = ", ".join(interrupted[:5])
        if len(interrupted) > 5:
            shown += f", ... ({len(interrupted)} in all)"
        log.warning("ignoring %d structure(s) with no _rank_ label, in favour "
                    "of a completed fold of the same sequence; an unranked "
                    "name is what a ColabFold run that died mid-write leaves "
                    "behind: %s", len(interrupted), shown)
    return sorted(best.values())


def structures_for(input_dir: Path, config) -> List[Path]:
    """Every predicted structure under ``input_dir``, filtered by ``pockets.models``."""
    found = list(input_dir.rglob("*.pdb"))
    if not found:
        raise PipelineError(f"no .pdb files under {input_dir}")
    keep = str(config.get("pockets.models", "rank_001"))
    chosen = select_structures(found, keep)
    if len(chosen) < len(found):
        log.info("%d of %d predicted structure(s): the top-ranked model of each "
                 "sequence (pockets.models: %s)", len(chosen), len(found), keep)
    return chosen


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


def _fpocket_runner(config, structures: List[Path]):
    def run_fpocket(input_dir: Path, out_dir: Path) -> None:
        require_tool("fpocket", why="external.fpocket.mode is 'run'")
        extra = [str(a) for a in (config.get("external.fpocket.args", []) or [])]
        for pdb in structures:
            local = out_dir / pdb.name
            if not local.exists():
                shutil.copy2(pdb, local)
            if (out_dir / f"{local.stem}_out").exists():
                continue
            # The filename only, from the file's own directory: fpocket crashes
            # (SIGTRAP) on a path over about 170 characters, which a real results
            # tree reaches easily -- results/<run>/s008_parse_pockets/fpocket_out/
            # plus a ColabFold name is already ~110, so a project a little deeper
            # in the filesystem would fail on every structure. Keeping the
            # argument short makes it independent of where the project lives.
            run_cmd(["fpocket", "-f", local.name, *extra], cwd=out_dir, logger=log)
    return run_fpocket


def _p2rank_runner(config, structures: List[Path]):
    def run_p2rank(input_dir: Path, out_dir: Path) -> None:
        require_tool("prank", why="external.p2rank.mode is 'run'")
        model = str(config.get("pockets.p2rank_model", "alphafold"))
        extra = [str(a) for a in (config.get("external.p2rank.args", []) or [])]
        for pdb in structures:
            # Skip what a previous attempt finished, as the fpocket loop does:
            # an interrupted run otherwise pays for every structure again.
            if (out_dir / f"{pdb.name}_predictions.csv").exists():
                continue
            run_cmd(["prank", "predict", "-f", str(pdb), "-o", str(out_dir),
                     "-c", model, *extra], logger=log)
    return run_p2rank


# --------------------------------------------------------------------------
# parsers
# --------------------------------------------------------------------------


def _log_skipped(tool: str, skipped: Sequence[str]) -> None:
    """Say which results in the output directory this run did not ask for."""
    if not skipped:
        return
    shown = ", ".join(sorted(skipped)[:5])
    if len(skipped) > 5:
        shown += f", ... ({len(skipped)} in all)"
    log.info("%s: %d result(s) in the output directory are not for a structure "
             "this run selected, and were not parsed: %s",
             tool, len(skipped), shown)


def parse_fpocket_dir(results_dir: Path, chain_map: Dict[str, Dict[str, str]],
                      wanted: Optional[Set[str]] = None) -> List[Dict]:
    """One row per pocket, residues as ``CHAIN_RESNUM_RESNAME``.

    ``wanted`` is the structure names this run selected, without ``.pdb``;
    results for anything else are skipped.  Pass it: this directory holds more
    than the current selection in two ordinary cases, and reading all of it is
    wrong in both.  It is never cleared, so an earlier run's results survive
    whatever changed since -- an interrupted ColabFold fold of ``u3067`` left
    three extra models behind, and because step 011 keys on ``model_id`` and
    *unions* residues, that one core's pocket-lining set became the union over
    four models instead of one.  And in ``submit`` mode the job script runs
    fpocket over every ``.pdb`` under the structures directory, so with
    ``pockets.models: rank_001`` the directory legitimately holds all five
    models per sequence while only one belongs in the table.
    """
    rows: List[Dict] = []
    known = list(chain_map)
    skipped: List[str] = []
    for folder in sorted(p for p in results_dir.rglob("*_out") if p.is_dir()):
        pdb_name = folder.name[: -len("_out")]
        if wanted is not None and pdb_name not in wanted:
            skipped.append(pdb_name)
            continue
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
    _log_skipped("fpocket", skipped)
    return rows


def parse_p2rank_dir(results_dir: Path, chain_map: Dict[str, Dict[str, str]],
                     wanted: Optional[Set[str]] = None) -> List[Dict]:
    """One row per predicted pocket, residues as ``CHAIN_RESNUM``.

    ``wanted`` is the structure names this run selected, *with* ``.pdb``, since
    that is the shape P2Rank gives its output files.  See
    :func:`parse_fpocket_dir` for why the filter is needed.
    """
    rows: List[Dict] = []
    known = list(chain_map)
    skipped: List[str] = []
    for predictions in sorted(results_dir.rglob("*_predictions.csv")):
        pdb_name = predictions.name[: -len("_predictions.csv")]
        if wanted is not None and pdb_name not in wanted:
            skipped.append(pdb_name)
            continue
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
    _log_skipped("P2Rank", skipped)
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

    structures = structures_for(structures_dir, config)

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
            is_complete=covers([p.stem for p in structures], ("{id}_out",),
                               directories=True, label="fpocket result"),
            local_runner=_fpocket_runner(config, structures),
            job_script_body=(
                f'# fpocket crashes on a path over ~170 characters, so each\n'
                f'# structure is given to it by name from its own directory.\n'
                f'for pdb in "{structures_dir}"/**/*.pdb; do\n'
                f'    ( cd "$(dirname "$pdb")" && fpocket -f "$(basename "$pdb")" )\n'
                f'done\n'
            ),
        ))
        rows = parse_fpocket_dir(Path(results), chain_map,
                                 wanted={p.stem for p in structures})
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
            is_complete=covers([p.name for p in structures],
                               ("{id}_predictions.csv",), label="p2rank result"),
            local_runner=_p2rank_runner(config, structures),
            job_script_body=(
                f'prank predict -f "{structures_dir}" '
                f'-o "{step_dir / "p2rank_out"}" '
                f'-c {config.get("pockets.p2rank_model", "alphafold")}\n'
            ),
        ))
        rows = parse_p2rank_dir(Path(results), chain_map,
                                wanted={p.name for p in structures})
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
