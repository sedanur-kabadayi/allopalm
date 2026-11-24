"""s007 - Build the ColabFold input FASTA, and cross the GPU boundary.

Ported from ``007. Creating the RdRp complex sequence fasta for ColabFold
input``, with three differences:

* The original read and wrote the same file, so a second run appended the
  polymerase to sequences that already carried it and produced four-chain
  records.  Here the input comes from s006 and the output is a new file in this
  step's directory, so re-running is idempotent.
* Chain order is derived from the config rather than assumed to be
  ``nsp7:nsp8:nsp8:nsp12``, and the resulting chain letters are written to
  ``chain_map.tsv``.  Downstream steps read that file instead of hardcoding
  "the polymerase is chain D".
* With ``complex.partners: []`` the polymerase is written as a single chain.

Two input sets are produced: the complex (or monomer) models and the
palmcore-only models, because step 010 intersects pockets found on both.

ColabFold itself runs through the external-tool boundary, so this step can
stop cleanly when the GPU is elsewhere.
"""

from __future__ import annotations

import shlex
from pathlib import Path
from string import ascii_uppercase
from typing import Dict, List, Optional

from .errors import PipelineError, ValidationError
from .external import ExternalRequest, has_files, obtain_results
from .stepbase import StepPlan, StepResult, main_for
from .steps import step_by_number
from .util import (FastaRecord, balanced_shards, ensure_dir, get_logger,
                   read_fasta, read_table, require_tool, run_cmd, write_fasta,
                   write_table)

SPEC = step_by_number(7)
log = get_logger(SPEC.module)

IN_PARTNERS = "partner_sequences.tsv"
IN_MAPPING = "palmcore_rdrp_mapping.csv"
IN_PALMCORE = "palmcore.faa"

OUT_DIR = "colabfold_input"
OUT_COMPLEX = "complex.fasta"
OUT_PALMCORE = "palmcore.fasta"
OUT_CHAINMAP = "chain_map.tsv"
RESULTS_DIRNAME = "colabfold_out"

CHAINMAP_FIELDS = ["model_set", "model_id", "n_chains", "chain_order", "core_chain"]


def plan(config, paths) -> StepPlan:
    step_dir = paths.step_dir(SPEC.number, create=False)
    inputs = [paths.step_dir(2, create=False) / IN_MAPPING,
              paths.step_dir(1, create=False) / IN_PALMCORE]
    if config.has_partners:
        inputs.append(paths.step_dir(6, create=False) / IN_PARTNERS)
    return StepPlan(
        inputs=inputs,
        outputs=[step_dir / OUT_DIR / OUT_COMPLEX,
                 step_dir / OUT_DIR / OUT_PALMCORE,
                 step_dir / OUT_CHAINMAP],
        parameters={
            "layout": config.get("complex.layout"),
            "partners": [{"name": p["name"], "copies": int(p.get("copies", 1))}
                         for p in config.partners],
            "core_position": config.get("complex.core_position", "last"),
        },
        tools=["colabfold_batch"] if config.tool_mode("colabfold") == "run" else [],
    )


#: a warning threshold, not a limit; 0 turns it off
DEFAULT_MAX_COMPLEX_LENGTH = 3000
#: sub-directory of the ColabFold input holding one FASTA per worker
SHARD_DIR = "shards"


def complex_length(record) -> int:
    """Residues in a multi-chain record (chains are joined with ':')."""
    return sum(len(s) for s in record.seq.split(":"))


def warn_if_oversized(records, limit: int) -> List[str]:
    """Warn about complexes longer than ``limit`` residues; returns their ids."""
    if not limit:
        return []
    too_long = [r.id for r in records if complex_length(r) > limit]
    if too_long:
        log.warning(
            "%d complex(es) exceed complex.max_complex_length %d aa (longest %d): "
            "they may not fit on one GPU. Raise the limit if yours does, or crop "
            "a partner.", len(too_long), limit, max(complex_length(r) for r in records))
    return too_long


def chain_letters(n: int) -> List[str]:
    if n <= len(ascii_uppercase):
        return list(ascii_uppercase[:n])
    return [f"{ascii_uppercase[i // 26 - 1]}{ascii_uppercase[i % 26]}" if i >= 26
            else ascii_uppercase[i] for i in range(n)]


def build_complex_records(config, core_seqs: Dict[str, str],
                          partner_rows: List[Dict]) -> "tuple[List[FastaRecord], List[Dict]]":
    """Assemble one multi-chain record per core, plus the chain map."""
    partners = config.partners
    core_position = config.get("complex.core_position", "last")

    by_core: Dict[str, Dict[str, str]] = {}
    for row in partner_rows:
        by_core.setdefault(row["core_id"], {})[row["partner"]] = row["sequence"]

    records: List[FastaRecord] = []
    chain_map: List[Dict] = []
    skipped: List[str] = []

    for core_id in sorted(core_seqs):
        core_seq = core_seqs[core_id]
        chains: List["tuple[str, str]"] = []
        found = by_core.get(core_id, {})
        complete = True
        for partner in partners:
            name = partner["name"]
            sequence = found.get(name)
            if not sequence:
                complete = False
                break
            for copy_index in range(int(partner.get("copies", 1))):
                label = name if int(partner.get("copies", 1)) == 1 else f"{name}#{copy_index + 1}"
                chains.append((label, sequence))
        if not complete:
            skipped.append(core_id)
            continue

        if core_position == "first":
            chains.insert(0, ("core", core_seq))
            core_index = 0
        else:
            chains.append(("core", core_seq))
            core_index = len(chains) - 1

        letters = chain_letters(len(chains))
        records.append(FastaRecord(
            id=core_id, seq=":".join(seq for _, seq in chains)
        ))
        chain_map.append({
            "model_set": "complex",
            "model_id": core_id,
            "n_chains": len(chains),
            "chain_order": " ".join(f"{letters[i]}={chains[i][0]}"
                                    for i in range(len(chains))),
            "core_chain": letters[core_index],
        })

    if skipped:
        log.warning("%d core(s) lack a complete partner set and were not written: %s",
                    len(skipped), ", ".join(skipped[:6]))
    return records, chain_map


def _cf_args(config) -> str:
    return " ".join(shlex.quote(str(a))
                    for a in (config.get("external.colabfold.args", []) or []))


def worker_count(config) -> int:
    """How many ColabFold predictions to run side by side, one per GPU."""
    from .remote import RemoteSettings

    workers = int(config.get("external.colabfold.workers", 0) or 0)
    gpus = config.get("external.colabfold.gpus", None) or []
    if workers > 0:
        return min(workers, len(gpus)) if gpus else workers
    return len(gpus) if gpus else 1


def write_shards(out_dir: Path, records_by_set: Dict[str, List[FastaRecord]],
                 workers: int) -> List[Path]:
    """One FASTA per worker per model set, named ``<set>.<NN>.fasta``.

    Shard *NN* of every set is folded by worker *NN*, so the two sets are
    balanced independently: a worker gets a fair share of the long complexes
    *and* of the short palmcores rather than all of one kind.
    """
    shard_dir = ensure_dir(out_dir / SHARD_DIR)
    written: List[Path] = []
    for name, records in records_by_set.items():
        for index, shard in enumerate(balanced_shards(records, workers)):
            written.append(write_fasta(shard_dir / f"{name}.{index:02d}.fasta", shard))
    return written


def _run_colabfold_jobs(jobs: List["tuple[Path, Path, Optional[int]]"],
                        extra: List[str]) -> None:
    """Run ``(fasta, out_dir, gpu)`` jobs, those on different GPUs at the same time."""
    import os
    import subprocess
    from collections import defaultdict

    by_gpu: Dict[Optional[int], List["tuple[Path, Path]"]] = defaultdict(list)
    for fasta, target, gpu in jobs:
        by_gpu[gpu].append((fasta, target))

    running = []
    for gpu, queue in by_gpu.items():
        env = dict(os.environ)
        if gpu is not None:
            env["CUDA_VISIBLE_DEVICES"] = str(gpu)
        script = " && ".join(
            " ".join(shlex.quote(part) for part in
                     ["colabfold_batch", *[str(a) for a in extra], str(f), str(o)])
            for f, o in queue)
        log.info("GPU %s: %d job(s)", gpu if gpu is not None else "default", len(queue))
        running.append((gpu, subprocess.Popen(["bash", "-c", script], env=env)))

    failed = [str(gpu) for gpu, process in running if process.wait() != 0]
    if failed:
        raise PipelineError(
            f"colabfold failed on GPU(s) {', '.join(failed)}. Its output is above; "
            "re-run with --resume to retry (finished predictions are kept).")


def _colabfold_runner(config, paths):
    def run_colabfold(input_dir: Path, out_dir: Path) -> None:
        require_tool("colabfold_batch", why="external.colabfold.mode is 'run'")
        extra = config.get("external.colabfold.args", []) or []
        workers = worker_count(config)
        gpus = [int(g) for g in (config.get("external.colabfold.gpus", None) or [])]

        if workers > 1:
            jobs = []
            for shard in sorted((input_dir / SHARD_DIR).glob("*.fasta")):
                model_set, index, _ = shard.name.split(".", 2)
                gpu = gpus[int(index) % len(gpus)] if gpus else None
                jobs.append((shard, ensure_dir(out_dir / model_set / index), gpu))
            log.info("colabfold: %d shard(s) over %d worker(s)", len(jobs), workers)
            _run_colabfold_jobs(jobs, extra)
            return

        for fasta in sorted(input_dir.glob("*.fasta")):
            target = ensure_dir(out_dir / fasta.stem)
            run_cmd(["colabfold_batch", *[str(a) for a in extra],
                     str(fasta), str(target)], logger=log)
    return run_colabfold


def run(config, paths) -> StepResult:
    step_dir = paths.step_dir(SPEC.number)
    out_dir = ensure_dir(step_dir / OUT_DIR)

    mapping_path = paths.step_dir(2, create=False) / IN_MAPPING
    palmcore_path = paths.step_dir(1, create=False) / IN_PALMCORE
    for path in (mapping_path, palmcore_path):
        if not path.exists():
            raise PipelineError(f"s007 needs an earlier step's output: {path}")

    mapping = read_table(mapping_path)
    core_seqs: Dict[str, str] = {}
    for row in mapping:
        accession = (row.get("matched_id") or "").strip()
        sequence = (row.get("full_rdrp_seq") or "").strip()
        if accession and sequence:
            core_seqs.setdefault(accession, sequence)
    if not core_seqs:
        raise ValidationError(f"{mapping_path.name} yielded no polymerase sequences")

    chain_map: List[Dict] = []

    if config.has_partners:
        partners_path = paths.step_dir(6, create=False) / IN_PARTNERS
        if not partners_path.exists():
            raise PipelineError(f"s007 needs s006 output: {partners_path}")
        partner_rows = read_table(partners_path)
        records, chain_map = build_complex_records(config, core_seqs, partner_rows)
        if not records:
            raise ValidationError(
                "no core had a complete partner set, so no complex could be built"
            )
        log.info("%d complex record(s), %d chain(s) each",
                 len(records), chain_map[0]["n_chains"] if chain_map else 0)
    else:
        records = [FastaRecord(id=core_id, seq=seq)
                   for core_id, seq in sorted(core_seqs.items())]
        chain_map = [{"model_set": "complex", "model_id": r.id, "n_chains": 1,
                      "chain_order": "A=core", "core_chain": "A"} for r in records]
        log.info("monomeric polymerase: %d single-chain record(s)", len(records))

    warn_if_oversized(records, int(config.get(
        "complex.max_complex_length", DEFAULT_MAX_COMPLEX_LENGTH) or 0))

    complex_path = write_fasta(out_dir / OUT_COMPLEX, records)

    palmcore_records = read_fasta(palmcore_path)
    palmcore_path_out = write_fasta(out_dir / OUT_PALMCORE, palmcore_records)
    chain_map.extend({
        "model_set": "palmcore", "model_id": r.id, "n_chains": 1,
        "chain_order": "A=palmcore", "core_chain": "A",
    } for r in palmcore_records)

    workers = worker_count(config)
    shards = write_shards(out_dir, {"complex": records, "palmcore": palmcore_records},
                          workers)
    if workers > 1:
        log.info("%d shard(s) for %d parallel worker(s), one GPU each",
                 len(shards), workers)

    chainmap_path = write_table(step_dir / OUT_CHAINMAP, chain_map,
                                fieldnames=CHAINMAP_FIELDS)

    core_chains = {row["core_chain"] for row in chain_map if row["model_set"] == "complex"}
    log.info("polymerase occupies chain %s in the complex models",
             "/".join(sorted(core_chains)))

    # -- ColabFold runs wherever it runs -----------------------------------
    results_dir = obtain_results(config, paths, ExternalRequest(
        tool="colabfold",
        step=SPEC.number,
        step_dir=step_dir,
        input_dir=out_dir,
        out_dirname=RESULTS_DIRNAME,
        is_complete=has_files("*.pdb", minimum=1),
        local_runner=_colabfold_runner(config, paths),
        job_script_body=(
            f"colabfold_batch {out_dir / OUT_COMPLEX} "
            f"{step_dir / RESULTS_DIRNAME}/complex\n"
            f"colabfold_batch {out_dir / OUT_PALMCORE} "
            f"{step_dir / RESULTS_DIRNAME}/palmcore\n"
        ),
        remote_body=(
            "colabfold_batch " + _cf_args(config)
            + " {inputs}/" + SHARD_DIR + "/complex.$n.fasta {results}/complex/$n\n"
            "colabfold_batch " + _cf_args(config)
            + " {inputs}/" + SHARD_DIR + "/palmcore.$n.fasta {results}/palmcore/$n\n"),
        instructions=[
            "Both FASTA files must be predicted: the complex models and the "
            "palmcore models. Step 010 intersects pockets found on both.",
        ],
    ))

    n_structures = len(list(Path(results_dir).rglob("*.pdb")))
    log.info("%d predicted structure(s) available at %s", n_structures, results_dir)

    return StepResult(
        inputs=[mapping_path, palmcore_path],
        outputs=[complex_path, palmcore_path_out, chainmap_path, Path(results_dir)],
        parameters={"colabfold_mode": config.tool_mode("colabfold"),
                    "core_chain": sorted(core_chains)},
        counts={
            "complex_records": len(records),
            "palmcore_records": len(palmcore_records),
            "structures_available": n_structures,
        },
        message=f"{len(records)} complex + {len(palmcore_records)} palmcore inputs; "
                f"{n_structures} structures available",
    )


main = main_for(SPEC, run)

if __name__ == "__main__":  # pragma: no cover
    main()
