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
import shutil
import time
from pathlib import Path
from string import ascii_uppercase
from typing import Dict, List, Mapping, Optional

from .errors import PipelineError, ValidationError
from .pdb_frame import THREE_TO_ONE
from .external import covers, ExternalRequest, obtain_results
from .stepbase import StepPlan, StepResult, main_for
from .steps import step_by_number
from .util import (FastaRecord, balanced_shards_by_set, ensure_dir, get_logger,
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
TODO_DIR = "todo"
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
            "split_msa": split_msa_enabled(config),
            "msa_args": msa_args(config),
        },
        tools=["colabfold_batch"] if config.tool_mode("colabfold") == "run" else [],
    )


#: a warning threshold, not a limit; 0 turns it off
DEFAULT_MAX_COMPLEX_LENGTH = 3000
#: sub-directory of the ColabFold input holding one FASTA per worker
SHARD_DIR = "shards"
#: alignments built by the --msa-only pass, one sub-directory per model set
MSA_DIR = "msas"
#: one directory of .a3m per worker per model set, built from MSA_DIR
MSA_SHARD_DIR = "msa_shards"
#: which record goes to which worker, read by both the local and remote paths
MSA_PLAN = "msa_shards.tsv"
#: builds MSA_SHARD_DIR from MSA_PLAN on whichever machine folds
MSA_SHARD_SCRIPT = "make_msa_shards.sh"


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
    """The configured ColabFold flags, with a trailing space when there are any.

    Empty by default, so the commands read ``colabfold_batch <in> <out>``
    rather than carrying a stray double space.
    """
    args = " ".join(shlex.quote(str(a))
                    for a in (config.get("external.colabfold.args", []) or []))
    return args + " " if args else ""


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

    Shard *NN* of every set is folded by worker *NN*.  The sets are balanced
    *together*, not one at a time, so that a worker holding an expensive
    complex is given correspondingly fewer palmcores and every worker finishes
    at about the same time.
    """
    shard_dir = ensure_dir(out_dir / SHARD_DIR)
    # A previous run with more workers left higher-numbered shards here, and
    # the resume path globs this directory.  Leaving them behind means their
    # records are read a second time and two GPUs fold the same structure:
    # --workers 2 after --workers 4 gave both workers the same three
    # complexes.  Writing a new split replaces the old one entirely.
    for stale in shard_dir.glob("*.fasta"):
        stale.unlink()
    written: List[Path] = []
    for name, shards in balanced_shards_by_set(records_by_set, workers).items():
        for index, shard in enumerate(shards):
            written.append(write_fasta(shard_dir / f"{name}.{index:02d}.fasta", shard))
    return written


def split_msa_enabled(config) -> bool:
    """True when the MSAs are built in one pass before any folding starts.

    Otherwise ColabFold searches the MSA server from inside each folding
    process: every worker holds a GPU idle while it waits on the network, and
    several workers query the server at once from one address, which ColabFold
    asks callers not to do.
    """
    return bool(config.get("external.colabfold.split_msa", True))


def msa_args(config) -> List[str]:
    """Flags for the ``--msa-only`` pass.

    They are separate from ``external.colabfold.args`` because ``--pair-mode``
    and ``--pair-strategy`` act when an alignment is *built* and are ignored
    when a prebuilt one is read back.  For a complex they therefore have to be
    given here; putting them on the folding command would silently do nothing.
    """
    return [str(a) for a in (config.get("external.colabfold.msa_args", []) or [])]


def a3m_for(msa_dir: Path, record_id: str) -> Optional[Path]:
    """The alignment ColabFold wrote for ``record_id``, whatever it named it.

    ColabFold names the file after the job, and the job name picks up a suffix
    from the MSA mode (``<id>_env.a3m``), so an exact match is tried first and
    a prefix match second.
    """
    exact = msa_dir / f"{record_id}.a3m"
    if exact.is_file():
        return exact
    matches = sorted(p for p in msa_dir.rglob(f"{record_id}*.a3m") if p.is_file())
    return matches[0] if matches else None


def records_missing_msa(msa_root: Path,
                        records_by_set: Dict[str, List[FastaRecord]]
                        ) -> Dict[str, List[FastaRecord]]:
    """Per model set, the records that have no alignment yet."""
    return {name: [r for r in records if a3m_for(msa_root / name, r.id) is None]
            for name, records in records_by_set.items()}


def write_msa_shard_plan(out_dir: Path,
                         records_by_set: Dict[str, List[FastaRecord]],
                         workers: int) -> Path:
    """``<set>\t<NN>\t<id>`` for every record: who folds what.

    The split is the single source of truth for both the local runner and the
    shell script that rebuilds it on a remote machine, so the two cannot
    drift apart.
    """
    rows = []
    for name, shards in balanced_shards_by_set(records_by_set, workers).items():
        for index, shard in enumerate(shards):
            for record in shard:
                rows.append((name, f"{index:02d}", record.id))
    path = out_dir / MSA_PLAN
    path.write_text("".join("\t".join(row) + "\n" for row in rows))
    return path


#: Rebuilds the per-worker alignment directories from MSA_PLAN.  It links
#: rather than copies, and always lands the link at ``<id>.a3m`` so ColabFold
#: names the model after the record whatever it called the alignment.
MSA_SHARD_SH = """#!/usr/bin/env bash
# Build one directory of alignments per worker, from {plan}.
set -euo pipefail
cd "$(dirname "$0")"
rm -rf {shards}
missing=0
while IFS=$'\t' read -r set idx id; do
  [ -n "${{set:-}}" ] || continue
  src="{msas}/$set/$id.a3m"
  if [ ! -f "$src" ]; then
    src=$(ls "{msas}/$set/$id"*.a3m 2>/dev/null | head -n 1 || true)
  fi
  if [ -z "$src" ] || [ ! -f "$src" ]; then
    echo "no alignment for $id in {msas}/$set" >&2
    missing=$((missing + 1))
    continue
  fi
  mkdir -p "{shards}/$set.$idx"
  ln -sf "../../$src" "{shards}/$set.$idx/$id.a3m"
done < {plan}
if [ "$missing" -gt 0 ]; then
  echo "$missing record(s) have no alignment; run the --msa-only pass first" >&2
  exit 1
fi
"""


def write_msa_shard_script(out_dir: Path) -> Path:
    import stat as _stat
    path = out_dir / MSA_SHARD_SCRIPT
    path.write_text(MSA_SHARD_SH.format(plan=MSA_PLAN, msas=MSA_DIR, shards=MSA_SHARD_DIR))
    path.chmod(path.stat().st_mode | _stat.S_IXUSR | _stat.S_IXGRP)
    return path


def link_msa_shards(input_dir: Path) -> List["tuple[Path, str, int]"]:
    """Build the per-worker alignment directories; returns ``(dir, set, index)``.

    The Python twin of :data:`MSA_SHARD_SH`, reading the same plan file.
    """
    import os
    import shutil

    plan = input_dir / MSA_PLAN
    if not plan.exists():
        raise PipelineError(f"the MSA shard plan is missing: {plan}")
    shard_root = input_dir / MSA_SHARD_DIR
    if shard_root.exists():
        shutil.rmtree(shard_root)
    built: Dict["tuple[str, int]", Path] = {}
    missing: List[str] = []
    for line in plan.read_text().splitlines():
        if not line.strip():
            continue
        name, index_text, record_id = line.split("\t")
        index = int(index_text)
        source = a3m_for(input_dir / MSA_DIR / name, record_id)
        if source is None:
            missing.append(record_id)
            continue
        target_dir = built.get((name, index))
        if target_dir is None:
            target_dir = ensure_dir(shard_root / f"{name}.{index:02d}")
            built[(name, index)] = target_dir
        link = target_dir / f"{record_id}.a3m"
        if link.exists() or link.is_symlink():
            link.unlink()
        try:
            os.symlink(os.path.relpath(source, target_dir), link)
        except OSError:
            shutil.copyfile(source, link)
    if missing:
        raise PipelineError(
            f"{len(missing)} record(s) have no alignment "
            f"(first: {', '.join(missing[:3])}); the --msa-only pass has not finished")
    return [(path, name, index) for (name, index), path in sorted(built.items())]


def finished_predictions(out_dir: Path) -> set:
    """Ids ColabFold has already finished anywhere under ``out_dir``.

    ColabFold marks a finished job with ``<id>.done.txt`` and skips it on a
    re-run -- but only within the one output directory it was given.  Workers
    each have their own, so a record that moved between workers would be
    folded a second time.  Collecting the markers across the whole tree keeps
    a resumed run from redoing hours of work.
    """
    if not out_dir.exists():
        return set()
    return {path.name[: -len(".done.txt")]
            for path in out_dir.rglob("*.done.txt")}


def model_sequence(pdb: Path) -> str:
    """The sequence a finished model actually encodes, chains joined by ``:``.

    ColabFold writes no SEQRES, so the chains are read off the CA atoms in the
    order they first appear -- which is the order of the ``:``-separated
    segments it was handed. AlphaFold models every residue of its input rather
    than an observed subset, so this reconstructs the input exactly and can be
    compared to the record character for character.
    """
    order: List[str] = []
    chains: Dict[str, List[str]] = {}
    with pdb.open() as handle:
        for line in handle:
            if not line.startswith("ATOM") or line[12:16] != " CA ":
                continue
            chain = line[21]
            if chain not in chains:
                chains[chain] = []
                order.append(chain)
            chains[chain].append(
                THREE_TO_ONE.get(line[17:20].strip().upper(), "X"))
    return ":".join("".join(chains[c]) for c in order)


def _finished_models(out_dir: Path) -> Dict[str, Path]:
    """``id -> the rank_001 model`` that each done marker vouches for."""
    models: Dict[str, Path] = {}
    if not out_dir.exists():
        return models
    for marker in out_dir.rglob("*.done.txt"):
        record_id = marker.name[: -len(".done.txt")]
        for pattern in (f"{record_id}_unrelaxed_rank_001*.pdb",
                        f"{record_id}_relaxed_rank_001*.pdb"):
            found = sorted(marker.parent.glob(pattern))
            if found:
                models[record_id] = found[0]
                break
    return models


def comparable_sequence(sequence: str) -> str:
    """The part of a sequence a finished model can be compared against.

    ColabFold drops an unknown residue rather than modelling it, so a record
    carrying four ``X`` comes back four residues shorter. An ``X`` left in
    either string therefore shifts the comparison out of frame and condemns a
    perfectly good model -- and because re-folding reproduces the same
    mismatch, such a record would be re-folded on every single resume, for
    ever. Measured on the 2026-12 influenza run: 5 of 290 records carry an
    ``X``, and for every one the model is exactly ``len(record) - count(X)``.

    Dropping ``X`` from both sides cannot hide a changed partner, because a
    real change moves the ordinary residues too. The chain separators are kept,
    so a record re-split into different chains is still caught.
    """
    return sequence.replace("\n", "").strip().upper().replace("X", "")


def stale_predictions(out_dir: Path,
                      expected: Mapping[str, str]) -> Dict[str, Path]:
    """Finished predictions whose model is not of the sequence now wanted.

    ColabFold's ``<id>.done.txt`` records only that *an* id finished, and the
    id here is the core accession. When step 006 gives a core different
    partners the accession does not change, so the marker still matches and the
    record is skipped -- the run folds nothing, reports success and analyses the
    superseded model. That is not hypothetical: the 2026-12-04 re-run changed
    the partners of three cores, and without this check all three would have
    kept their old complexes, two of them the PB1+PB2+PB2 chimeras the whole
    re-run existed to replace.

    Comparing against the model on disk rather than a sidecar file is what lets
    this validate predictions that were made before the check existed.
    """
    stale: Dict[str, Path] = {}
    for record_id, model in sorted(_finished_models(out_dir).items()):
        want = expected.get(record_id)
        if want is None:
            continue
        try:
            got = model_sequence(model)
        except OSError:          # unreadable: leave the resume alone
            log.debug("could not read %s to validate its marker", model)
            continue
        if comparable_sequence(got) != comparable_sequence(want):
            stale[record_id] = model
    return stale


def quarantine_stale(out_dir: Path, stale: Mapping[str, Path]) -> Optional[Path]:
    """Move a superseded prediction aside so ColabFold folds it again.

    Queueing the record is not enough: ColabFold skips any job whose
    ``<id>.done.txt`` it finds in the output directory it was given, so the
    marker and the files it vouches for have to leave. They are moved, never
    deleted -- a superseded model is still the evidence of what the old input
    produced, and the run that made it took GPU hours.
    """
    if not stale:
        return None
    bucket = out_dir.parent / "superseded" / time.strftime("%Y%m%d-%H%M%S")
    for record_id, model in sorted(stale.items()):
        target = ensure_dir(bucket / model.parent.name)
        for path in sorted(model.parent.glob(f"{record_id}*")):
            shutil.move(str(path), str(target / path.name))
    return bucket


def _drop_stale(out_dir: Path, done: set,
                records_by_set: Mapping[str, List[FastaRecord]]) -> set:
    """Remove superseded ids from ``done`` so they are folded again."""
    expected = {record.id: record.seq
                for records in records_by_set.values() for record in records}
    stale = stale_predictions(out_dir, expected)
    if not stale:
        return done
    bucket = quarantine_stale(out_dir, stale)
    log.warning(
        "%d finished prediction(s) are of a sequence the run no longer asks "
        "for, so they will be folded again; the superseded files were moved "
        "to %s: %s", len(stale), bucket, ", ".join(sorted(stale)[:6]))
    return done - set(stale)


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


def _remaining_jobs(input_dir: Path, out_dir: Path, workers: int,
                    gpus: List[int]) -> "tuple[List[tuple[Path, Path, Optional[int]]], int]":
    """``(fasta, out_dir, gpu)`` for the work still to do, balanced afresh.

    The shards on disk balance the *whole* family.  On a resumed run most of
    that is already folded, and what is left is not divided evenly by the same
    split -- a worker that drew the expensive complexes has had them done for
    hours, yet its palmcore share stays small while another worker carries
    sixty.  So the finished records are removed first and the remainder is
    balanced again, which is what keeps every GPU busy to the end.

    The trimmed shards are written to a subdirectory of their own: the shard
    glob is not recursive, so they are never mistaken for shards themselves.
    """
    done = finished_predictions(out_dir)
    by_set: Dict[str, List[FastaRecord]] = {}
    seen: Dict[str, set] = {}
    for shard in sorted((input_dir / SHARD_DIR).glob("*.fasta")):
        model_set = shard.name.split(".", 1)[0]
        records = by_set.setdefault(model_set, [])
        already = seen.setdefault(model_set, set())
        for record in read_fasta(shard):
            # Each record belongs to exactly one shard, so a repeat means the
            # directory holds shards from two different splits.  Folding it
            # twice costs a GPU hour and gains nothing.
            if record.id in already:
                continue
            already.add(record.id)
            records.append(record)

    done = _drop_stale(out_dir, done, by_set)
    total = sum(len(records) for records in by_set.values())
    remaining = {name: [r for r in records if r.id not in done]
                 for name, records in by_set.items()}
    skipped = total - sum(len(records) for records in remaining.values())

    todo_dir = ensure_dir(input_dir / SHARD_DIR / TODO_DIR)
    for stale in todo_dir.glob("*.fasta"):
        stale.unlink()
    jobs: List["tuple[Path, Path, Optional[int]]"] = []
    for name, shards in balanced_shards_by_set(remaining, workers).items():
        for index, shard_records in enumerate(shards):
            if not shard_records:
                continue
            todo = write_fasta(todo_dir / f"{name}.{index:02d}.fasta", shard_records)
            gpu = gpus[index % len(gpus)] if gpus else None
            jobs.append((todo, ensure_dir(out_dir / name / f"{index:02d}"), gpu))
    return jobs, skipped


def _build_msas(input_dir: Path, config) -> None:
    """One serial ``--msa-only`` pass over whatever still lacks an alignment.

    Only the missing records are submitted, so a resumed run does not ask the
    server again for the ones it already has.
    """
    msa_root = ensure_dir(input_dir / MSA_DIR)
    records_by_set = {path.stem: list(read_fasta(path))
                      for path in sorted(input_dir.glob("*.fasta"))}
    todo = records_missing_msa(msa_root, records_by_set)
    outstanding = sum(len(records) for records in todo.values())
    if not outstanding:
        log.info("colabfold: every alignment is already built")
        return
    have = sum(len(r) for r in records_by_set.values()) - outstanding
    if have:
        log.info("colabfold: %d alignment(s) already built, %d to go", have, outstanding)
    todo_dir = ensure_dir(input_dir / MSA_DIR / TODO_DIR)
    for name, records in todo.items():
        if not records:
            continue
        fasta = write_fasta(todo_dir / f"{name}.fasta", records)
        log.info("colabfold: building %d alignment(s) for %s", len(records), name)
        run_cmd(["colabfold_batch", "--msa-only", *msa_args(config),
                 str(fasta), str(ensure_dir(msa_root / name))], logger=log)
    still = records_missing_msa(msa_root, records_by_set)
    short = sum(len(records) for records in still.values())
    if short:
        raise PipelineError(
            f"the --msa-only pass finished but {short} record(s) still have no "
            f"alignment under {msa_root}; see the ColabFold output above")


def _msa_fold_jobs(input_dir: Path, out_dir: Path, workers: int,
                   gpus: List[int]) -> "tuple[List[tuple[Path, Path, Optional[int]]], int]":
    """Fold-from-alignment jobs for the records that are not finished yet."""
    done = finished_predictions(out_dir)
    records_by_set = {path.stem: list(read_fasta(path))
                      for path in sorted(input_dir.glob("*.fasta"))}
    done = _drop_stale(out_dir, done, records_by_set)
    total = sum(len(records) for records in records_by_set.values())
    remaining = {name: [r for r in records if r.id not in done]
                 for name, records in records_by_set.items()}
    skipped = total - sum(len(records) for records in remaining.values())
    write_msa_shard_plan(input_dir, remaining, workers)
    jobs = [(shard_dir, ensure_dir(out_dir / name / f"{index:02d}"),
             gpus[index % len(gpus)] if gpus else None)
            for shard_dir, name, index in link_msa_shards(input_dir)]
    return jobs, skipped


def _colabfold_runner(config, paths):
    def run_colabfold(input_dir: Path, out_dir: Path) -> None:
        require_tool("colabfold_batch", why="external.colabfold.mode is 'run'")
        extra = config.get("external.colabfold.args", []) or []
        workers = worker_count(config)
        gpus = [int(g) for g in (config.get("external.colabfold.gpus", None) or [])]

        if split_msa_enabled(config):
            _build_msas(input_dir, config)
            jobs, skipped = _msa_fold_jobs(input_dir, out_dir, workers, gpus)
            if skipped:
                log.info("colabfold: %d prediction(s) already finished, skipping", skipped)
            if not jobs:
                log.info("colabfold: every prediction is already finished")
                return
            log.info("colabfold: folding %d shard(s) over %d worker(s) from prebuilt MSAs",
                     len(jobs), workers)
            _run_colabfold_jobs(jobs, extra)
            return

        if workers > 1:
            jobs, skipped = _remaining_jobs(input_dir, out_dir, workers, gpus)
            if skipped:
                log.info("colabfold: %d prediction(s) already finished, skipping", skipped)
            if not jobs:
                log.info("colabfold: every prediction is already finished")
                return
            log.info("colabfold: %d shard(s) over %d worker(s)", len(jobs), workers)
            _run_colabfold_jobs(jobs, extra)
            return

        for fasta in sorted(input_dir.glob("*.fasta")):
            target = ensure_dir(out_dir / fasta.stem)
            run_cmd(["colabfold_batch", *[str(a) for a in extra],
                     str(fasta), str(target)], logger=log)
    return run_colabfold


def _setup_body(config) -> str:
    """The once-only phase: build every alignment, then lay out the shards."""
    if not split_msa_enabled(config):
        return ""
    flags = (" " + " ".join(shlex.quote(a) for a in msa_args(config))
             if msa_args(config) else "")
    return (
        f"colabfold_batch --msa-only{flags} "
        "{inputs}/" + OUT_COMPLEX + " {inputs}/" + MSA_DIR + "/complex\n"
        f"colabfold_batch --msa-only{flags} "
        "{inputs}/" + OUT_PALMCORE + " {inputs}/" + MSA_DIR + "/palmcore\n"
        "bash {inputs}/" + MSA_SHARD_SCRIPT + "\n")


def _remote_body(config) -> str:
    """The per-worker phase."""
    if split_msa_enabled(config):
        return (
            "colabfold_batch " + _cf_args(config)
            + "{inputs}/" + MSA_SHARD_DIR + "/complex.$n {results}/complex/$n\n"
            "colabfold_batch " + _cf_args(config)
            + "{inputs}/" + MSA_SHARD_DIR + "/palmcore.$n {results}/palmcore/$n\n")
    return (
        "colabfold_batch " + _cf_args(config)
        + "{inputs}/" + SHARD_DIR + "/complex.$n.fasta {results}/complex/$n\n"
        "colabfold_batch " + _cf_args(config)
        + "{inputs}/" + SHARD_DIR + "/palmcore.$n.fasta {results}/palmcore/$n\n")


def _job_script_body(config, out_dir: Path, step_dir: Path) -> str:
    """The single-machine script handed to whoever runs ColabFold elsewhere."""
    results = step_dir / RESULTS_DIRNAME
    if split_msa_enabled(config):
        # The setup phase has already built the alignments and the shard
        # directories; this folds them without touching the MSA server.
        return (f"for shard in {out_dir / MSA_SHARD_DIR}/complex.*; do\n"
                f'  colabfold_batch {_cf_args(config)}"$shard" '
                f'{results}/complex/"$(basename "$shard" | cut -d. -f2)"\n'
                f"done\n"
                f"for shard in {out_dir / MSA_SHARD_DIR}/palmcore.*; do\n"
                f'  colabfold_batch {_cf_args(config)}"$shard" '
                f'{results}/palmcore/"$(basename "$shard" | cut -d. -f2)"\n'
                f"done\n")
    return (f"colabfold_batch {out_dir / OUT_COMPLEX} {results}/complex\n"
            f"colabfold_batch {out_dir / OUT_PALMCORE} {results}/palmcore\n")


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
    records_by_set = {"complex": records, "palmcore": palmcore_records}
    shards = write_shards(out_dir, records_by_set, workers)
    if workers > 1:
        log.info("%d shard(s) for %d parallel worker(s), one GPU each",
                 len(shards), workers)
    if split_msa_enabled(config):
        # Written here, not in the runner, so that the machine that folds gets
        # the split and the script that rebuilds it along with the inputs.
        write_msa_shard_plan(out_dir, records_by_set, workers)
        write_msa_shard_script(out_dir)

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
        is_complete=covers(
            [r.id for r in records] + [r.id for r in palmcore_records],
            ("{id}.done.txt", "{id}_unrelaxed_rank_001*.pdb",
             "{id}_relaxed_rank_001*.pdb"),
            label="prediction"),
        local_runner=_colabfold_runner(config, paths),
        job_script_body=_job_script_body(config, out_dir, step_dir),
        remote_body=_remote_body(config),
        setup_body=_setup_body(config),
        instructions=[
            "Both FASTA files must be predicted: the complex models and the "
            "palmcore models. Step 010 intersects pockets found on both.",
            *(["The MSAs are built first, in one pass, then the workers fold "
               "from them: run the --msa-only commands (and make_msa_shards.sh) "
               "before the folding commands."]
              if split_msa_enabled(config) else []),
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
