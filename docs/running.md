# Running allopalm

## Usage

```bash
# a whole family, folding on another machine's GPUs over SSH
allopalm --family Flaviviridae --gpu-host my-gpu-box --gpus 2,3,4,5

# the same, folding on this machine's own GPUs
allopalm --family Flaviviridae --gpus 0,1

# fetch what is missing, then stop (--dry-run only lists it)
allopalm --config config/flaviviridae.yaml --prepare-only

# an existing config, fetching what it needs first
allopalm --config config/coronaviridae.yaml --prepare

# carry on from where a run stopped, reattaching to a GPU job still going
allopalm --config config/coronaviridae.yaml --resume

# a range of steps; what would run; rerun one step
allopalm --config config/coronaviridae.yaml --from 10 --to 13
allopalm --config config/coronaviridae.yaml --dry-run
allopalm --config config/coronaviridae.yaml --resume --force 11

# the step registry
allopalm --list-steps
```

| flag | what it does |
|---|---|
| `--family NAME` | write `config/<name>.yaml` if it is not there, prepare, then run |
| `--gpu-host HOST` | fold on that SSH host instead of stopping; the host needs only `colabfold_batch`, `ssh` and `rsync` |
| `--gpus 2,3,4,5` | the GPUs ColabFold may use — one worker on each, side by side |
| `--workers N` | fold on only `N` of those GPUs at a time |
| `--prepare` / `--prepare-only` | fetch missing data and tools (`--prepare-only` then stops) |
| `--email you@example.org` | contact address for NCBI; or set `NCBI_EMAIL`, or be asked in a terminal |
| `--resume` / `--force N` | skip finished steps / rerun step `N` anyway |
| `--dry-run` | print what would happen and touch nothing |

`python run_pipeline.py ...`, `python -m virus_allostery ...` and
`virus-allostery ...` all run the same command. The NCBI address is used for
that run only and is never written to a file.

Any step also runs on its own:

```bash
python -m virus_allostery.s010_consensus --config config/coronaviridae.yaml
```

### Exit codes

| code | meaning |
|---|---|
| 0 | every requested step completed |
| 1 | a step failed |
| 3 | stopped cleanly, waiting on work that happens elsewhere — re-run with `--resume` |

Exit 3 is not an error. It is what `submit` mode does when it has written the
inputs and a job script and the next move is yours.

## Resuming, and the manifest

Each step appends to `results/<run_name>/manifest.json`, recording its inputs
and their SHA-256 hashes, its outputs, its parameters, the versions of the
external tools it used, timestamps, and its status.

`--resume` skips a step when **all** of these hold:

- its last recorded status was `ok`
- its parameter hash is unchanged (so editing a threshold in the config reruns
  the steps that read it, and only those)
- its input hash is unchanged (so rerunning an upstream step invalidates the
  steps below it)
- every output it claims to have written still exists

`--dry-run` prints the reason a step is not considered fresh, so you can see
*why* something would rerun before it does.

## External tools that run elsewhere

ColabFold, fpocket and P2Rank each take a mode:

```yaml
external:
  colabfold:   {mode: remote, host: my-gpu-box, gpus: [2, 3]}
  fpocket:     {mode: run}
  p2rank:      {mode: run}
  frustraiseq: {mode: remote, host: my-gpu-box}
```

- **`run`** — invoke it locally; results land under the step directory.
- **`remote`** — run it on another machine over SSH (below). `--gpu-host` sets it.
- **`submit`** — write the inputs and a job script, print what to run and where
  to put the results, and stop cleanly with exit code 3. Nothing crashes.
- **`import`** — read results from `external.<tool>.results_dir`.

### Running ColabFold on a GPU host

Folding is the expensive step, and `remote` mode keeps it where the GPUs are.
It copies the inputs to the host, starts the job **detached** (`setsid nohup`),
polls it, and copies the models back. Closing the laptop or pressing Ctrl-C does
not kill it: `--resume` reattaches to the running job instead of starting a
second one, and `colabfold_batch` skips predictions it has already made, so a
crash on the far side resumes too.

```yaml
external:
  colabfold:
    mode: remote
    host: my-gpu-box                    # as in ~/.ssh/config; must not ask for a password
    gpus: [2, 3, 4, 5]                  # one worker per GPU, folding side by side
    workers: 4                          # optional: use only this many of them
    remote_dir: ~/virus_allostery/run1  # default: ~/virus_allostery/<run_name>
    setup: ["source ~/miniforge3/etc/profile.d/conda.sh", "conda activate colabfold"]
    poll_seconds: 60
    timeout_hours: 72
```

`--gpu-host`, `--gpus` and `--workers` set these from the command line.

**MSAs are built once, up front.** By default step 007 folds in two phases.
First one serial `colabfold_batch --msa-only` pass over the whole family writes
one `.a3m` per record into `colabfold_input/msas/complex/` and
`colabfold_input/msas/palmcore/`; then the fold pass reads those alignments
instead of searching again. Without this the same MSA search runs once per
shard, which on a GPU box is the bulk of the wall clock and is not what the
GPUs are there for. A rerun looks at which `.a3m` files are already on disk and
searches only the records that are missing, so an interrupted search resumes
where it stopped.

Put anything that changes how the alignment is built in
`external.colabfold.msa_args`, not in `args`: `--pair-mode` and
`--pair-strategy` apply while the MSA is searched and are ignored when
`colabfold_batch` reads a supplied `.a3m` back, so for a paired complex the
pairing is decided in phase one. Set `external.colabfold.split_msa: false` to
go back to the one-phase behaviour, where each worker searches and folds its
own FASTA shard.

**How the work is split.** The fold pass needs a directory of `.a3m` per
worker, so step 007 writes `colabfold_input/msa_shards/complex.00/` and so on,
each holding symlinks (copies, where symlinks are not available) to that
worker's alignments under the record's own id. `msa_shards.tsv` is the plan
those links are made from, and `make_msa_shards.sh` rebuilds them on the far
side from the same file, so the host does not need this pipeline to repair a
lost link. With `split_msa: false` the shards are FASTA instead, one per worker
in `colabfold_input/shards/`, named `complex.00.fasta`, `palmcore.00.fasta`.

Either way the split is balanced by predicted folding cost (length squared),
not record count, so one worker does not get every 2,200 aa complex while
another gets a pile of 380 aa palmcores; and the two model sets are balanced
separately, so each worker gets a fair share of both. The job script then runs
one worker per GPU, each pinned with `CUDA_VISIBLE_DEVICES`, all at once, and
fails if any worker fails.

With no `gpus` list the least-loaded GPUs are read from `nvidia-smi` at run
time. If fewer GPUs turn up than there are workers, the list is padded rather
than truncated: a missing GPU slows the job down, it never silently leaves part
of the family unfolded.

**On the host you need** `ssh`, `rsync` and `colabfold_batch` — not a copy of
this pipeline. Progress, state and per-worker logs stay in `remote_dir`
(`.colabfold.status`, `colabfold.log`, `logs/worker.NN.log`).

**Running on the GPU machine itself.** Install `allopalm` there and drop
`--gpu-host`, keeping `--gpus`: naming GPUs without a host means "fold here",
so the input is sharded the same way and one `colabfold_batch` runs per GPU in
parallel, with no copying at all.

```bash
allopalm --config config/orthomyxoviridae.yaml --gpus 2,3,4,5 --resume
```

ColabFold is usually installed in a conda environment of its own, which
`allopalm`'s environment cannot see. Point to it once and every later run finds
it, while `allopalm`'s own MMseqs2 and MAFFT still win:

```bash
conda activate allopalm
mkdir -p "$CONDA_PREFIX/etc/conda/activate.d"
echo 'export PATH="$PATH:$HOME/miniforge3/envs/colabfold/bin"' \
    > "$CONDA_PREFIX/etc/conda/activate.d/colabfold.sh"
```

FrustrAI-Seq (step 013) is the same story, and the same one line solves it.
Appending rather than prepending is what keeps these environments from
shadowing `allopalm`'s own tools; each console script carries its own
interpreter in its shebang, so it runs correctly from any PATH:

```bash
echo 'export PATH="$PATH:$HOME/miniforge3/envs/frustraiseq/bin"' \
    > "$CONDA_PREFIX/etc/conda/activate.d/frustraiseq.sh"
```

Step 013 skips itself when no frustration table exists and `frustraiseq` is not
on PATH, so a missing install costs you the frustration columns, never the run.
Name the accelerator in the config, because `mode: run` passes only what
`external.frustraiseq.args` holds and the tool otherwise chooses for itself:

```yaml
external:
  frustraiseq: {mode: run, args: ["--accelerator", "cuda"]}
```

### Manual cycle (`submit` mode)

```bash
virus-allostery --config config/coronaviridae.yaml
# ... stops at s007 with exit 3 and a job script
# run the job script where ColabFold is, put the results in colabfold_out/
virus-allostery --config config/coronaviridae.yaml --resume
```

---

[← back to the README](../README.md)
