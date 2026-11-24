# Virus-Allostery

Finds conserved, druggable, allosterically-coupled pockets on viral
RNA-dependent RNA polymerases, and annotates the final candidates with which of
their conserved residues are also energetically frustrated.

Everything family-specific lives in a YAML config, and for a viral family the
config writes itself. The only input is the family name:

```bash
git clone https://github.com/<you>/Virus-Allostery && cd Virus-Allostery
conda env create -f environment.yml && conda activate virus-allostery

virus-allostery --family Caliciviridae --gpu-host my-gpu-box
```

That one command

1. writes `config/caliciviridae.yaml` from the family presets;
2. fetches what the run needs, listing each item first with its size: the
   Serratus alignment, the PalmDB palmcores for the family, the NCBI polymerase
   set (sampled by genus when the family is large), the search database, and
   P2Rank;
3. picks the reference structure itself: the best-resolved PDB chain of the
   family that carries the catalytic motif once, with the numbering frame read
   from it;
4. runs the 13 steps, sending the ColabFold jobs to `my-gpu-box` over SSH and
   copying the results back, with no manual copy.

Every choice it makes is written to `results/<run>/`, and any of them can be
pinned in the config. Re-running does nothing that is already done.

What it cannot do for you: the **FrustraAI CSV** is produced outside this
pipeline, so step 13 is skipped (with a message) until you add it; and a family
with **no polymerase structure in the PDB** (*Astroviridae* today) stops with a
clear message, because there is no numbering frame to read.

Without `--gpu-host`, the run stops at step 7 with the ColabFold inputs and a
job script, and `--resume` continues once you have the results.

---

## Contents

- [Install](#install)
- [Usage](#usage)
- [The steps](#the-steps)
- [Resuming, and the manifest](#resuming-and-the-manifest)
- [External tools that run elsewhere](#external-tools-that-run-elsewhere)
- [Preparing inputs](#preparing-inputs)
- [Config reference](#config-reference)
- [Adding a new viral family](#adding-a-new-viral-family)
- [Tests](#tests)
- [What changed from the original twelve steps](#what-changed-from-the-original-twelve-steps)

---

## Install

```bash
conda env create -f environment.yml     # Python, MMseqs2, MAFFT, fpocket, Java 17
conda activate virus-allostery
```

or, if you already have the tools, `pip install -e .` (Python 3.10+; PyYAML,
numpy and Biopython). Install from a clone, not from PyPI: `--prepare` calls the
fetch scripts in `scripts/`. `openpyxl` is optional (`pip install -e '.[xlsx]'`)
and only adds a coloured mapping spreadsheet.

Needed by the steps that use them: **MMseqs2** (002, 004, 006), **MAFFT** (009),
**fpocket** and **P2Rank** (008; `--prepare` installs P2Rank into `./tools`),
and **ColabFold** (007), which normally lives on a GPU machine you reach over
SSH — see [External tools that run elsewhere](#external-tools-that-run-elsewhere).
For the GPU host, `ssh <host>` must work without a password, and `colabfold_batch`
must be on the PATH there (or give `external.colabfold.setup`).

`run_pipeline.py` also works from a plain checkout, without installing.

---

## Usage

```bash
# the whole thing, from a family name
virus-allostery --family Flaviviridae --gpu-host my-gpu-box --gpus 2,3

# fetch what is missing and stop (add --dry-run to only list it)
virus-allostery --config config/flaviviridae.yaml --prepare-only

# an existing config, fetching what it needs first
virus-allostery --config config/coronaviridae.yaml --prepare

# pick up where a previous run stopped
virus-allostery --config config/coronaviridae.yaml --resume

# a range of steps; what would run; rerun one step
virus-allostery --config config/coronaviridae.yaml --from 10 --to 13
virus-allostery --config config/coronaviridae.yaml --dry-run
virus-allostery --config config/coronaviridae.yaml --resume --force 11

# the step registry
virus-allostery --list-steps
```

`python run_pipeline.py ...` and `python -m virus_allostery ...` are the same
command. NCBI asks automated clients to identify themselves: pass `--email` or
set `NCBI_EMAIL`, or be asked in a terminal; the address is used for that run
only and is never written to a file.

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

---

## The steps

Results go to `results/<run_name>/sNNN_<name>/`.

| step | module | what it does |
|---|---|---|
| 001 | `s001_palmcore` | Palmcore sequences from PalmDB, filtered to the target taxon |
| 002 | `s002_rdrp` | Full-length polymerases matched to each palmcore (MMseqs2) |
| 003 | `s003_query_fasta` | One query FASTA per distinct polymerase accession |
| 004 | `s004_search` | Homology search against the pinned local database |
| 005 | `s005_select_hits` | Deterministic hit selection with a rejection log |
| 006 | `s006_partners` | Partner subunit retrieval, one search per configured partner |
| 007 | `s007_complex_fasta` | ColabFold input FASTA, and the ColabFold boundary |
| 008 | `s008_parse_pockets` | fpocket and P2Rank pockets parsed to CSV |
| 009 | `s009_align` | Palmcore↔polymerase alignment, residue mapping, and the two MSAs |
| 010 | `s010_consensus` | Consensus pockets (fpocket ∩ P2Rank) |
| 011 | `s011_conserved` | Conserved pocket residues |
| 012 | `s012_rank_pockets` | Filtering, clustering and ranking of pocket regions |
| 013 | `s013_frustration` | Frustration × conservation, merged into the ranked pockets |

Step 006 is skipped automatically when `complex.partners` is empty.

Every module exposes the same pair of functions:

```python
plan(config, paths) -> StepPlan     # declared inputs/outputs/parameters, cheap
run(config, paths)  -> StepResult   # the work, returning a manifest fragment
```

`plan` is what lets `--resume` and `--dry-run` decide whether a step needs to
run without running it.

---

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

---

## External tools that run elsewhere

ColabFold, fpocket and P2Rank each take a mode:

```yaml
external:
  colabfold: {mode: remote, host: my-gpu-box, gpus: [2, 3]}
  fpocket:   {mode: run}
  p2rank:    {mode: run}
```

- **`run`** — invoke it locally; results land under the step directory.
- **`remote`** — run it on another machine over SSH (below). `--gpu-host` sets it.
- **`submit`** — write the inputs and a job script, print what to run and where
  to put the results, and stop cleanly with exit code 3. Nothing crashes.
- **`import`** — read results from `external.<tool>.results_dir`.

### Running ColabFold on a GPU host

`remote` copies the inputs to the host, starts `colabfold_batch` there detached
(`setsid nohup`), polls it, and copies the results back. Closing the laptop or
pressing Ctrl-C does not stop the job; `--resume` finds it and carries on instead
of starting a second one, and `colabfold_batch` itself skips predictions already
done, so a crash on the far side also resumes.

```yaml
external:
  colabfold:
    mode: remote
    host: my-gpu-box                    # as in ~/.ssh/config; must not ask for a password
    remote_dir: ~/virus_allostery/run1  # default: ~/virus_allostery/<run_name>
    gpus: [2, 3, 4, 5]                  # the least-loaded of these is used; default: any
    setup: ["source ~/miniforge3/etc/profile.d/conda.sh", "conda activate colabfold"]
    poll_seconds: 60
    timeout_hours: 72
```

Only `ssh`, `rsync` and `colabfold_batch` are needed; the host does not need a copy
of this pipeline. Status and the log are kept in `remote_dir` (`.colabfold.status`,
`colabfold.log`).

### Manual cycle (`submit` mode)

```bash
virus-allostery --config config/coronaviridae.yaml
# ... stops at s007 with exit 3 and a job script
# run the job script where ColabFold is, put the results in colabfold_out/
virus-allostery --config config/coronaviridae.yaml --resume
```

---

## Preparing inputs

**PalmDB** (steps 001):

```bash
mkdir -p data/palmdb && cd data/palmdb
wget https://s3.amazonaws.com/palm.db/palmdb.current.tar.gz
tar -xzf palmdb.current.tar.gz
cat palmcore/*.palmcore.faa > all_palmcore.faa
```

You also need `label_sotu.tsv` from the same release and a one-per-line list of
the sOTU ids for your family (`taxon.palmdb_filter.sotu_ids_file`). The
coronavirus list is every sequence in the Serratus Coronaviridae tree at
<https://serratus.io/trees>, downloaded as an MSA: 81 records, and the ids and
the sequences match the list and `sotus.palmprint.faa` exactly. Getting that
file is still a manual step.

**Checking the list.** PalmDB's `u_tax.tsv` labels each unique palmprint with
its phylum through species. It is useful as a *check* on your list and not as a
way to build one, for two reasons seen on the coronavirus data. The labels are
partial: for Serratus-derived palmprints they are predicted from a
40%-identity consensus rather than taken from NCBI, and 11 of the 81
tree-selected sOTUs have no family label at all. And the coverage is partial:
only 148,008 of the 513,176 sOTU representatives (29%) appear in the 2021
file, so a family filter cannot see sOTUs added since. Among the ones it can
see, the Coronaviridae-labelled sOTUs are exactly the 70 inside the 81.

Mind the units: `u_tax.tsv` labels *unique palmprints* (1,021 are labelled
Coronaviridae), while the id list holds *sOTU representatives*. Only 70 of
those 1,021 are sOTU representatives, and they are the same 70. Comparing 1,021
with 81 compares different things.

```bash
python scripts/check_sotus.py --ids serratus_81_summary_1.csv \
    --column palmdb_sotu_id --taxonomy u_tax.tsv --expected Coronaviridae
```

Each id lands in one of four buckets: `agree`, `conflict` (PalmDB labels it as
a different taxon — a mistyped id or a list built for the wrong family),
`unlabelled` (PalmDB knows it but has no label at that rank) or `not_found`
(not in this taxonomy file, usually a release mismatch). Only `conflict` is a
finding, and the script exits 1 when there is one. On the real coronavirus
list: 70 agree, 11 unlabelled, 0 conflict.

Set `taxon.palmdb_filter.taxonomy_tsv` and the same check runs inside step 001,
writing `sotu_taxonomy_check.tsv`; `taxonomy_check: error` makes a conflict
abort the run instead of warning. `u_tax.tsv` is published in the
[PalmDB repository](https://github.com/rcedgar/palmdb) for the 2021-03-14
release. I have not confirmed that the current S3 tarball ships it, and the
check matches by id, so a file from a different release than your ids will
report most of them as `not_found`.

**The search database** (steps 002, 004, 006) — built once per family:

```bash
python scripts/build_database.py --config config/coronaviridae.yaml \
    --email you@example.org
```

This fetches the taxon's proteins from NCBI, builds the MMseqs2 index, and
writes `<database>.provenance.json` with the build date, the Entrez query and
the source accession count. Step 004 copies that into the manifest: a search is
only reproducible if the thing being searched is pinned.

NCBI asks automated clients to identify themselves. Pass `--email`, set
`NCBI_EMAIL`, or run in a terminal and you will be asked. The answer is used for
that run only and is never written to the config, the manifest or any file. With
no terminal (cron, CI) and no address, the script stops rather than guessing.

**Partner queries** (step 006) — a FASTA of known sequences for each partner,
one file per `complex.partners[].query_fasta`.

**Frustration** (step 013) — a FrustraAI per-residue CSV with columns
`id,residue,frustration_index,frustration_class,surprisal`, where the ids match
the palmcore sequence ids.

---

## Config reference

`config/_template.yaml` documents every field. The short version:

| section | what it controls | family-specific? |
|---|---|---|
| `run_name` | results directory name | yes |
| `taxon` | PalmDB filter, NCBI query, length window, genus labels | **yes** |
| `reference` | reference structure, species string, numbering frame | **yes** |
| `complex` | layout, partners, chain order | **yes** |
| `search` | engine, database, sensitivity, e-value | database yes, rest usually no |
| `hit_selection` | every criterion that used to be a judgement call | keywords yes, thresholds usually no |
| `pockets` | detectors, consensus overlap, probability floor | usually no |
| `conservation` | aligners, gap penalties, coverage denominator | usually no |
| `ranking` | thresholds, clustering gap, scoring weights | tuned per family |
| `frustration` | input CSV and the three thresholds | thresholds usually no |
| `external` | run / submit / import per tool | your machines, not the family |

Three fields deserve particular care.

**The reference polymerase and palmcore are derived by default.**
`reference.species_string: auto` and `reference.palmcore_id: auto` (or leaving
them out) make step 002 choose them:

- *Polymerase:* the sequence most similar to `reference.structure`'s own
  sequence (local alignment, identity over the shorter sequence, 5-mer
  shortlist for large pools). No organism name has to match NCBI's wording. A
  best match below `reference.min_structure_identity` (default 0.90) is an
  error that lists the closest candidates, because the numbering frame is read
  off this sequence.
- *Palmcore:* the sOTU whose palmcore matched that polymerase in step 002
  (highest identity, then bitscore, then lowest id). If none did, the palmcore
  most similar to the reference sequence, and the log says so.

What was chosen, how, and the identities go to
`results/<run>/s002_rdrp/reference_resolved.json`; nothing is written back to
the config, and a resume does not need the network. **A value pinned in the
config always wins**: `rdrp_accession` > `species_string` > the structure for
the polymerase, a literal `palmcore_id` for the palmcore. The coronavirus config
pins all three. Run unpinned from `6m71`, the same rules pick
`YP_009725307.1` (100.0% identical) and `u944`, the values that were typed by
hand.

`species_string`, when you do pin it, **is matched in full** against the
organism in the FASTA header, the bracketed name at the end of an NCBI defline.
A substring would do the wrong thing: `"coronavirus 2"` is also a substring of
`"Human coronavirus 229E"`, and a wrong reference shifts every residue number
without any symptom. Zero and ambiguous matches both abort; RefSeq wins a tie.

**The anchor motif generalises, the number does not.** The numbering frame is
derived, not assumed:

```
offset = anchor_resnum − index_of_anchor_motif
```

Most viral RdRps carry GDD; coronaviruses carry SDD. If the motif occurs more
than once the run aborts rather than guessing — set `reference.anchor_occurrence`
to say which one is catalytic. The derived frame is then checked against
`reference.sanity_check`, an independent residue, and aborts if it disagrees.
Do not omit the sanity check: without it a wrong frame is completely silent.

**`conservation.coverage_denominator` is a real choice, not a detail.**
`fixed` (the default, and the original behaviour) divides the pocket
frequencies by every structure of that set, so a structure that produced no
consensus pocket counts as a structure where the residue is not pocket-lining.
`covering` divides by the structures that produced at least one. Use `covering`
if the structures without pockets are *missing data* — a failed prediction —
rather than genuine negatives. In the coronavirus run, 40 of 72 palmcore
structures yielded consensus pockets, so the two settings differ by a factor of
nearly two in `palmcore_pocket_pct`, and `ranking.min_palm_pct` was tuned
against `fixed`.

---

## Adding a new viral family

### The short path

```bash
virus-allostery --family Flaviviridae --dry-run     # writes the config, lists what it would fetch
virus-allostery --family Flaviviridae --gpu-host my-gpu-box
```

`virus-allostery --family X` scaffolds a config from
`src/virus_allostery/data/families.yaml`, which carries the known architecture
for 23 families: catalytic motif, partner layout, annotation keywords, and
which Serratus alignment supplies the sOTU ids. `python scripts/new_family.py
--list` shows what the table knows. **Nothing in `src/` branches on a family
name** — the presets only pre-fill a config, so an unlisted family is still just
a config you write by hand.

Two things about that table are worth knowing before trusting it:

**What was measured, and what wasn't.** `anchor_motif`, `serratus_clade` and
`n_sotus` were measured from each family's own palmprints and carry a
`provenance` line (Coronaviridae: *SDD in 95% of 81 palmprints*). Everything
else — length ranges, partner copy numbers, annotation keywords — comes from
the literature and is marked `UNVERIFIED` in the generated config. Those are
exactly the fields that silently reject every hit when wrong: for influenza,
every one of the PB1, PA and PB2 ranges in the literature turned out too narrow
and would have dropped whole genera. Count at NCBI per range before a long run.

**The structure and numbering frame are derived, not supplied.**
`reference.structure`, `anchor_resnum` and `sanity_check` are all `auto`. The
structure is the best-resolved PDB chain of the family (RCSB, by taxonomy
lineage) that carries `anchor_motif` exactly once, inside the modelled part of
the chain; the anchor is that motif's own author residue number; and the sanity
residue is a second residue, far from the motif, that the reference polymerase
also has where the numbering predicts. If none agrees the run stops. The choice
and the structures passed over are in `results/<run>/reference_structure.json`
and `s002_rdrp/reference_resolved.json`. Pin any of the three to override it.

### Where the sOTU ids come from

Set `taxon.palmdb_filter.serratus_msa` and step 001 reads the ids from the
Serratus alignment's headers — no hand-made id list. The alignment holds
palmprints (~150 aa); the palmcore sequences still come from PalmDB.

The Serratus release is dated **2021-07-01** and uses the ICTV names of that
time, so three modern names map onto older clades, and two families have no
alignment at all:

| modern name | 2021 clade | note |
|---|---|---|
| `Fiersviridae` | `Leviviridae` | 29,108 sOTUs — subsample before running |
| `Sedoreoviridae` | `Reoviridae` | the tarball predates the Reoviridae split |
| `Spinareoviridae` | `Reoviridae` | shares that one alignment |
| `Pneumoviridae` | — | only 9 palmprints; below the tree threshold |
| `Birnaviridae` | — | **not runnable**, see below |

### Four things that will bite

- **Scale.** The coronavirus run was 81 sOTUs. Rhabdoviridae is 976,
  Picornaviridae 631, Fiersviridae 29,108. Nothing subsamples for you;
  `new_family.py` warns and you decide.
- **Polyproteins.** Two different things, and they were once confused.
  *Monomeric* families whose polymerase is cleaved from a polyprotein
  (Picornaviridae, Flaviviridae, Hepeviridae, Astroviridae, Caliciviridae) are
  not blocked by it: steps 003-005, which only feed partner retrieval, are
  skipped, and step 002 matches palmcores to a reference set that can be
  enlarged by cutting the polymerase out of annotated polyproteins (see
  "Cutting the polymerase out of polyproteins" below). *Families with partners
  cleaved from the same polyprotein* (Coronaviridae) genuinely need the
  polyprotein, because step 006 looks for nsp7 and nsp8 inside it. See
  "Polyprotein sources".
- **Intra-family splits.** Orthoflavivirus `NS5` is ~900 aa; Hepacivirus
  `NS5B` is ~590 aa. One alignment over both is mostly gaps. Filter to a genus.
- **Permuted palms.** Birnaviridae's palm runs C-A-B, which is how PalmDB
  *detects* palmprints — so PalmDB holds just 4 Birnaviridae sOTUs and Serratus
  built no tree. This is an upstream data limit, not a config problem, and the
  preset is marked unsupported.

### The numbering frame, derived from the structure

`reference.anchor_resnum` and `reference.sanity_check` are the guard against
being handed the wrong sequence, and they only work when the number comes from
somewhere *other* than the sequence being numbered. Read off the sequence
itself, the offset is `+1` by construction and the check verifies nothing.

PDB author residue numbering is that independent source, and with
`anchor_resnum: auto` and `sanity_check: auto` (what the scaffold writes) step
002 reads it for you: the anchor from the structure, the sanity residue from
whichever far-away residue the reference polymerase also has at the predicted
position. Any constant offset between the two numberings is fine; what stops the
run is an insertion or deletion that makes none of the candidates agree. To look
at or pin the values by hand, `derive_frame.py` does the same thing on its own:

```bash
python scripts/derive_frame.py --config config/coronaviridae.yaml
python scripts/derive_frame.py --config config/flaviviridae.yaml --write
```

It locates the catalytic motif in the structure, reads its author residue
number, proposes a second residue at least 100 positions away (rarer amino
acids first, so a shift cannot land on another one by luck), and — when
`taxon.reference_fasta` is present — checks the sequence against the structure
before writing anything. `--write` refuses while that check fails.

On the coronavirus config it recovers `anchor_resnum: 759` from 6M71 chain A
and confirms the reference sequence agrees. Fed an ORF1ab polyprotein instead
of nsp12, it fails with the offset named:

```
CROSS-CHECK FAILED against reference.rdrp_accession YP_009725307.1:
  - the structure puts SDD at residue 759, but in the reference sequence it is
    at position 4852 -- an offset of -4092 rather than +1. The sequence is
    probably a polyprotein where the mature protein was expected.
```

What it cannot catch is a structure and a sequence that share the *same* wrong
convention, which is why the proposal is printed for a human rather than
applied silently.

### Polyprotein sources (same_polyprotein with partners)

For Coronaviridae the partners nsp7 and nsp8 are cleaved from the same ORF1ab
polyprotein as nsp12, so step 006 has to search *inside the polyprotein*. That
needs a different set of records from the one step 002 uses:

| set | holds | used by | built from |
|---|---|---|---|
| reference | the polymerase as a mature protein | step 002 | `taxon.ncbi_query` |
| source | the polyprotein containing it | steps 004-006 | `search.ncbi_query` |

`build_database.py` builds both (`--dry-run` shows the plan). The source query
**must be restricted**: `"ORF1ab polyprotein"` within Coronaviridae matches over
four million records, nearly all SARS-CoV-2 genomes. With `srcdb_refseq[Properties]`
it is 59, which is what the original BLAST search used (`refseq_protein`), and
the build refuses anything over `--max-records` (default 5000) rather than
quietly truncating.

Because the hits are polyproteins, set `hit_selection.extract_aligned_region:
true`. `length_range` is then measured on the aligned region instead of the
record: a 932-aa polymerase inside a 7096-aa record fails `[800, 1100]` on the
record and passes it on the region. Step 005 writes the cut-out regions to
`selected_regions.faa` and keeps the whole records in `selected_sources.faa`,
which step 006 needs.

Verified on the real SARS-CoV-2 RefSeq polyprotein (YP_009724389.1): steps
004-006 recover nsp12 at 4393-5324, nsp7 at 3860-3942 and nsp8 at 3943-4140,
each byte-identical to the mature protein. Without the option, the same hit is
rejected as too long and step 005 aborts, which is the failure this fixes.

### Cutting the polymerase out of polyproteins

For a monomeric family whose polymerase is deposited mostly inside an uncleaved
polyprotein, few records hold it as a mature protein: Picornaviridae 760,
Flaviviridae 94, **Hepeviridae 4** (counted 2026-11-23). The polyproteins already
say where the polymerase is, so `build_database.py` can cut it out and add it to
the reference set:

```bash
python scripts/build_database.py --config config/hepeviridae.yaml --dry-run
python scripts/survey_polyproteins.py --config config/hepeviridae.yaml \
    --full-length-aa 1500 --email you@example.org
```

Set `taxon.polyprotein_extraction` (the scaffolder fills it in for the five
families above). The polyproteins are fetched as GenPept, the polymerase is
located from their annotation, and the result is merged with the records
deposited as the mature protein. Every record's fate is written to
`<reference_fasta>.extraction.tsv`.

**What is cut is not always the mature chain.** NCBI's annotation offers two
different things:

| `prefer` | source | for example |
|---|---|---|
| `core` (default) | the CDD *catalytic core domain* of the RdRp | 274 aa in Hepeviridae, 239 in Astroviridae, 566 in Flavivirus NS5 |
| `mature` | a `mat_peptide` you name in `mature_names` | `3D`, 459 aa in rabovirus A1 |
| `mature_then_core` | the mature chain where annotated, else the domain | mixes the two, and says so |

`core` is the default because it is present across all five families, whereas
`mat_peptide` appears only on some records (none of the Hepeviridae,
Astroviridae, Flaviviridae or Caliciviridae records inspected had one). The
cost is that the "full-length polymerase" for these families is the catalytic
domain. For Flaviviridae that is also the point: the whole-NS5 records include
the methyltransferase and the extracted domain does not, so the preset sets
`combine: only` and the incompatible records are not mixed in.

**The motif sites are the completeness test.** The same records annotate
"conserved polymerase motif A/B/C" as `Site` features, and they must fall inside
the extracted region. `min_motifs: 3` keeps only regions containing them. This
matters more than a length bound: some complete cores are simply *defined*
shorter by a different CDD model (316-356 aa against 459 in Picornaviridae, all
with every motif inside), so a tight length range threw away 17% of valid
polymerases, while a truncated domain from a partial record loses its motifs.
`length_range` is kept as a loose sanity bound.

**A domain can be shorter than the palmcore, so the cut can be widened.** The
CDD domain is the catalytic core; the palmcore (median 378 aa in Caliciviridae)
reaches past it. On the first real Caliciviridae run, 122 of 198 palmcores
matched a domain cut (298-316 aa), and the alignment covered a median of only
81% of the palmcore (minimum 68%). The overhang was almost all N-terminal
(median 70 aa; C-terminal 4 aa, p90 16), so a symmetric margin would have been
wrong. `margin: [N, C]` adds residues around a *domain* cut, clamped at the
polyprotein ends (a clamp is reported in the audit). A mature chain is already
the whole protein and is never widened. The audit keeps `domain_start` and
`domain_end`. With `margin: [80, 20]`, 136 of 199 palmcores matched a cut, the
overhang fell to a median of 0 aa, coverage rose to a median of 99% (minimum
82%, none below 80%), and the one palmcore that had no hit now has one. Measure
the overhang for a new family before choosing the numbers; `length_range` must
be raised to the widened size.

How well it works, measured 2026-11-23:

| family | RefSeq polyproteins | polymerases kept | GenBank near-full-length with the annotation |
|---|---|---|---|
| Picornaviridae | 197 | 194 | 91% (118 of 130) |
| Flaviviridae | 88 | 86 | 77% (128 of 167) |
| Hepeviridae | 7 | 6 | 96% (87 of 91) |
| Astroviridae | 19 | 19 | 98% (128 of 130) |
| Caliciviridae | 25 | 25 | **37% (28 of 75)** |

Read those with three caveats. *Annotated records are not a random sample*:
Caliciviridae is the clear case, where many full-length records (rabbit
haemorrhagic disease virus among them) carry no domain annotation at all. *The
RefSeq default is thin for some families* -- 6 distinct Hepeviridae polymerases
against 153 sOTUs -- which is why Hepeviridae and Astroviridae drop the RefSeq
restriction (4,276 and 1,162 records fit the 5,000-record budget), while
Picornaviridae, Flaviviridae and Caliciviridae keep it, being far too large. And
*an extracted region's numbering is not the structure's*: `derive_frame.py` says
so and skips the +1 offset test for a reference cut out of a polyprotein, and
the `sanity_check` residue has to fall inside the region.

### Large families: the NCBI query is sampled by genus

`build_database.py` matches each polymerase name in the protein-name field **or**
the record title: `[Protein Name]` is an exact phrase, so `PB1` found 332 of about
204,000 influenza PB1 records (nearly all are named "polymerase PB1"). A query that
matches more than `--max-records` (default 5000) is not truncated. NCBI lists newest
first, so "the first 5000" would be one outbreak, and influenza A alone is 88% of the
family. Instead the genera under `taxon.name` are read from NCBI Taxonomy, each gets
the same quota (300, or `max_records / genera` if that is smaller), a small genus is
taken whole, and records in no listed genus form a stratum of their own. The quota is
drawn from evenly spaced blocks of the result list. Per-genus counts are written to
the provenance file. Set `taxon.ncbi_query: auto` to rebuild the query from
`hit_selection.require_annotation_any` and the length range.

### Partner query FASTAs

Step 006 searches each partner subunit with its own query sequence, so every
entry in `complex.partners` needs one of two things:

- `query_chain: C` -- read the sequence of that chain from `reference.structure`.
  When a holoenzyme entry exists this needs no file at all (influenza: 7QTL has
  PA as chain A, PB1 as B and PB2 as C). It is a single sequence, enough for a
  homology search; the chain id is the author chain id, as in `reference.chain`.
- `query_fasta: path` -- a FASTA you maintain, for several query sequences or a
  family with no complex in PDB. Build one from NCBI:

```bash
python scripts/fetch_partner_queries.py --config config/coronaviridae.yaml --dry-run
python scripts/fetch_partner_queries.py --config config/coronaviridae.yaml \
    --email you@example.org
```

The protein names come from each partner's `require_annotation_any` and are
OR-ed, because the same subunit is spelled differently by different submitters
(influenza `PA` is `P3` in types C and D). A `.provenance.json` is written
beside each FASTA with the exact Entrez query. A config with `partners: []`
has nothing to do and the script says so.

Step 006 also writes `s006_partner_log.tsv`: every pairing problem and every
polymerase left out of step 007 for lack of a partner, so none drops out
silently. Step 007 warns when a complex exceeds `complex.max_complex_length`
(default 3000 aa; 0 turns it off). It is a warning, not a limit.

Those keywords and length ranges are preset values and are **not verified**.
If a length range matches nothing, the script aborts rather than leaving an
empty query set for step 006 to search with.

### Which fields change, by hand


RdRp architecture varies by family. Do not carry the coronavirus layout across:

| family | catalytic core | obligate partners | genomic layout |
|---|---|---|---|
| *Coronaviridae* | nsp12 | nsp7 ×1, nsp8 ×2 | single polyprotein (ORF1ab) |
| *Orthomyxoviridae* | PB1 | PA ×1, PB2 ×1 | **segmented** — one RNA per subunit |
| *Flaviviridae* | NS5 | none (RdRp + MTase in one chain) | single polyprotein |
| *Picornaviridae* | 3D<sup>pol</sup> | none | single polyprotein |

Start from the template:

```bash
cp config/_template.yaml config/flaviviridae.yaml
```

### What you must change

1. **`run_name`**, and the PalmDB sOTU id list for the family.
2. **`taxon.ncbi_query`** — the protein name differs: `nsp12`, `NS5`,
   `3D polymerase`, `PB1`.
3. **`taxon.length_range`** — ~460 aa for 3D<sup>pol</sup>, ~760 for PB1, ~900
   for NS5, ~930 for nsp12.
4. **`reference`** — nothing, normally: `structure`, `anchor_resnum`,
   `sanity_check`, `species_string` and `palmcore_id` are all `auto`. Pin a
   `structure` and `chain` to choose the structure yourself, or give the numbers
   (`scripts/derive_frame.py` prints them). If the frame and the reference
   sequence disagree the run aborts, which is the point of having both.
5. **`complex`** — see below.
6. **`hit_selection.require_annotation_any`** — the family's own vocabulary. If
   its annotations are too inconsistent for keywords, leave
   `annotation_fallback: true`: selection falls back to the search statistics
   and says so in the log and the manifest.
7. **`search.database`**, then build it once.

### Monomeric families — *Flaviviridae*, *Picornaviridae*

```yaml
complex:
  partners: []
```

That is the whole change. Step 006 is skipped, step 007 writes single-chain
ColabFold inputs, and the polymerase becomes chain A — which step 010 picks up
from `chain_map.tsv` rather than from a hardcoded chain letter.

### Segmented families — *Orthomyxoviridae*

PA and PB2 sit on different accessions from PB1, so they cannot be found by
searching the record PB1 came from:

```yaml
complex:
  layout: segmented
  partners:
    - name: PA
      copies: 1
      retrieval: mmseqs2
      query_fasta: data/queries/orthomyxoviridae_pa.faa
      length_range: [690, 740]
      require_annotation_any: ["polymerase acidic", "PA"]
      pair_by: [organism, strain, taxid]
    - name: PB2
      copies: 1
      retrieval: mmseqs2
      query_fasta: data/queries/orthomyxoviridae_pb2.faa
      length_range: [740, 780]
      require_annotation_any: ["polymerase basic 2", "PB2"]
      pair_by: [organism, strain, taxid]
```

Each partner is searched against the same database as the core and paired back
by organism, strain and taxid. With `layout: same_polyprotein` the partners are
instead located *within* the selected source record and paired by accession.

### What you can usually leave alone

`pockets.*`, `conservation.*` (apart from the denominator question), and the
whole of `external.*`, which describes your machines rather than the family.
`ranking.*` will need re-tuning: those thresholds were fitted to the
coronavirus run.

### Check before you commit to a long run

```bash
python run_pipeline.py --config config/flaviviridae.yaml --dry-run
python run_pipeline.py --config config/flaviviridae.yaml --from 1 --to 5
python scripts/review_selection.py results/<run_name>/s005_select_hits/
```

Step 005 prints hits in, hits out and a count per rejection reason, and warns
when a single criterion rejects more than `warn_rejection_fraction` of all hits
— usually a sign that a threshold is wrong for the family rather than that the
data is bad. An empty or implausibly large selection aborts there rather than
flowing downstream into an alignment of nothing.

---

## Tests

```bash
python -m unittest discover -s tests -t .
```

Stdlib `unittest`, no extra dependency; pytest collects them too. The whole
suite runs in well under a second on a ten-sequence fixture set.

| file | covers |
|---|---|
| `test_reference.py` | offset derivation, repeated motifs, the `"coronavirus 2"` / 229E trap |
| `test_selection.py` | a fixed hit table in, the selected set *and* the rejection reasons out |
| `test_msa_gaps.py` | gaps as missing data, coverage denominators, no pseudocount |
| `test_frustration.py` | class-mapping verification, sequence validation, the identity split |
| `test_config.py` | defaults, validation, step skipping |
| `test_pdb_frame.py` | frame derivation from a structure, the cross-check, percentile thresholds |
| `test_genpept.py` | extraction from real GenPept records, `min_motifs`, the merge, the build plan, the survey, the frame guard |
| `test_polyprotein_extraction.py` | aligned-region selection, the real SARS-CoV-2 polyprotein through steps 004-006, the database plan |
| `test_ncbi_queries.py` | Entrez query building, length filtering, the partner fetcher |
| `test_family_presets.py` | the preset table, Serratus reader, layout vocabulary, scaffolder |
| `test_palmdb_taxonomy.py` | the PalmDB cross-check: four buckets, step 001 integration, the script |
| `test_driver_resume.py` | `--resume`, `--force`, cache invalidation and its cascade |
| `test_regression_mini.py` | steps 010→013 end to end on the fixtures |
| `test_regression_coronavirus.py` | the real run — **tiered**, see below |

### The coronavirus regression test

This is the test that answers "did the refactor change a result?". Not all of
the original run's intermediates are still on disk, so it runs in tiers and
each one activates as soon as its inputs exist.

| tier | checks | needs |
|---|---|---|
| 1 | step 012 reproduces the seven ranked regions | `consensus_pocket_residues.csv`, `expected_regions.csv` |
| 1b | the numbering frame on the real reference sequence | the step 002 mapping table |
| 2 | steps 010→012 end to end | the pocket CSVs, residue mapping, both MSAs |
| 3 | step 013 and the universal columns | the FrustraAI CSV |

Tiers 1 and 1b are active. Build the fixture with:

```bash
python scripts/make_regression_fixture.py --config config/coronaviridae.yaml \
    --conserved consensus_pocket_residues.csv \
    --expected  pocket_region_ranking_filtered.csv \
    --mapping   corona_core_72_final.csv
```

`--help` lists what each further tier needs. The script accepts several column
spellings for the mapping table (`palmdb_sotu_id` or `sotu_id`,
`matched_description` or `annotation`) and says which it renamed.

**The fixture directory is gitignored.** `tests/data/coronavirus/` holds
unpublished research results and this repository is public, so nothing in it is
committed. Rebuild it locally from the command above.

Tier 2 needs files that do not currently exist anywhere on disk: the per-model
fpocket and P2Rank residue CSVs, `residue_mapping.csv`, and the 72-sequence
palmcore and 39-sequence polymerase MSAs. The MSAs that are around
(`corona_palmprints.msa`, `unique_full_rdrp.msa`) hold 88 and 35 sequences, so
they are from earlier iterations and would not reproduce the published
percentages.

---

## What changed from the original twelve steps

The original folders are still in the repository, unmodified, so the two can be
compared. Behaviour was preserved except where noted here.

### Preserved exactly

The selection rules, thresholds and arithmetic of steps 001, 002, 003, 008,
010, 011 and 012 are unchanged — they now read their values from the config
instead of from literals. `config/coronaviridae.yaml` carries the values that
were in the code, so the coronavirus run is the same run.

Verified, not assumed: fed the original `consensus_pocket_residues.csv` (308
residues), step 012 reproduces all seven ranked regions **cell for cell** —
every column of every row, not just the ones singled out in the tests. See tier
1 of the regression test.

Two things that fell out of doing that:

**`np.mean` is load-bearing and must stay.** `round()` disagrees between a
numpy float64 and a plain Python float on exact `.X5` boundaries: both hold the
same bits, but Python rounds the true decimal value (`94.5499999…` → 94.5)
while numpy multiplies by ten, rounds half-to-even and divides (→ 94.6). One
cell of the published result sits on such a boundary — `avg_cons` for
`D_574-D_588`. The original used `np.mean`, so step 012 still does, and a test
pins the value. Python's answer is arguably the more correct one; changing it
is a decision about the data rather than a refactor, so it has not been made.

**`amino_acids` is space-separated, which the committed step 012 was not.** The
committed script used `"".join(...)` → `KPGGSGDATTANSI`, but the published
`pocket_region_ranking_filtered.csv` holds `K P G G S G D A T T A N S I`, so
the committed script cannot have produced it. The published form is the one
being matched, because it lines each letter up with its residue in the
`residues` column above. A test asserts the two columns always have the same
number of entries.

One exception worth knowing: the Entrez query in `002. RdRp` used
`800:1100[Sequence Length]`, while the brief's example config said
`[800, 1000]`. The config keeps **1100**, matching what was actually run.

### Changed deliberately

- **Steps 004 and 005 are gone**, replaced by a local MMseqs2 search and a pure
  selection function. There is no interactive path and no flag to bring one
  back. They were not ported verbatim first, because nothing downstream of them
  could be reproduced from an interactive step anyway; the originals remain in
  the repository for comparison.
- **Step 006 is partner-driven.** It no longer knows the names nsp7 and nsp8,
  no longer assumes two cofactors, and handles segmented genomes.
- **Step 009 uses Biopython rather than EMBOSS `water`** by default, with the
  same algorithm and penalties (Smith-Waterman, BLOSUM62, gap open 10, extend
  0.5). Set `conservation.pairwise_aligner: water` to go back. It also builds
  the two MSAs, which used to be two `mafft` commands written in a comment.
- **The mapping between steps is CSV**, not a spreadsheet. The coloured XLSX is
  still written when `openpyxl` is installed; nothing reads it.
- **Chain letters come from `chain_map.tsv`**, which step 007 derives from the
  configured chain order, instead of the literals `"D"` and `"A"`.

### Bugs found in the original, and what was done about them

| where | problem | now |
|---|---|---|
| `007` | no `import os`; input and output were the same file, so a second run appended the polymerase to sequences that already had it | each step writes to its own directory; re-running is idempotent |
| `006` | the aligned region was taken as first-block-start to last-block-end, which **includes the gaps between blocks** — a short subunit against a long polyprotein silently picks up extra polyprotein | step rewritten around MMseqs2; the span is one local alignment's target start/end, and anything outside `length_range` is rejected with a reason |
| `006` | `aligned_query = best.format("fasta").splitlines()` computed and never used | gone |
| `009` | alignment coordinates recovered by regex over EMBOSS output, matching `mid[:10]` against every line; accessions sharing a ten-character prefix collide, and the end-coordinate regex took the last match anywhere in the file | coordinates come from the alignment object; nothing is parsed |
| `009` | `csv` used but never imported | fixed |
| `011` | referenced `consensus_rdrp` / `consensus_palm` as globals left behind by `010`, and used `csv` without importing it — the two files only ran as one concatenated script | step 011 reads step 010's table |
| `001` | downloads `palmdb.current.tar.gz`, extracts `palmcore.tar.gz` | the download is documented in the README; the step reads the extracted files |
| `010` | the palmcore→polymerase offset was `resnum + rdrp_start − 1`, correct only when the palmcore aligns from its own residue 1 | `rdrp_start + (resnum − core_start)`, which reduces to the old formula when `core_start == 1`; step 009 logs how many pairs differ |

Two things reported as bugs during review turned out not to be, and are
recorded here so they are not "fixed" later by mistake:

- **The 72→39 collapse in `002` loses nothing.** Every best hit sharing a target
  accession carries the same target sequence, so which one "wins" the `seen`
  dict does not matter, and all 72 palmcore rows survive in the mapping table.
- **The `N_PALM = 72` denominator in `011` is a choice, not an error.** See
  `conservation.coverage_denominator` above. The default preserves it.

### The numbering frame, checked against the real data

`reference.anchor_resnum` and `reference.sanity_check.resnum` must be expressed
in the same numbering as the sequence stored in the mapping table. For the
coronavirus run they are, and this is now confirmed rather than assumed:
`YP_009725307.1` is 932 aa, `SDD` occurs exactly once at position 759, residue
618 is `D`, and the frame therefore derives to offset `+1`. Tier 1b of the
regression test asserts all of it, including that `"coronavirus 2"` fails to
resolve against the real 39-sequence set.

If a polyprotein is ever supplied where an nsp12 is expected, the frame will be
wrong by the nsp12 start offset — in ORF1ab numbering the same motif sits near
4852 rather than 759. The sanity check catches exactly that, which is why it is
mandatory, and a test feeds it the wrong anchor to prove it does.

---

## License

MIT, see [LICENSE](LICENSE). The data the pipeline downloads (PalmDB, Serratus, NCBI,
the PDB) and the external tools it calls (MMseqs2, MAFFT, fpocket, P2Rank,
ColabFold) have their own terms.
