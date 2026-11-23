# Virus-Allostery

Finds conserved, druggable, allosterically-coupled pockets on viral
RNA-dependent RNA polymerases, and annotates the final candidates with which of
their conserved residues are also energetically frustrated.

Everything family-specific lives in a YAML config. Pointing the pipeline at
*Flaviviridae* NS5, *Picornaviridae* 3D<sup>pol</sup> or *Orthomyxoviridae* PB1
is a config change, not a code change.

```bash
python run_pipeline.py --config config/coronaviridae.yaml
```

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
pip install -e .
```

Python 3.9+. Runtime dependencies are PyYAML, numpy and Biopython. `openpyxl`
is optional (`pip install -e '.[xlsx]'`) and only adds the coloured mapping
spreadsheet; nothing in the pipeline reads it.

External tools, needed only by the steps that use them: **MMseqs2** (steps 002,
004, 006), **MAFFT** or **FAMSA** (step 009), **fpocket** and **P2Rank** (step
008), **ColabFold** (step 007). Any of the last four can run on another machine
— see [External tools that run elsewhere](#external-tools-that-run-elsewhere).

The driver works from a source checkout without installing, too: `run_pipeline.py`
puts `src/` on the path itself.

---

## Usage

```bash
# everything
python run_pipeline.py --config config/coronaviridae.yaml

# pick up where a previous run stopped
python run_pipeline.py --config config/coronaviridae.yaml --resume

# a range of steps
python run_pipeline.py --config config/coronaviridae.yaml --from 10 --to 13

# what would run, touching nothing
python run_pipeline.py --config config/coronaviridae.yaml --dry-run

# rerun one step even though it is cached
python run_pipeline.py --config config/coronaviridae.yaml --resume --force 11

# the step registry
python run_pipeline.py --list-steps
```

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
  colabfold: {mode: submit}
  fpocket:   {mode: run}
  p2rank:    {mode: run}
```

- **`run`** — invoke it locally; results land under the step directory.
- **`submit`** — write the inputs and a job script, print what to run and where
  to put the results, and stop cleanly with exit code 3. Nothing crashes.
- **`import`** — read results from `external.<tool>.results_dir`.

A typical ColabFold cycle:

```bash
python run_pipeline.py --config config/coronaviridae.yaml
# ... stops at s007 with exit 3 and a job script

scp -r results/coronaviridae_2026/s007_complex_fasta/colabfold_input gpu-box:~/
ssh gpu-box 'bash run_colabfold.sh'
scp -r gpu-box:~/colabfold_out results/coronaviridae_2026/s007_complex_fasta/

python run_pipeline.py --config config/coronaviridae.yaml --resume
```

In `submit` mode the step checks for results first, so `--resume` continues
through it once they are in place.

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
the sOTU ids for your family, curated from the Serratus tree
(`taxon.palmdb_filter.sotu_ids_file`).

**The search database** (steps 002, 004, 006) — built once per family:

```bash
python scripts/build_database.py --config config/coronaviridae.yaml \
    --email you@example.org
```

This fetches the taxon's proteins from NCBI, builds the MMseqs2 index, and
writes `<database>.provenance.json` with the build date, the Entrez query and
the source accession count. Step 004 copies that into the manifest: a search is
only reproducible if the thing being searched is pinned.

NCBI asks automated clients to identify themselves. Pass `--email` or set
`NCBI_EMAIL`; nothing is read from your environment otherwise.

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

**`reference.species_string` is matched in full**, against the organism in the
FASTA header — the bracketed name at the end of an NCBI defline. A substring
would do the wrong thing: `"coronavirus 2"` is also a substring of
`"Human coronavirus 229E"`, and selecting the wrong reference shifts every
residue number downstream without any symptom. Zero matches and ambiguous
matches both abort; RefSeq wins a tie between otherwise equal records.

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
4. **`reference`** — the whole block. Take the complete organism name for
   `species_string`, set `anchor_motif` (usually GDD), and read `anchor_resnum`
   and an independent `sanity_check` residue off your reference sequence. If
   the two disagree the run aborts, which is the point of having both.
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
| `test_driver_resume.py` | `--resume`, `--force`, cache invalidation and its cascade |
| `test_regression_mini.py` | steps 010→013 end to end on the fixtures |
| `test_regression_coronavirus.py` | the real seven regions — **skipped until the fixture exists** |

### Activating the coronavirus regression test

This is the test that answers "did the refactor change a result?". It needs the
cached intermediates of the existing run, which were never committed alongside
the twelve scripts:

```bash
python scripts/make_regression_fixture.py \
    --config config/coronaviridae.yaml \
    --mapping palmcore_rdrp_mapping.xlsx \
    --fpocket fpocket_rdrp_residues.csv \
    --fpocket-palmcore fpocket_palmcore_residues.csv \
    --p2rank p2rank_rdrp_residues.csv \
    --p2rank-palmcore p2rank_palmcore_residues.csv \
    --residue-mapping residue_mapping.csv \
    --rdrp-msa rdrp_39_msa.fasta \
    --palmcore-msa palmcore_72_msa.fasta \
    --expected pocket_region_ranking_filtered.csv \
    --frustration output_all_palmcore.csv

python -m unittest tests.test_regression_coronavirus
```

Until then it skips with a message saying what is missing.

---

## What changed from the original twelve steps

The original folders are still in the repository, unmodified, so the two can be
compared. Behaviour was preserved except where noted here.

### Preserved exactly

The selection rules, thresholds and arithmetic of steps 001, 002, 003, 008,
010, 011 and 012 are unchanged — they now read their values from the config
instead of from literals. `config/coronaviridae.yaml` carries the values that
were in the code, so the coronavirus run is the same run.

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

### Still open

`reference.anchor_resnum` and `reference.sanity_check.resnum` must be expressed
in the same numbering as the sequence stored in the mapping table — for
coronaviruses, nsp12 numbering, which is what SDD@759 and D618 are. If a
polyprotein is ever supplied where an nsp12 is expected, the frame will be
wrong by the nsp12 start offset; the sanity check is what catches that, which
is why it is mandatory.
