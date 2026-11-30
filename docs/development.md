# Development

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
| 3 | step 013 and the universal columns | FrustrAI-Seq, or a frustration CSV |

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

## What changed from the original twelve steps

The original scripts are kept unmodified in [`legacy/`](legacy/), so the two can
be compared; each step module's docstring names the one it was ported from.
Behaviour was preserved except where noted here.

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

[← back to the README](../README.md)
