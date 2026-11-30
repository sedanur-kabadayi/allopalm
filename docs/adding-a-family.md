# Adding a new viral family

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

[← back to the README](../README.md)
