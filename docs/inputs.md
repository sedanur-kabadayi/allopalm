# Inputs and how they are obtained

**Normally none.** `allopalm --family X`, or `--prepare` with an existing
config, fetches everything and lists each item with its size before downloading
it. `--prepare-only --dry-run` shows what it would do and touches nothing:

```
missing  serratus_alignment   Serratus alignment for Caliciviridae   would fetch (27 MB)
missing  palmdb_labels        PalmDB source-to-sOTU table            would fetch (196 MB)
missing  palmcores            palmcores for the family               would fetch (4.9 GB streamed)
missing  reference_structure  best-resolved PDB chain of the family  would fetch
missing  ncbi_sequences       polymerase set from NCBI               would fetch
missing  tool:prank           P2Rank                                 would fetch (276 MB)
```

What it does for each, and what it cannot do:

| input | how it is obtained |
|---|---|
| Serratus alignment (the sOTU ids) | `scripts/fetch_serratus_trees.py` — one 27 MB tarball, 97 clades |
| PalmDB `label_sotu.tsv` | `scripts/fetch_palmdb.py` |
| the family's palmcores | `scripts/fetch_palmdb.py --palmcores` streams the 4.9 GB release and keeps only what the config needs |
| reference structure and numbering | derived from the family name (see [Adding a viral family](adding-a-family.md)) |
| NCBI polymerases + MMseqs2 database | `scripts/build_database.py`, genus-sampled when the family is large |
| partner subunits | `query_chain` reads them from the reference structure; `query_fasta` if you'd rather supply them |
| P2Rank | downloaded and installed into `./tools` |
| frustration table | predicted by step 013 (below) |
| **your NCBI contact address** | **the one thing you supply** — `--email`, `NCBI_EMAIL`, or you are asked in a terminal |

NCBI asks automated clients to identify themselves. The address is used for
that run only and is never written to the config, the manifest or any file.
With no terminal (cron, CI) and no address, the run stops rather than guessing.

Everything below is for doing a step by hand, or for checking what was fetched.

### The sOTU ids, and checking them

The ids come from the Serratus per-clade alignment named by
`taxon.palmdb_filter.serratus_msa`; there is no hand-made list. The coronavirus
set is every sequence in the Serratus Coronaviridae tree at
<https://serratus.io/trees> — 81 records, whose ids and sequences match
`sotus.palmprint.faa` exactly. `taxon.palmdb_filter.sotu_ids_file` still accepts
a one-per-line list for a clade Serratus has no alignment for.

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

**Frustration** (step 013) — nothing, normally. Step 013 predicts the table
itself: it writes the ungapped palmcore alignment rows to a FASTA, runs
[FrustrAI-Seq](https://github.com/leuschjanphilipp/FrustrAI-Seq) over them, and saves the result to `frustration.csv`
so a later run reuses it instead of paying for the GPU again. Feeding it the
alignment rows rather than step 001's FASTA is deliberate — those are exactly
the ids and residues the table is then validated against.

FrustrAI-Seq predicts frustration from sequence alone, needs a GPU and
downloads a 2.4 GB model on first use, so it usually lives on the same machine
as ColabFold:

```yaml
external:
  frustraiseq: {mode: remote, host: my-gpu-box}   # or mode: run, locally
```

Supply a table of your own by putting it at `frustration.csv` with columns
`id,residue,frustration_index,frustration_class,surprisal` and ids matching the
palmcore sequence ids; an existing file is always used as it stands.

---

[← back to the README](../README.md)
