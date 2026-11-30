<h1 align="center">allopalm</h1>

<p align="center">
  <b>Conserved, druggable, allosterically coupled pockets on the palm domain of
  viral RNA-dependent RNA polymerases.</b>
</p>

<p align="center">
  <a href="LICENSE"><img alt="license: MIT" src="https://img.shields.io/badge/license-MIT-blue.svg"></a>
  <img alt="python 3.10+" src="https://img.shields.io/badge/python-3.10%2B-blue.svg">
  <a href="https://github.com/sedanur-kabadayi/allopalm/actions/workflows/tests.yml"><img alt="tests" src="https://github.com/sedanur-kabadayi/allopalm/actions/workflows/tests.yml/badge.svg"></a>
</p>

---

## Run it

Install on the machine you work from, not on the GPU machine — the GPU machine
needs only `colabfold_batch`, reached over SSH.

```bash
git clone https://github.com/sedanur-kabadayi/allopalm && cd allopalm
conda env create -f environment.yml
conda activate allopalm
pip install -e .
```

Then one command per viral family:

```bash
allopalm --family Caliciviridae --gpu-host my-gpu-box --gpus 2,3,4,5
```

It writes the config, downloads everything it needs, picks the reference
structure, folds on the GPUs and ranks the pockets. The only thing you supply
is an NCBI contact address (`--email`, `NCBI_EMAIL`, or it asks).

```bash
allopalm --family Caliciviridae --dry-run     # what it would do, touching nothing
allopalm --config config/x.yaml --gpus 0,1    # fold on this machine's GPUs
allopalm --config config/x.yaml --resume      # pick up where it stopped
allopalm --list-steps
```

`python run_pipeline.py …` is the same command without installing.
**[Full command reference →](docs/running.md)**

---

## The steps

Results go to `results/<run_name>/sNNN_<name>/`.

| step | what it does |
|---|---|
| 001 | Palmcore sequences from PalmDB, filtered to the family |
| 002 | Full-length polymerases matched to each palmcore; reference and numbering frame chosen |
| 003–005 | Query FASTAs, homology search, hit selection with a rejection log |
| 006 | Partner subunit retrieval (skipped for a monomeric polymerase) |
| 007 | ColabFold input, folded on the GPUs |
| 008 | fpocket and P2Rank pockets, on the top-ranked model of each sequence |
| 009 | Palmcore↔polymerase alignment and residue mapping |
| 010 | Consensus pockets — those both detectors agree on |
| 011 | Pocket frequency and conservation per residue |
| 012 | Filtering, clustering and ranking of pocket regions |
| 013 | Per-residue frustration (predicted with FrustrAI-Seq), merged into the ranking |

A pocket has to survive all four tests to be ranked: found on the palmcore
folded **alone** and in the full-length polymerase (so it belongs to the palm
domain), agreed on by **two independent detectors**, present across a share of
the **family**, and **conserved** in the family's own alignment.

---

## What you get

| file | contents |
|---|---|
| `s012_rank_pockets/pocket_region_ranking.csv` | **the result** — ranked pocket regions with `residue_range`, pocket frequency in the polymerase and the palmcore, conservation and a combined score |
| `s013_frustration/pocket_region_ranking_frustration.csv` | the same, with frustration merged in |
| `s011_conserved/consensus_pocket_residues.csv` | the per-residue evidence behind the ranking |
| `s010_consensus/consensus_pockets.csv` | every pocket both detectors agreed on |
| `reference_structure.json`, `s002_rdrp/reference_resolved.json` | which structure, polymerase and palmcore were chosen, and what was passed over |
| `manifest.json` | every step: inputs, parameters, tool versions, counts and the hashes `--resume` compares |

Residue numbers are the reference polymerase's own, derived from the PDB
structure's author numbering and cross-checked against the sequence, so they
can be read straight onto a structure.

---

## Status

Research code. The full pipeline has run end to end on *Coronaviridae* (which
it was refactored from, and which has a regression test) and *Caliciviridae*;
*Orthomyxoviridae* exercises the segmented-partner path. 581 unit tests.

Expect to meet real problems on a new family. Preset length ranges and
annotation keywords come from the literature and are marked `UNVERIFIED` in a
generated config — for influenza all three were too narrow and dropped whole
genera. Count records at NCBI before a long run.

`allopalm` localises pockets and annotates them with conservation and
frustration; it does not itself measure dynamic coupling to the active site.

---

## Documentation

| | |
|---|---|
| [Running allopalm](docs/running.md) | every flag, resuming, the manifest, GPUs and remote execution |
| [Inputs](docs/inputs.md) | what is downloaded, and checking the sOTU list |
| [Configuration](docs/configuration.md) | every config field |
| [Adding a viral family](docs/adding-a-family.md) | presets, numbering frames, polyproteins, segmented genomes |
| [Development](docs/development.md) | tests, and what changed from the original twelve scripts |

---

## References

`allopalm` is a pipeline around other people's tools and data. If you publish
results from it, cite the ones you actually used.

**Structure prediction**

- Mirdita M, Schütze K, Moriwaki Y, Heo L, Ovchinnikov S, Steinegger M.
  ColabFold: making protein folding accessible to all. *Nature Methods* 19,
  679–682 (2022). [doi:10.1038/s41592-022-01488-1][colabfold] ·
  [github.com/sokrypton/ColabFold](https://github.com/sokrypton/ColabFold)
- Jumper J, Evans R, Pritzel A, *et al.* Highly accurate protein structure
  prediction with AlphaFold. *Nature* 596, 583–589 (2021).
  [doi:10.1038/s41586-021-03819-2](https://doi.org/10.1038/s41586-021-03819-2)

**Pocket detection**

- Le Guilloux V, Schmidtke P, Tuffery P. Fpocket: an open source platform for
  ligand pocket detection. *BMC Bioinformatics* 10, 168 (2009).
  [doi:10.1186/1471-2105-10-168][fpocket] ·
  [github.com/Discngine/fpocket](https://github.com/Discngine/fpocket)
- Krivák R, Hoksza D. P2Rank: machine learning based tool for rapid and accurate
  prediction of ligand binding sites from protein structure. *Journal of
  Cheminformatics* 10, 39 (2018). [doi:10.1186/s13321-018-0285-8][p2rank] ·
  [github.com/rdk/p2rank](https://github.com/rdk/p2rank)

**Polymerase barcodes and the family's sequences**

- Babaian A, Edgar R. Ribovirus classification by a polymerase barcode sequence.
  *PeerJ* 10, e14055 (2022). [doi:10.7717/peerj.14055][palmdb] — PalmDB,
  palmprints and sOTUs. [github.com/ababaian/palmdb](https://github.com/ababaian/palmdb)
- Edgar RC, Taylor J, Lin V, *et al.* Petabase-scale sequence alignment catalyses
  viral discovery. *Nature* 602, 142–147 (2022).
  [doi:10.1038/s41586-021-04332-2](https://doi.org/10.1038/s41586-021-04332-2) —
  Serratus, source of the per-clade alignments.
- Sayers EW, Beck J, Bolton EE, *et al.* Database resources of the National
  Center for Biotechnology Information. *Nucleic Acids Research* 52, D33–D43
  (2024). [doi:10.1093/nar/gkad1044](https://doi.org/10.1093/nar/gkad1044) —
  NCBI Entrez, the polymerase and partner sequences.

**Energetic frustration**

- Leusch J-P, Poley-Gil M, Fernandez-Martin M, Schlensok J, Simonetti FL,
  Bordin N, Rost B, Parra RG, Heinzinger M. FrustrAI-Seq: scaling local
  energetic frustration to the protein sequence space. *bioRxiv* (2026).
  [doi:10.64898/2026.02.03.703498][frustrai] ·
  [github.com/leuschjanphilipp/FrustrAI-Seq](https://github.com/leuschjanphilipp/FrustrAI-Seq)
- Parra RG, Schafer NP, Radusky LG, Tsai M-Y, Guzovsky AB, Wolynes PG,
  Ferreiro DU. Protein Frustratometer 2. *Nucleic Acids Research* 44, W356–W360
  (2016). [doi:10.1093/nar/gkw304](https://doi.org/10.1093/nar/gkw304) — the
  frustration framework FrustrAI-Seq scales up.

**Alignment, search and structures**

- Steinegger M, Söding J. MMseqs2 enables sensitive protein sequence searching
  for the analysis of massive data sets. *Nature Biotechnology* 35, 1026–1028
  (2017). [doi:10.1038/nbt.3988](https://doi.org/10.1038/nbt.3988)
- Katoh K, Standley DM. MAFFT multiple sequence alignment software version 7.
  *Molecular Biology and Evolution* 30, 772–780 (2013).
  [doi:10.1093/molbev/mst010](https://doi.org/10.1093/molbev/mst010)
- Burley SK, Bhikadiya C, Bi C, *et al.* RCSB Protein Data Bank. *Nucleic Acids
  Research* 51, D488–D508 (2023).
  [doi:10.1093/nar/gkac1077](https://doi.org/10.1093/nar/gkac1077) — the
  structure search.
- Armstrong DR, Berrisford JM, Conroy MJ, *et al.* PDBe: improved findability of
  macromolecular structure data in the PDB. *Nucleic Acids Research* 48,
  D335–D343 (2020). [doi:10.1093/nar/gkz990](https://doi.org/10.1093/nar/gkz990)
  — sequences and author numbering.
- Cock PJA, Antao T, Chang JT, *et al.* Biopython. *Bioinformatics* 25,
  1422–1423 (2009).
  [doi:10.1093/bioinformatics/btp163](https://doi.org/10.1093/bioinformatics/btp163)

[colabfold]: https://doi.org/10.1038/s41592-022-01488-1
[fpocket]: https://doi.org/10.1186/1471-2105-10-168
[p2rank]: https://doi.org/10.1186/s13321-018-0285-8
[palmdb]: https://doi.org/10.7717/peerj.14055
[frustrai]: https://doi.org/10.64898/2026.02.03.703498

---

## Citing

Cite `allopalm` with the metadata in [`CITATION.cff`](CITATION.cff) — GitHub's
"Cite this repository" button reads it — and the tools above for the parts of
the method they provide.

## License

MIT, see [LICENSE](LICENSE). The data the pipeline downloads (PalmDB, Serratus,
NCBI, the PDB) and the tools it calls have their own terms.
