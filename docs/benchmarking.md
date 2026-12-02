# Benchmarking allopalm

How to answer the reviewer's question: *is it faster than an existing tool, more accurate
than one, or — if no tool exists — can it recover known sites?*

Short answer: **no competing tool exists**, so "faster" is off the table and "more accurate"
is only available against generic (non-viral) allosteric predictors. The primary claim has
to be **site recovery**, and we already have one worked example that holds up.

---

## 1. The literature search: is there a competitor?

### 1.1 No RdRp-specific allosteric site predictor exists

No published method predicts allosteric or non-nucleoside-inhibitor pockets on viral RdRps
as a family-level, structure-driven pipeline. The two nearest things in the literature are
both single-target studies, not methods:

**(a) The Thumb-1 conservation paper** — *"The RdRp Thumb-1 Pocket Is a Conserved Target for
Broad-Spectrum Antiviral Development"*, Viruses 2026, 18(11):1290, doi
[10.3390/v18111290](https://doi.org/10.3390/v18111290) (Model Medicines / Scripps / UCSD).

This is the closest precedent in *intent* — conserved pocket, cross-virus, antiviral
framing — and it is worth citing as motivation. It is **not a competitor**, because it
performs no pocket discovery:

| | Thumb-1 paper | allopalm |
|---|---|---|
| Pocket definition | 15 HCV NS5B residues hand-picked within 5 Å of ten co-crystal ligands | fpocket + P2Rank detection on predicted structures |
| Structures | HCV `4AEP` chain A, SARS-CoV-2 `6M71` chain A | every sOTU representative in the family |
| Cross-virus step | PyMOL `cealign` of two chains | MSA-backed consensus across the family |
| Conservation | "ten of the fifteen residues have a SARS-CoV-2 residue within 1.5 Å" | per-column sequence conservation over the family alignment |
| Benchmark | none | this document |

Its residue set is `392LA393, 395AA396, T399, 424IL425, 428HF429, 492LGVP495, W500, R503`
(HCV NS5B numbering; thumb domain 371–528, nsp12 equivalent 816–920). Co-crystals used:
2BRK, 2BRL, 2DXS, 2XWY, 2WCX, 3MWW, 3Q0Z, 4DRU, 4GMC, 4NLD. It mentions Palm-1 (dasabuvir)
and Palm-2 (nesbuvir) in passing but does no palm analysis.

**(b) The RSV "new druggable site" paper** — ACS Omega 2024, 10(21), PMID 38799318, doi
[10.1021/acsomega.4c01207](https://doi.org/10.1021/acsomega.4c01207). A computationally
predicted allosteric pocket in RSV L, found by virtual screening + MD on one protein, then
supported by 20-passage resistance selection (M59I, L81I, N216S, N224S, V338I). One target,
no generalisable method, no benchmark. Also not a competitor.

### 1.2 Generic allosteric predictors are the only available head-to-head

These are protein-agnostic and can be run on RdRp structures. The reference comparison is
**AlloBench** (ACS Omega 2025, doi [10.1021/acsomega.5c01263](https://doi.org/10.1021/acsomega.5c01263)),
which benchmarked ten of them on 100 proteins.

| Tool | Detector | Runnable locally from source |
|---|---|---|
| APOP | Fpocket | yes |
| PASSer (Rank / AutoML / Ensemble) | Fpocket | AutoML yes; Rank/Ensemble web |
| Ohm | none (perturbation propagation) | yes |
| ALLO | DoGSiteScorer 2.0 | yes |
| STRESS | none | yes |
| AlloPred | Fpocket | yes |
| AllositePro / Allosite | Fpocket | web only |

**The published bar is very low.** Median Jaccard index of the top-1 prediction across 100
proteins: PASSer Ensemble 0.060, PASSer AutoML 0.046, APOP 0.040, ALLO 0.025, Allosite
0.011, and AlloPred / PASSer Rank / AllositePro / STRESS / Ohm all **0.000**. Accuracy at
JI > 0.5: PASSer Ensemble 18%, APOP 15%, PASSer AutoML 13%; *"no program exceeded 60% at any
cutoff"*. The authors note that most predictions had **no overlap at all** with the known site.

Caveat to state up front: AlloBench **excluded structures containing nucleic acids**, which
removes RNA-bound polymerase complexes, and no RdRp is named in its dataset. So their
numbers are context, not a like-for-like score on our targets. If we quote them we must run
the tools ourselves on the same RdRp targets we test allopalm on.

---

## 2. What we already have: the ground-truth resource

Two curated files, built Aug 2026, in `~/sfcluster/`:

- **`RdRp_allosteric_sites.csv`** — 55 literature rows across 5 families
  (Hepacivirus, Flavivirus, Coronavirus, Picorna-/Calicivirus, Negative-strand RNA virus),
  each with PDB IDs, ligand, experimental evidence type, confidence, **numbering convention**,
  PMID and DOI. 16 rows concern the palm region.
- **`RdRp_allosteric_site_residues.csv`** — 841 residue-contact rows, 36 polymerase × pocket ×
  PDB records covering 20 distinct polymerase × pocket combinations. Contacts are
  structure-derived at **≤ 4.5 Å** from the modulator, with apo-structure mappings where
  available.

This is the benchmark's gold standard and it is already done. It does not need rebuilding.

### 2.1 Palm-region allosteric sites, by family

| Family | Virus / protein | Site | PDB (ligand) | Residue-level? |
|---|---|---|---|---|
| Hepacivirus | HCV NS5B | **Palm I (NNI-3)** | 2GIQ (NN2), 4EAW (0NQ / IDX375) | yes |
| Hepacivirus | HCV NS5B | **Palm II (NNI-4)** | 3FQK, 3FQL (79Z), 4NLD (2N5) | yes |
| Flavivirus | DENV2/3 NS5 | N pocket (thumb/palm interface) | 5K5M, 5I3P, 5I3Q, 5JJR, 5JJS | yes |
| Flavivirus | ZIKV NS5 | N-pocket equivalent | 6LD2–6LD5 | yes |
| Flavivirus | DENV2 NS5 | PN-1 covalent site (palm + thumb) | — (LC-MS/MS, HDX-MS) | yes, but construct numbering |
| Coronavirus | SARS-CoV-2 nsp12 | NiRAN ↔ palm interdomain interface | 6YYT, 6XEZ | Y129, S709, D218 |
| Picorna-/Calici | Poliovirus 3Dpol | Interface I, palm side | — (mutagenesis) | L342, D349 |
| Picorna-/Calici | CVB3 3Dpol | NTP-induced palm closure | — (kinetics only) | **no** |
| Negative-strand | MeV / NiV L | ERDRP-0519 pocket (fingers/palm) | 9VUL, 9VUM | T662, L664, Y667, E740, G741, Q744, T751, S768, D773, Q775, H816 |
| Negative-strand | RSV L | compound-22 pocket (palm, near motif E) | 9N36 | K885, Y423, G337, Y861, N812 |

### 2.2 The HCV palm sites in full (the strongest gold standard)

Derived from the ≤ 4.5 Å contact table, HCV NS5B genotype 1b (Con1/BK) numbering:

```
Palm I  (NNI-3), n=21  — 2GIQ (NN2), 4EAW (0NQ / IDX375)
  193 197 200 288 291 316 317 318 319 366 368 384 410 411 414 415 446 447 448 449 556

Palm II (NNI-4), n=24  — 3FQK, 3FQL (79Z / nesbuvir-class), 4NLD (2N5)
  192 193 197 200 204 314 315 316 319 320 321 360 363 364 365 366 368 369 370 384
  414 415 448 555

shared by both  : 193 197 200 316 319 366 368 384 414 415 448
Palm I only     : 288 291 317 318 410 411 446 447 449 556
Palm II only    : 192 204 314 315 320 321 360 363 364 365 369 370 555
```

Two independent checks that this set is right:

1. **Clinical resistance positions land inside it.** Every dasabuvir (Palm I) resistance
   substitution — C316Y, M414T, Y448C/H, S556G — is in the Palm I set. These come from
   clinical surveillance (PMID 19767319), a source completely independent of the crystal
   contacts.
2. **The 4EAW literature row lists the same residues** by name: *Phe193, Pro197, Arg200,
   Ser288, Asn291, Tyr316-Asp319, Cys366, Ser368, Leu384, Asn411, Met414-Tyr415,
   Gln446-Gly449, Ser556* (PMID 28416131).

⚠ **Palm I abuts the catalytic GDD motif** (317-318-319 are inside it). Any method that
merely finds the active site will score partial credit on Palm I. The benchmark **must**
report overlap with motif C separately, or score Palm I on the non-catalytic subset only.

### 2.3 Numbering traps recorded in the curated table

- **Flavivirus NS5**: full-length numbering (RdRp domain ≈ 267–900). Papers using an
  RdRp-domain construct differ by ~270.
- **DENV2 PN-1 paper** (PMID 41328325): numbers its own recombinant construct from ~1, **not**
  full-length NS5. The table flags this explicitly.
- **HCV NS5B**: genotype 1b Con1/BK convention throughout; PDB `auth` numbering matches.
- **PDBe `binding_sites`** can return SEQRES-relative numbering rather than `auth`.

---

## 3. The three benchmarks

### B1 — Site recovery (primary claim)

Run allopalm on each family that has residue-level palm ground truth, and ask: do the
top-ranked conserved regions land on the known allosteric site more often than chance?

**Worked example already in hand — Caliciviridae.** Reference structure `8TUF` chain A
(norovirus GII, BFF46955.1); numbering verified as standard norovirus RdRp numbering because
motif C GDD falls at 342–344. Output is three regions, 13 residues:

| rank | range | residues | score |
|---|---|---|---|
| 1 | A_165–168 | L K D E | 50.5 |
| 2 | A_113–127 | L T S G K | 43.4 |
| 3 | A_299–303 | P S G P | 39.6 |

Ground truth: human norovirus GII Site-B / NAF2 pocket, PDB `4LQ3`, ligand `20V` (PPNDS),
25 contact residues: 166, 167, 168, 323–326, 352–354, 357, 392, 406, 407, 410, 411, 413,
414, 419, 439, 443, 446, 504, 507, 510.

**The rank-1 region contains 166, 167 and 168 — three genuine Site-B contacts.**

Computed against the actual scorable pool (274 residues carrying a resnum in
`s011_conserved/consensus_pocket_residues.csv`, spanning 1–392):

| comparison | K | n | hits | P(X ≥ k), hypergeometric |
|---|---|---|---|---|
| rank-1 region vs human noro 4LQ3 | 7 | 4 | 3 | **4.1 × 10⁻⁵** |
| rank-1 region vs murine noro 4O4R | 9 | 4 | 2 | 5.6 × 10⁻³ |
| rank-1 region vs union of both | 13 | 4 | 3 | 3.3 × 10⁻⁴ |
| all 3 regions vs human noro 4LQ3 | 7 | 13 | 3 | 2.6 × 10⁻³ |

Precision of the rank-1 region = 3/4 = **0.75**. Jaccard = 0.115. Recall = 0.12.

Note `K = 7`, not 25: **only 7 of the 25 Site-B contacts fall inside allopalm's scorable
window at all**, because the palmcore region stops at 392 and much of Site-B sits in the
thumb beyond it. Of the seven it could have found, it put three in its top four. This is the
honest framing — and it is a stronger result than the raw recall suggests.

**Targets to run.** Ranked by strength of ground truth:

| Priority | Family to run | Ground truth | Why |
|---|---|---|---|
| 1 | **Flaviviridae / Hepacivirus** | HCV Palm I + Palm II, 21 + 24 residues, 5 co-crystals | best-characterised palm site in any virus; two distinct pockets |
| 2 | **Flaviviridae / Flavivirus** | DENV + ZIKV N pocket, 9 structures | tests cross-genus transfer within one family |
| 3 | **Paramyxoviridae / Pneumoviridae** | MeV + NiV ERDRP-0519, RSV compound-22 | genuine palm-subdomain pockets, recent cryo-EM |
| 4 | **Picornaviridae** | CVB3 template channel, polio Interface I | weaker: part kinetic-only |
| 5 | Coronaviridae | nsp12 NiRAN–palm interface, 3 residues | thin ground truth |
| — | *Caliciviridae* | *done* | *keep as the worked example* |

**Orthomyxoviridae is not a benchmark target** — the curated table has no residue-level
allosteric site for influenza polymerase (the one influenza row is a PA-surface svRNA
channel, medium confidence). The influenza run is a capability demonstration, not evidence.

### B2 — Head-to-head against generic predictors

On the *same* reference structures used in B1, run APOP, PASSer AutoML, Ohm, ALLO, STRESS
and AlloPred, and score all methods identically. This converts "no competitor exists" into
"the general-purpose competitors do worse", which is a stronger answer to the reviewer.

The unit mismatch has to be handled explicitly (§4).

### B3 — Runtime and scale (secondary)

Not a speed claim against a competitor, since there is none. Report instead what the
pipeline does that single-structure tools cannot: *n* sOTU representatives folded, wall-clock
on *k* GPUs, cost per family. Frame as throughput, not as a win.

---

## 4. Metric choice — and why Jaccard alone would misrepresent allopalm

**allopalm's output unit is not a pocket.** It emits a small set of conserved residue
*regions* in a family reference numbering — 13 residues for Caliciviridae. Published
predictors emit a ranked list of pockets on one structure, typically 20–40 residues each.
Ground-truth sites here are 19–42 residues.

Consequence: Jaccard has a hard ceiling for us. Even a *perfect* rank-1 region that is
entirely inside Site-B scores JI ≤ 4/25 = 0.16, because the union is dominated by the 21
ground-truth residues we never claimed. Scoring allopalm on JI alone penalises it for being
specific.

**Proposed metric set**, reported together:

1. **Precision of the top-ranked region** — fraction of predicted residues that are genuine
   contacts. This is the metric that matches what allopalm claims. (Caliciviridae: 0.75.)
2. **Hypergeometric enrichment** against the explicitly stated scorable pool — the
   significance test. Always state N and K, because K ≠ full site size whenever the site
   extends outside the palmcore window.
3. **Jaccard index**, for comparability with AlloBench only, with the ceiling stated.
   (Caliciviridae rank-1: 0.115, above every AlloBench median — but that is one protein, and
   it must not be presented as a sweep.)
4. **Catalytic-motif overlap**, reported separately, so active-site rediscovery is not
   counted as allosteric-site discovery.

For B2, score the baselines on the same four metrics. To compare fairly, either truncate
each baseline's top pocket to its *n* highest-scoring residues (matching allopalm's region
size) or expand allopalm's region to all residues within 5 Å — do one, state which, and
report both methods' numbers under it.

---

## 5. Caveats to state before a reviewer finds them

- **Scorable window.** Only 274 of the reference's residues carry a resnum; sites in the
  thumb are partly or wholly invisible. Always report K, not the full site size.
- **Only `rank_001` is analysed.** `pockets.models: rank_001` means 1 of 5 ColabFold models
  per structure reaches fpocket/P2Rank. Pocket detection on a single model is a known
  variance source.
- **Palm I abuts the catalytic GDD** (§2.2). Report motif-C overlap separately.
- **AlloBench excluded nucleic-acid-containing structures**, so its published medians are not
  measured on polymerase complexes. Re-run the baselines rather than quoting those numbers
  as the comparison.
- **n of families is small.** Even running all five priority targets gives five data points.
  The honest claim is "recovers known sites in *k* of 5 families", not a performance curve.
- **Ranking weights are coronavirus-fitted.** `min_rdrp_pct: 30`, `min_palm_pct: 12`,
  `min_avg_conservation: 80`, `max_gap: 8`, weights `{avg_rdrp: 1, avg_palm: 2, avg_cons: 1}`
  were tuned on coronaviruses and never re-tuned. If we tune them on the benchmark families
  the benchmark stops being held out — tune on at most one family and declare it.
- **Caliciviridae cannot be both the worked example and a test case.** It informed
  development. Treat it as the illustration; the held-out claim rests on the families in B1
  that have not been run.

---

## 6. What to do next, in order

1. Run allopalm on **Flaviviridae** (HCV). This is the single highest-value experiment: the
   palm ground truth is strongest, there are two distinct palm pockets to separate, and
   resistance data gives an orthogonal check.
2. Score it with the §4 metric set and write the result down whichever way it comes out.
3. If HCV recovers Palm I or Palm II, run priorities 2 and 3 and report *k* of 5.
4. Only then run the B2 baselines, on the same structures.
