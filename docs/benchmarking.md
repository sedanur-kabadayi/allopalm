# Benchmarking allopalm

How to answer the reviewer's question: *is it faster than an existing tool, more accurate
than one, or — if no tool exists — can it recover known sites?*

Short answer: **no competing tool exists**, so "faster" is off the table and "more accurate"
is only available against generic (non-viral) allosteric predictors. The primary claim has
to be **site recovery**, and **as of 2026-12-05 there is no validated site-recovery result.**
The Caliciviridae worked example was withdrawn on 2026-12-04 (§B1), and the one held-out
comparison run since — influenza against the 5′-vRNA hook site — is negative. This document
is the plan for getting a real one, not a record of having one.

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

> **WITHDRAWN 2026-12-04.** The Caliciviridae worked example below was the
> project's only site-recovery result, and it does not survive the
> counting-space fix (`ab6f447`). It is kept in full, struck through, because a
> withdrawn claim that is deleted cannot be audited.

**Worked example — Caliciviridae — WITHDRAWN.** Reference structure `8TUF`
chain A (norovirus GII, BFF46955.1); numbering verified as standard norovirus
RdRp numbering because motif C GDD falls at 342–344.

~~Output is three regions, 13 residues:~~

| rank | range | residues | score |
|---|---|---|---|
| ~~1~~ | ~~A_165–168~~ | ~~L K D E~~ | ~~50.5~~ |
| ~~2~~ | ~~A_113–127~~ | ~~L T S G K~~ | ~~43.4~~ |
| ~~3~~ | ~~A_299–303~~ | ~~P S G P~~ | ~~39.6~~ |

~~**The rank-1 region contains 166, 167 and 168 — three genuine Site-B
contacts.** Against the 274-residue scorable pool: K = 7, n = 4, hits = 3,
P = 4.1 × 10⁻⁵, precision 0.75.~~

**Why it is withdrawn.** Steps 010, 011 and 013 projected palmcore residue
numbers into polymerase numbering with a single affine shift, and step 011 then
intersected the two model sets in that fabricated space. The shift is exact
only for a palmcore that aligns to its polymerase in one ungapped block; 102 of
the 199 Caliciviridae pairs are not, and the shift misnumbers 37.8% of the
palmcore residues in the aligned span. **The three residues that made the
claim — 166, 167, 168 — were put in the rank-1 region by that error.**

### B1 as it actually stands, after the fix

Same run, same inputs, steps 010 → 012 recomputed. 274 residues / 3 regions
becomes 101 residues / 8:

| rank | range | residues | score |
|---|---|---|---|
| 1 | A_300–309 | S G P T S N | 72.3 |
| 2 | A_113–127 | L T S G K | 64.9 |
| 3 | A_341–344 | Y G D D | 62.1 |
| 4 | A_242–247 | D Y W D | 59.8 |
| 5 | A_374 | K | 52.2 |
| 6 | A_217 | V | 51.6 |
| 7 | A_391 | L | 45.4 |
| 8 | A_165–183 | L K K K R L | 44.6 |

Against the same ground truth (4LQ3, ligand `20V` = PPNDS; 25 contacts, of which
8 are in the new 101-residue pool and 22 within its 93–446 span):

| comparison | K | n | hits | P(X ≥ k) |
|---|---|---|---|---|
| rank-1 region vs human noro 4LQ3 | 8 | 6 | 0 | 1.00 |
| all 8 regions vs human noro 4LQ3 | 8 | 28 | 1 (166) | 0.93 |
| all 8 regions vs murine noro 4O4R | 10 | 28 | 3 (166, 341, 391) | 0.56 |
| all 8 regions vs the union of both | 13 | 28 | 3 | 0.76 |

**There is no site-recovery signal against Site-B.** Recall of the drawable set
falls from 3/7 to 1/8. This is the primary claim, and it is gone.

The curated table holds a **second** norovirus entry that the withdrawn analysis
never used — murine norovirus `4O4R` (70 rows, chains A/B/C, same ligand `20V`,
Q80J95, PMID 24657439; 20 distinct residues, 10 of them in the 101-residue
pool). It does not rescue the claim: P = 0.56, and of its three hits `341` is
the catalytic tyrosine of Y-GDD, which the positive control below already
counts, so it is not independent evidence. Scoring against both entries at once
is worse still (P = 0.76).

Two things make this a corrected method rather than a broken one, and both are
independent of the numbering the bug corrupted:

1. **Deposited-structure druggability.** fpocket on 8TUF chain A finds one
   genuinely druggable cavity (pocket #1, druggability 0.990, 945 Å³, 28 of the
   491 modelled residues). The consensus set's overlap with it:

   | | residues | in pocket #1 | enrichment over 5.7% baseline | P |
   |---|---|---|---|---|
   | before | 274 | 27 (9.9%) | 1.7× | 1.1 × 10⁻⁶ |
   | after | 101 | 24 (23.8%) | 4.2× | 3.1 × 10⁻¹⁴ |

   The output lost 63% of its rows and kept 24 of those 27. Ranks 1 and 2 both
   sit in that cavity (2/6 and 5/5).

2. **The catalytic motif, as a positive control.** A palm-domain method that
   cannot find the catalytic aspartate triad is not working. The affine version
   never reported it for Caliciviridae at all, and buried it for influenza at
   rank 7 of 7 (score 34.6). After the fix it is Caliciviridae **rank 3 of 8**
   (`A_341–344`, Y-**GDD**, score 62.1) and Orthomyxoviridae **rank 2 of 9**
   (`C_443–446`, S-**SDD**, score 47.6), over a wider score spread in both.

   The influenza comparison is against the run `ab6f447` actually displaced —
   consensus 198 / conserved 316 / 7 regions, 2026-12-04 17:32 — not against the
   earlier contaminated 198 / 314 / 8 run in which SDD sat at rank 3. Those are
   different runs. `analysis/before_projection_fix/` holds a different family on
   each machine: the influenza state above on the GPU host, the Caliciviridae
   one (350 / 274 / 3) in the local checkout.

**What this means for B1.** Site-B is largely a *thumb* site and this is a
palm-domain method, and the loss happens in two distinct stages that must not be
collapsed into one. Of the 25 contacts, **22 fall inside the pool's span**
(93–446) but only **8 are in the pool itself** — the other 14 (323–326, 352–354,
357, 406, 411, 414, 419, 439, 443) are residues no consensus pocket ever covered.
So the window is not the binding constraint; the sparseness of the consensus set
is. The withdrawn result read a palm-edge coincidence as recovery of a thumb
pocket. B1 therefore needs a family whose ground-truth site
is genuinely in the palm, which is what priority 1 below already is. Until one
of those runs, **allopalm has no validated site-recovery claim** — and the one
held-out test run since, influenza against `IAV_5Hook`, is negative (below).

**Targets to run.** Ranked by strength of ground truth:

| Priority | Family to run | Ground truth | Why |
|---|---|---|---|
| 1 | **Flaviviridae / Hepacivirus** | HCV Palm I + Palm II, 21 + 24 residues, 5 co-crystals | best-characterised palm site in any virus; two distinct pockets |
| 2 | **Flaviviridae / Flavivirus** | DENV + ZIKV N pocket, 9 structures | tests cross-genus transfer within one family |
| 3 | **Paramyxoviridae / Pneumoviridae** | MeV + NiV ERDRP-0519, RSV compound-22 | genuine palm-subdomain pockets, recent cryo-EM |
| 4 | **Picornaviridae** | CVB3 template channel, polio Interface I | weaker: part kinetic-only |
| 5 | Coronaviridae | nsp12 NiRAN–palm interface, 3 residues | thin ground truth |
| 0 | **Caliciviridae** | Site-B, but only 8 of 25 contacts are in the palm window | re-run: the published result was withdrawn 2026-12-04, and Site-B may simply be out of scope for a palm method |

### B1 as it stands for Orthomyxoviridae — one held-out test, negative

This section previously read *"Orthomyxoviridae is not a benchmark target"*. The
premise was right and the conclusion was wrong, so both are kept here.

The premise still holds: **our own curated table has no residue-level allosteric
site for influenza polymerase.** `RdRp_allosteric_sites.csv` carries exactly one
influenza row — a PA-surface svRNA channel, medium confidence, residues from
paper text (Lys328, Lys539, Arg566), no PDB — and
`RdRp_allosteric_site_residues.csv` has **zero** influenza rows out of 841.

What does not follow is that influenza cannot be scored, because a residue-level
site exists **outside** that table. An external RdRp allostery benchmark
(2026-12, `~/.gemini/antigravity/scratch/viral_rdrp_allostery/`) defines
`IAV_5Hook`: the 5′-vRNA promoter activation pocket on **PB1**, from `4WSB`
chain B (bat influenza A H17N10, Pflug *et al.*, doi
[10.1038/nature14009](https://doi.org/10.1038/nature14009)), 20 residues, 35.4 Å
from the active site.

**Its numbering frame is ours.** Verified, not assumed: residues 444–446 in that
benchmark's own cleaned coordinates are SER-ASP-ASP, so its motif C sits exactly
where `reference.anchor_resnum: 444` puts ours. Both are standard influenza PB1
numbering, so the two can be compared with no conversion, despite 7QTL and 4WSB
being different strains.

Scored against the current run (126-residue pool spanning 163–566, 9 regions,
28 residues):

| | n | value |
|---|---|---|
| ground-truth residues | 20 | 30, 32, 33, 34, 37, 38, 188, 190, 200, 201, 203, 238, 354, 355, 356, 358, 365, 382, 385, 676 |
| inside the pool's 163–566 span | 13 | 188, 190, 200, 201, 203, 238, 354, 355, 356, 358, 365, 382, 385 |
| inside the pool itself (K) | 5 | 354, 355, 356, 382, 385 |
| **hit by any of the 9 regions** | **0** | **P(X ≥ 0) = 1.0** |

**Zero.** Not one of the 20 contacts is in a ranked region, and the three
best-scoring regions (`C_481`, `C_443–446`, `C_491–494`) are nowhere near them.

**How much this counts against the method.** Less than the bare number suggests,
and this must be stated rather than used as an excuse. The 5′ hook is an
**RNA-binding activation interface** — in `4WSB` the bound partner is chain V,
a 16-mer vRNA promoter, not a small molecule — while allopalm selects for
fpocket + P2Rank **druggable cavities**. Failing to rank an RNA-binding surface
is close to in-scope behaviour. It is nevertheless the first held-out
ground-truth comparison this project has run, the first that could not have been
tuned on, and it is negative. Recorded as such.

⚠ **Before importing anything else from that benchmark, audit it.** Its own
Caliciviridae entry is labelled *"Site-B Thumb Pocket (PPNDS)"* on PDB `4LQ9`,
but `4LQ9` contains `21D` (naphthalene-1,5-disulfonic acid) — that is **NAF2**,
not PPNDS; PPNDS is `20V`, in `4LQ3`. Its two `21D` copies also sit in **two
different pockets** (PDBe ARPEGGIO `bm1`: 29, 170, 415, 418–420, 434, 436–437,
440, 506; `bm2`: 67, 171–172, 175, 181, 183) and its 20-residue target merges
both, so a predictor scores a hit on either. That entry shares only 4 of 20
residues with our own `4LQ3` contact set. `IAV_5Hook` was checked individually
against the deposited structure and holds up; the rest of its roster has not been.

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
