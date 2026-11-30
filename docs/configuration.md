# Configuration reference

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

[← back to the README](../README.md)
