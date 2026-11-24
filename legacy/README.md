# The original twelve steps

These are the scripts this pipeline was refactored from: mixed shell and Python
notes, one file per step, written against *Coronaviridae* and run by hand in
order. They are kept because they are the provenance of every rule in `src/` —
each step module's docstring says which of these it was ported from, and what
was deliberately changed.

They are **not** runnable as they stand: paths, the family and the reference
sequences are hard-coded, and several steps expect files a previous step left in
the working directory. Use `allopalm` instead; see the repository README.

What changed, and the bugs found while porting, is written up in
[What changed from the original twelve steps](../README.md#what-changed-from-the-original-twelve-steps).
