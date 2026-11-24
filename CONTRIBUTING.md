# Contributing

Bug reports and pull requests are welcome.

## Running the tests

```bash
pip install -e .
python -m unittest discover -t . -s tests
```

They need no network and no external tools: everything that would reach NCBI,
PDBe, RCSB or a GPU host is faked. The suite should stay that way — a test that
needs the internet is a test that fails in CI and on a plane.

## What a change should come with

- **A test that fails without it.** Name it after the behaviour, not the
  function: `test_a_short_gpu_list_never_skips_a_shard`, not `test_gpus`.
- **Numbers that are measured, not assumed.** Length ranges, record counts and
  identity thresholds in `src/virus_allostery/data/families.yaml` are marked
  verified or `UNVERIFIED` for a reason. If you add one, say where it came from
  and when you counted it.
- **No family-specific branching in `src/`.** Everything a family needs belongs
  in its YAML config or the preset table.

## Adding a viral family

You do not need to change any code: see
[Adding a new viral family](README.md#adding-a-new-viral-family). If a family
needs a preset that is not in the table yet, add it there with its provenance
line.

## Style

The code aims to be readable by someone who knows the biology but not this
codebase. Comments explain *why*, especially where a simpler-looking
alternative is wrong — several of them record bugs that were actually hit.
