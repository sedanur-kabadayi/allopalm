#!/usr/bin/env python3
"""Scaffold a config for a new viral family from the preset table.

    python scripts/new_family.py --family Flaviviridae
    python scripts/new_family.py --list
    python scripts/new_family.py --family Picornaviridae --out config/picorna.yaml

What it fills in comes from ``src/virus_allostery/data/families.yaml``: the
catalytic motif, the partner architecture, the annotation keywords, and the
Serratus alignment to read the sOTU ids from.

What it deliberately leaves blank is the numbering frame --
``reference.anchor_resnum`` and ``reference.sanity_check``. Those are
literature values, and a plausible-looking wrong number there shifts every
residue downstream in silence. The generated config therefore **fails
validation until you fill them in**, which is the intended behaviour: run
``--dry-run`` and it will tell you exactly what is missing.

Everything written is a starting point to review, not an answer.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path
from typing import List, Optional

SRC = Path(__file__).resolve().parent.parent / "src"
if SRC.is_dir() and str(SRC) not in sys.path:
    sys.path.insert(0, str(SRC))

from virus_allostery.errors import PipelineError                   # noqa: E402
from virus_allostery.family_presets import (LARGE_FAMILY,          # noqa: E402
                                            get_preset, list_families,
                                            metadata)
from virus_allostery.ncbi import build_query                       # noqa: E402
from virus_allostery.serratus import RELEASE, msa_path             # noqa: E402
from virus_allostery.util import configure_logging, get_logger     # noqa: E402

log = get_logger("new_family")

TEMPLATE = """\
# {family} -- scaffolded by scripts/new_family.py
#
# WHAT IS FILLED IN, AND HOW FAR TO TRUST IT
#   verified from the Serratus {release} alignments:
#     reference.anchor_motif   {motif_provenance}
#     taxon.palmdb_filter.serratus_msa ({n_sotus} sOTUs)
#   from the literature, NOT verified -- check these against NCBI before a run:
#     taxon.length_range, hit_selection.length_range, every partner length_range
#     and copies, and all require_annotation_any keyword lists.
#
# WHAT YOU MUST STILL SUPPLY
#   reference.structure, reference.anchor_resnum, reference.sanity_check
#   (species_string and palmcore_id default to 'auto' and are derived)
#   The config fails validation until the last two are set. That is deliberate.

run_name: {run_name}

taxon:
  name: {family}

  palmdb_filter:
    # sOTU ids are read from the Serratus alignment's headers. No hand-made list.
    serratus_msa: {msa}
    label_sotu_tsv: data/palmdb/label_sotu.tsv
    # Written by: python scripts/fetch_palmdb.py --palmcores --config <this file>
    palmcore_fasta: data/palmdb/palmcore_{slug}.faa
    # Optional cross-check of those ids against PalmDB's own family labels.
    # taxonomy_tsv: data/palmdb/u_tax.tsv
    # taxonomy_check: warn

  # Built by ncbi.build_query: each name is matched as a protein name OR in the
  # record title (influenza PB1 is named "polymerase PB1", which the exact
  # protein-name phrase "PB1" misses). A query over the record limit is sampled
  # by genus automatically; set this to 'auto' to rebuild it from
  # hit_selection.require_annotation_any.
  ncbi_query: >-
    {ncbi_query}
  reference_fasta: data/ncbi/{slug}_rdrp.faa
  length_range: [{lo}, {hi}]        # UNVERIFIED
{extraction_block}
reference:
  # ---- fill these in -------------------------------------------------------
  structure: TODO_PDB_ID
  chain: A
  # 'auto': step 002 picks the polymerase most similar to `structure`, and the
  # palmcore matched to it. What it chose, and why, is written to
  # results/<run>/s002_rdrp/reference_resolved.json. Pin either by setting
  # species_string / rdrp_accession / palmcore_id here; a pinned value wins.
  species_string: auto
  palmcore_id: auto
  # min_structure_identity: 0.90    # best match below this is an error

  anchor_motif: {motif}             # verified: {motif_provenance}
  # anchor_resnum is the residue number of the motif's FIRST character, in the
  # same numbering as reference_fasta. Read it off your reference sequence and
  # confirm it against the literature.
  # anchor_resnum: TODO
  # A second, independent residue. The derived frame is checked against it and
  # the run aborts if they disagree. Do not skip it.
  # sanity_check: {{resnum: TODO, residue: TODO}}
  # If the motif occurs more than once, say which one is catalytic:
  # anchor_occurrence: 1
  # --------------------------------------------------------------------------

complex:
  layout: {layout}
  core_position: last
  partners:{partners_inline}{partners_block}

search:
  engine: mmseqs2
{database_lines}  sensitivity: 7.5
  max_seqs: 1000
  evalue: 1.0e-10

hit_selection:
  min_identity_pct: 30
  min_query_coverage_pct: 70
  max_evalue: 1.0e-20
  length_range: [{lo}, {hi}]        # UNVERIFIED
{extract_lines}  require_annotation_any: {annotations}
  exclude_annotation_any: ["partial", "hypothetical", "putative"]
  annotation_fallback: true
  dedupe: {{by: taxid, identity_threshold: 0.98, keep: longest}}
  max_per_taxid: 1
  min_selected: 1

pockets:
  detectors: [fpocket, p2rank]
  consensus_min_overlap: 0.30
  min_probability: 0.30
  p2rank_model: alphafold

conservation:
  aligner: mafft
  mafft_args: "--auto"
  pairwise_aligner: biopython
  coverage_denominator: fixed

ranking:
  # Fitted to the coronavirus run. They WILL need re-tuning for {family}.
  min_rdrp_pct: 30
  min_palm_pct: 12
  min_avg_conservation: 80
  max_gap: 8
  weights: {{avg_rdrp: 1, avg_palm: 2, avg_cons: 1}}

frustration:
  csv: data/frustration/{slug}_palmcore.csv
  min_identity_pct: 90
  min_highly_frustrated_pct: 50
  min_coverage_pct: 50
  flag_universal: true
  index_direction: lower_is_more_frustrated

external:
  colabfold: {{mode: submit}}
  fpocket: {{mode: run}}
  p2rank: {{mode: run}}
"""

PARTNER_BLOCK = """
    - name: {name}
      copies: {copies}
      retrieval: mmseqs2
      query_fasta: data/queries/{slug}_{name_lc}.faa   # YOU must supply this
      length_range: {length_range}          # UNVERIFIED
      require_annotation_any: {annotations}{pair_by}"""


def render(preset, msa: str, run_name: str, year: str) -> str:
    slug = preset.name.lower()
    lo, hi = (preset.length_range or [400, 1200])[:2]

    if preset.partners:
        blocks = ""
        for partner in preset.partners:
            pair_by = ""
            if preset.layout == "segmented":
                keys = partner.get("pair_by", ["organism", "strain", "taxid"])
                pair_by = f"\n      pair_by: {list(keys)}"
            blocks += PARTNER_BLOCK.format(
                name=partner["name"], copies=partner.get("copies", 1),
                slug=slug, name_lc=str(partner["name"]).lower(),
                length_range=list(partner.get("length_range", [50, 1500])),
                annotations=list(partner.get("require_annotation_any", [])),
                pair_by=pair_by)
        partners_inline, partners_block = "", blocks
    else:
        partners_inline = " []   # monomeric: steps 006 and 007 build a single chain"
        partners_block = ""

    if preset.partners:
        database_lines = f"  database: data/db/{slug}_nr\n"
        if preset.source_names:
            source_query = build_query(preset.name, preset.source_names, None,
                                       extra=preset.source_filter)
            database_lines += (
                "  # The records that CONTAIN the polymerase: partners are looked for\n"
                "  # inside them. Restricted (RefSeq), because the unrestricted query\n"
                "  # matches millions of near-identical genomes.\n"
                f"  ncbi_query: >-\n    {source_query}\n")
    else:
        database_lines = ("  # no database: steps 003-005 feed only partner retrieval and are\n"
                          "  # skipped for a family without partners\n")

    if preset.source_names:
        extract_lines = ("  # The targets are polyproteins, so the length bound applies to the\n"
                         "  # aligned region (the polymerase) and not to the whole record.\n"
                         "  extract_aligned_region: true\n")
        annotations = list(preset.require_annotation_any) + ["polyprotein"]
    else:
        extract_lines = ""
        annotations = list(preset.require_annotation_any)

    q_lo, q_hi = lo, hi                      # the standalone records' bounds
    extraction_block = ""
    x = preset.extraction
    if x:
        xlo, xhi = x["length_range"]
        if x.get("combine", "add") == "only":
            lo, hi = xlo, xhi
        else:
            lo, hi = min(lo, xlo), max(hi, xhi)
        terms = " OR ".join(f'"{n}"[Protein Name]' for n in x["names"])
        extra = "srcdb_refseq[Properties]" if x.get("refseq_only") else ""
        query = f'"{preset.name}"[Organism] AND ({terms})' + (f" AND ({extra})" if extra else "")
        meas = x.get("measured") or {}
        notes = [
            "# Cut the polymerase out of annotated polyproteins and add it to the",
            "# reference set. What is cut is the CDD catalytic core domain, which is",
            "# SHORTER than the mature chain; every record's source is in the audit.",
        ]
        if meas:
            notes.append(f"# Measured {meas['counted']}: RefSeq gives {meas['refseq_kept']} of "
                         f"{meas['refseq_records']} polymerases; "
                         f"{meas['full_length_with_core']} of {meas['full_length_records']} "
                         f"near-full-length GenBank records carry the annotation.")
        if x.get("refseq_only"):
            notes.append("# RefSeq only, because the unrestricted query matches "
                         f"{meas.get('genbank_total', 'a great many'):,} records. "
                         "Drop the filter and raise max_records for more.")
        if x.get("combine") == "only":
            notes.append("# combine: only -- " + " ".join(str(x.get("combine_reason", "")).split()))
        block = "\n".join("  " + n for n in notes)
        extraction_block = (
            f"\n{block}\n"
            "  polyprotein_extraction:\n"
            f"    query: >-\n      {query}\n"
            f"    prefer: {x.get('prefer', 'core')}\n"
            f"    combine: {x.get('combine', 'add')}\n"
            f"    length_range: {list(x['length_range'])}\n"
            f"    min_motifs: {x.get('min_motifs', 3)}\n"
            + (f"    margin: {list(x['margin'])}   # [N-terminal, C-terminal] aa added around the domain\n"
               if x.get("margin") else "")
            +
            "    max_records: 5000\n")

    return TEMPLATE.format(
        extraction_block=extraction_block, q_lo=q_lo, q_hi=q_hi,
        ncbi_query=build_query(preset.name, [preset.rdrp_name, "RNA-dependent RNA polymerase"],
                               [q_lo, q_hi]),
        database_lines=database_lines, extract_lines=extract_lines,
        family=preset.name, run_name=run_name, slug=slug, msa=msa,
        rdrp_name=preset.rdrp_name, motif=preset.anchor_motif,
        motif_provenance=preset.provenance or "not recorded",
        n_sotus=preset.n_sotus if preset.n_sotus is not None else "?",
        layout=preset.layout, lo=lo, hi=hi,
        annotations=annotations,
        partners_inline=partners_inline, partners_block=partners_block,
        release=RELEASE, year=year)


def main(argv: Optional[List[str]] = None) -> int:
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--family", help="family name, e.g. Flaviviridae")
    parser.add_argument("--list", action="store_true", help="list known families")
    parser.add_argument("--out", type=Path, help="output path (default config/<family>.yaml)")
    parser.add_argument("--serratus-dir", type=Path, default=Path("data/serratus"))
    parser.add_argument("--run-name", help="default <family>_<year>")
    parser.add_argument("--year", default="2026")
    parser.add_argument("--force", action="store_true",
                        help="write even for a family marked unsupported, or overwrite")
    args = parser.parse_args(argv)

    import logging
    configure_logging(logging.INFO)

    if args.list:
        meta = metadata()
        print(f"presets from Serratus {meta.get('serratus_release', '?')} / "
              f"PalmDB {meta.get('palmdb_release', '?')}\n")
        print(f"{'family':<20}{'clade in tarball':<22}{'sOTUs':>7}  motif")
        print("-" * 64)
        for name in list_families():
            p = get_preset(name)
            clade = p.serratus_clade or "(no alignment)"
            mark = " *" if p.renamed else ""
            flag = "" if p.supported else "   [unsupported]"
            print(f"{name:<20}{clade + mark:<22}"
                  f"{p.n_sotus if p.n_sotus is not None else '?':>7}  {p.anchor_motif}{flag}")
        print("\n* the 2021 tarball uses a different name for this clade")
        return 0

    if not args.family:
        parser.error("--family is required (or --list)")

    preset = get_preset(args.family)
    run_name = args.run_name or f"{preset.name.lower()}_{args.year}"
    out = args.out or Path("config") / f"{preset.name.lower()}.yaml"

    warnings = preset.warnings()
    if warnings:
        print()
        for w in warnings:
            print(f"  WARNING  {w}\n")

    if not preset.supported and not args.force:
        print(f"refusing to scaffold {preset.name}: it is marked unsupported "
              "above. Use --force if you still want the file.", file=sys.stderr)
        return 1

    if preset.has_alignment:
        msa = msa_path(args.serratus_dir, preset.serratus_clade)
        if not Path(msa).exists():
            log.warning("%s does not exist yet. Fetch it with: "
                        "python scripts/fetch_serratus_trees.py", msa)
        msa_value = str(msa)
    else:
        msa_value = ("TODO -- no Serratus alignment for this clade; "
                     "supply sotu_ids_file instead")

    if out.exists() and not args.force:
        print(f"refusing to overwrite {out} (use --force)", file=sys.stderr)
        return 1
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(render(preset, msa_value, run_name, args.year))

    print(f"wrote {out}")
    print("\nbefore this will run, fill in:")
    print("  reference.structure          a PDB id for the family")
    print("  (species_string and palmcore_id are 'auto': step 002 chooses them)")
    print("  reference.anchor_resnum      the motif's first residue number")
    print("  reference.sanity_check       an independent residue to verify the frame")
    print(f"\nthen check it with:\n  python run_pipeline.py --config {out} --dry-run")
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except PipelineError as err:
        print(f"\nerror: {err}\n", file=sys.stderr)
        sys.exit(1)
