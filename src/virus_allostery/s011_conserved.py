"""s011 - Conserved pocket residues.

Ported from ``011. Conserved pocket residues``, which could not run on its own:
it referenced ``consensus_rdrp`` and ``consensus_palm`` as globals left behind
by step 010 and used ``csv`` without importing it.  It reads s010's table now.

Four hardcoded values became config:

* ``REF_MID = "YP_009725307.1"``  -> ``reference.rdrp_accession``, or resolved
  from ``reference.species_string`` matched in full.
* ``REF_SOTU = "u944"``           -> ``reference.palmcore_id``.
* ``PALM_RDRP_START = 465``       -> read from step 009's residue mapping.
* ``N_RDRP`` / ``N_PALM``         -> counted, with the denominator chosen by
  ``conservation.coverage_denominator``.

That last one is a real choice rather than a bug fix, so the default preserves
the original behaviour.  ``fixed`` divides by every structure of that set that
entered the pipeline -- a structure that yielded no consensus pocket counts as
a structure where the residue is not pocket-lining.  ``covering`` divides by
the structures that produced at least one consensus pocket, which is the right
denominator if those structures are missing data (a failed prediction) rather
than genuine negatives.

**The counting space changed (2026-12).**  This step used to intersect the two
model sets in residue-number space, after step 010 had projected the palmcore
numbers with an affine shift.  That shift is exact only for a palmcore that
aligns to its polymerase in one ungapped block, and 102 of 199 Caliciviridae
pairs do not, so ``set(rdrp_counts) & set(palm_counts)`` was intersecting
integers that named different residues.  Counting now happens in **alignment
columns** -- each model's residues go into the column space of the MSA that
model belongs to -- and the two column spaces are joined by the single
reference bridge in ``reference_bridge``.  Residue numbers are produced only
at the end, from the reference polymerase's frame.

Two consequences worth stating plainly, because they make the output smaller:

* A palm column with no polymerase counterpart is dropped and listed in
  ``unmapped_pocket_residues.csv`` with a reason.  It used to be given a
  fabricated counterpart by the affine formula.
* A residue whose conservation could not be read on one side is dropped as
  well.  It used to be written with ``0.0`` conservation on that side, which
  halved its ``avg_seq_conservation`` and then silently failed step 012's
  ``min_avg_conservation`` -- a filter rejecting rows for missing data while
  reporting them as low-conservation.
"""

from __future__ import annotations

from collections import Counter
from pathlib import Path
from typing import Dict, List, Optional, Set

from .errors import PipelineError, ValidationError
from .msa import Alignment, ColumnStats
from .reference import frame_from_config, pick_reference
from .reference_bridge import build_bridge
from .reference_resolve import apply_resolved_frame
from .reference_resolve import effective_reference
from .stepbase import StepPlan, StepResult, main_for
from .steps import step_by_number
from .util import FastaRecord, get_logger, pct, read_table, write_table

SPEC = step_by_number(11)
log = get_logger(SPEC.module)

IN_CONSENSUS = "consensus_pockets.csv"
IN_MAPPING = "palmcore_rdrp_mapping.csv"
IN_RDRP_MSA = "rdrp_msa.fasta"
IN_PALM_MSA = "palmcore_msa.fasta"
IN_BLOCKS = "pairwise_blocks.csv"

OUT_CSV = "consensus_pocket_residues.csv"
OUT_UNMAPPED = "unmapped_pocket_residues.csv"
OUT_BRIDGE = "reference_bridge.csv"

FIELDS = [
    "rdrp_residue", "resnum", "amino_acid",
    "rdrp_pocket_freq", "rdrp_pocket_pct",
    "palmcore_pocket_freq", "palmcore_pocket_pct",
    "rdrp_seq_conservation", "rdrp_coverage",
    "palmcore_seq_conservation", "palmcore_coverage",
    "palmcore_column", "avg_seq_conservation",
    # provenance: every number above is reachable from these
    "rdrp_column", "reference_position", "reference_aa",
]

UNMAPPED_FIELDS = ["model_set", "model_id", "item", "value", "reason"]

# The bridge itself, written out so step 013 reads it instead of
# rebuilding it: one source of truth for "which polymerase residue is
# this palmcore column?", where there used to be three affine copies.
BRIDGE_FIELDS = ["palm_column", "rdrp_column", "reference_position",
                 "resnum", "reference_aa"]

# Why a pocket residue did not reach the output. Each is a real loss, not a
# rounding detail, so each is written out rather than counted and forgotten.
REASONS = {
    "model_not_in_msa":
        "the model has consensus pockets but no row in its MSA",
    "residue_beyond_sequence":
        "the residue number is past the end of that model's sequence",
    "palm_column_not_bridged":
        "no polymerase counterpart: the reference palmcore is gapped there, or "
        "the pairwise alignment left that position unmatched",
    "no_reference_residue":
        "the reference polymerase is gapped at that alignment column, so the "
        "column has no residue number",
    "one_set_only":
        "pocket-lining in only one of the two model sets",
}


def plan(config, paths) -> StepPlan:
    step_dir = paths.step_dir(SPEC.number, create=False)
    return StepPlan(
        inputs=[paths.step_dir(10, create=False) / IN_CONSENSUS,
                paths.step_dir(2, create=False) / IN_MAPPING,
                paths.step_dir(9, create=False) / IN_RDRP_MSA,
                paths.step_dir(9, create=False) / IN_PALM_MSA,
                paths.step_dir(9, create=False) / IN_BLOCKS],
        outputs=[step_dir / OUT_CSV, step_dir / OUT_UNMAPPED,
                 step_dir / OUT_BRIDGE],
        parameters={
            "coverage_denominator": config.get("conservation.coverage_denominator",
                                               "fixed"),
            # see s010: bumped when the counting space changes, so --resume
            # cannot serve a table built by the affine version.
            "counting_space": "alignment_columns_v2",
            "reference": {
                "species_string": config.get("reference.species_string", None),
                "rdrp_accession": config.get("reference.rdrp_accession", None),
                "palmcore_id": config.get("reference.palmcore_id", None),
                "structure": config.get("reference.structure", None),
                "anchor_motif": config.get("reference.anchor_motif", None),
                "anchor_resnum": config.get("reference.anchor_resnum", None),
            },
        },
    )


def reference_records(mapping_rows: List[Dict]) -> List[FastaRecord]:
    """Full-length polymerases as FASTA records carrying their organism.

    The MSA headers are bare accessions, so the species string is matched
    against the mapping table, which kept the organism from the search.
    """
    records: Dict[str, FastaRecord] = {}
    for row in mapping_rows:
        accession = (row.get("matched_id") or "").strip()
        sequence = (row.get("full_rdrp_seq") or "").strip()
        if not accession or not sequence or accession in records:
            continue
        organism = (row.get("organism") or "").strip()
        annotation = (row.get("annotation") or "").strip()
        description = f"{annotation} [{organism}]" if organism else annotation
        records[accession] = FastaRecord(id=accession, description=description,
                                         seq=sequence)
    return list(records.values())


def _reject_projected_table(rows: List[Dict], path: Path) -> None:
    """Refuse an s010 table from before the counting space changed.

    Step 010 used to write palmcore residues already projected into polymerase
    numbering; such a table has no ``space`` column.  Reading one here would
    treat projected numbers as model-local positions -- wrong, and silently so.
    Five bugs in this pipeline have now been a fresh step reading a stale
    artefact, so this one is checked rather than assumed.
    """
    if rows and "space" not in rows[0]:
        raise ValidationError(
            f"{path.name} was written by a version of step 010 that projected "
            "palmcore residues into polymerase numbering with an affine offset. "
            "Step 011 counts in alignment columns now and needs each model's own "
            "numbering. Re-run step 010 with `--from 10` and no --resume."
        )


def pocket_columns(rows: List[Dict], model_set: str, alignment,
                   unmapped: List[Dict]) -> "tuple[Counter, Set[str]]":
    """How many structures of this set show each **alignment column** in a pocket.

    A model's residue number is its 1-based position in the sequence the MSA
    holds for that model, so the column is a lookup and not a projection.  That
    identity is not an assumption: ``tests/test_reference_bridge.py`` checks it
    against fpocket's own RESNAME for every pocket residue of a run.

    A column is counted once per structure however many of its pockets cover it.
    """
    counts: Counter = Counter()
    models: Set[str] = set()
    per_model: Dict[str, Set[int]] = {}
    for row in rows:
        if row.get("model_set") != model_set:
            continue
        model_id = row.get("model_id", "")
        residues = {int(r) for r in (row.get("residues") or "").split() if r.isdigit()}
        per_model.setdefault(model_id, set()).update(residues)

    for model_id, residues in sorted(per_model.items()):
        if model_id not in alignment.seqs:
            unmapped.append({"model_set": model_set, "model_id": model_id,
                             "item": "model", "value": len(residues),
                             "reason": "model_not_in_msa"})
            continue
        position_to_column = alignment.position_to_column(model_id)
        models.add(model_id)
        columns: Set[int] = set()
        for resnum in sorted(residues):
            column = position_to_column.get(resnum)
            if column is None:
                unmapped.append({"model_set": model_set, "model_id": model_id,
                                 "item": "resnum", "value": resnum,
                                 "reason": "residue_beyond_sequence"})
                continue
            columns.add(column)
        counts.update(columns)
    return counts, models


def bridge_palm_columns(palm_counts: Counter, bridge,
                        unmapped: List[Dict]) -> Counter:
    """Palm-MSA columns -> rdrp-MSA columns, through the reference pair.

    A column the bridge does not reach is dropped and recorded.  The affine
    formula this replaced reached every column, including the ones the pairwise
    aligner had declined to match.
    """
    out: Counter = Counter()
    for palm_column, count in palm_counts.items():
        rdrp_column = bridge.rdrp_column_for_palm(palm_column)
        if rdrp_column is None:
            unmapped.append({"model_set": "palmcore", "model_id": "",
                             "item": "palm_column", "value": palm_column,
                             "reason": "palm_column_not_bridged"})
            continue
        out[rdrp_column] = count
    return out


def core_chain(paths, model_set: str = "complex", default: str = "A") -> str:
    """The chain letter the polymerase occupies, from step 007's chain map.

    This used to be a hard-coded ``D``, which was the chain nsp12 happened to
    get in the four-chain coronavirus complex. A monomeric family's polymerase
    is chain A, so every residue label in the output named a chain that did not
    exist in the model.
    """
    chainmap_path = paths.step_dir(7, create=False) / "chain_map.tsv"
    if chainmap_path.exists():
        chains = {row.get("core_chain") for row in read_table(chainmap_path)
                  if row.get("model_set") == model_set and row.get("core_chain")}
        if len(chains) == 1:
            return chains.pop()
        if chains:
            log.warning("the %s models do not agree on which chain the polymerase "
                        "is (%s); labelling residues with %r",
                        model_set, ", ".join(sorted(chains)), default)
    return default


def _structure_totals(config, paths, model_set: str, covering: int) -> int:
    """Denominator for the pocket-frequency percentages."""
    mode = str(config.get("conservation.coverage_denominator", "fixed"))
    if mode == "covering":
        return covering
    chainmap_path = paths.step_dir(7, create=False) / "chain_map.tsv"
    if chainmap_path.exists():
        total = sum(1 for row in read_table(chainmap_path)
                    if row.get("model_set") == model_set)
        if total:
            return total
    return covering


def run(config, paths) -> StepResult:
    step_dir = paths.step_dir(SPEC.number)
    consensus_path = paths.step_dir(10, create=False) / IN_CONSENSUS
    mapping_path = paths.step_dir(2, create=False) / IN_MAPPING
    rdrp_msa_path = paths.step_dir(9, create=False) / IN_RDRP_MSA
    palm_msa_path = paths.step_dir(9, create=False) / IN_PALM_MSA
    blocks_path = paths.step_dir(9, create=False) / IN_BLOCKS
    for path in (consensus_path, mapping_path,
                 rdrp_msa_path, palm_msa_path, blocks_path):
        if not path.exists():
            raise PipelineError(f"s011 needs an earlier step's output: {path}")

    consensus_rows = read_table(consensus_path)
    mapping_rows = read_table(mapping_path)
    _reject_projected_table(consensus_rows, consensus_path)

    # -- the alignments and the reference, before anything is counted -------
    rdrp_alignment = Alignment.load(rdrp_msa_path)
    palm_alignment = Alignment.load(palm_msa_path)

    accession, palm_reference_id = effective_reference(config, paths)
    reference = pick_reference(reference_records(mapping_rows), config,
                               accession=accession)
    log.info("reference polymerase: %s", reference.id)
    if reference.id not in rdrp_alignment.seqs:
        raise ValidationError(
            f"reference {reference.id} is not in {rdrp_msa_path.name}; the MSA "
            "and the mapping table disagree about which polymerases are included"
        )
    apply_resolved_frame(config, paths)
    frame = frame_from_config(reference.seq, config, source_id=reference.id)

    aligned_reference = rdrp_alignment.ungapped(reference.id)
    if aligned_reference != reference.seq.upper():
        raise ValidationError(
            f"the aligned copy of {reference.id} does not match its unaligned "
            f"sequence ({len(aligned_reference)} vs {len(reference.seq)} aa after "
            "removing gaps). The MSA and the mapping table are out of step."
        )

    if not palm_reference_id:
        raise ValidationError(
            "no reference palmcore: set reference.palmcore_id, or leave it as "
            "'auto' and let step 002 choose it"
        )
    if palm_reference_id not in palm_alignment.seqs:
        raise ValidationError(
            f"reference.palmcore_id {palm_reference_id!r} is not in "
            f"{palm_msa_path.name} ({len(palm_alignment)} sequences)"
        )

    bridge = build_bridge(palm_alignment=palm_alignment,
                          rdrp_alignment=rdrp_alignment,
                          blocks_path=blocks_path,
                          palm_reference_id=palm_reference_id,
                          rdrp_reference_id=reference.id)

    # -- count in each set's own column space, then join --------------------
    unmapped: List[Dict] = []
    rdrp_counts, rdrp_models = pocket_columns(consensus_rows, "complex",
                                              rdrp_alignment, unmapped)
    palm_raw, palm_models = pocket_columns(consensus_rows, "palmcore",
                                           palm_alignment, unmapped)
    if not rdrp_counts or not palm_raw:
        raise ValidationError(
            "consensus pockets are missing for one of the two model sets "
            f"(complex: {len(rdrp_models)} structures, "
            f"palmcore: {len(palm_models)} structures). "
            "Step 011 intersects the two, so both are required."
        )
    palm_counts = bridge_palm_columns(palm_raw, bridge, unmapped)
    log.info("pocket columns: complex %d, palmcore %d (%d of them bridged)",
             len(rdrp_counts), len(palm_raw), len(palm_counts))

    common = set(rdrp_counts) & set(palm_counts)
    for column in sorted(set(rdrp_counts) ^ set(palm_counts)):
        unmapped.append({
            "model_set": "complex" if column in rdrp_counts else "palmcore",
            "model_id": "", "item": "rdrp_column", "value": column,
            "reason": "one_set_only"})
    if not common:
        raise ValidationError(
            "no alignment column is pocket-lining in both the complex and the "
            "palmcore models. The reference bridge covers "
            f"{bridge.n_bridged} of {bridge.n_reference_core_positions} reference "
            "palmcore positions; check that step 009 aligned the reference pair."
        )
    log.info("%d alignment column(s) pocket-lining in both model sets", len(common))

    n_rdrp = _structure_totals(config, paths, "complex", len(rdrp_models))
    n_palm = _structure_totals(config, paths, "palmcore", len(palm_models))
    log.info("denominators (%s): complex %d, palmcore %d",
             config.get("conservation.coverage_denominator", "fixed"), n_rdrp, n_palm)
    if n_palm > len(palm_models):
        log.info("%d of %d palmcore structures produced no consensus pocket; with "
                 "coverage_denominator 'fixed' they count as negatives",
                 n_palm - len(palm_models), n_palm)

    # -- name the columns, in the reference polymerase's own numbering ------
    rdrp_stats = rdrp_alignment.all_column_stats()
    palm_stats = palm_alignment.all_column_stats()
    reference_column_to_position = {
        column: position
        for position, column in rdrp_alignment.position_to_column(reference.id).items()
    }

    bridge_rows = []
    for palm_column, rdrp_column in sorted(bridge.palm_to_rdrp.items()):
        position = reference_column_to_position.get(rdrp_column)
        bridge_rows.append({
            "palm_column": palm_column,
            "rdrp_column": rdrp_column,
            "reference_position": position if position is not None else "",
            "resnum": frame.resnum(position - 1) if position is not None else "",
            "reference_aa": reference.seq[position - 1].upper() if position is not None else "",
        })

    chain = core_chain(paths)
    results: List[Dict] = []
    for column in sorted(common):
        position = reference_column_to_position.get(column)
        if position is None:
            unmapped.append({"model_set": "both", "model_id": "",
                             "item": "rdrp_column", "value": column,
                             "reason": "no_reference_residue"})
            continue
        resnum = frame.resnum(position - 1)
        palm_column = bridge.rdrp_to_palm.get(column)

        stats = rdrp_stats[column]
        rdrp_conservation, amino_acid, rdrp_coverage = (
            stats.identity_pct, stats.consensus, stats.coverage)
        palm_stat = palm_stats[palm_column]
        palm_conservation, palm_coverage = palm_stat.identity_pct, palm_stat.coverage

        results.append({
            "rdrp_residue": f"{chain}_{resnum}",
            "resnum": resnum,
            "amino_acid": amino_acid,
            "rdrp_pocket_freq": rdrp_counts[column],
            "rdrp_pocket_pct": pct(rdrp_counts[column], n_rdrp),
            "palmcore_pocket_freq": palm_counts[column],
            "palmcore_pocket_pct": pct(palm_counts[column], n_palm),
            "rdrp_seq_conservation": rdrp_conservation,
            "rdrp_coverage": rdrp_coverage,
            "palmcore_seq_conservation": palm_conservation,
            "palmcore_coverage": palm_coverage,
            "palmcore_column": palm_column,
            "avg_seq_conservation": round((rdrp_conservation + palm_conservation) / 2, 1),
            "rdrp_column": column,
            "reference_position": position,
            "reference_aa": reference.seq[position - 1].upper(),
        })

    if not results:
        raise ValidationError(
            f"{len(common)} column(s) are pocket-lining in both model sets, but "
            "the reference polymerase is gapped at every one of them, so none "
            f"can be given a residue number. See {OUT_UNMAPPED}."
        )

    out_path = write_table(step_dir / OUT_CSV, results, fieldnames=FIELDS)
    unmapped_path = write_table(step_dir / OUT_UNMAPPED, unmapped,
                                fieldnames=UNMAPPED_FIELDS)
    bridge_path = write_table(step_dir / OUT_BRIDGE, bridge_rows,
                              fieldnames=BRIDGE_FIELDS)
    log.info("wrote %d residues to %s", len(results), out_path.name)
    by_reason = Counter(row["reason"] for row in unmapped)
    for reason, n in by_reason.most_common():
        log.info("  not carried through: %d x %s -- %s", n, reason,
                 REASONS.get(reason, ""))

    return StepResult(
        inputs=[consensus_path, mapping_path,
                rdrp_msa_path, palm_msa_path, blocks_path],
        outputs=[out_path, unmapped_path, bridge_path],
        parameters={
            "reference_polymerase": reference.id,
            "reference_palmcore": palm_reference_id,
            "numbering_frame": frame.describe(),
            "reference_bridge": bridge.describe(),
            "counting_space": "alignment_columns_v2",
            "n_rdrp_denominator": n_rdrp,
            "n_palm_denominator": n_palm,
        },
        counts={
            "residues_common": len(results),
            "columns_common": len(common),
            "complex_structures_with_pockets": len(rdrp_models),
            "palmcore_structures_with_pockets": len(palm_models),
            "bridged_reference_positions": bridge.n_bridged,
            "unmapped_items": len(unmapped),
            **{f"unmapped_{k}": v for k, v in sorted(by_reason.items())},
        },
        message=f"{len(results)} residues pocket-lining in both model sets",
    )


main = main_for(SPEC, run)

if __name__ == "__main__":  # pragma: no cover
    main()
