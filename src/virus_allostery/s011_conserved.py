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
"""

from __future__ import annotations

from collections import Counter
from pathlib import Path
from typing import Dict, List, Optional, Set

from .errors import PipelineError, ValidationError
from .msa import Alignment, ColumnStats
from .reference import frame_from_config, pick_reference
from .reference_resolve import apply_resolved_frame
from .reference_resolve import effective_reference
from .stepbase import StepPlan, StepResult, main_for
from .steps import step_by_number
from .util import FastaRecord, get_logger, pct, read_table, write_table

SPEC = step_by_number(11)
log = get_logger(SPEC.module)

IN_CONSENSUS = "consensus_pockets.csv"
IN_MAPPING = "palmcore_rdrp_mapping.csv"
IN_RESIDUE_MAP = "residue_mapping.csv"
IN_RDRP_MSA = "rdrp_msa.fasta"
IN_PALM_MSA = "palmcore_msa.fasta"

OUT_CSV = "consensus_pocket_residues.csv"

FIELDS = [
    "rdrp_residue", "resnum", "amino_acid",
    "rdrp_pocket_freq", "rdrp_pocket_pct",
    "palmcore_pocket_freq", "palmcore_pocket_pct",
    "rdrp_seq_conservation", "rdrp_coverage",
    "palmcore_seq_conservation", "palmcore_coverage",
    "palmcore_column", "avg_seq_conservation",
]


def plan(config, paths) -> StepPlan:
    step_dir = paths.step_dir(SPEC.number, create=False)
    return StepPlan(
        inputs=[paths.step_dir(10, create=False) / IN_CONSENSUS,
                paths.step_dir(2, create=False) / IN_MAPPING,
                paths.step_dir(9, create=False) / IN_RESIDUE_MAP,
                paths.step_dir(9, create=False) / IN_RDRP_MSA,
                paths.step_dir(9, create=False) / IN_PALM_MSA],
        outputs=[step_dir / OUT_CSV],
        parameters={
            "coverage_denominator": config.get("conservation.coverage_denominator",
                                               "fixed"),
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


def pocket_residue_counts(rows: List[Dict], model_set: str) -> "tuple[Counter, Set[str]]":
    """How many structures of this set show each residue in any consensus pocket."""
    counts: Counter = Counter()
    per_model: Dict[str, Set[int]] = {}
    for row in rows:
        if row.get("model_set") != model_set:
            continue
        model_id = row.get("model_id", "")
        residues = {int(r) for r in (row.get("residues") or "").split() if r.isdigit()}
        per_model.setdefault(model_id, set()).update(residues)
    for residues in per_model.values():
        counts.update(residues)
    return counts, set(per_model)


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
    residue_map_path = paths.step_dir(9, create=False) / IN_RESIDUE_MAP
    rdrp_msa_path = paths.step_dir(9, create=False) / IN_RDRP_MSA
    palm_msa_path = paths.step_dir(9, create=False) / IN_PALM_MSA
    for path in (consensus_path, mapping_path, residue_map_path,
                 rdrp_msa_path, palm_msa_path):
        if not path.exists():
            raise PipelineError(f"s011 needs an earlier step's output: {path}")

    consensus_rows = read_table(consensus_path)
    mapping_rows = read_table(mapping_path)

    rdrp_counts, rdrp_models = pocket_residue_counts(consensus_rows, "complex")
    palm_counts, palm_models = pocket_residue_counts(consensus_rows, "palmcore")
    if not rdrp_counts or not palm_counts:
        raise ValidationError(
            "consensus pockets are missing for one of the two model sets "
            f"(complex: {len(rdrp_models)} structures, "
            f"palmcore: {len(palm_models)} structures). "
            "Step 011 intersects the two, so both are required."
        )

    common = set(rdrp_counts) & set(palm_counts)
    if not common:
        raise ValidationError(
            "no residue is pocket-lining in both the complex and the palmcore "
            "models; the two numbering frames are probably not aligned"
        )
    log.info("%d residue(s) pocket-lining in both model sets", len(common))

    n_rdrp = _structure_totals(config, paths, "complex", len(rdrp_models))
    n_palm = _structure_totals(config, paths, "palmcore", len(palm_models))
    log.info("denominators (%s): complex %d, palmcore %d",
             config.get("conservation.coverage_denominator", "fixed"), n_rdrp, n_palm)
    if n_palm > len(palm_models):
        log.info("%d of %d palmcore structures produced no consensus pocket; with "
                 "coverage_denominator 'fixed' they count as negatives",
                 n_palm - len(palm_models), n_palm)

    # -- reference sequences and the numbering frame -----------------------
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

    palm_offsets = {row["sotu_id"]: row for row in read_table(residue_map_path)}
    if palm_reference_id not in palm_offsets:
        raise ValidationError(
            f"no residue mapping for reference.palmcore_id {palm_reference_id!r}; "
            "step 009 did not align it to a polymerase"
        )
    palm_row = palm_offsets[palm_reference_id]
    palm_rdrp_start = int(palm_row["rdrp_start"])
    palm_core_start = int(palm_row.get("core_start") or 1)
    log.info("palmcore reference %s maps to polymerase residue %d onwards",
             palm_reference_id, palm_rdrp_start)

    # -- per-column conservation -------------------------------------------
    rdrp_stats = rdrp_alignment.all_column_stats()
    palm_stats = palm_alignment.all_column_stats()

    rdrp_resnum_to_column = rdrp_alignment.resnum_to_column(reference.id, frame)
    palm_position_to_column = palm_alignment.position_to_column(palm_reference_id)

    chain = core_chain(paths)
    results: List[Dict] = []
    for resnum in sorted(common):
        column = rdrp_resnum_to_column.get(resnum)
        if column is not None:
            stats = rdrp_stats[column]
            rdrp_conservation, amino_acid, rdrp_coverage = (
                stats.identity_pct, stats.consensus, stats.coverage)
        else:
            rdrp_conservation, amino_acid, rdrp_coverage = 0.0, "-", 0

        # polymerase residue -> position in the palmcore reference
        palm_position = resnum - palm_rdrp_start + palm_core_start
        palm_column = palm_position_to_column.get(palm_position)
        if palm_column is not None:
            palm_stat = palm_stats[palm_column]
            palm_conservation, palm_coverage = palm_stat.identity_pct, palm_stat.coverage
        else:
            palm_conservation, palm_coverage = 0.0, 0

        results.append({
            "rdrp_residue": f"{chain}_{resnum}",
            "resnum": resnum,
            "amino_acid": amino_acid,
            "rdrp_pocket_freq": rdrp_counts[resnum],
            "rdrp_pocket_pct": pct(rdrp_counts[resnum], n_rdrp),
            "palmcore_pocket_freq": palm_counts[resnum],
            "palmcore_pocket_pct": pct(palm_counts[resnum], n_palm),
            "rdrp_seq_conservation": rdrp_conservation,
            "rdrp_coverage": rdrp_coverage,
            "palmcore_seq_conservation": palm_conservation,
            "palmcore_coverage": palm_coverage,
            "palmcore_column": palm_column if palm_column is not None else "",
            "avg_seq_conservation": round((rdrp_conservation + palm_conservation) / 2, 1),
        })

    out_path = write_table(step_dir / OUT_CSV, results, fieldnames=FIELDS)
    log.info("wrote %d residues to %s", len(results), out_path.name)

    return StepResult(
        inputs=[consensus_path, mapping_path, residue_map_path,
                rdrp_msa_path, palm_msa_path],
        outputs=[out_path],
        parameters={
            "reference_polymerase": reference.id,
            "reference_palmcore": palm_reference_id,
            "numbering_frame": frame.describe(),
            "n_rdrp_denominator": n_rdrp,
            "n_palm_denominator": n_palm,
        },
        counts={
            "residues_common": len(results),
            "complex_structures_with_pockets": len(rdrp_models),
            "palmcore_structures_with_pockets": len(palm_models),
        },
        message=f"{len(results)} residues pocket-lining in both model sets",
    )


main = main_for(SPEC, run)

if __name__ == "__main__":  # pragma: no cover
    main()
