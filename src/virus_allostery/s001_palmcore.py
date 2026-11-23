"""s001 - Palmcore sequences from PalmDB, filtered to the target taxon.

Ported from ``001. Palmcore``.  Same selection rule: one representative SRA run
per sOTU, the first one seen in ``label_sotu.tsv``; sequences are renamed to
their sOTU id.  The ``seqkit grep`` + inline-python pipeline is done in Python
here, which removes a dependency and makes the "which SRA won" decision
explicit and recorded.
"""

from __future__ import annotations

from pathlib import Path
from typing import Dict, List

from .errors import PipelineError, ValidationError
from .palmdb_taxonomy import check_ids, load_taxonomy, normalise_mode
from .serratus import read_clade_ids
from .stepbase import StepPlan, StepResult, main_for
from .steps import step_by_number
from .util import (FastaRecord, get_logger, read_fasta, write_fasta, write_table)

SPEC = step_by_number(1)
log = get_logger(SPEC.module)

OUT_FASTA = "palmcore.faa"
OUT_MAP = "sotu_representatives.tsv"
OUT_CHECK = "sotu_taxonomy_check.tsv"


def _taxonomy_settings(config, paths):
    """The optional PalmDB cross-check, or None when it is not configured."""
    tsv = config.get("taxon.palmdb_filter.taxonomy_tsv", None)
    if not tsv:
        return None
    mode = normalise_mode(config.get("taxon.palmdb_filter.taxonomy_check", "warn"))
    if mode == "off":
        return None
    return {
        "path": paths.resolve(tsv),
        "mode": mode,
        "rank": str(config.get("taxon.palmdb_filter.taxonomy_rank", "family")),
        "expected": str(config.get("taxon.palmdb_filter.expected_taxon",
                                   config.get("taxon.name"))),
    }


def _id_source(config, paths) -> "tuple[Path, str]":
    """Where the sOTU ids come from: a Serratus alignment or a plain list.

    ``serratus_msa`` wins when set, because it is the file Serratus publishes
    for the clade -- no transcribing ids by hand. The alignment holds
    palmprints; only its headers are read here.
    """
    msa = config.get("taxon.palmdb_filter.serratus_msa", None)
    if msa:
        return paths.resolve(msa), "serratus_msa"
    return paths.resolve(config.require("taxon.palmdb_filter.sotu_ids_file")), "sotu_ids_file"


def listed_sotus(config, paths) -> List[str]:
    """The sOTU ids the family is defined by, in file order."""
    source_path, source_kind = _id_source(config, paths)
    if source_kind == "serratus_msa":
        return read_clade_ids(source_path)
    return [line.strip() for line in source_path.read_text().splitlines()
            if line.strip() and not line.startswith("#")]


def first_occurrence(label_sotu_path, targets) -> Dict[str, str]:
    """sOTU -> its representative source id: the first one in ``label_sotu.tsv``."""
    targets = set(targets)
    sotu_to_sra: Dict[str, str] = {}
    with open(label_sotu_path) as fh:
        for line in fh:
            parts = line.split()
            if len(parts) != 2:
                continue
            sra_id, sotu_id = parts
            if sotu_id in targets and sotu_id not in sotu_to_sra:
                sotu_to_sra[sotu_id] = sra_id
    return sotu_to_sra


def _inputs(config, paths) -> Dict[str, Path]:
    return {
        "sotu_ids": _id_source(config, paths)[0],
        "label_sotu": paths.resolve(config.require("taxon.palmdb_filter.label_sotu_tsv")),
        "palmcore": paths.resolve(config.require("taxon.palmdb_filter.palmcore_fasta")),
    }


def plan(config, paths) -> StepPlan:
    step_dir = paths.step_dir(SPEC.number, create=False)
    inputs = _inputs(config, paths)
    tax = _taxonomy_settings(config, paths)
    outputs = [step_dir / OUT_FASTA, step_dir / OUT_MAP]
    parameters = {
        "taxon": config.get("taxon.name"),
        "sotu_ids_file": paths.rel(inputs["sotu_ids"]),
        "id_source": _id_source(config, paths)[1],
        "representative_rule": "first occurrence in label_sotu.tsv",
    }
    in_files = list(inputs.values())
    if tax:
        in_files.append(tax["path"])
        outputs.append(step_dir / OUT_CHECK)
        parameters["taxonomy_check"] = {k: v for k, v in tax.items() if k != "path"}
    return StepPlan(inputs=in_files, outputs=outputs, parameters=parameters)


def run(config, paths) -> StepResult:
    step_dir = paths.step_dir(SPEC.number)
    inputs = _inputs(config, paths)

    for name, path in inputs.items():
        if not path.exists():
            raise PipelineError(
                f"s001 input missing ({name}): {path}\n"
                "  PalmDB inputs are fetched once: scripts/fetch_palmdb.py "
                "(label_sotu.tsv, and --palmcores for the sequences); see the "
                "README section 'Preparing inputs'."
            )

    source_path, source_kind = _id_source(config, paths)
    listed = listed_sotus(config, paths)
    if source_kind == "serratus_msa":
        log.info("sOTU ids read from the Serratus alignment %s", source_path.name)
    target_sotus = set(listed)
    if len(listed) != len(target_sotus):
        log.warning("%d duplicate id(s) in %s", len(listed) - len(target_sotus),
                    source_path.name)
    if not target_sotus:
        raise ValidationError(f"{source_path} lists no sOTU ids")
    log.info("target sOTUs: %d", len(target_sotus))

    check_outputs: List[Path] = []
    check_counts: Dict[str, int] = {}
    tax = _taxonomy_settings(config, paths)
    if tax:
        check = check_ids(sorted(target_sotus), load_taxonomy(tax["path"], rank=tax["rank"]),
                          expected=tax["expected"], rank=tax["rank"])
        for line in check.summary_lines():
            log.info("%s", line)
        check_outputs.append(write_table(
            step_dir / OUT_CHECK, check.rows(),
            fieldnames=["id", "status", f"palmdb_{tax['rank']}"]))
        check_counts = {f"taxonomy_{k}": v for k, v in check.counts().items()}
        if check.conflicts:
            message = (f"{len(check.conflicts)} of {len(target_sotus)} listed sOTU(s) "
                       f"are labelled by PalmDB as a different {tax['rank']} from "
                       f"{tax['expected']!r}: " + ", ".join(check.conflicts[:8]))
            if tax["mode"] == "error":
                raise ValidationError(
                    message + f"\n  See {check_outputs[0]}. Fix the id list, or set "
                    "taxon.palmdb_filter.taxonomy_check to 'warn' if PalmDB's "
                    "predicted label is the one that is wrong.")
            log.warning("%s (see %s)", message, OUT_CHECK)

    # one representative SRA run per sOTU, first occurrence wins
    sotu_to_sra = first_occurrence(inputs["label_sotu"], target_sotus)

    missing = sorted(target_sotus - set(sotu_to_sra))
    if missing:
        log.warning("%d of %d target sOTUs are absent from %s (e.g. %s)",
                    len(missing), len(target_sotus), inputs["label_sotu"].name,
                    ", ".join(missing[:6]))
    if not sotu_to_sra:
        raise ValidationError(
            f"none of the {len(target_sotus)} target sOTUs appear in "
            f"{inputs['label_sotu']}; the taxon filter and the PalmDB release "
            "do not match"
        )

    sra_to_sotu = {sra: sotu for sotu, sra in sotu_to_sra.items()}

    records = read_fasta(inputs["palmcore"])
    log.info("read %d palmcore sequences from %s", len(records), inputs["palmcore"].name)

    selected: List[FastaRecord] = []
    seen_sotu = set()
    for record in records:
        sotu = sra_to_sotu.get(record.id)
        if sotu is None or sotu in seen_sotu:
            continue
        seen_sotu.add(sotu)
        selected.append(FastaRecord(id=sotu, description="", seq=record.seq))

    if not selected:
        raise ValidationError(
            f"no palmcore sequence matched any of the {len(sra_to_sotu)} "
            "representative SRA ids; check that palmcore_fasta is the release "
            "label_sotu.tsv was built from"
        )

    not_in_fasta = sorted(set(sotu_to_sra) - seen_sotu)
    if not_in_fasta:
        log.warning("%d sOTU representative(s) had no sequence in the palmcore FASTA: %s",
                    len(not_in_fasta), ", ".join(not_in_fasta[:6]))

    selected.sort(key=lambda r: r.id)

    fasta_path = write_fasta(step_dir / OUT_FASTA, selected)
    map_path = write_table(
        step_dir / OUT_MAP,
        [{"sotu_id": r.id, "sra_id": sotu_to_sra[r.id], "length": len(r.seq)}
         for r in selected],
        fieldnames=["sotu_id", "sra_id", "length"],
    )

    log.info("selected %d palmcore sequences", len(selected))

    return StepResult(
        inputs=list(inputs.values()),
        outputs=[fasta_path, map_path, *check_outputs],
        parameters={"taxon": config.get("taxon.name")},
        counts={
            **check_counts,
            "target_sotus": len(target_sotus),
            "sotus_with_representative": len(sotu_to_sra),
            "sotus_missing_from_label_map": len(missing),
            "palmcore_sequences_written": len(selected),
        },
        message=(f"{len(selected)} palmcore sequences for {config.get('taxon.name')}"),
    )


main = main_for(SPEC, run)

if __name__ == "__main__":  # pragma: no cover
    main()
