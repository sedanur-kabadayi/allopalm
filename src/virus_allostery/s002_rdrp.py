"""s002 - Full-length polymerase sequences matched to each palmcore.

Ported from ``002. RdRp``.  Same method: MMseqs2 search of the palmcore
sequences against a reference set of full-length polymerases, best hit per
query by bitscore, one FASTA record per distinct target.

Two changes, both recorded in the manifest rather than silent:

* The canonical mapping is written as CSV.  The coloured spreadsheet is still
  produced when ``openpyxl`` is installed, but no step reads it -- an
  interchange format between pipeline steps should not need a spreadsheet
  library to parse.
* The genus keyword table moved into the config (``taxon.genus_patterns``).
  It was a coronavirus-only list; it is now optional and family-supplied.
"""

from __future__ import annotations

from pathlib import Path
from typing import Dict, List, Optional

from .errors import PipelineError, ValidationError
from .reference import organism_of, pick_reference
from .reference_resolve import (TIE_WINDOW, Resolved, is_auto, resolve_reference_palmcore,
                                resolve_reference_polymerase, save_resolved,
                                DEFAULT_MIN_IDENTITY, RESOLVED_FILE)
from .search_engine import (HIT_COLUMNS, SearchSpec, best_hit_per_query,
                            hits_from_tsv, run_search)
from .stepbase import StepPlan, StepResult, main_for
from .steps import step_by_number
from .util import (FastaRecord, get_logger, read_fasta, write_fasta, write_table)

SPEC = step_by_number(2)
log = get_logger(SPEC.module)

IN_PALMCORE = "palmcore.faa"
OUT_HITS = "search_hits.tsv"
OUT_FASTA = "rdrp_unique.faa"
OUT_MAPPING = "palmcore_rdrp_mapping.csv"
OUT_XLSX = "palmcore_rdrp_mapping.xlsx"

MAPPING_FIELDS = [
    "sotu_id", "matched_id", "genus", "pident", "evalue", "bits",
    "core_length", "rdrp_length", "organism", "annotation",
    "core_domain_seq", "full_rdrp_seq",
]


def _reference_fasta(config, paths) -> Path:
    return paths.resolve(config.require("taxon.reference_fasta"))


def _derives_reference(config) -> bool:
    """True when the reference polymerase or palmcore is chosen, not pinned."""
    species = config.get("reference.species_string", None)
    return (is_auto(config.get("reference.palmcore_id", None))
            or (not config.get("reference.rdrp_accession", None) and is_auto(species)))


def plan(config, paths) -> StepPlan:
    step_dir = paths.step_dir(SPEC.number, create=False)
    spec = SearchSpec.from_config(config, paths)
    return StepPlan(
        inputs=[paths.step_dir(1, create=False) / IN_PALMCORE, _reference_fasta(config, paths)],
        outputs=[step_dir / OUT_HITS, step_dir / OUT_FASTA, step_dir / OUT_MAPPING]
        + ([step_dir / RESOLVED_FILE] if _derives_reference(config) else []),
        parameters={
            "search": spec.as_parameters(),
            "length_range": config.get("taxon.length_range", None),
            "best_hit_rule": "max bitscore, ties by lower e-value then target id",
            "reference": {k: config.get(f"reference.{k}", None) for k in
                          ("structure", "chain", "species_string", "rdrp_accession",
                           "palmcore_id", "min_structure_identity")},
        },
        tools=["mmseqs"] if spec.engine == "mmseqs2" else ["blastp"],
    )


def classify_genus(description: str, patterns: Optional[Dict[str, List[str]]]) -> str:
    """Label a sequence by keyword, using the config's table.

    Returns "" when no table is configured -- genus labelling is a convenience
    for the human-facing spreadsheet, not something the pipeline depends on.
    """
    if not patterns:
        return ""
    text = (description or "").lower()
    for genus, keywords in patterns.items():
        for keyword in keywords or []:
            if str(keyword).lower() in text:
                return genus
    return patterns.get("_default", "Unknown") if isinstance(patterns, dict) else "Unknown"


def _write_xlsx(path: Path, rows: List[Dict], colours: Optional[Dict[str, str]]) -> Optional[Path]:
    try:
        from openpyxl import Workbook
        from openpyxl.styles import Font, PatternFill
    except ImportError:
        log.info("openpyxl not installed; skipping %s (the CSV is the canonical "
                 "mapping, nothing downstream reads the spreadsheet)", path.name)
        return None

    workbook = Workbook()
    sheet = workbook.active
    sheet.append(MAPPING_FIELDS)
    for cell in sheet[1]:
        cell.font = Font(bold=True)
    for row in rows:
        sheet.append([row.get(field, "") for field in MAPPING_FIELDS])
        colour = (colours or {}).get(row.get("genus", ""), None)
        if colour:
            fill = PatternFill(start_color=colour, end_color=colour, fill_type="solid")
            for cell in sheet[sheet.max_row]:
                cell.fill = fill
    workbook.save(path)
    return path


def resolve_references(config, paths, rows: List[Dict]) -> Optional[Path]:
    """Settle the reference polymerase and palmcore, recording how.

    Precedence for the polymerase: ``rdrp_accession`` > ``species_string`` >
    the sequence of ``reference.structure``. For the palmcore: a pinned
    ``palmcore_id`` > the palmcore matched to the reference polymerase.
    Returns the audit file, or ``None`` when everything was pinned and there
    was nothing to derive.
    """
    pinned_accession = config.get("reference.rdrp_accession", None) or None
    species = config.get("reference.species_string", None)
    pinned_palm = config.get("reference.palmcore_id", None)
    by_structure = pinned_accession is None and is_auto(species)
    palm_auto = is_auto(pinned_palm)
    anchor_auto = is_auto(config.get("reference.anchor_resnum", None))
    sanity_auto = is_auto(config.get("reference.sanity_check", None))
    if not by_structure and not palm_auto and not (anchor_auto or sanity_auto):
        return None

    pool: Dict[str, FastaRecord] = {}
    for row in rows:
        accession = row.get("matched_id") or ""
        if accession and accession not in pool and row.get("full_rdrp_seq"):
            organism = row.get("organism") or ""
            pool[accession] = FastaRecord(
                id=accession, seq=row["full_rdrp_seq"],
                description=f"{row.get('annotation') or ''} [{organism}]" if organism
                else row.get("annotation") or "")
    records = list(pool.values())

    notes: List[str] = []
    resolved_kwargs: Dict = {}
    entity = None
    structure = chain = ""
    if by_structure or anchor_auto or sanity_auto:
        from .pdb_frame import fetch_entity
        from .structure_pick import effective_structure
        structure, chain = effective_structure(config, paths)
        if not structure or structure.upper().startswith("TODO"):
            raise ValidationError(
                "the reference polymerase is chosen by sequence similarity to "
                "reference.structure, which is not set. Give a PDB id, or pin "
                "reference.rdrp_accession.")
        entity = fetch_entity(structure, chain)
    if by_structure:
        min_identity = float(config.get("reference.min_structure_identity",
                                        DEFAULT_MIN_IDENTITY))
        support: Dict[str, float] = {}
        for row in rows:
            accession = row.get("matched_id") or ""
            try:
                support[accession] = max(support.get(accession, 0.0), float(row["pident"]))
            except (KeyError, TypeError, ValueError):
                continue
        choice = resolve_reference_polymerase(
            entity.sequence, records, organism_of=organism_of,
            min_identity=min_identity, support=support)
        reference_id, reference_seq = choice.accession, pool[choice.accession].seq
        rdrp_how = "structure"
        resolved_kwargs.update(
            structure=structure, chain=chain,
            identity_to_structure=round(choice.identity * 100, 1),
            coverage_of_structure=round(choice.coverage * 100, 1),
            runners_up=[{"id": c.id, "organism": c.organism,
                         "identity_pct": round(c.identity * 100, 1)}
                        for c in choice.runners_up])
        log.info("reference polymerase %s [%s]: %.1f%% identical to %s chain %s "
                 "(covers %.1f%% of it)", reference_id, choice.organism or "?",
                 choice.identity * 100, structure, chain, choice.coverage * 100)
        if choice.identity < 0.98:
            notes.append(
                f"the structure's own sequence is not in the pool; the closest is "
                f"{choice.identity:.1%} identical. The numbering frame is checked "
                "against this sequence in step 011.")
        if choice.tie_broken_from:
            notes.append(
                f"{choice.tie_broken_from} was marginally closer to the structure, but "
                f"{reference_id} (within {TIE_WINDOW:.0%}) has the better palmcore match, "
                "so it is the reference.")
        if choice.runners_up and choice.runners_up[0].identity == choice.identity:
            notes.append(
                f"{choice.runners_up[0].id} is equally identical; "
                f"{reference_id} was taken by coverage, then id.")
    else:
        reference = pick_reference(records, config)
        reference_id, reference_seq = reference.id, reference.seq
        rdrp_how = "pinned" if pinned_accession else "species_string"

    if anchor_auto or sanity_auto:
        from .pdb_frame import locate_motif
        from .structure_pick import choose_sanity
        motif = str(config.require("reference.anchor_motif"))
        positions = locate_motif(entity.sequence, motif)
        occurrence = int(config.get("reference.anchor_occurrence", 1) or 1)
        if not positions or occurrence > len(positions):
            raise ValidationError(
                f"{motif.upper()} is not in {structure.upper()} chain {chain}")
        if len(positions) > 1 and not config.get("reference.anchor_occurrence", None):
            raise ValidationError(
                f"{motif.upper()} occurs {len(positions)} times in {structure.upper()} "
                f"chain {chain}; set reference.anchor_occurrence to the catalytic one")
        seqres_position = positions[occurrence - 1]
        author = entity.author_at(seqres_position)
        if author is None:
            raise ValidationError(
                f"{motif.upper()} is not modelled in {structure.upper()} chain {chain}, "
                "so it has no residue number. Choose another structure.")
        anchor = author if anchor_auto else int(config.get("reference.anchor_resnum"))
        if sanity_auto:
            sanity_resnum, sanity_residue = choose_sanity(
                entity, seqres_position, anchor, reference_seq, motif)
        else:
            pinned = config.get("reference.sanity_check")
            sanity_resnum, sanity_residue = int(pinned["resnum"]), str(pinned["residue"])
        resolved_kwargs.update(anchor_resnum=anchor, sanity_resnum=sanity_resnum,
                               sanity_residue=sanity_residue)
        log.info("numbering frame from %s chain %s: %s at residue %d; sanity %s%d",
                 structure.upper(), chain, motif.upper(), anchor, sanity_residue,
                 sanity_resnum)

    if palm_auto:
        palm = resolve_reference_palmcore(rows, reference_id, reference_seq)
        palm_id, palm_how, palm_identity = palm.sotu_id, palm.how, palm.identity
        log.info("reference palmcore %s (%s%s; %d candidate%s)", palm_id,
                 palm.how.replace("_", " "),
                 f", {palm.identity:.1f}% identity" if palm.identity is not None else "",
                 palm.n_candidates, "" if palm.n_candidates == 1 else "s")
        if palm.how == "most_similar":
            notes.append(
                "no palmcore was matched to the reference polymerase itself; the "
                "palmcore most similar to it was used.")
    else:
        palm_id, palm_how, palm_identity = str(pinned_palm), "pinned", None

    for note in notes:
        log.warning(note)
    if structure and 'structure' not in resolved_kwargs:
        resolved_kwargs.update(structure=structure, chain=chain)
    return save_resolved(paths, Resolved(
        rdrp_accession=reference_id, rdrp_how=rdrp_how, palmcore_id=palm_id,
        palmcore_how=palm_how, palmcore_identity=palm_identity, notes=notes,
        **resolved_kwargs))


def run(config, paths) -> StepResult:
    step_dir = paths.step_dir(SPEC.number)
    palmcore_path = paths.step_dir(1, create=False) / IN_PALMCORE
    reference_path = _reference_fasta(config, paths)

    if not palmcore_path.exists():
        raise PipelineError(f"s002 needs s001 output: {palmcore_path}")
    if not reference_path.exists():
        raise PipelineError(
            f"reference polymerase FASTA not found: {reference_path}\n"
            f"  Fetch it with: python scripts/build_database.py --config "
            f"{config.source} --fasta-only"
        )

    palmcore = read_fasta(palmcore_path)
    reference = read_fasta(reference_path)
    log.info("%d palmcore queries vs %d reference polymerases",
             len(palmcore), len(reference))

    length_range = config.get("taxon.length_range", None)
    if length_range:
        lo, hi = length_range
        kept = [r for r in reference if lo <= len(r.seq) <= hi]
        if not kept:
            raise ValidationError(
                f"taxon.length_range {length_range} excluded all {len(reference)} "
                f"reference sequences (lengths "
                f"{min(len(r.seq) for r in reference)}-"
                f"{max(len(r.seq) for r in reference)} aa)"
            )
        if len(kept) != len(reference):
            log.info("length filter %s: %d of %d reference sequences kept",
                     length_range, len(kept), len(reference))
            reference_path = write_fasta(step_dir / "reference_filtered.faa", kept)
        reference = kept

    spec = SearchSpec.from_config(config, paths)
    hits_tsv = run_search(palmcore_path, reference_path, step_dir / OUT_HITS,
                          spec=spec, workdir=step_dir, columns=HIT_COLUMNS)
    hits = hits_from_tsv(hits_tsv)
    if not hits:
        raise ValidationError(
            f"the search returned no hits for {len(palmcore)} palmcore queries. "
            "Check search.sensitivity and search.evalue, and that the reference "
            "set really is this taxon's polymerases."
        )
    log.info("%d hits, %d queries with at least one", len(hits),
             len({h.query for h in hits}))

    best = best_hit_per_query(hits)
    unmatched = [r.id for r in palmcore if r.id not in best]
    if unmatched:
        log.warning("%d palmcore quer%s produced no hit: %s", len(unmatched),
                    "y" if len(unmatched) == 1 else "ies", ", ".join(unmatched[:8]))

    # one FASTA record per distinct target; all palmcores keep their row below
    unique: Dict[str, str] = {}
    for sotu in sorted(best):
        hit = best[sotu]
        unique.setdefault(hit.target, hit.tseq)
    if not unique:
        raise ValidationError("no full-length polymerase sequences were recovered")

    missing_seq = [t for t, s in unique.items() if not s]
    if missing_seq:
        raise ValidationError(
            f"{len(missing_seq)} target(s) came back without a sequence "
            f"(e.g. {missing_seq[:3]}); the search output is missing the tseq column"
        )

    fasta_path = write_fasta(
        step_dir / OUT_FASTA,
        [FastaRecord(id=target, seq=seq) for target, seq in sorted(unique.items())],
    )

    genus_patterns = config.get("taxon.genus_patterns", None)
    rows: List[Dict] = []
    for record in palmcore:
        hit = best.get(record.id)
        rows.append({
            "sotu_id": record.id,
            "matched_id": hit.target if hit else "",
            "genus": classify_genus(hit.theader if hit else "", genus_patterns),
            "pident": hit.pident if hit else "",
            "evalue": hit.evalue if hit else "",
            "bits": hit.bits if hit else "",
            "core_length": len(record.seq),
            "rdrp_length": len(hit.tseq) if hit else "",
            "organism": (hit.organism or "") if hit else "",
            "annotation": hit.annotation if hit else "",
            "core_domain_seq": record.seq,
            "full_rdrp_seq": hit.tseq if hit else "",
        })
    rows.sort(key=lambda r: (r["matched_id"], r["sotu_id"]))

    mapping_path = write_table(step_dir / OUT_MAPPING, rows, fieldnames=MAPPING_FIELDS)
    outputs = [hits_tsv, fasta_path, mapping_path]

    resolved_file = resolve_references(config, paths, rows)
    if resolved_file:
        outputs.append(resolved_file)

    xlsx = _write_xlsx(step_dir / OUT_XLSX, rows, config.get("taxon.genus_colours", None))
    if xlsx:
        outputs.append(xlsx)

    log.info("%d palmcore -> %d distinct full-length polymerases",
             len(best), len(unique))

    return StepResult(
        inputs=[palmcore_path, reference_path],
        outputs=outputs,
        parameters={"search": spec.as_parameters()},
        counts={
            "palmcore_queries": len(palmcore),
            "reference_sequences": len(reference),
            "queries_matched": len(best),
            "queries_unmatched": len(unmatched),
            "unique_polymerases": len(unique),
        },
        message=f"{len(best)}/{len(palmcore)} palmcore matched, "
                f"{len(unique)} distinct polymerases",
    )


main = main_for(SPEC, run)

if __name__ == "__main__":  # pragma: no cover
    main()
