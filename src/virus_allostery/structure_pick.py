"""Choosing the reference structure for a family, and the numbering frame from it.

A family config used to need three literature values: a PDB id, the residue
number of the catalytic motif in that structure, and a second residue to check
the numbering against. All three can be read from the structure itself.

* The structure is the best-resolved PDB chain under the family's NCBI taxonomy
  lineage that carries the catalytic motif once, inside the modelled part of the
  chain (RCSB search, then PDBe for sequence and numbering).
* The anchor is that motif's own *author* residue number, which is exact.
* The sanity residue is a second residue, at least ``MIN_ANCHOR_DISTANCE`` away,
  that the reference polymerase also has at the position the frame predicts. If
  none agrees the frame is suspect, and that is an error, not a guess.

What was chosen, and what was passed over, is written to
``reference_structure.json`` in the run directory so the choice can be audited
or pinned.
"""

from __future__ import annotations

import json
import urllib.error
import urllib.request
from dataclasses import asdict, dataclass, field
from pathlib import Path
from typing import Callable, Dict, List, Optional, Sequence, Tuple

from .errors import PipelineError, ValidationError
from .pdb_frame import (MIN_ANCHOR_DISTANCE, PDBE, Entity, _get_json, fetch_entity,
                        locate_motif, propose_sanity_residues)
from .reference_resolve import is_auto
from .util import get_logger

log = get_logger("structure_pick")

RCSB_SEARCH = "https://search.rcsb.org/rcsbsearch/v2/query"
STRUCTURE_FILE = "reference_structure.json"
#: candidates fetched from RCSB, best resolution first
SEARCH_ROWS = 100
#: valid candidates to look at before settling on the best-resolved one
MAX_EVALUATED = 40
#: a chain shorter than this share of the polymerase length range is a fragment
MIN_LENGTH_SHARE = 0.8


@dataclass
class StructureChoice:
    pdb_id: str
    chain: str
    entity_id: int
    molecule_name: str
    length: int
    seqres_position: int
    anchor_resnum: int
    rank: int = 0                       # position in RCSB's resolution order
    considered: int = 0
    passed_over: List[Dict] = field(default_factory=list)
    notes: List[str] = field(default_factory=list)


# --------------------------------------------------------------------------
# network (replaceable in tests)
# --------------------------------------------------------------------------


def rcsb_candidates(family: str, min_length: int, rows: int = SEARCH_ROWS) -> List[Tuple[str, int]]:
    """``(pdb_id, entity_id)`` of polymerase chains in ``family``, best resolution first."""
    body = {
        "query": {"type": "group", "logical_operator": "and", "nodes": [
            {"type": "terminal", "service": "text", "parameters": {
                "attribute": "rcsb_entity_source_organism.taxonomy_lineage.name",
                "operator": "exact_match", "value": family}},
            {"type": "terminal", "service": "text", "parameters": {
                "attribute": "rcsb_polymer_entity.pdbx_description",
                "operator": "contains_words", "value": "polymerase"}},
            {"type": "terminal", "service": "text", "parameters": {
                "attribute": "entity_poly.rcsb_sample_sequence_length",
                "operator": "greater_or_equal", "value": int(min_length)}},
        ]},
        "return_type": "polymer_entity",
        "request_options": {
            "paginate": {"start": 0, "rows": rows},
            "sort": [{"sort_by": "rcsb_entry_info.resolution_combined",
                      "direction": "asc"}]},
    }
    request = urllib.request.Request(
        RCSB_SEARCH, data=json.dumps(body).encode(),
        headers={"Content-Type": "application/json"})
    try:
        with urllib.request.urlopen(request, timeout=45) as response:
            raw = response.read().decode()
    except urllib.error.URLError as exc:
        raise PipelineError(f"RCSB search failed: {exc}") from exc
    if not raw.strip():                     # HTTP 204: nothing matched
        return []
    out = []
    for item in json.loads(raw).get("result_set", []):
        pdb_id, _, entity = item["identifier"].partition("_")
        out.append((pdb_id.lower(), int(entity or 1)))
    return out


def pdbe_entities(pdb_id: str) -> List[Dict]:
    """Polypeptide entities of an entry: id, name, chains and sequence."""
    molecules = _get_json(f"{PDBE}/pdb/entry/molecules/{pdb_id}").get(pdb_id, [])
    return [{"entity_id": m["entity_id"], "name": (m.get("molecule_name") or [""])[0],
             "chains": m.get("in_chains") or [], "sequence": m.get("sequence") or ""}
            for m in molecules if m.get("molecule_type") == "polypeptide(L)"]


# --------------------------------------------------------------------------
# choosing
# --------------------------------------------------------------------------


def pick_structure(family: str, motif: str, *, min_length: int,
                   candidates: Callable = rcsb_candidates,
                   entities: Callable = pdbe_entities,
                   entity_fetch: Callable = fetch_entity) -> StructureChoice:
    """The best-resolved chain of ``family`` whose catalytic ``motif`` is usable."""
    found = candidates(family, min_length)
    if not found:
        raise ValidationError(
            f"no PDB entry has a polymerase chain of {family} (at least {min_length} aa). "
            "Without a structure there is no numbering frame; set reference.structure, "
            "reference.anchor_resnum and reference.sanity_check by hand from a homolog.")

    passed_over: List[Dict] = []
    seen_entries = set()
    for rank, (pdb_id, entity_id) in enumerate(found[:MAX_EVALUATED * 3], start=1):
        if len(seen_entries) >= MAX_EVALUATED:
            break
        seen_entries.add(pdb_id)
        try:
            mol = next((e for e in entities(pdb_id) if e["entity_id"] == entity_id), None)
        except PipelineError as exc:
            passed_over.append({"entry": pdb_id, "why": f"PDBe lookup failed: {exc}"})
            continue
        if mol is None or not mol["chains"]:
            passed_over.append({"entry": pdb_id, "why": "entity not found at PDBe"})
            continue
        positions = locate_motif(mol["sequence"], motif)
        if len(positions) != 1:
            passed_over.append({"entry": pdb_id, "entity": entity_id,
                                "why": f"{motif} occurs {len(positions)} times in "
                                       f"{mol['name'] or 'the chain'}"})
            continue
        chain = mol["chains"][0]
        try:
            entity = entity_fetch(pdb_id, chain)
        except (PipelineError, ValidationError) as exc:
            passed_over.append({"entry": pdb_id, "why": str(exc)})
            continue
        author = entity.author_at(positions[0])
        if author is None:
            passed_over.append({"entry": pdb_id, "entity": entity_id,
                                "why": f"{motif} is not modelled (no author number)"})
            continue
        choice = StructureChoice(
            pdb_id=pdb_id.upper(), chain=chain, entity_id=entity_id,
            molecule_name=mol["name"], length=len(mol["sequence"]),
            seqres_position=positions[0], anchor_resnum=author, rank=rank,
            considered=len(seen_entries), passed_over=passed_over[:20])
        log.info("reference structure %s chain %s (%s, %d aa): %s at residue %d "
                 "(RCSB resolution rank %d; %d entr%s passed over)", choice.pdb_id,
                 chain, mol["name"] or "unnamed", choice.length, motif.upper(), author,
                 rank, len(passed_over), "y" if len(passed_over) == 1 else "ies")
        return choice

    raise ValidationError(
        f"{len(found)} polymerase chain(s) of {family} were found in the PDB but none "
        f"has {motif.upper()} exactly once inside its modelled part. First reasons: "
        + "; ".join(f"{p['entry']}: {p['why']}" for p in passed_over[:5]))


def choose_sanity(entity: Entity, anchor_seqres: int, anchor_resnum: int,
                  reference_sequence: str, motif: str,
                  tried: int = 40) -> Tuple[int, str]:
    """A second residue the structure and the reference polymerase agree on.

    The frame predicts where each structure residue falls in the reference
    sequence: ``index = resnum - (anchor_resnum - motif_index)``. A candidate is
    accepted when the reference has the same amino acid at that index. Rarer
    amino acids are tried first, so a frame that is off by one rarely agrees by
    luck. Residues on both sides of the motif are candidates, so an indel on one
    side does not make a correct frame look wrong.
    """
    positions = locate_motif(reference_sequence, motif)
    if not positions:
        raise ValidationError(
            f"{motif.upper()} is not in the reference polymerase, so the structure's "
            "numbering cannot be checked against it.")
    # The frame maps a residue number to a position in the reference sequence;
    # its offset is whatever makes the motif line up (8TUF's author numbers are
    # the sequence position plus one), so any constant offset is fine. What it
    # cannot survive is an insertion or deletion between the motif and the
    # residue being checked, and that is what the agreement test catches.
    offset = anchor_resnum - (positions[0] - 1)
    for resnum, letter in propose_sanity_residues(entity, anchor_seqres, count=tried):
        index = resnum - offset
        if 0 <= index < len(reference_sequence) and reference_sequence[index].upper() == letter:
            return resnum, letter
    raise ValidationError(
        f"none of {tried} candidate residues of {entity.pdb_id.upper()} agrees with the "
        f"reference polymerase at the position the numbering predicts. They are probably "
        "different proteins.")


# --------------------------------------------------------------------------
# config glue
# --------------------------------------------------------------------------


def structure_file(paths) -> Path:
    return paths.run_dir / STRUCTURE_FILE


def effective_structure(config, paths, *, picker: Callable = pick_structure) -> Tuple[str, str]:
    """``(pdb_id, chain)``: the configured structure, or the one chosen for the family.

    The choice is cached in the run directory so a resumed run uses the same
    structure even if the PDB gains a better one in the meantime.
    """
    given = config.get("reference.structure", None)
    chain = str(config.get("reference.chain", "A") or "A")
    if not is_auto(given):
        return str(given), chain

    path = structure_file(paths)
    if path.exists():
        saved = json.loads(path.read_text())
        return saved["pdb_id"], saved["chain"]

    family = str(config.require("taxon.name"))
    motif = str(config.require("reference.anchor_motif"))
    length_range = config.get("taxon.length_range", None)
    min_length = int(length_range[0] * MIN_LENGTH_SHARE) if length_range else 300
    choice = picker(family, motif, min_length=min_length)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(asdict(choice), indent=2, sort_keys=True) + "\n")
    log.info("reference structure written to %s", path)
    return choice.pdb_id, choice.chain
