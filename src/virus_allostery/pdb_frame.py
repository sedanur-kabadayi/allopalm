"""Deriving the numbering frame from a PDB structure.

``reference.anchor_resnum`` only does work when it comes from a source other
than the sequence being numbered.  Taken from the sequence itself the offset is
+1 by construction and the sanity check verifies nothing.

The config already names a structure, and **PDB author residue numbering is
that independent source**: it is assigned by depositors following the mature
protein's convention, not derived from whatever FASTA this pipeline was handed.
So locating the catalytic motif in the structure and reading its author residue
number gives a number that can then be checked against the sequence.

What this catches is the failure that matters: a polyprotein supplied where a
mature protein was expected.  SARS-CoV-2's SDD sits at nsp12 759 and at ORF1ab
~4852; the structure says 759, so the mismatch is loud.

What it does not catch is a structure and a sequence that share the same wrong
convention.  That is rarer, and the second anchor makes it rarer still, but it
is not impossible -- which is why the proposal is printed for a human and
written only on request.
"""

from __future__ import annotations

import json
import urllib.error
import urllib.request
from dataclasses import dataclass, field
from typing import Dict, List, Optional, Sequence

from .errors import PipelineError, ValidationError
from .util import get_logger

log = get_logger("pdb_frame")

PDBE = "https://www.ebi.ac.uk/pdbe/api"
TIMEOUT = 60

THREE_TO_ONE = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q",
    "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K",
    "MET": "M", "PHE": "F", "PRO": "P", "SER": "S", "THR": "T", "TRP": "W",
    "TYR": "Y", "VAL": "V", "SEC": "U", "PYL": "O", "MSE": "M",
}

#: A sanity residue this far from the anchor cannot be satisfied by a local
#: coincidence around the motif.
MIN_ANCHOR_DISTANCE = 100


@dataclass
class Residue:
    seqres: int          # 1-based position in the entity sequence
    author: int          # author-assigned residue number
    name: str            # three-letter code
    insertion: str = ""

    @property
    def one_letter(self) -> str:
        return THREE_TO_ONE.get(self.name.upper(), "X")


@dataclass
class Entity:
    pdb_id: str
    entity_id: int
    chain: str
    sequence: str
    molecule_name: str = ""
    residues: List[Residue] = field(default_factory=list)

    @property
    def by_seqres(self) -> Dict[int, Residue]:
        return {r.seqres: r for r in self.residues}

    def author_at(self, seqres: int) -> Optional[int]:
        residue = self.by_seqres.get(seqres)
        return residue.author if residue else None


@dataclass
class FrameProposal:
    pdb_id: str
    chain: str
    motif: str
    seqres_position: int           # 1-based position in the entity sequence
    anchor_resnum: int             # author residue number of the motif's first char
    occurrences: List[int] = field(default_factory=list)
    sanity_candidates: List["tuple[int, str]"] = field(default_factory=list)
    author_offset: int = 0         # author - seqres, 0 when they agree
    notes: List[str] = field(default_factory=list)

    @property
    def ambiguous(self) -> bool:
        return len(self.occurrences) > 1


def _get_json(url: str) -> Dict:
    try:
        with urllib.request.urlopen(url, timeout=TIMEOUT) as response:
            return json.loads(response.read().decode())
    except urllib.error.HTTPError as exc:
        if exc.code == 404:
            raise ValidationError(f"PDBe has no record at {url}") from None
        raise PipelineError(f"PDBe request failed ({exc.code}): {url}") from exc
    except Exception as exc:
        raise PipelineError(f"could not reach PDBe: {exc}") from exc


def fetch_entity(pdb_id: str, chain: str) -> Entity:
    """The sequence and author numbering of one chain."""
    pdb_id = pdb_id.strip().lower()
    chain = chain.strip()

    molecules = _get_json(f"{PDBE}/pdb/entry/molecules/{pdb_id}").get(pdb_id, [])
    if not molecules:
        raise ValidationError(f"PDBe returned no entities for {pdb_id}")

    chosen = None
    available = []
    for molecule in molecules:
        chains = molecule.get("in_chains") or []
        available.extend(chains)
        if chain in chains and molecule.get("sequence"):
            chosen = molecule
            break
    if chosen is None:
        raise ValidationError(
            f"{pdb_id} has no protein chain {chain!r}. Chains present: "
            f"{sorted(set(available))}"
        )

    entity = Entity(
        pdb_id=pdb_id,
        entity_id=int(chosen["entity_id"]),
        chain=chain,
        sequence=(chosen.get("sequence") or "").upper(),
        molecule_name=" ".join(chosen.get("molecule_name") or []),
    )

    listing = _get_json(
        f"{PDBE}/pdb/entry/residue_listing/{pdb_id}/chain/{chain}").get(pdb_id, {})
    for molecule in listing.get("molecules", []):
        if int(molecule.get("entity_id", -1)) != entity.entity_id:
            continue
        for chain_block in molecule.get("chains", []):
            for residue in chain_block.get("residues", []):
                entity.residues.append(Residue(
                    seqres=int(residue["residue_number"]),
                    author=int(residue["author_residue_number"]),
                    name=str(residue.get("residue_name", "")),
                    insertion=str(residue.get("author_insertion_code", "") or ""),
                ))
    if not entity.residues:
        raise ValidationError(
            f"{pdb_id} chain {chain}: PDBe listed no observed residues")
    log.info("%s chain %s: %s, %d aa in SEQRES, %d observed",
             pdb_id.upper(), chain, entity.molecule_name or "protein",
             len(entity.sequence), len(entity.residues))
    return entity


def locate_motif(sequence: str, motif: str) -> List[int]:
    """1-based positions where ``motif`` starts."""
    sequence, motif = (sequence or "").upper(), (motif or "").upper()
    if not motif:
        raise ValidationError("a catalytic motif is required")
    out, start = [], sequence.find(motif)
    while start != -1:
        out.append(start + 1)
        start = sequence.find(motif, start + 1)
    return out


def propose_sanity_residues(entity: Entity, anchor_seqres: int,
                            count: int = 3) -> List["tuple[int, str]"]:
    """Observed residues far enough from the anchor to be a real second check.

    Rarer amino acids come first: a frame shift that lands on another tryptophan
    is less likely than one landing on another leucine.
    """
    rarity = "WCMHYFQNIDPKRTSEGVLA"
    candidates = []
    for residue in entity.residues:
        if abs(residue.seqres - anchor_seqres) < MIN_ANCHOR_DISTANCE:
            continue
        letter = residue.one_letter
        if letter == "X":
            continue
        if residue.insertion:
            continue
        candidates.append((rarity.find(letter), residue.author, letter))
    candidates.sort(key=lambda c: (c[0], c[1]))
    return [(author, letter) for _, author, letter in candidates[:count]]


def propose_frame(entity: Entity, motif: str,
                  occurrence: Optional[int] = None) -> FrameProposal:
    positions = locate_motif(entity.sequence, motif)
    if not positions:
        raise ValidationError(
            f"motif {motif.upper()!r} does not occur in {entity.pdb_id.upper()} "
            f"chain {entity.chain} ({len(entity.sequence)} aa). Most viral RdRps "
            "carry GDD; coronaviruses carry SDD. Check reference.anchor_motif."
        )

    if len(positions) > 1 and occurrence is None:
        raise ValidationError(
            f"motif {motif.upper()!r} occurs {len(positions)} times in "
            f"{entity.pdb_id.upper()} chain {entity.chain} (positions "
            f"{positions}). Pass --occurrence to say which one is catalytic, "
            "and set reference.anchor_occurrence to match."
        )
    index = (occurrence or 1) - 1
    if not 0 <= index < len(positions):
        raise ValidationError(
            f"--occurrence {occurrence} but the motif occurs {len(positions)} "
            f"time(s) at {positions}")
    seqres_position = positions[index]

    author = entity.author_at(seqres_position)
    notes: List[str] = []
    if author is None:
        raise ValidationError(
            f"the motif sits at SEQRES position {seqres_position} but that "
            f"residue is not observed in {entity.pdb_id.upper()} chain "
            f"{entity.chain}, so it has no author number. Pick another "
            "structure, or set anchor_resnum by hand."
        )

    offsets = {r.author - r.seqres for r in entity.residues}
    if len(offsets) > 1:
        notes.append(
            f"author numbering is not a constant offset from the sequence "
            f"(offsets seen: {sorted(offsets)[:5]}), which usually means gaps "
            "or insertion codes. The motif's own author number is still exact."
        )
    author_offset = (author - seqres_position)

    return FrameProposal(
        pdb_id=entity.pdb_id.upper(), chain=entity.chain, motif=motif.upper(),
        seqres_position=seqres_position, anchor_resnum=author,
        occurrences=positions, author_offset=author_offset,
        sanity_candidates=propose_sanity_residues(entity, seqres_position),
        notes=notes,
    )


def cross_check(proposal: FrameProposal, reference_sequence: str,
                sanity: Optional["tuple[int, str]"] = None) -> List[str]:
    """Does the reference FASTA agree with the structure?

    This is the whole point: two sources, one number.  Returns a list of
    problems, empty when they agree.
    """
    problems: List[str] = []
    positions = locate_motif(reference_sequence, proposal.motif)
    if not positions:
        problems.append(
            f"the motif {proposal.motif} is not in the reference sequence at "
            f"all, though it is in {proposal.pdb_id}. They are not the same "
            "protein."
        )
        return problems

    offset = proposal.anchor_resnum - (positions[0] - 1)
    if offset != 1:
        problems.append(
            f"the structure puts {proposal.motif} at residue "
            f"{proposal.anchor_resnum}, but in the reference sequence it is at "
            f"position {positions[0]} -- an offset of {offset:+d} rather than "
            "+1. The sequence is probably a polyprotein where the mature "
            "protein was expected."
        )

    if sanity:
        resnum, expected = sanity
        index = resnum - offset
        if not 0 <= index < len(reference_sequence):
            problems.append(
                f"sanity residue {resnum} falls outside the reference sequence")
        elif reference_sequence[index].upper() != expected.upper():
            problems.append(
                f"sanity check disagrees: the structure has {expected}{resnum}, "
                f"the reference sequence has {reference_sequence[index]} there."
            )
    return problems
