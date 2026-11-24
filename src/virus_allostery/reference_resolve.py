"""Choosing the reference polymerase and reference palmcore without being told.

Two config fields used to be typed by hand:

``reference.species_string``  which virus's polymerase is the reference
``reference.palmcore_id``     which sOTU's palmcore the palmcore MSA is read in

Both can be derived, and deriving them is safer than typing them.

**Reference polymerase: by sequence, not by name.**  The structure named in
``reference.structure`` has a sequence.  The reference is the polymerase in the
pool that is most similar to it.  No organism string has to be matched against
NCBI's wording, and the reference is, by construction, the sequence the
structure was solved from or its nearest relative.  A weak best match is an
error, not a guess: the numbering frame is read off this sequence.

**Reference palmcore: by what step 002 already found.**  Each palmcore is
matched to a full-length polymerase.  The reference palmcore is the one whose
matched polymerase *is* the reference (highest identity, then bitscore, then
lowest id).  If none is, the palmcore most similar to the reference sequence
is used and the identity is reported.

Precedence is always: a value pinned in the config > derived.  Nothing derived
is written back to the config.  It goes to ``reference_resolved.json`` in the
step 002 directory, so a run is auditable and a resume does not need the
network again.
"""

from __future__ import annotations

import json
from collections import Counter
from dataclasses import asdict, dataclass, field
from pathlib import Path
from typing import Dict, List, Mapping, Optional, Sequence

from .errors import PipelineError, ValidationError
from .util import FastaRecord, get_logger

log = get_logger("reference_resolve")

AUTO = "auto"
RESOLVED_FILE = "reference_resolved.json"
DEFAULT_MIN_IDENTITY = 0.90
SHORTLIST = 25
KMER = 5


def is_auto(value) -> bool:
    """True when a reference field asks to be derived: missing, blank or ``auto``."""
    return value is None or str(value).strip().lower() in ("", AUTO)


# --------------------------------------------------------------------------
# sequence similarity
# --------------------------------------------------------------------------


@dataclass
class Similarity:
    identity: float      # matches / length of the shorter sequence
    matches: int
    aligned: int         # columns in the local alignment
    coverage: float      # aligned part of the structure sequence / its length


def _aligner():
    from Bio import Align
    from Bio.Align import substitution_matrices
    aligner = Align.PairwiseAligner()
    aligner.mode = "local"
    aligner.substitution_matrix = substitution_matrices.load("BLOSUM62")
    aligner.open_gap_score = -11
    aligner.extend_gap_score = -1
    return aligner


def similarity(query: str, target: str, *, aligner=None) -> Similarity:
    """Local-alignment identity of two protein sequences.

    Identity is taken over the *shorter* sequence, so a polymerase domain cut
    out of a polyprotein compares fairly with a full-length structure.
    """
    query, target = query.upper(), target.upper()
    if not query or not target:
        return Similarity(0.0, 0, 0, 0.0)
    aligner = aligner or _aligner()
    best = aligner.align(query, target)[0]
    counts = best.counts()
    matches = int(counts.identities)
    aligned = int(counts.identities + counts.mismatches)
    q_covered = sum(int(end) - int(start) for start, end in best.aligned[0])
    shorter = min(len(query), len(target))
    return Similarity(identity=matches / shorter, matches=matches, aligned=aligned,
                      coverage=q_covered / len(query))


def _kmers(sequence: str, k: int = KMER) -> Counter:
    sequence = sequence.upper()
    return Counter(sequence[i:i + k] for i in range(len(sequence) - k + 1))


def shortlist(query: str, records: Sequence[FastaRecord],
              n: int = SHORTLIST) -> List[FastaRecord]:
    """The ``n`` records sharing the most 5-mers with ``query``.

    Aligning a few hundred sequences is instant; a few thousand is not. The
    shortlist is deterministic (ties broken by id) and only ever drops records
    that share almost no exact 5-mers with the structure.
    """
    if len(records) <= n:
        return list(records)
    wanted = set(_kmers(query))
    scored = sorted(records, key=lambda r: (-len(wanted & set(_kmers(r.seq))), r.id))
    return scored[:n]


# --------------------------------------------------------------------------
# reference polymerase
# --------------------------------------------------------------------------


@dataclass
class Candidate:
    id: str
    organism: str
    length: int
    identity: float
    coverage: float


@dataclass
class ReferenceChoice:
    accession: str
    organism: str
    identity: float
    coverage: float
    runners_up: List[Candidate] = field(default_factory=list)
    #: set when palmcore support, not identity alone, decided between near-ties
    tie_broken_from: Optional[str] = None


#: candidates this close to the best identity are treated as equally good copies
#: of the structure, and the one with the best palmcore match is preferred
TIE_WINDOW = 0.03


def resolve_reference_polymerase(
    structure_sequence: str,
    records: Sequence[FastaRecord],
    *,
    organism_of=lambda description: "",
    min_identity: float = DEFAULT_MIN_IDENTITY,
    support: Optional[Mapping[str, float]] = None,
    tie_window: float = TIE_WINDOW,
) -> ReferenceChoice:
    """The pool record most similar to the structure's sequence.

    ``support`` maps a record id to the best palmcore identity it received.
    Strains within ``tie_window`` of the best identity are equally good stand-ins
    for the structure (97.8% against 97.6% is noise), but not equally good
    references: the palmcore used with the reference should actually belong to
    it. Among such near-ties the best-supported one is taken. Without
    ``support`` the most identical wins, as before.

    Raises ``ValidationError`` when the best match is below ``min_identity``:
    the frame is read off this sequence, so a distant relative is not a
    reference. The error lists the best candidates so the choice is visible.
    """
    if not records:
        raise ValidationError("no polymerase sequences to choose a reference from")
    aligner = _aligner()
    scored: List[Candidate] = []
    for record in shortlist(structure_sequence, records):
        sim = similarity(structure_sequence, record.seq, aligner=aligner)
        scored.append(Candidate(
            id=record.id, organism=organism_of(record.description) or "",
            length=len(record.seq), identity=sim.identity, coverage=sim.coverage))
    # most identical first; then the one covering more of the structure; then
    # a stable tie-break so two runs never disagree
    scored.sort(key=lambda c: (-round(c.identity, 6), -round(c.coverage, 6), c.id))
    best = scored[0]
    tie_broken_from = None
    if support is not None:
        near = [c for c in scored if best.identity - c.identity <= tie_window]
        pick = max(near, key=lambda c: (support.get(c.id, 0.0), round(c.identity, 6),
                                        round(c.coverage, 6), c.id))
        if pick.id != best.id:
            tie_broken_from = best.id
            scored.remove(pick)
            scored.insert(0, pick)
            best = pick
    if best.identity < min_identity:
        lines = "\n".join(
            f"    {c.id:<22} {c.identity:6.1%} identity, {c.coverage:5.1%} of the "
            f"structure  [{c.organism or '?'}]" for c in scored[:5])
        raise ValidationError(
            f"no polymerase in the pool is at least {min_identity:.0%} identical to "
            f"the reference structure (best {best.identity:.1%}, {best.id}).\n"
            f"  Closest:\n{lines}\n"
            "  The numbering frame is read off the reference sequence, so a distant "
            "relative is not safe to use. Either choose a structure closer to this "
            "pool, lower reference.min_structure_identity knowingly, or pin "
            "reference.rdrp_accession.")
    return ReferenceChoice(accession=best.id, organism=best.organism,
                           identity=best.identity, coverage=best.coverage,
                           runners_up=scored[1:4], tie_broken_from=tie_broken_from)


# --------------------------------------------------------------------------
# reference palmcore
# --------------------------------------------------------------------------


@dataclass
class PalmcoreChoice:
    sotu_id: str
    how: str                   # "matched_to_reference" or "most_similar"
    identity: Optional[float]  # pident of the match, or similarity to the reference
    n_candidates: int


def _num(value) -> float:
    try:
        return float(value)
    except (TypeError, ValueError):
        return float("-inf")


def resolve_reference_palmcore(rows: Sequence[Mapping[str, str]],
                               reference_accession: str,
                               reference_sequence: str) -> PalmcoreChoice:
    """The sOTU whose palmcore best represents the reference polymerase.

    ``rows`` is step 002's mapping table. Only palmcores that matched some
    polymerase qualify, because step 009 can only place those.
    """
    placed = [r for r in rows if (r.get("matched_id") or "").strip()]
    if not placed:
        raise ValidationError(
            "no palmcore was matched to a polymerase, so there is no palmcore to use "
            "as the reference")

    direct = [r for r in placed if r["matched_id"] == reference_accession]
    if direct:
        direct.sort(key=lambda r: (-_num(r.get("pident")), -_num(r.get("bits")),
                                   r["sotu_id"]))
        best = direct[0]
        pident = _num(best.get("pident"))
        return PalmcoreChoice(
            sotu_id=best["sotu_id"], how="matched_to_reference",
            identity=None if pident == float("-inf") else pident,
            n_candidates=len(direct))

    aligner = _aligner()
    scored = []
    for row in placed:
        seq = row.get("core_domain_seq") or ""
        if seq:
            scored.append((similarity(reference_sequence, seq, aligner=aligner), row))
    if not scored:
        raise ValidationError("palmcore sequences are missing from the mapping table")
    scored.sort(key=lambda p: (-round(p[0].identity, 6), p[1]["sotu_id"]))
    sim, best = scored[0]
    return PalmcoreChoice(sotu_id=best["sotu_id"], how="most_similar",
                          identity=round(sim.identity * 100, 1),
                          n_candidates=len(scored))


# --------------------------------------------------------------------------
# what step 002 records, and what later steps read
# --------------------------------------------------------------------------


@dataclass
class Resolved:
    rdrp_accession: str
    rdrp_how: str                    # "pinned", "species_string" or "structure"
    palmcore_id: str
    palmcore_how: str                # "pinned", "matched_to_reference" or "most_similar"
    structure: str = ""
    chain: str = ""
    identity_to_structure: Optional[float] = None
    coverage_of_structure: Optional[float] = None
    palmcore_identity: Optional[float] = None
    runners_up: List[Dict] = field(default_factory=list)
    notes: List[str] = field(default_factory=list)
    #: numbering frame read from the structure when the config says 'auto'
    anchor_resnum: Optional[int] = None
    sanity_resnum: Optional[int] = None
    sanity_residue: Optional[str] = None


def resolved_path(paths) -> Path:
    return paths.step_dir(2, create=False) / RESOLVED_FILE


def save_resolved(paths, resolved: Resolved) -> Path:
    path = paths.step_dir(2) / RESOLVED_FILE
    path.write_text(json.dumps(asdict(resolved), indent=2, sort_keys=True) + "\n")
    return path


def load_resolved(paths) -> Resolved:
    path = resolved_path(paths)
    if not path.exists():
        raise PipelineError(
            f"{path} does not exist. The reference polymerase or palmcore is set to "
            "'auto' and is chosen by step 002; run it first (--from 2), or pin "
            "reference.rdrp_accession / reference.palmcore_id in the config.")
    return Resolved(**json.loads(path.read_text()))


def effective_reference(config, paths):
    """``(rdrp_accession_or_None, palmcore_id_or_None)`` after precedence.

    A pinned config value wins. ``None`` for the accession means "use the old
    species-string match", which is what a config that sets ``species_string``
    and no accession still gets.
    """
    pinned_accession = config.get("reference.rdrp_accession", None)
    species = config.get("reference.species_string", None)
    pinned_palm = config.get("reference.palmcore_id", None)

    accession: Optional[str] = pinned_accession or None
    palm: Optional[str] = None if is_auto(pinned_palm) else str(pinned_palm)
    need_accession = accession is None and is_auto(species)
    need_palm = palm is None

    if need_accession or need_palm:
        resolved = load_resolved(paths)
        if need_accession:
            accession = resolved.rdrp_accession
        if need_palm:
            palm = resolved.palmcore_id
    return accession, palm


def apply_resolved_frame(config, paths) -> bool:
    """Fill ``reference.anchor_resnum`` / ``sanity_check`` from step 002 when they are 'auto'.

    Returns True if anything was filled. A value pinned in the config is left
    alone.
    """
    anchor_auto = is_auto(config.get("reference.anchor_resnum", None))
    sanity_auto = is_auto(config.get("reference.sanity_check", None))
    if not (anchor_auto or sanity_auto):
        return False
    resolved = load_resolved(paths)
    if anchor_auto:
        if resolved.anchor_resnum is None:
            raise PipelineError(
                "reference.anchor_resnum is 'auto' but step 002 recorded none; "
                "re-run it (--force 2)")
        config.set("reference.anchor_resnum", int(resolved.anchor_resnum))
    if sanity_auto:
        if resolved.sanity_resnum is None or not resolved.sanity_residue:
            raise PipelineError(
                "reference.sanity_check is 'auto' but step 002 recorded none; "
                "re-run it (--force 2)")
        config.set("reference.sanity_check", {"resnum": int(resolved.sanity_resnum),
                                              "residue": str(resolved.sanity_residue)})
    return True
