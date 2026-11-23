"""The reference sequence and the numbering frame.

Two things here decide whether every residue number downstream is right:

1.  **Picking the reference sequence.**  The config gives a species string and
    it is matched *in full* against the organism field of the FASTA header --
    the bracketed name NCBI puts at the end of a defline.  A substring match
    would let ``"coronavirus 2"`` select ``"Human coronavirus 229E"`` and shift
    every number silently.  Zero matches and ambiguous matches both abort.

2.  **Deriving the offset.**  ``offset = anchor_resnum - anchor_index``, where
    ``anchor_index`` is the 0-based position of the catalytic motif in the
    reference sequence.  The motif generalises across families (SDD, GDD);
    the number does not.  The derived frame is then checked against
    ``reference.sanity_check`` and aborts if it disagrees.
"""

from __future__ import annotations

import re
from dataclasses import dataclass
from typing import Dict, Iterable, List, Optional, Sequence

from .errors import ConfigError, ValidationError
from .util import FastaRecord, get_logger

log = get_logger("reference")

#: NCBI puts the organism in square brackets at the end of the defline.
ORGANISM_RE = re.compile(r"\[([^\[\]]+)\]\s*$")

#: RefSeq protein accessions: two letters, underscore, digits.
REFSEQ_RE = re.compile(r"^(?:YP|NP|XP|WP|AP|ZP)_\d", re.IGNORECASE)


def organism_of(description: str) -> Optional[str]:
    """The bracketed organism at the end of a defline, if there is one."""
    if not description:
        return None
    match = ORGANISM_RE.search(description.strip())
    return match.group(1).strip() if match else None


def is_refseq(accession: str) -> bool:
    return bool(REFSEQ_RE.match(accession or ""))


def find_reference_record(
    records: Sequence[FastaRecord],
    species_string: str,
    *,
    prefer_refseq: bool = True,
) -> FastaRecord:
    """Return the single record whose organism equals ``species_string``.

    Raises ``ValidationError`` on zero matches or on an ambiguity that
    preferring RefSeq cannot resolve.
    """
    target = (species_string or "").strip()
    if not target:
        raise ConfigError("reference.species_string must be set")

    exact = [r for r in records if (organism_of(r.description) or "").strip() == target]

    if not exact:
        # Show the near misses: this is where a truncated species string
        # ("coronavirus 2") announces itself.
        lowered = target.lower()
        near = [r for r in records
                if lowered in (r.description or "").lower()
                or lowered in (organism_of(r.description) or "").lower()]
        detail = ""
        if near:
            sample = "\n    ".join(
                f"{r.id}  [{organism_of(r.description) or '?'}]" for r in near[:8]
            )
            detail = (
                f"\n  {len(near)} sequence(s) merely *contain* that text, which is "
                f"not good enough -- a substring match here shifts every residue "
                f"number downstream. For example:\n    {sample}"
            )
        raise ValidationError(
            f"reference.species_string {target!r} matched no sequence's organism "
            f"exactly (searched {len(records)} sequences).{detail}\n"
            "  Set reference.species_string to the complete organism name as it "
            "appears in the FASTA header."
        )

    if len(exact) > 1 and prefer_refseq:
        refseq = [r for r in exact if is_refseq(r.id)]
        if len(refseq) == 1:
            log.info("reference: %d sequences matched %r; keeping the RefSeq record %s",
                     len(exact), target, refseq[0].id)
            return refseq[0]
        if len(refseq) > 1:
            exact = refseq

    if len(exact) > 1:
        ids = ", ".join(r.id for r in exact[:10])
        more = "" if len(exact) <= 10 else f" (and {len(exact) - 10} more)"
        raise ValidationError(
            f"reference.species_string {target!r} matched {len(exact)} sequences: "
            f"{ids}{more}.\n"
            "  Exactly one is required. Narrow the input set, or pin the reference "
            "with reference.rdrp_accession."
        )

    return exact[0]


def pick_reference(
    records: Sequence[FastaRecord],
    config,
    accession: Optional[str] = None,
) -> FastaRecord:
    """Reference record by explicit accession if configured, else by species.

    ``accession`` overrides the config: step 011 passes the accession that
    step 002 derived from the structure when ``species_string`` is ``auto``.
    """
    accession = accession or config.get("reference.rdrp_accession", None)
    if accession:
        matches = [r for r in records if r.id == accession
                   or r.id.split(".")[0] == str(accession).split(".")[0]]
        if not matches:
            raise ValidationError(
                f"reference.rdrp_accession {accession!r} is not among the "
                f"{len(records)} sequences available at this step."
            )
        if len(matches) > 1:
            raise ValidationError(
                f"reference.rdrp_accession {accession!r} is ambiguous: "
                f"{', '.join(r.id for r in matches)}"
            )
        record = matches[0]
        # Cross-check against the species string so a mismatched pair is loud.
        species = (config.get("reference.species_string", "") or "").strip()
        organism = organism_of(record.description)
        if species and species.lower() != "auto" and organism and organism != species:
            raise ValidationError(
                f"reference.rdrp_accession {accession!r} has organism {organism!r} "
                f"but reference.species_string is {species!r}. One of them is wrong."
            )
        return record
    return find_reference_record(records, config.require("reference.species_string"))


# --------------------------------------------------------------------------
# numbering frame
# --------------------------------------------------------------------------


@dataclass(frozen=True)
class NumberingFrame:
    """Maps 0-based sequence index <-> residue number.

    ``resnum = index + offset``
    """

    offset: int
    anchor_motif: str
    anchor_resnum: int
    anchor_index: int
    source_id: str
    length: int

    def resnum(self, index: int) -> int:
        return index + self.offset

    def index(self, resnum: int) -> int:
        return resnum - self.offset

    def contains(self, resnum: int) -> bool:
        idx = self.index(resnum)
        return 0 <= idx < self.length

    def residue_at(self, sequence: str, resnum: int) -> Optional[str]:
        idx = self.index(resnum)
        if 0 <= idx < len(sequence):
            return sequence[idx]
        return None

    def describe(self) -> str:
        return (f"{self.anchor_motif}@{self.anchor_resnum} in {self.source_id} "
                f"-> offset {self.offset:+d} (index {self.anchor_index})")


def find_motif_positions(sequence: str, motif: str) -> List[int]:
    """All 0-based start positions of ``motif`` in ``sequence``."""
    seq = (sequence or "").upper()
    needle = (motif or "").upper()
    if not needle:
        return []
    out: List[int] = []
    start = seq.find(needle)
    while start != -1:
        out.append(start)
        start = seq.find(needle, start + 1)
    return out


def derive_frame(
    sequence: str,
    *,
    anchor_motif: str,
    anchor_resnum: int,
    sanity_check: Optional[Dict] = None,
    occurrence: Optional[int] = None,
    source_id: str = "reference",
) -> NumberingFrame:
    """Derive and verify the residue-numbering frame.

    ``occurrence`` (1-based) disambiguates a motif that appears more than once;
    without it, a repeated motif is an error rather than a guess.
    """
    positions = find_motif_positions(sequence, anchor_motif)

    if not positions:
        raise ValidationError(
            f"anchor motif {anchor_motif!r} does not occur in the reference "
            f"sequence {source_id} ({len(sequence)} aa). Most viral RdRps carry "
            "GDD rather than SDD -- check reference.anchor_motif for this family."
        )

    if len(positions) > 1:
        if occurrence is None:
            listed = ", ".join(str(p + 1) for p in positions[:10])
            raise ValidationError(
                f"anchor motif {anchor_motif!r} occurs {len(positions)} times in "
                f"{source_id} (sequence positions {listed}). Set "
                "reference.anchor_occurrence to say which one is catalytic."
            )
        if not 1 <= occurrence <= len(positions):
            raise ConfigError(
                f"reference.anchor_occurrence is {occurrence} but motif "
                f"{anchor_motif!r} occurs {len(positions)} time(s) in {source_id}"
            )
        anchor_index = positions[occurrence - 1]
    else:
        anchor_index = positions[0]

    offset = anchor_resnum - anchor_index
    frame = NumberingFrame(
        offset=offset,
        anchor_motif=anchor_motif.upper(),
        anchor_resnum=anchor_resnum,
        anchor_index=anchor_index,
        source_id=source_id,
        length=len(sequence),
    )

    if sanity_check:
        verify_frame(frame, sequence, sanity_check)

    log.info("numbering frame: %s", frame.describe())
    return frame


def verify_frame(frame: NumberingFrame, sequence: str, sanity_check: Dict) -> None:
    """Abort unless the configured sanity residue sits where the frame says."""
    resnum = sanity_check.get("resnum")
    expected = str(sanity_check.get("residue", "")).upper()
    if resnum is None or not expected:
        raise ConfigError(
            "reference.sanity_check needs both resnum and residue"
        )

    index = frame.index(int(resnum))
    if not 0 <= index < len(sequence):
        raise ValidationError(
            f"numbering frame check failed: residue {resnum} maps to sequence "
            f"index {index}, outside the reference sequence (0..{len(sequence) - 1}).\n"
            f"  Frame: {frame.describe()}\n"
            "  Either reference.anchor_resnum or reference.sanity_check.resnum is "
            "expressed in a different numbering than the reference sequence."
        )

    found = sequence[index].upper()
    if found != expected:
        raise ValidationError(
            f"numbering frame check failed: expected {expected} at residue "
            f"{resnum}, found {found}.\n"
            f"  Frame: {frame.describe()}\n"
            f"  Sequence around it: ...{sequence[max(0, index - 5):index + 6]}...\n"
            "  Refusing to continue with a wrong frame -- every residue number "
            "downstream would be shifted by the same unknown amount."
        )

    log.info("numbering frame check passed: %s%s as configured", expected, resnum)


def frame_from_config(sequence: str, config, *, source_id: str = "reference") -> NumberingFrame:
    return derive_frame(
        sequence,
        anchor_motif=config.require("reference.anchor_motif"),
        anchor_resnum=int(config.require("reference.anchor_resnum")),
        sanity_check=config.get("reference.sanity_check", None),
        occurrence=config.get("reference.anchor_occurrence", None),
        source_id=source_id,
    )
