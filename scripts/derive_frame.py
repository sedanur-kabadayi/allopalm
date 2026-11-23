#!/usr/bin/env python3
"""Derive reference.anchor_resnum and reference.sanity_check from the structure.

    python scripts/derive_frame.py --config config/coronaviridae.yaml
    python scripts/derive_frame.py --pdb 6m71 --chain A --motif SDD
    python scripts/derive_frame.py --config config/flaviviridae.yaml --write

These two fields are the pipeline's guard against being handed the wrong
sequence, and they only work when the number comes from somewhere other than
the sequence being numbered. Taken from the sequence itself the offset is +1 by
construction and the check verifies nothing.

The config already names a structure, and PDB author residue numbering is that
independent source. This locates the catalytic motif in the structure, reads
its author residue number, proposes a second residue far enough away to be a
real check, and -- when ``taxon.reference_fasta`` exists -- confirms the
sequence agrees with the structure before writing anything.

``--write`` edits the config in place. Without it, nothing is modified.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path
from typing import List, Optional

SRC = Path(__file__).resolve().parent.parent / "src"
if SRC.is_dir() and str(SRC) not in sys.path:
    sys.path.insert(0, str(SRC))

from virus_allostery.config import load_config                      # noqa: E402
from virus_allostery.errors import PipelineError, ValidationError   # noqa: E402
from virus_allostery.pdb_frame import (cross_check, fetch_entity,   # noqa: E402
                                       propose_frame)
from virus_allostery.reference import organism_of                   # noqa: E402
from virus_allostery.reference_resolve import (DEFAULT_MIN_IDENTITY,  # noqa: E402
                                               is_auto,
                                               resolve_reference_polymerase)
from virus_allostery.reference_build import is_extracted_id          # noqa: E402
from virus_allostery.stepbase import paths_for                      # noqa: E402
from virus_allostery.util import configure_logging, get_logger, read_fasta  # noqa: E402

log = get_logger("derive_frame")


def pick_reference_sequence(config, paths, entity=None) -> "tuple[Optional[str], str, Optional[str]]":
    """The reference sequence to cross-check against, if one is available."""
    fasta = config.get("taxon.reference_fasta", None)
    if not fasta:
        return None, "taxon.reference_fasta is not set", None
    path = paths.resolve(fasta)
    if not path.exists():
        return None, f"{path} does not exist yet (run build_database.py)", None

    records = read_fasta(path)
    accession = config.get("reference.rdrp_accession", None)
    if accession:
        for record in records:
            if record.id == accession or record.id.split(".")[0] == str(accession).split(".")[0]:
                return record.seq, f"reference.rdrp_accession {record.id}", record.id
        return None, f"{accession} is not in {path.name}", None

    species = (config.get("reference.species_string", "") or "").strip()
    if is_auto(species):
        return _pick_by_structure(config, records, entity)
    if species and not species.startswith("TODO"):
        matches = [r for r in records
                   if (organism_of(r.description) or "").strip() == species]
        if len(matches) == 1:
            return matches[0].seq, f"species_string -> {matches[0].id}", matches[0].id
        return None, (f"species_string matched {len(matches)} sequences; "
                      "pin reference.rdrp_accession"), None
    return None, "neither reference.rdrp_accession nor species_string is set", None


def _pick_by_structure(config, records, entity):
    """The reference when species_string is 'auto': the closest sequence to the
    structure, which is the same rule step 002 applies."""
    if entity is None:
        return None, "no structure sequence to compare against", None
    min_identity = float(config.get("reference.min_structure_identity",
                                    DEFAULT_MIN_IDENTITY))
    try:
        choice = resolve_reference_polymerase(
            entity.sequence, records, organism_of=organism_of,
            min_identity=min_identity)
    except ValidationError as exc:
        return None, str(exc), None
    record = next(r for r in records if r.id == choice.accession)
    return (record.seq,
            f"closest to the structure: {record.id} "
            f"({choice.identity:.1%} identical)", record.id)


def write_back(path: Path, anchor: int, sanity: "tuple[int, str]") -> None:
    text = path.read_text()
    resnum, residue = sanity
    replacements = [
        ("  # anchor_resnum: TODO", f"  anchor_resnum: {anchor}"),
        ("  # sanity_check: {resnum: TODO, residue: TODO}",
         f"  sanity_check: {{resnum: {resnum}, residue: {residue}}}"),
    ]
    changed = False
    for old, new in replacements:
        if old in text:
            text = text.replace(old, new, 1)
            changed = True
    if not changed:
        import re
        text, n1 = re.subn(r"^(\s*)anchor_resnum:.*$",
                           rf"\g<1>anchor_resnum: {anchor}", text, count=1,
                           flags=re.M)
        text, n2 = re.subn(r"^(\s*)sanity_check:.*$",
                           rf"\g<1>sanity_check: {{resnum: {resnum}, residue: {residue}}}",
                           text, count=1, flags=re.M)
        if not (n1 or n2):
            raise PipelineError(
                f"could not find anchor_resnum / sanity_check lines in {path}; "
                "set them by hand")
    path.write_text(text)


def main(argv: Optional[List[str]] = None) -> int:
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--config", type=Path)
    parser.add_argument("--pdb", help="PDB id (overrides reference.structure)")
    parser.add_argument("--chain", help="chain (overrides reference.chain)")
    parser.add_argument("--motif", help="catalytic motif (overrides reference.anchor_motif)")
    parser.add_argument("--occurrence", type=int,
                        help="which occurrence is catalytic, if the motif repeats")
    parser.add_argument("--sanity-index", type=int, default=0,
                        help="which proposed sanity residue to use (default 0)")
    parser.add_argument("--write", action="store_true",
                        help="write the values into the config")
    parser.add_argument("-v", "--verbose", action="store_true")
    args = parser.parse_args(argv)

    import logging
    configure_logging(logging.DEBUG if args.verbose else logging.INFO)

    config = paths = None
    pdb_id, chain, motif = args.pdb, args.chain, args.motif
    occurrence = args.occurrence

    if args.config:
        config = load_config(args.config, validate_config=False)
        paths = paths_for(config)
        pdb_id = pdb_id or config.get("reference.structure", None)
        chain = chain or config.get("reference.chain", "A")
        motif = motif or config.get("reference.anchor_motif", None)
        occurrence = occurrence or config.get("reference.anchor_occurrence", None)

    missing = [n for n, v in (("--pdb", pdb_id), ("--chain", chain),
                              ("--motif", motif)) if not v]
    if missing:
        parser.error(f"need {', '.join(missing)} (or a --config that supplies them)")
    if str(pdb_id).upper().startswith("TODO"):
        parser.error("reference.structure is still a placeholder; set a real PDB id")

    entity = fetch_entity(str(pdb_id), str(chain))
    proposal = propose_frame(entity, str(motif), occurrence)

    print()
    print(f"  structure      {proposal.pdb_id} chain {proposal.chain}"
          f"  ({entity.molecule_name or 'protein'})")
    print(f"  motif          {proposal.motif} at sequence position "
          f"{proposal.seqres_position}"
          + (f" (occurrence {occurrence} of {len(proposal.occurrences)})"
             if len(proposal.occurrences) > 1 else ""))
    print(f"  anchor_resnum  {proposal.anchor_resnum}"
          f"   <- author residue number, from the structure")
    if proposal.author_offset != 1:
        print(f"                 (author numbering runs {proposal.author_offset:+d} "
              "from the sequence position)")
    for note in proposal.notes:
        print(f"  note           {note}")

    if not proposal.sanity_candidates:
        raise ValidationError(
            "no residue far enough from the anchor to serve as a second check; "
            "set sanity_check by hand")
    index = max(0, min(args.sanity_index, len(proposal.sanity_candidates) - 1))
    sanity = proposal.sanity_candidates[index]
    print(f"  sanity_check   {{resnum: {sanity[0]}, residue: {sanity[1]}}}")
    others = ", ".join(f"{a}{r}" for a, r in proposal.sanity_candidates
                       if (a, r) != sanity)
    if others:
        print(f"                 alternatives: {others}  (--sanity-index)")

    # ---- the cross-check, which is the point ------------------------------
    status = 0
    if config is not None:
        sequence, how, reference_id = pick_reference_sequence(config, paths, entity)
        print()
        if sequence is not None and reference_id and is_extracted_id(reference_id):
            print(f"  NOT cross-checked: {reference_id} is a region cut out of a "
                  "polyprotein.")
            print("  The structure's author numbering is for the mature chain, so the")
            print("  +1 offset test only applies to a mature protein, and a region does")
            print("  not start at its first residue. The numbers above are still correct")
            print("  for the structure. Choose a sanity_check residue that falls inside")
            print("  the region, or the run will say it is outside the reference.")
        elif sequence is None:
            print(f"  NOT cross-checked: {how}")
            print("  The structure alone gives a number; it becomes evidence only")
            print("  once the reference sequence is checked against it.")
        else:
            problems = cross_check(proposal, sequence, sanity)
            if problems:
                print(f"  CROSS-CHECK FAILED against {how}:")
                for problem in problems:
                    print(f"    - {problem}")
                status = 1
            else:
                print(f"  cross-check passed against {how}:")
                print(f"    the reference sequence puts {proposal.motif} and "
                      f"{sanity[1]}{sanity[0]} exactly where the structure does.")

    if args.write:
        if status:
            print("\n  refusing to --write while the cross-check fails.")
            return 1
        if not args.config:
            parser.error("--write needs --config")
        write_back(Path(args.config), proposal.anchor_resnum, sanity)
        print(f"\n  wrote anchor_resnum and sanity_check into {args.config}")
        try:
            load_config(args.config)
            print("  the config now validates.")
        except Exception as exc:
            print(f"  it still does not validate: {exc}")
    else:
        print("\n  nothing written. Add --write to put these in the config:")
        print(f"    anchor_resnum: {proposal.anchor_resnum}")
        print(f"    sanity_check: {{resnum: {sanity[0]}, residue: {sanity[1]}}}")
    return status


if __name__ == "__main__":
    try:
        sys.exit(main())
    except PipelineError as err:
        print(f"\nerror: {err}\n", file=sys.stderr)
        sys.exit(1)
