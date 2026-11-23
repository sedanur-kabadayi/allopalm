"""Deriving the numbering frame from a structure, and percentile thresholds.

No network: ``fetch_entity`` is the only part that talks to PDBe and everything
below it is pure, so the tests build an Entity directly.
"""

from __future__ import annotations

import unittest

from . import _path  # noqa: F401

from virus_allostery.errors import ValidationError
from virus_allostery.pdb_frame import (MIN_ANCHOR_DISTANCE, Entity, Residue,
                                       cross_check, locate_motif, propose_frame,
                                       propose_sanity_residues)
from virus_allostery.s012_rank_pockets import resolve_threshold

ONE_TO_THREE = {
    "A": "ALA", "C": "CYS", "D": "ASP", "E": "GLU", "F": "PHE", "G": "GLY",
    "H": "HIS", "I": "ILE", "K": "LYS", "L": "LEU", "M": "MET", "N": "ASN",
    "P": "PRO", "Q": "GLN", "R": "ARG", "S": "SER", "T": "THR", "V": "VAL",
    "W": "TRP", "Y": "TYR",
}


def make_entity(sequence: str, *, offset: int = 0, missing=()) -> Entity:
    """An Entity whose author numbers run ``seqres + offset``."""
    residues = [
        Residue(seqres=i + 1, author=i + 1 + offset, name=ONE_TO_THREE[aa])
        for i, aa in enumerate(sequence) if (i + 1) not in set(missing)
    ]
    return Entity(pdb_id="0tst", entity_id=1, chain="A", sequence=sequence,
                  molecule_name="test polymerase", residues=residues)


# a 900-aa protein with SDD at 759, W at 162, and D at 618
SEQ = (["A"] * 900)
for _i, _aa in ((161, "W"), (617, "D"), (758, "S"), (759, "D"), (760, "D")):
    SEQ[_i] = _aa
SEQUENCE = "".join(SEQ)


class TestMotifLocation(unittest.TestCase):
    def test_one_based_positions(self):
        self.assertEqual(locate_motif(SEQUENCE, "SDD"), [759])

    def test_all_occurrences(self):
        self.assertEqual(locate_motif("GDDxxGDD", "GDD"), [1, 6])

    def test_absent_motif(self):
        self.assertEqual(locate_motif(SEQUENCE, "GDN"), [])

    def test_empty_motif_rejected(self):
        self.assertRaises(ValidationError, locate_motif, SEQUENCE, "")


class TestFrameProposal(unittest.TestCase):
    def test_reads_the_author_number_not_the_index(self):
        """The whole point: the number comes from the structure."""
        proposal = propose_frame(make_entity(SEQUENCE), "SDD")
        self.assertEqual(proposal.seqres_position, 759)
        self.assertEqual(proposal.anchor_resnum, 759)

    def test_author_offset_is_followed(self):
        """A structure numbered from 1000 gives 1758, not 759."""
        proposal = propose_frame(make_entity(SEQUENCE, offset=999), "SDD")
        self.assertEqual(proposal.seqres_position, 759)
        self.assertEqual(proposal.anchor_resnum, 1758)

    def test_missing_motif_mentions_gdd(self):
        with self.assertRaises(ValidationError) as ctx:
            propose_frame(make_entity(SEQUENCE), "GDN")
        self.assertIn("GDD", str(ctx.exception))

    def test_repeated_motif_aborts_without_an_occurrence(self):
        entity = make_entity("GDD" + "A" * 300 + "GDD")
        with self.assertRaises(ValidationError) as ctx:
            propose_frame(entity, "GDD")
        self.assertIn("occurs 2 times", str(ctx.exception))

    def test_repeated_motif_with_an_occurrence(self):
        entity = make_entity("GDD" + "A" * 300 + "GDD")
        self.assertEqual(propose_frame(entity, "GDD", 2).anchor_resnum, 304)

    def test_unobserved_motif_is_refused(self):
        """A residue absent from the model has no author number to read."""
        entity = make_entity(SEQUENCE, missing=[759])
        with self.assertRaises(ValidationError) as ctx:
            propose_frame(entity, "SDD")
        self.assertIn("not observed", str(ctx.exception))


class TestSanityCandidates(unittest.TestCase):
    def test_candidates_are_far_from_the_anchor(self):
        entity = make_entity(SEQUENCE)
        for resnum, _ in propose_sanity_residues(entity, 759):
            self.assertGreaterEqual(abs(resnum - 759), MIN_ANCHOR_DISTANCE)

    def test_rare_residues_come_first(self):
        """A shift landing on another tryptophan is less likely than on alanine."""
        entity = make_entity(SEQUENCE)
        self.assertEqual(propose_sanity_residues(entity, 759)[0], (162, "W"))

    def test_proposal_carries_candidates(self):
        self.assertTrue(propose_frame(make_entity(SEQUENCE), "SDD").sanity_candidates)


class TestCrossCheck(unittest.TestCase):
    """Two sources, one number -- the check that makes the value evidence."""

    def setUp(self):
        self.proposal = propose_frame(make_entity(SEQUENCE), "SDD")

    def test_agreement_reports_nothing(self):
        self.assertEqual(cross_check(self.proposal, SEQUENCE, (162, "W")), [])

    def test_polyprotein_is_caught(self):
        """The failure this exists for: SDD at 759 in nsp12, ~4852 in ORF1ab."""
        problems = cross_check(self.proposal, "A" * 4093 + SEQUENCE)
        self.assertEqual(len(problems), 1)
        self.assertIn("polyprotein", problems[0])
        self.assertIn("-4092", problems[0])

    def test_wrong_protein_is_caught(self):
        problems = cross_check(self.proposal, "A" * 900)
        self.assertIn("not the same protein", problems[0])

    def test_sanity_residue_disagreement_is_caught(self):
        """Even when the motif agrees, a second anchor can still disagree."""
        mutated = SEQUENCE[:161] + "A" + SEQUENCE[162:]
        problems = cross_check(self.proposal, mutated, (162, "W"))
        self.assertEqual(len(problems), 1)
        self.assertIn("sanity check disagrees", problems[0])

    def test_sanity_outside_the_sequence_is_caught(self):
        problems = cross_check(self.proposal, SEQUENCE, (5000, "W"))
        self.assertIn("outside the reference sequence", problems[0])


class TestPercentileThresholds(unittest.TestCase):
    VALUES = [float(x) for x in range(1, 101)]      # 1..100

    def test_plain_numbers_pass_through(self):
        self.assertEqual(resolve_threshold(30, self.VALUES), 30.0)
        self.assertEqual(resolve_threshold(12.5, self.VALUES), 12.5)

    def test_percentile_is_resolved_from_the_data(self):
        self.assertAlmostEqual(resolve_threshold("p50", self.VALUES), 50.5, places=1)
        self.assertAlmostEqual(resolve_threshold("p0", self.VALUES), 1.0, places=1)
        self.assertAlmostEqual(resolve_threshold("p100", self.VALUES), 100.0, places=1)

    def test_case_insensitive_and_whitespace_tolerant(self):
        self.assertAlmostEqual(resolve_threshold(" P85 ", self.VALUES),
                               resolve_threshold("p85", self.VALUES))

    def test_fractional_percentile(self):
        self.assertTrue(resolve_threshold("p87.5", self.VALUES) > 80)

    def test_garbage_is_rejected(self):
        for bad in ("eighty", "85", "p", "pp85", "%85"):
            with self.assertRaises(ValidationError, msg=bad):
                resolve_threshold(bad, self.VALUES)

    def test_out_of_range_percentile_rejected(self):
        self.assertRaises(ValidationError, resolve_threshold, "p101", self.VALUES)

    def test_empty_data_is_an_error_not_a_silent_zero(self):
        with self.assertRaises(ValidationError) as ctx:
            resolve_threshold("p85", [])
        self.assertIn("no values", str(ctx.exception))


if __name__ == "__main__":
    unittest.main()
