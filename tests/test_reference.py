"""The numbering frame and the reference-sequence trap."""

from __future__ import annotations

import unittest

from . import _path  # noqa: F401

from virus_allostery.errors import ValidationError
from virus_allostery.reference import (derive_frame, find_motif_positions,
                                       find_reference_record, organism_of)
from virus_allostery.util import FastaRecord

# SDD at 1-based positions 21-23
REFPOL = "MKTAYIAKQRQISFVKSHFS" + "SDD" + "APKGLNVEQWRTYCMLE"


def record(acc, organism, seq="MKTAY"):
    return FastaRecord(id=acc,
                       description=f"RNA-dependent RNA polymerase [{organism}]",
                       seq=seq)


SARS2 = "Severe acute respiratory syndrome coronavirus 2"
E229 = "Human coronavirus 229E"


class TestOrganismParsing(unittest.TestCase):
    def test_bracketed_organism(self):
        self.assertEqual(organism_of("nsp12 [Human coronavirus 229E]"), E229)

    def test_no_brackets(self):
        self.assertIsNone(organism_of("nsp12"))

    def test_takes_the_trailing_group(self):
        self.assertEqual(
            organism_of("polyprotein [cleaved] [Test virus alpha]"),
            "Test virus alpha",
        )


class TestSpeciesStringTrap(unittest.TestCase):
    """A substring match would pick the wrong virus and shift every number."""

    def setUp(self):
        self.records = [
            record("YP_009725307.1", SARS2),
            record("NP_073550.1", E229),
            record("YP_009944365.1", "Middle East respiratory syndrome coronavirus"),
        ]

    def test_full_string_selects_exactly_one(self):
        found = find_reference_record(self.records, SARS2)
        self.assertEqual(found.id, "YP_009725307.1")

    def test_truncated_species_string_aborts(self):
        """'coronavirus 2' is also a substring of 'Human coronavirus 229E'."""
        with self.assertRaises(ValidationError) as ctx:
            find_reference_record(self.records, "coronavirus 2")
        message = str(ctx.exception)
        self.assertIn("matched no sequence's organism exactly", message)
        # the error names the near miss that would have been picked up
        self.assertIn("229E", message)

    def test_229e_is_not_reachable_by_the_truncated_string(self):
        found = find_reference_record(self.records, E229)
        self.assertEqual(found.id, "NP_073550.1")

    def test_zero_matches_aborts(self):
        with self.assertRaises(ValidationError):
            find_reference_record(self.records, "Influenza A virus")

    def test_ambiguity_resolved_by_refseq(self):
        records = self.records + [record("ABC12345.1", SARS2)]
        found = find_reference_record(records, SARS2)
        self.assertEqual(found.id, "YP_009725307.1")

    def test_ambiguity_without_refseq_aborts(self):
        records = [record("ABC12345.1", SARS2), record("DEF67890.1", SARS2)]
        with self.assertRaises(ValidationError) as ctx:
            find_reference_record(records, SARS2)
        self.assertIn("matched 2 sequences", str(ctx.exception))


class TestMotifSearch(unittest.TestCase):
    def test_positions_are_zero_based(self):
        self.assertEqual(find_motif_positions(REFPOL, "SDD"), [20])

    def test_finds_overlapping_occurrences(self):
        self.assertEqual(find_motif_positions("AAAA", "AA"), [0, 1, 2])


class TestFrameDerivation(unittest.TestCase):
    def test_offset_is_resnum_minus_index(self):
        frame = derive_frame(REFPOL, anchor_motif="SDD", anchor_resnum=21,
                             sanity_check={"resnum": 5, "residue": "Y"})
        self.assertEqual(frame.anchor_index, 20)
        self.assertEqual(frame.offset, 1)
        self.assertEqual(frame.resnum(0), 1)
        self.assertEqual(frame.index(21), 20)

    def test_non_unit_offset(self):
        """A reference that starts partway into the protein."""
        frame = derive_frame(REFPOL, anchor_motif="SDD", anchor_resnum=759,
                             sanity_check={"resnum": 743, "residue": "Y"})
        self.assertEqual(frame.offset, 739)
        self.assertEqual(frame.resnum(frame.anchor_index), 759)

    def test_sanity_check_failure_aborts(self):
        with self.assertRaises(ValidationError) as ctx:
            derive_frame(REFPOL, anchor_motif="SDD", anchor_resnum=21,
                         sanity_check={"resnum": 5, "residue": "D"})
        self.assertIn("expected D at residue 5, found Y", str(ctx.exception))

    def test_missing_motif_aborts_and_mentions_gdd(self):
        with self.assertRaises(ValidationError) as ctx:
            derive_frame(REFPOL, anchor_motif="GDD", anchor_resnum=21)
        self.assertIn("GDD", str(ctx.exception))

    def test_repeated_motif_aborts_rather_than_guessing(self):
        seq = "GDDAAAAGDD"
        with self.assertRaises(ValidationError) as ctx:
            derive_frame(seq, anchor_motif="GDD", anchor_resnum=1)
        self.assertIn("anchor_occurrence", str(ctx.exception))

    def test_repeated_motif_with_occurrence(self):
        seq = "GDDAAAAGDD"
        frame = derive_frame(seq, anchor_motif="GDD", anchor_resnum=100,
                             occurrence=2)
        self.assertEqual(frame.anchor_index, 7)
        self.assertEqual(frame.offset, 93)

    def test_sanity_resnum_outside_sequence_aborts(self):
        with self.assertRaises(ValidationError) as ctx:
            derive_frame(REFPOL, anchor_motif="SDD", anchor_resnum=21,
                         sanity_check={"resnum": 5000, "residue": "Y"})
        self.assertIn("outside the reference sequence", str(ctx.exception))


if __name__ == "__main__":
    unittest.main()
