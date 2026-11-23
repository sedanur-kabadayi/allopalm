"""Gaps are missing data, not deletions."""

from __future__ import annotations

import math
import unittest

from . import _path  # noqa: F401

from virus_allostery.msa import Alignment, information_content

#            col:  1234
SEQS = {
    "s1": "ACDE",
    "s2": "ACDE",
    "s3": "A-DE",
    "s4": "A-DF",
    "s5": "A-GE",
}


class TestCoverage(unittest.TestCase):
    def setUp(self):
        self.alignment = Alignment(list(SEQS), dict(SEQS))

    def test_fully_covered_invariant_column(self):
        stats = self.alignment.column_stats(0)
        self.assertEqual(stats.coverage, 5)
        self.assertEqual(stats.consensus, "A")
        self.assertEqual(stats.identity_pct, 100.0)
        self.assertTrue(stats.is_invariant)

    def test_percentages_are_over_covering_sequences_only(self):
        """Column 2 is C,C,-,-,- : 100% of the 2 that cover it, not 40%."""
        stats = self.alignment.column_stats(1)
        self.assertEqual(stats.coverage, 2)
        self.assertEqual(stats.n_sequences, 5)
        self.assertEqual(stats.identity_pct, 100.0)
        self.assertEqual(stats.coverage_pct, 40.0)
        self.assertTrue(stats.is_invariant)

    def test_coverage_is_carried_so_it_cannot_be_misread(self):
        stats = self.alignment.column_stats(1)
        self.assertNotEqual(stats.coverage, stats.n_sequences)
        self.assertEqual((stats.coverage, stats.n_sequences), (2, 5))

    def test_mixed_column(self):
        """Column 3 is D,D,D,D,G -> 80% identity over 5 covering."""
        stats = self.alignment.column_stats(2)
        self.assertEqual(stats.coverage, 5)
        self.assertEqual(stats.consensus, "D")
        self.assertEqual(stats.identity_pct, 80.0)
        self.assertFalse(stats.is_invariant)

    def test_all_gap_column(self):
        alignment = Alignment(["a", "b"], {"a": "--", "b": "--"})
        stats = alignment.column_stats(0)
        self.assertEqual(stats.coverage, 0)
        self.assertEqual(stats.consensus, "-")
        self.assertEqual(stats.identity_pct, 0.0)
        self.assertFalse(stats.is_invariant)


class TestPositionMapping(unittest.TestCase):
    def setUp(self):
        self.alignment = Alignment(list(SEQS), dict(SEQS))

    def test_gaps_shift_positions(self):
        """s3 is A-DE: its residue 2 is D, in column 3."""
        mapping = self.alignment.position_to_column("s3")
        self.assertEqual(mapping, {1: 0, 2: 2, 3: 3})

    def test_round_trip(self):
        forward = self.alignment.position_to_column("s3")
        backward = self.alignment.column_to_position("s3")
        for position, column in forward.items():
            self.assertEqual(backward[column], position)

    def test_gap_columns_have_no_position(self):
        backward = self.alignment.column_to_position("s3")
        self.assertNotIn(1, backward)

    def test_ungapped(self):
        self.assertEqual(self.alignment.ungapped("s3"), "ADE")

    def test_resnum_mapping_uses_the_frame(self):
        from virus_allostery.reference import NumberingFrame

        frame = NumberingFrame(offset=100, anchor_motif="A", anchor_resnum=100,
                               anchor_index=0, source_id="s1", length=4)
        mapping = self.alignment.resnum_to_column("s1", frame)
        self.assertEqual(mapping, {100: 0, 101: 1, 102: 2, 103: 3})


class TestInformationContent(unittest.TestCase):
    def test_no_pseudocount_on_an_invariant_column(self):
        """logomaker's default would add a count to every amino acid and show
        phantom letters; an invariant column must score the full log2(20)."""
        alignment = Alignment(["a", "b", "c"], {"a": "K", "b": "K", "c": "K"})
        bits = information_content(alignment.column_stats(0))
        self.assertAlmostEqual(bits, math.log2(20), places=6)

    def test_even_split_scores_one_bit_less(self):
        alignment = Alignment(["a", "b"], {"a": "K", "b": "R"})
        bits = information_content(alignment.column_stats(0))
        self.assertAlmostEqual(bits, math.log2(20) - 1.0, places=6)

    def test_gaps_do_not_dilute(self):
        """A column that is K in everything covering it is invariant whether or
        not other sequences are gapped there."""
        alignment = Alignment(["a", "b", "c"], {"a": "K", "b": "-", "c": "-"})
        bits = information_content(alignment.column_stats(0))
        self.assertAlmostEqual(bits, math.log2(20), places=6)

    def test_empty_column(self):
        alignment = Alignment(["a"], {"a": "-"})
        self.assertEqual(information_content(alignment.column_stats(0)), 0.0)


class TestAlignmentValidation(unittest.TestCase):
    def test_ragged_sequences_rejected(self):
        from virus_allostery.errors import ValidationError

        with self.assertRaises(ValidationError):
            Alignment(["a", "b"], {"a": "ACDE", "b": "ACD"})

    def test_unknown_sequence_id(self):
        from virus_allostery.errors import ValidationError

        alignment = Alignment(["a"], {"a": "ACDE"})
        with self.assertRaises(ValidationError):
            alignment.position_to_column("nope")


if __name__ == "__main__":
    unittest.main()
