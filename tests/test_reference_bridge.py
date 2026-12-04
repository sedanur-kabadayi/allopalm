"""The palmcore domain is not the polymerase shifted by a constant.

Steps 010, 011 and 013 each carried

    polymerase_resnum = rdrp_start + (core_resnum - core_start)

which is exact only when the pairwise alignment is one ungapped block.  On the
2026-11 Caliciviridae run 102 of 199 pairs are not -- up to 23 blocks -- and the
shift misnumbers 37.8% of the palmcore residues in the aligned span, so step
011's
``set(rdrp_counts) & set(palm_counts)`` was intersecting integers that named
different residues in the two model sets.  The published rank-1 region came
out of that intersection.

These tests pin the replacement: an explicit per-residue bridge built from the
alignment's own blocks, which refuses to answer where the alignment did not.
"""

from __future__ import annotations

import tempfile
import unittest
from pathlib import Path

from . import _path  # noqa: F401

from virus_allostery.errors import ValidationError
from virus_allostery.msa import Alignment
from virus_allostery.reference_bridge import (BLOCK_FIELDS, Block, ReferenceBridge,
                                              blocks_from_aligned, blocks_to_rows,
                                              build_bridge, core_to_rdrp_positions,
                                              load_blocks)
from virus_allostery.util import write_fasta, write_table
from virus_allostery.util import FastaRecord


def affine(resnum: int, *, rdrp_start: int, core_start: int) -> int:
    """The formula this work removed, kept so the tests can show it failing."""
    return rdrp_start + (resnum - core_start)


class TestBlock(unittest.TestCase):
    def test_a_block_must_be_ungapped_on_both_sides(self):
        with self.assertRaises(ValidationError):
            Block(core_start=1, core_end=10, rdrp_start=40, rdrp_end=45)

    def test_length_counts_both_endpoints(self):
        self.assertEqual(Block(1, 10, 41, 50).length, 10)

    def test_biopython_half_open_becomes_one_based_inclusive(self):
        # Bio.Align .aligned is 0-based, half-open.
        blocks = blocks_from_aligned([(0, 10), (12, 20)], [(40, 50), (55, 63)])
        self.assertEqual([(b.core_start, b.core_end) for b in blocks],
                         [(1, 10), (13, 20)])
        self.assertEqual([(b.rdrp_start, b.rdrp_end) for b in blocks],
                         [(41, 50), (56, 63)])


class TestPositionMap(unittest.TestCase):
    def test_single_block_agrees_with_the_affine_formula(self):
        """The 3% of pairs the old code was right about."""
        blocks = [Block(core_start=1, core_end=5, rdrp_start=41, rdrp_end=45)]
        mapped = core_to_rdrp_positions(blocks)
        for core in range(1, 6):
            self.assertEqual(mapped[core], affine(core, rdrp_start=41, core_start=1))

    def test_a_second_block_breaks_the_affine_formula(self):
        """An insertion in the polymerase shifts everything after it."""
        blocks = [Block(1, 5, 41, 45), Block(6, 10, 60, 64)]
        mapped = core_to_rdrp_positions(blocks)
        self.assertEqual(mapped[5], 45)
        self.assertEqual(mapped[6], 60)            # the real answer
        self.assertEqual(affine(6, rdrp_start=41, core_start=1), 46)
        self.assertNotEqual(mapped[6], affine(6, rdrp_start=41, core_start=1))

    def test_an_unaligned_residue_has_no_answer(self):
        """The affine formula answered for every residue, matched or not."""
        blocks = [Block(1, 5, 41, 45), Block(8, 10, 60, 62)]
        mapped = core_to_rdrp_positions(blocks)
        for core in (6, 7):
            self.assertNotIn(core, mapped)

    def test_displacement_grows_with_the_gap(self):
        blocks = [Block(1, 20, 101, 120), Block(21, 40, 281, 300)]
        mapped = core_to_rdrp_positions(blocks)
        self.assertEqual(mapped[40] - affine(40, rdrp_start=101, core_start=1), 160)


class TestLoadBlocks(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.dir = Path(self.tmp.name)

    def tearDown(self):
        self.tmp.cleanup()

    def _write(self, rows):
        return write_table(self.dir / "pairwise_blocks.csv", rows,
                           fieldnames=BLOCK_FIELDS)

    def test_round_trips_through_the_csv(self):
        blocks = [Block(1, 5, 41, 45), Block(6, 10, 60, 64)]
        path = self._write(blocks_to_rows("u1", "ACC.1", blocks))
        loaded = load_blocks(path)
        self.assertEqual(loaded[("u1", "ACC.1")], blocks)

    def test_keeps_pairs_apart(self):
        rows = (blocks_to_rows("u1", "A.1", [Block(1, 5, 41, 45)])
                + blocks_to_rows("u2", "B.1", [Block(1, 5, 91, 95)]))
        loaded = load_blocks(self._write(rows))
        self.assertEqual(set(loaded), {("u1", "A.1"), ("u2", "B.1")})

    def test_overlapping_blocks_are_refused(self):
        rows = blocks_to_rows("u1", "A.1", [Block(1, 10, 41, 50)])
        rows += blocks_to_rows("u1", "A.1", [Block(5, 14, 80, 89)])
        with self.assertRaises(ValidationError):
            load_blocks(self._write(rows))

    def test_backwards_blocks_are_refused(self):
        rows = blocks_to_rows("u1", "A.1", [Block(1, 10, 41, 50)])
        rows += blocks_to_rows("u1", "A.1", [Block(11, 20, 20, 29)])
        with self.assertRaises(ValidationError):
            load_blocks(self._write(rows))


class _Frame:
    """The only part of a NumberingFrame the bridge writer touches."""

    def __init__(self, offset=1):
        self.offset = offset

    def resnum(self, index):
        return index + self.offset


class TestBuildBridge(unittest.TestCase):
    """A reference palmcore and a reference polymerase, each inside an MSA."""

    CORE = "KLMNPQRS"            # 8 residues
    POLY = "AAAAKLMNWWWWPQRS"    # core 1-4 at 5-8, core 5-8 at 13-16

    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.dir = Path(self.tmp.name)
        self.palm = Alignment(["uREF", "other"],
                              {"uREF": "KLMN--PQRS", "other": "KLMNXXPQRS"})
        self.rdrp = Alignment(["REF.1", "other"],
                              {"REF.1": self.POLY, "other": self.POLY})
        self.blocks_path = write_table(
            self.dir / "pairwise_blocks.csv",
            blocks_to_rows("uREF", "REF.1",
                           [Block(1, 4, 5, 8), Block(5, 8, 13, 16)]),
            fieldnames=BLOCK_FIELDS)

    def tearDown(self):
        self.tmp.cleanup()

    def _bridge(self):
        return build_bridge(palm_alignment=self.palm, rdrp_alignment=self.rdrp,
                            blocks_path=self.blocks_path,
                            palm_reference_id="uREF", rdrp_reference_id="REF.1")

    def test_every_reference_core_position_is_bridged(self):
        bridge = self._bridge()
        self.assertEqual(bridge.n_bridged, 8)
        self.assertEqual(bridge.n_reference_core_positions, 8)

    def test_the_bridge_follows_the_blocks_not_a_shift(self):
        bridge = self._bridge()
        # palm column 0 is core position 1 -> polymerase 5 -> rdrp column 4
        self.assertEqual(bridge.rdrp_column_for_palm(0), 4)
        # palm column 6 is core position 5 -> polymerase 13 -> rdrp column 12
        self.assertEqual(bridge.rdrp_column_for_palm(6), 12)
        # the affine answer for core position 5 would have been 9
        self.assertNotEqual(bridge.rdrp_column_for_palm(6), 8)

    def test_a_gap_column_has_no_counterpart(self):
        bridge = self._bridge()
        for gap_column in (4, 5):          # 'uREF' is gapped there
            self.assertIsNone(bridge.rdrp_column_for_palm(gap_column))

    def test_the_bridge_inverts(self):
        bridge = self._bridge()
        for palm_column, rdrp_column in bridge.palm_to_rdrp.items():
            self.assertEqual(bridge.rdrp_to_palm[rdrp_column], palm_column)

    def test_a_missing_reference_pair_is_an_error_not_an_empty_bridge(self):
        path = write_table(self.dir / "other_blocks.csv",
                           blocks_to_rows("uOTHER", "REF.1", [Block(1, 4, 5, 8)]),
                           fieldnames=BLOCK_FIELDS)
        with self.assertRaises(ValidationError) as ctx:
            build_bridge(palm_alignment=self.palm, rdrp_alignment=self.rdrp,
                         blocks_path=path, palm_reference_id="uREF",
                         rdrp_reference_id="REF.1")
        self.assertIn("reference pair", str(ctx.exception))


class TestMonotonicity(unittest.TestCase):
    def test_a_bridge_that_folds_back_is_refused(self):
        """Two palm columns onto one rdrp column would merge two residues."""
        with self.assertRaises(ValidationError):
            ReferenceBridge(palm_to_rdrp={0: 10, 1: 10},
                            rdrp_column_to_position={10: 1},
                            palm_reference_id="uREF", rdrp_reference_id="REF.1",
                            n_reference_core_positions=2, n_bridged=2)

    def test_a_bridge_that_runs_backwards_is_refused(self):
        with self.assertRaises(ValidationError):
            ReferenceBridge(palm_to_rdrp={0: 20, 1: 10},
                            rdrp_column_to_position={10: 1, 20: 2},
                            palm_reference_id="uREF", rdrp_reference_id="REF.1",
                            n_reference_core_positions=2, n_bridged=2)

    def test_an_increasing_bridge_is_accepted(self):
        bridge = ReferenceBridge(palm_to_rdrp={0: 10, 1: 14, 2: 15},
                                 rdrp_column_to_position={10: 1, 14: 2, 15: 3},
                                 palm_reference_id="uREF",
                                 rdrp_reference_id="REF.1",
                                 n_reference_core_positions=3, n_bridged=3)
        self.assertEqual(bridge.rdrp_column_for_palm(1), 14)


if __name__ == "__main__":  # pragma: no cover
    unittest.main()
