"""End-to-end regression over the mini fixture set.

Runs steps 010 -> 013 from cached intermediate files -- the same thing the
coronavirus regression test does, on a fixture small enough to finish in
milliseconds.  It pins the numbers the refactor must not change.

The fixtures are built so that the answers are known by construction:

* polymerase residues 20-26 and 30 are pocket-lining in both model sets, as
  are 7-10; a gap of 10 between them means two regions at max_gap 8
* palmcore columns 18 and 22 (polymerase residues 22 and 26) are invariant and
  highly frustrated in every covering sequence -- the universal class
* column 26 (residue 30) is 8x V, 1x I, 1x gap: frustrated only in the
  sequences carrying the consensus residue, so frustration tracks identity
* column 13 (residue 17) is frustrated in both the consensus and the
  non-consensus sequences, so it does not track identity
* u010 is missing one residue in the middle, so its pairwise alignment is two
  blocks: palmcore 26-29 sits at polymerase 31-34, not 30-33.  The affine
  offset step 010 used to apply got that structure wrong by one.

The expected residue list is unchanged by the 2026-12 counting-space fix,
which is the point: the reference pair here aligns in a single ungapped block,
and where an affine offset is valid the bridge must agree with it exactly.
"""

from __future__ import annotations

import logging
import shutil
import tempfile
import unittest
from pathlib import Path

from . import _path  # noqa: F401

from virus_allostery import s010_consensus, s011_conserved, s012_rank_pockets
from virus_allostery import s013_frustration
from virus_allostery.config import load_config
from virus_allostery.paths import RunPaths
from virus_allostery.util import configure_logging, read_table

FIXTURES = Path(__file__).resolve().parent / "data" / "mini"


class MiniPipelineTestCase(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        configure_logging(logging.CRITICAL)
        cls._tmp = tempfile.TemporaryDirectory()
        root = Path(cls._tmp.name) / "project"
        shutil.copytree(FIXTURES, root)

        cls.config = load_config(root / "config.yaml")
        cls.paths = RunPaths(root, cls.config.run_name,
                             cls.config.get("results_root", "results"))

        cls.r010 = s010_consensus.run(cls.config, cls.paths)
        cls.r011 = s011_conserved.run(cls.config, cls.paths)
        cls.r012 = s012_rank_pockets.run(cls.config, cls.paths)
        cls.r013 = s013_frustration.run(cls.config, cls.paths)

    @classmethod
    def tearDownClass(cls):
        cls._tmp.cleanup()

    def table(self, step, name):
        return read_table(self.paths.step_dir(step, create=False) / name)


class TestConsensus(MiniPipelineTestCase):
    def test_both_model_sets_produce_pockets(self):
        self.assertEqual(self.r010.counts["structures_complex"], 3)
        self.assertEqual(self.r010.counts["structures_palmcore"], 3)

    def test_pocket_count(self):
        # 2 pockets x (3 complex + 3 palmcore) structures
        self.assertEqual(self.r010.counts["consensus_pockets"], 12)

    def test_step_010_keeps_each_model_in_its_own_numbering(self):
        """s010 used to project here, with an affine offset that is wrong
        somewhere for half of all real pairs. It projects nothing now; s011
        does the joining."""
        rows = self.table(10, "consensus_pockets.csv")
        palm = [r for r in rows if r["model_set"] == "palmcore"]
        residues = {int(x) for r in palm for x in r["residues"].split()}
        self.assertIn(18, residues)             # palmcore residue 18, as modelled
        self.assertEqual({r["space"] for r in palm}, {"palmcore_model"})

        # 22 is in this set too -- as palmcore residue 22, which is polymerase
        # residue 26, not polymerase residue 22. The same integer naming two
        # different residues is exactly what made the old intersection wrong,
        # so the column says which space the numbers are in.
        self.assertIn(22, residues)
        complex_rows = [r for r in self.table(10, "consensus_pockets.csv")
                        if r["model_set"] == "complex"]
        self.assertEqual({r["space"] for r in complex_rows}, {"polymerase_model"})

    def test_step_011_renames_palmcore_residues_through_the_bridge(self):
        """palmcore 18 -> polymerase 22 and palmcore 22 -> polymerase 26."""
        rows = {int(r["resnum"]): r for r in
                self.table(11, "consensus_pocket_residues.csv")}
        self.assertIn(22, rows)
        self.assertIn(26, rows)
        self.assertEqual(int(rows[22]["palmcore_column"]), 17)   # 0-based
        self.assertEqual(int(rows[26]["palmcore_column"]), 21)

    def test_the_space_column_says_which_numbering_a_row_is_in(self):
        rows = self.table(10, "consensus_pockets.csv")
        spaces = {r["model_set"]: r["space"] for r in rows}
        self.assertEqual(spaces, {"palmcore": "palmcore_model",
                                  "complex": "polymerase_model"})


class TestConserved(MiniPipelineTestCase):
    def test_residues_common_to_both_model_sets(self):
        rows = self.table(11, "consensus_pocket_residues.csv")
        resnums = sorted(int(r["resnum"]) for r in rows)
        self.assertEqual(resnums, [7, 8, 9, 10, 20, 21, 22, 23, 24, 25, 26, 30])

    def test_numbering_frame_was_derived_and_checked(self):
        self.assertIn("SDD@21", self.r011.parameters["numbering_frame"])
        self.assertIn("offset +1", self.r011.parameters["numbering_frame"])

    def test_reference_resolved_from_the_species_string(self):
        self.assertEqual(self.r011.parameters["reference_polymerase"],
                         "YP_TEST001.1")

    def test_fixed_denominator_counts_every_structure(self):
        """10 palmcore models exist, 3 produced pockets: 3/10 = 30%."""
        self.assertEqual(self.r011.parameters["n_palm_denominator"], 10)
        rows = {int(r["resnum"]): r for r in
                self.table(11, "consensus_pocket_residues.csv")}
        self.assertAlmostEqual(float(rows[22]["palmcore_pocket_pct"]), 30.0)
        self.assertAlmostEqual(float(rows[22]["rdrp_pocket_pct"]), 100.0)

    def test_amino_acid_comes_from_the_reference_frame(self):
        rows = {int(r["resnum"]): r for r in
                self.table(11, "consensus_pocket_residues.csv")}
        self.assertEqual(rows[22]["amino_acid"], "D")
        self.assertEqual(rows[26]["amino_acid"], "K")
        self.assertEqual(rows[30]["amino_acid"], "V")

    def test_palmcore_coverage_is_carried(self):
        rows = {int(r["resnum"]): r for r in
                self.table(11, "consensus_pocket_residues.csv")}
        # residue 30 is gapped in u010
        self.assertEqual(int(rows[30]["palmcore_coverage"]), 9)
        self.assertEqual(int(rows[22]["palmcore_coverage"]), 10)


class TestRanking(MiniPipelineTestCase):
    def test_two_regions(self):
        self.assertEqual(self.r012.counts["regions"], 2)

    def test_region_boundaries(self):
        regions = {r["residue_range"]: r for r in
                   self.table(12, "pocket_region_ranking.csv")}
        self.assertEqual(sorted(regions), ["D_20-D_30", "D_7-D_10"])
        self.assertEqual(int(regions["D_20-D_30"]["n_residues"]), 8)
        self.assertEqual(int(regions["D_7-D_10"]["n_residues"]), 4)

    def test_ranked_by_combined_score(self):
        rows = self.table(12, "pocket_region_ranking.csv")
        scores = [float(r["combined_score"]) for r in rows]
        self.assertEqual(scores, sorted(scores, reverse=True))
        self.assertEqual(rows[0]["rank"], "1")
        self.assertEqual(rows[0]["residue_range"], "D_20-D_30")

    def test_weights_are_applied(self):
        """combined = (1*avg_rdrp + 2*avg_palm + 1*avg_cons) / 4"""
        row = self.table(12, "pocket_region_ranking.csv")[0]
        expected = (float(row["avg_rdrp_pct"])
                    + 2 * float(row["avg_palm_pct"])
                    + float(row["avg_cons"])) / 4
        self.assertAlmostEqual(float(row["combined_score"]), expected, places=1)

    def test_amino_acid_string(self):
        regions = {r["residue_range"]: r for r in
                   self.table(12, "pocket_region_ranking.csv")}
        # residues 20,21,22,23,24,25,26,30 of MKTAYIAKQRQISFVKSHFSSDDAPKGLNVEQWRTYCMLE
        # One letter per residue, in the same order and spacing as `residues`.
        self.assertEqual(regions["D_20-D_30"]["amino_acids"], "S S D D A P K V")
        self.assertEqual(len(regions["D_20-D_30"]["amino_acids"].split()),
                         len(regions["D_20-D_30"]["residues"].split()))


class TestFrustrationStep(MiniPipelineTestCase):
    def test_every_column_is_reported(self):
        rows = self.table(13, "s013_columns.csv")
        self.assertEqual(len(rows), 30)
        self.assertEqual(self.r013.counts["alignment_sequences"], 10)

    def test_two_universal_columns(self):
        self.assertEqual(self.r013.counts["columns_universal"], 2)
        rows = [r for r in self.table(13, "s013_columns.csv")
                if r["universal"] == "1"]
        self.assertEqual(sorted(int(r["resnum"]) for r in rows), [22, 26])

    def test_hits_are_the_columns_that_pass(self):
        hits = self.table(13, "s013_hits.csv")
        self.assertEqual(sorted(int(r["resnum"]) for r in hits), [22, 26, 30])

    def test_identity_tracking_column(self):
        rows = {int(r["resnum"]): r for r in self.table(13, "s013_columns.csv")
                if r["resnum"]}
        row = rows[30]
        self.assertEqual(row["frustration_tracks_identity"], "1")
        self.assertEqual(int(row["coverage"]), 9)
        self.assertEqual(int(row["n_consensus"]), 8)
        self.assertEqual(float(row["pct_consensus_highly"]), 100.0)
        self.assertEqual(int(row["n_other"]), 1)
        self.assertEqual(float(row["pct_other_highly"]), 0.0)

    def test_column_that_averages_high_does_not_track_identity(self):
        rows = {int(r["resnum"]): r for r in self.table(13, "s013_columns.csv")
                if r["resnum"]}
        row = rows[17]
        self.assertEqual(float(row["pct_highly_frustrated"]), 100.0)
        self.assertEqual(float(row["pct_other_highly"]), 100.0)
        self.assertEqual(row["frustration_tracks_identity"], "0")
        self.assertEqual(row["passes_thresholds"], "0")  # 70% identity < 85

    def test_coverage_percentages_use_the_covering_denominator(self):
        rows = {int(r["resnum"]): r for r in self.table(13, "s013_columns.csv")
                if r["resnum"]}
        # 8 of the 9 covering sequences are frustrated, not 8 of 10
        self.assertAlmostEqual(float(rows[30]["pct_highly_frustrated"]), 88.9,
                               places=1)
        self.assertAlmostEqual(float(rows[30]["identity_pct"]), 88.9, places=1)
        self.assertEqual(float(rows[30]["coverage_pct"]), 90.0)

    def test_invariant_column_has_full_information_content(self):
        import math

        rows = {int(r["resnum"]): r for r in self.table(13, "s013_columns.csv")
                if r["resnum"]}
        self.assertAlmostEqual(float(rows[22]["information_bits"]),
                               math.log2(20), places=2)


class TestFrustrationMergedIntoRanking(MiniPipelineTestCase):
    def setUp(self):
        self.regions = {r["residue_range"]: r for r in
                        self.table(13, "pocket_region_ranking_frustration.csv")}

    def test_original_columns_survive(self):
        self.assertEqual(int(self.regions["D_20-D_30"]["n_residues"]), 8)
        self.assertEqual(self.regions["D_20-D_30"]["rank"], "1")

    def test_frustrated_conserved_residues_listed(self):
        row = self.regions["D_20-D_30"]
        self.assertEqual(int(row["n_frustrated_conserved"]), 3)
        self.assertEqual(row["frustrated_conserved_residues"], "D22 K26 V30")

    def test_universal_flag(self):
        self.assertEqual(self.regions["D_20-D_30"]["has_universal_residue"], "1")
        self.assertEqual(self.regions["D_20-D_30"]["candidate_class"], "universal")

    def test_region_without_frustration_is_not_flagged(self):
        row = self.regions["D_7-D_10"]
        self.assertEqual(int(row["n_frustrated_conserved"]), 0)
        self.assertEqual(row["has_universal_residue"], "0")
        self.assertEqual(row["candidate_class"], "")

    def test_tracking_residue_reported(self):
        self.assertEqual(self.regions["D_20-D_30"]["tracks_identity_at"], "V30")

    def test_pocket_frustration_summary(self):
        row = self.regions["D_20-D_30"]
        self.assertEqual(float(row["max_pct_highly_frustrated"]), 100.0)
        self.assertLess(float(row["min_frustration_index"]), 0)


if __name__ == "__main__":
    unittest.main()
