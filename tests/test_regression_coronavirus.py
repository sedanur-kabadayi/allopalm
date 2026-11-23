"""Regression test against the real coronavirus run.

This is the test that answers "did the refactor change a result?".  It runs
steps 010 -> 013 from cached intermediate files of the original run and asserts
that the ranked regions come out as they did before.

It **skips** until the cached intermediates are in place, because the twelve
original scripts were committed without their outputs.  To activate it:

    tests/data/coronavirus/
        config.yaml                      # usually a copy of config/coronaviridae.yaml
        frustration.csv                  # FrustraAI per-residue output
        expected_regions.csv             # the ranked table as it is today
        results/coronaviridae_2026/
            s002_rdrp/palmcore_rdrp_mapping.csv
            s007_complex_fasta/chain_map.tsv
            s008_parse_pockets/fpocket_residues.csv
            s008_parse_pockets/p2rank_residues.csv
            s009_align/residue_mapping.csv
            s009_align/rdrp_msa.fasta
            s009_align/palmcore_msa.fasta

``expected_regions.csv`` needs at least ``residue_range`` and
``combined_score``; ``rank`` and ``n_residues`` are checked when present.

Run ``python scripts/make_regression_fixture.py --help`` for a walk-through of
where each file comes from.
"""

from __future__ import annotations

import logging
import shutil
import tempfile
import unittest
from pathlib import Path

from . import _path  # noqa: F401

FIXTURES = Path(__file__).resolve().parent / "data" / "coronavirus"
EXPECTED = FIXTURES / "expected_regions.csv"

SKIP_REASON = (
    f"no cached coronavirus intermediates at {FIXTURES} "
    "(see this module's docstring for the layout)"
)


@unittest.skipUnless(EXPECTED.exists(), SKIP_REASON)
class TestCoronavirusRegression(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        from virus_allostery import (s010_consensus, s011_conserved,
                                     s012_rank_pockets, s013_frustration)
        from virus_allostery.config import load_config
        from virus_allostery.paths import RunPaths
        from virus_allostery.util import configure_logging, read_table

        configure_logging(logging.CRITICAL)
        cls._tmp = tempfile.TemporaryDirectory()
        root = Path(cls._tmp.name) / "project"
        shutil.copytree(FIXTURES, root)

        cls.read_table = staticmethod(read_table)
        cls.config = load_config(root / "config.yaml")
        cls.paths = RunPaths(root, cls.config.run_name,
                             cls.config.get("results_root", "results"))

        s010_consensus.run(cls.config, cls.paths)
        s011_conserved.run(cls.config, cls.paths)
        cls.r012 = s012_rank_pockets.run(cls.config, cls.paths)

        cls.actual = read_table(
            cls.paths.step_dir(12, create=False) / "pocket_region_ranking.csv")
        cls.expected = read_table(EXPECTED)

        cls.r013 = None
        if (root / cls.config.get("frustration.csv", "frustration.csv")).exists():
            cls.r013 = s013_frustration.run(cls.config, cls.paths)

    @classmethod
    def tearDownClass(cls):
        cls._tmp.cleanup()

    def test_same_number_of_regions(self):
        self.assertEqual(len(self.actual), len(self.expected),
                         "the refactor changed how many pocket regions come out")

    def test_same_regions_in_the_same_order(self):
        self.assertEqual([r["residue_range"] for r in self.actual],
                         [r["residue_range"] for r in self.expected])

    def test_same_scores(self):
        for actual, expected in zip(self.actual, self.expected):
            self.assertAlmostEqual(
                float(actual["combined_score"]), float(expected["combined_score"]),
                places=1,
                msg=f"combined_score changed for {expected['residue_range']}",
            )

    def test_same_residue_counts(self):
        if "n_residues" not in self.expected[0]:
            self.skipTest("expected_regions.csv has no n_residues column")
        for actual, expected in zip(self.actual, self.expected):
            self.assertEqual(int(actual["n_residues"]), int(expected["n_residues"]),
                             f"residue count changed for {expected['residue_range']}")

    def test_frustration_annotation_preserves_the_ranking(self):
        if self.r013 is None:
            self.skipTest("no frustration CSV in the fixture")
        annotated = self.read_table(
            self.paths.step_dir(13, create=False)
            / "pocket_region_ranking_frustration.csv")
        self.assertEqual([r["residue_range"] for r in annotated],
                         [r["residue_range"] for r in self.actual])

    def test_universal_columns(self):
        """Two columns met the bar in the original analysis: one in the
        catalytic site (found blind, as a positive control) and one in the
        chosen target region."""
        if self.r013 is None:
            self.skipTest("no frustration CSV in the fixture")
        expected = (FIXTURES / "expected_universal_columns.txt")
        if not expected.exists():
            self.skipTest("no expected_universal_columns.txt in the fixture")
        wanted = sorted(line.strip() for line in expected.read_text().splitlines()
                        if line.strip() and not line.startswith("#"))
        rows = self.read_table(
            self.paths.step_dir(13, create=False) / "s013_columns.csv")
        found = sorted(f"{r['consensus']}{r['resnum']}" for r in rows
                       if r["universal"] == "1")
        self.assertEqual(found, wanted)


if __name__ == "__main__":
    unittest.main()
