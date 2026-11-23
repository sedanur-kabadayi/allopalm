"""The driver's caching: --resume, --force, and cache invalidation.

The cache key is computed in two places -- from a step's plan before it runs,
and into the manifest after it ran. If those two drift apart, --resume silently
stops working and every step reruns, which looks like it is "just being
careful" rather than like a bug. These tests pin them together.
"""

from __future__ import annotations

import contextlib
import io
import json
import shutil
import tempfile
import unittest
from pathlib import Path

from . import _path  # noqa: F401

from virus_allostery.cli import EXIT_OK, build_parser, main

FIXTURES = Path(__file__).resolve().parent / "data" / "mini"
STEPS = ("--from", "10", "--to", "13")


class DriverTestCase(unittest.TestCase):
    def setUp(self):
        self._tmp = tempfile.TemporaryDirectory()
        self.root = Path(self._tmp.name) / "project"
        shutil.copytree(FIXTURES, self.root)
        self.config = self.root / "config.yaml"

    def tearDown(self):
        self._tmp.cleanup()

    def run_driver(self, *extra):
        """Run the driver, keeping its progress log out of the test output."""
        argv = ["--config", str(self.config), "--project-root", str(self.root),
                *STEPS, *extra]
        with contextlib.redirect_stdout(io.StringIO()):
            return main(argv)

    @property
    def manifest(self):
        path = self.root / "results" / "mini_test" / "manifest.json"
        return json.loads(path.read_text())

    def statuses(self):
        return {rec["step"]: rec["status"] for rec in self.manifest["steps"]}

    def runs(self):
        """How many times each step has actually executed.

        Read from the manifest history rather than from finished_at, which has
        one-second resolution and so cannot tell two runs of this suite apart.
        """
        counts = {}
        for entry in self.manifest["history"]:
            counts[entry["step"]] = counts.get(entry["step"], 0) + 1
        return counts


class TestFirstRun(DriverTestCase):
    def test_runs_and_records_every_step(self):
        self.assertEqual(self.run_driver(), EXIT_OK)
        self.assertEqual(self.statuses(), {10: "ok", 11: "ok", 12: "ok", 13: "ok"})

    def test_manifest_records_hashes_and_counts(self):
        self.run_driver()
        records = {rec["step"]: rec for rec in self.manifest["steps"]}
        for step in (10, 11, 12, 13):
            self.assertTrue(records[step]["params_hash"])
            self.assertTrue(records[step]["inputs_hash"])
            self.assertTrue(records[step]["inputs"])
            self.assertTrue(records[step]["outputs"])
        self.assertEqual(records[12]["counts"]["regions"], 2)
        self.assertEqual(records[13]["counts"]["columns_universal"], 2)

    def test_inputs_carry_a_content_hash(self):
        self.run_driver()
        records = {rec["step"]: rec for rec in self.manifest["steps"]}
        for entry in records[11]["inputs"]:
            self.assertTrue(entry["exists"])
            self.assertTrue(entry["sha256"])


class TestResume(DriverTestCase):
    def test_nothing_reruns_when_nothing_changed(self):
        self.run_driver()
        before = self.runs()
        self.assertEqual(self.run_driver("--resume"), EXIT_OK)
        self.assertEqual(self.runs(), before,
                         "a resume with no changes reran at least one step")

    def test_force_reruns_only_that_step(self):
        self.run_driver()
        before = self.runs()
        self.assertEqual(self.run_driver("--resume", "--force", "12"), EXIT_OK)
        after = self.runs()
        self.assertEqual(after[12], before[12] + 1)
        for step in (10, 11, 13):
            self.assertEqual(after[step], before[step],
                             f"step {step} reran although only 12 was forced")

    def test_a_missing_output_reruns_the_step(self):
        self.run_driver()
        before = self.runs()
        (self.root / "results" / "mini_test" / "s012_rank_pockets"
         / "pocket_region_ranking.csv").unlink()
        self.run_driver("--resume")
        self.assertEqual(self.runs()[12], before[12] + 1)


class TestInvalidation(DriverTestCase):
    def _edit(self, old, new):
        self.config.write_text(self.config.read_text().replace(old, new))

    def test_changing_a_threshold_reruns_the_steps_that_read_it(self):
        """max_gap is read by 012 (clustering) and reaches 013 through its
        output. 010 and 011 never see it."""
        self.run_driver()
        before = self.runs()
        self._edit("max_gap: 8", "max_gap: 3")
        self.run_driver("--resume")
        after = self.runs()

        self.assertEqual(after[10], before[10], "010 does not read max_gap")
        self.assertEqual(after[11], before[11], "011 does not read max_gap")
        self.assertEqual(after[12], before[12] + 1, "012 clusters with max_gap")

    def test_the_change_cascades_downstream(self):
        """013 reruns because 012's output -- its input -- changed."""
        self.run_driver()
        before = self.runs()
        self._edit("max_gap: 8", "max_gap: 3")
        self.run_driver("--resume")
        self.assertEqual(self.runs()[13], before[13] + 1)

        regions = (self.root / "results" / "mini_test" / "s013_frustration"
                   / "pocket_region_ranking_frustration.csv").read_text()
        # at max_gap 3 the 26->30 jump splits the big region in two
        self.assertIn("D_20-D_26", regions)

    def test_changing_a_frustration_threshold_reruns_only_013(self):
        self.run_driver()
        before = self.runs()
        self._edit("min_highly_frustrated_pct: 50", "min_highly_frustrated_pct: 95")
        self.run_driver("--resume")
        after = self.runs()
        for step in (10, 11, 12):
            self.assertEqual(after[step], before[step])
        self.assertEqual(after[13], before[13] + 1)


class TestDryRun(DriverTestCase):
    def test_dry_run_writes_nothing(self):
        results = self.root / "results" / "mini_test"
        before = sorted(p.name for p in results.iterdir())
        self.assertEqual(self.run_driver("--dry-run"), EXIT_OK)
        self.assertEqual(sorted(p.name for p in results.iterdir()), before)
        self.assertFalse((results / "manifest.json").exists())

    def test_dry_run_after_a_real_run_reports_cached(self):
        self.run_driver()
        before = self.runs()
        self.assertEqual(self.run_driver("--resume", "--dry-run"), EXIT_OK)
        self.assertEqual(self.runs(), before)


class TestArguments(DriverTestCase):
    def test_from_after_to_is_rejected(self):
        argv = ["--config", str(self.config), "--project-root", str(self.root),
                "--from", "12", "--to", "10"]
        self.assertNotEqual(main(argv), EXIT_OK)

    def test_unknown_force_step_is_rejected(self):
        argv = ["--config", str(self.config), "--project-root", str(self.root),
                *STEPS, "--force", "99"]
        self.assertNotEqual(main(argv), EXIT_OK)

    def test_list_steps_needs_no_config(self):
        out = io.StringIO()
        with contextlib.redirect_stdout(out):
            self.assertEqual(main(["--list-steps"]), EXIT_OK)
        self.assertIn("s013_frustration", out.getvalue())

    def test_parser_defaults_span_every_step(self):
        args = build_parser().parse_args(["--config", "x.yaml"])
        self.assertEqual(args.from_step, 1)
        self.assertEqual(args.to_step, 13)


if __name__ == "__main__":
    unittest.main()
