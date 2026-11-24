"""Config loading, defaults and validation."""

from __future__ import annotations

import tempfile
import textwrap
import unittest
from pathlib import Path

from . import _path  # noqa: F401

from virus_allostery.config import DEFAULTS, Config, load_config, validate
from virus_allostery.errors import ConfigError
from virus_allostery.steps import STEPS, should_skip, step_by_number

REPO = Path(__file__).resolve().parent.parent

MINIMAL = textwrap.dedent("""
    run_name: unit_test
    taxon:
      name: Testviridae
    reference:
      species_string: "Test virus alpha"
      anchor_motif: GDD
      anchor_resnum: 100
      sanity_check: {resnum: 50, residue: K}
    search:
      database: data/db/test
    complex:
      partners: []
""")


def write_config(directory: Path, text: str, name="config.yaml") -> Path:
    path = directory / name
    path.write_text(text)
    return path


class TestShippedConfigs(unittest.TestCase):
    def test_coronaviridae_config_is_valid(self):
        config = load_config(REPO / "config" / "coronaviridae.yaml")
        self.assertEqual(config.run_name, "coronaviridae_2026")
        self.assertEqual(len(config.partners), 2)
        self.assertEqual(config.get("complex.layout"), "same_polyprotein")

    def test_coronaviridae_keeps_the_original_thresholds(self):
        config = load_config(REPO / "config" / "coronaviridae.yaml")
        self.assertEqual(config.get("pockets.min_probability"), 0.30)
        self.assertEqual(config.get("pockets.consensus_min_overlap"), 0.30)
        self.assertEqual(config.get("ranking.min_rdrp_pct"), 30)
        self.assertEqual(config.get("ranking.min_palm_pct"), 12)
        self.assertEqual(config.get("ranking.min_avg_conservation"), 80)
        self.assertEqual(config.get("ranking.max_gap"), 8)
        self.assertEqual(config.get("ranking.weights"),
                         {"avg_rdrp": 1, "avg_palm": 2, "avg_cons": 1})
        self.assertEqual(config.get("conservation.coverage_denominator"), "fixed")

    def test_mini_fixture_config_is_valid(self):
        config = load_config(REPO / "tests" / "data" / "mini" / "config.yaml")
        self.assertEqual(config.run_name, "mini_test")


class TestDefaults(unittest.TestCase):
    def test_defaults_are_merged_under_user_values(self):
        with tempfile.TemporaryDirectory() as tmp:
            config = load_config(write_config(Path(tmp), MINIMAL))
        self.assertEqual(config.get("pockets.consensus_min_overlap"),
                         DEFAULTS["pockets"]["consensus_min_overlap"])
        self.assertEqual(config.get("taxon.name"), "Testviridae")

    def test_user_values_win(self):
        text = MINIMAL + "pockets:\n  consensus_min_overlap: 0.75\n"
        with tempfile.TemporaryDirectory() as tmp:
            config = load_config(write_config(Path(tmp), text))
        self.assertEqual(config.get("pockets.consensus_min_overlap"), 0.75)
        # sibling defaults survive the merge
        self.assertEqual(config.get("pockets.detectors"), ["fpocket", "p2rank"])

    def test_missing_key_raises(self):
        config = Config({"a": {"b": 1}})
        self.assertEqual(config.get("a.b"), 1)
        self.assertEqual(config.get("a.c", "fallback"), "fallback")
        with self.assertRaises(ConfigError):
            config.get("a.c")


class TestValidation(unittest.TestCase):
    def _invalid(self, text):
        with tempfile.TemporaryDirectory() as tmp:
            with self.assertRaises(ConfigError) as ctx:
                load_config(write_config(Path(tmp), text))
        return str(ctx.exception)

    def test_all_problems_reported_at_once(self):
        text = textwrap.dedent("""
            run_name: "not a valid name"
            taxon: {}
            reference:
              anchor_motif: ZZZ
              anchor_resnum: -4
            complex:
              layout: nonsense
        """)
        message = self._invalid(text)
        self.assertIn("run_name", message)
        self.assertIn("taxon.name", message)
        self.assertIn("anchor_motif", message)
        self.assertIn("anchor_resnum", message)
        self.assertIn("complex.layout", message)

    def test_a_missing_sanity_check_is_chosen_automatically(self):
        """No longer an error: step 002 picks a residue the reference agrees on."""
        text = MINIMAL.replace("  sanity_check: {resnum: 50, residue: K}\n", "")
        with tempfile.TemporaryDirectory() as tmp:
            load_config(write_config(Path(tmp), text))

    def test_a_malformed_sanity_check_is_still_rejected(self):
        text = MINIMAL.replace("{resnum: 50, residue: K}", "{resnum: fifty, residue: KK}")
        message = self._invalid(text)
        self.assertIn("sanity_check.resnum", message)
        self.assertIn("sanity_check.residue", message)

    def test_partner_needs_a_query_fasta(self):
        text = MINIMAL.replace(
            "  partners: []",
            "  partners:\n    - {name: cofactor, copies: 1}")
        self.assertIn("query_fasta", self._invalid(text))

    def test_segmented_partner_needs_pairing_fields(self):
        text = MINIMAL.replace(
            "  partners: []",
            "  layout: segmented\n"
            "  partners:\n"
            "    - name: PA\n"
            "      copies: 1\n"
            "      query_fasta: data/queries/pa.faa\n"
            "      pair_by: []")
        self.assertIn("pair_by", self._invalid(text))

    def test_import_mode_needs_a_results_dir(self):
        text = MINIMAL + "external:\n  colabfold:\n    mode: import\n"
        self.assertIn("results_dir", self._invalid(text))

    def test_inverted_length_range(self):
        text = MINIMAL.replace(
            "  name: Testviridae",
            "  name: Testviridae\n  length_range: [1000, 800]")
        self.assertIn("inverted", self._invalid(text))

    def test_zero_weights_rejected(self):
        text = MINIMAL + "ranking:\n  weights: {avg_rdrp: 0, avg_palm: 0, avg_cons: 0}\n"
        self.assertIn("sum to zero", self._invalid(text))

    def test_unknown_detector(self):
        text = MINIMAL + "pockets:\n  detectors: [fpocket, magic]\n"
        self.assertIn("magic", self._invalid(text))

    def test_monomeric_config_is_valid(self):
        with tempfile.TemporaryDirectory() as tmp:
            config = load_config(write_config(Path(tmp), MINIMAL))
        validate(config)
        self.assertFalse(config.has_partners)


class TestStepSkipping(unittest.TestCase):
    def test_partner_step_skipped_when_monomeric(self):
        with tempfile.TemporaryDirectory() as tmp:
            config = load_config(write_config(Path(tmp), MINIMAL))
        reason = should_skip(step_by_number(6), config)
        self.assertIsNotNone(reason)
        self.assertIn("monomeric", reason)

    def test_partner_step_runs_when_partners_are_configured(self):
        config = load_config(REPO / "config" / "coronaviridae.yaml")
        self.assertIsNone(should_skip(step_by_number(6), config))

    def test_partner_only_steps_are_skipped_for_a_monomer(self):
        """3-5 find the polyprotein a polymerase came from, for step 6 alone."""
        with tempfile.TemporaryDirectory() as tmp:
            config = load_config(write_config(Path(tmp), MINIMAL))
        skipped = [s.number for s in STEPS if should_skip(s, config)]
        self.assertEqual(skipped, [3, 4, 5, 6])

    def test_nothing_downstream_reads_the_skipped_steps(self):
        """The reason the skip is safe: only step 6 consumes steps 3-5."""
        import re
        src = Path(__file__).resolve().parent.parent / "src" / "virus_allostery"
        # the check must be able to fail: step 006 does read step 005
        self.assertRegex((src / "s006_partners.py").read_text(), r"step_dir\(5\b")
        for module in sorted(src.glob("s0*.py")):
            number = int(module.name[1:4])
            if number in (3, 4, 5, 6):
                continue
            text = module.read_text()
            for reads in (3, 4, 5):
                self.assertNotRegex(
                    text, rf"step_dir\({reads}\b",
                    f"{module.name} reads step {reads}'s output, so skipping it "
                    "for a monomer would break this step")

    def test_all_steps_run_when_partners_are_configured(self):
        config = load_config(REPO / "config" / "coronaviridae.yaml")
        self.assertEqual([s.number for s in STEPS if should_skip(s, config)], [])

    def test_a_monomer_needs_no_search_database(self):
        text = "\n".join(l for l in MINIMAL.splitlines()
                         if "database: data/db/test" not in l and l.strip() != "search:")
        with tempfile.TemporaryDirectory() as tmp:
            config = load_config(write_config(Path(tmp), text))
        self.assertFalse(config.has_partners)
        self.assertIsNone(config.get("search.database", None))

    def test_partners_without_a_database_is_an_error(self):
        text = "\n".join(l for l in MINIMAL.splitlines()
                         if "database: data/db/test" not in l and l.strip() != "search:")
        text = text.replace("partners: []",
                            "partners:\n    - {name: P, copies: 1, query_fasta: q.faa}")
        with tempfile.TemporaryDirectory() as tmp:
            with self.assertRaises(ConfigError) as ctx:
                load_config(write_config(Path(tmp), text))
        self.assertIn("search.database is required", str(ctx.exception))

    def test_every_step_has_a_module_and_a_directory(self):
        numbers = [s.number for s in STEPS]
        self.assertEqual(numbers, sorted(numbers))
        self.assertEqual(len(set(numbers)), len(numbers))
        for spec in STEPS:
            self.assertTrue(spec.dirname.startswith(f"s{spec.number:03d}_"))


if __name__ == "__main__":
    unittest.main()
