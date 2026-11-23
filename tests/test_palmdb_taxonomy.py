"""The PalmDB taxonomy cross-check."""

from __future__ import annotations

import contextlib
import io
import logging
import shutil
import tempfile
import unittest
from pathlib import Path

from . import _path  # noqa: F401

from virus_allostery import s001_palmcore
from virus_allostery.config import load_config
from virus_allostery.errors import ConfigError, ConfigError as _CE, ValidationError
from virus_allostery.palmdb_taxonomy import (AGREE, CONFLICT, NOT_FOUND, UNLABELLED,
                                             check_ids, load_taxonomy)
from virus_allostery.paths import RunPaths
from virus_allostery.util import configure_logging, read_table

HEADER = "Label\tphylum\tclass\torder\tfamily\tgenus\tspecies\n"
ROWS = [
    ("u1", "Pisuviricota", "Pisoniviricetes", "Nidovirales", "Coronaviridae", "Betacoronavirus", "SARS"),
    ("u2", "Pisuviricota", "Pisoniviricetes", "Nidovirales", "Coronaviridae", ".", "."),
    ("u3", "Kitrinoviricota", "Flasuviricetes", "Amarillovirales", "Flaviviridae", "Flavivirus", "WNV"),
    ("u4", ".", ".", ".", ".", ".", "."),
]


def write_taxonomy(directory: Path, name="u_tax.tsv") -> Path:
    path = directory / name
    path.write_text(HEADER + "".join("\t".join(r) + "\n" for r in ROWS))
    return path


class TestClassification(unittest.TestCase):
    def setUp(self):
        self._tmp = tempfile.TemporaryDirectory()
        self.taxonomy = load_taxonomy(write_taxonomy(Path(self._tmp.name)))

    def tearDown(self):
        self._tmp.cleanup()

    def check(self, ids, **kw):
        return check_ids(ids, self.taxonomy, expected="Coronaviridae", **kw)

    def test_four_buckets(self):
        result = self.check(["u1", "u3", "u4", "u99"])
        self.assertEqual(result.status, {"u1": AGREE, "u3": CONFLICT,
                                         "u4": UNLABELLED, "u99": NOT_FOUND})

    def test_only_a_different_label_is_a_conflict(self):
        """Unlabelled and unknown ids are not findings."""
        result = self.check(["u4", "u99"])
        self.assertEqual(result.conflicts, [])

    def test_conflict_names_what_palmdb_says(self):
        result = self.check(["u3"])
        self.assertEqual(result.observed["u3"], "Flaviviridae")
        self.assertIn("labelled 'Flaviviridae'", "\n".join(result.summary_lines()))

    def test_comparison_ignores_case(self):
        result = check_ids(["u1"], self.taxonomy, expected="coronaviridae")
        self.assertEqual(result.status["u1"], AGREE)

    def test_other_ranks(self):
        taxonomy = load_taxonomy(write_taxonomy(Path(self._tmp.name), "g.tsv"),
                                 rank="genus")
        result = check_ids(["u1", "u2"], taxonomy, expected="Betacoronavirus",
                           rank="genus")
        self.assertEqual(result.status, {"u1": AGREE, "u2": UNLABELLED})

    def test_duplicates_and_blanks_are_ignored(self):
        result = self.check(["u1", " u1 ", "", "u1"])
        self.assertEqual(list(result.status), ["u1"])

    def test_warns_when_most_ids_are_unknown(self):
        result = self.check(["u1", "x1", "x2"])
        self.assertIn("different PalmDB release", "\n".join(result.summary_lines()))

    def test_expected_taxon_is_required(self):
        with self.assertRaises(ConfigError):
            check_ids(["u1"], self.taxonomy, expected="")


class TestLoading(unittest.TestCase):
    def test_wrong_file_is_rejected(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "x.tsv"
            path.write_text("a\tb\n1\t2\n")
            with self.assertRaises(ValidationError) as ctx:
                load_taxonomy(path)
            self.assertIn("u_tax.tsv", str(ctx.exception))

    def test_unknown_rank_is_rejected(self):
        with tempfile.TemporaryDirectory() as tmp:
            with self.assertRaises(ConfigError):
                load_taxonomy(write_taxonomy(Path(tmp)), rank="kingdom")


class TestStepIntegration(unittest.TestCase):
    """Step 001 with the optional check switched on."""

    CONFIG = """
run_name: tax_test
taxon:
  name: Coronaviridae
  palmdb_filter:
    sotu_ids_file: ids.txt
    label_sotu_tsv: label_sotu.tsv
    palmcore_fasta: palmcore.faa
    taxonomy_tsv: u_tax.tsv
    taxonomy_check: {mode}
reference:
  species_string: "x"
  anchor_motif: GDD
  anchor_resnum: 10
  sanity_check: {{resnum: 1, residue: M}}
search:
  database: db
"""

    def build(self, mode, ids):
        configure_logging(logging.CRITICAL)
        self._tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self._tmp.cleanup)
        root = Path(self._tmp.name)
        write_taxonomy(root)
        (root / "ids.txt").write_text("\n".join(ids) + "\n")
        (root / "label_sotu.tsv").write_text(
            "".join(f"SRR{i}\t{u}\n" for i, u in enumerate(ids)))
        (root / "palmcore.faa").write_text(
            "".join(f">SRR{i}\nMKTAYIAK\n" for i, _ in enumerate(ids)))
        (root / "config.yaml").write_text(self.CONFIG.format(mode=mode))
        config = load_config(root / "config.yaml")
        return config, RunPaths(root, config.run_name)

    def test_warn_mode_records_a_conflict_but_continues(self):
        config, paths = self.build("warn", ["u1", "u3"])
        result = s001_palmcore.run(config, paths)
        self.assertEqual(result.counts["taxonomy_conflict"], 1)
        self.assertEqual(result.counts["palmcore_sequences_written"], 2)
        table = read_table(paths.step_dir(1, create=False) / "sotu_taxonomy_check.tsv")
        self.assertEqual({r["id"]: r["status"] for r in table},
                         {"u1": AGREE, "u3": CONFLICT})

    def test_error_mode_aborts_on_a_conflict(self):
        config, paths = self.build("error", ["u1", "u3"])
        with self.assertRaises(ValidationError) as ctx:
            s001_palmcore.run(config, paths)
        self.assertIn("u3", str(ctx.exception))

    def test_error_mode_passes_when_nothing_conflicts(self):
        config, paths = self.build("error", ["u1", "u2", "u4"])
        result = s001_palmcore.run(config, paths)
        self.assertEqual(result.counts["taxonomy_conflict"], 0)

    def test_off_mode_skips_the_check_entirely(self):
        config, paths = self.build("off", ["u1", "u3"])
        result = s001_palmcore.run(config, paths)
        self.assertNotIn("taxonomy_conflict", result.counts)
        self.assertFalse(
            (paths.step_dir(1, create=False) / "sotu_taxonomy_check.tsv").exists())

    def test_the_taxonomy_file_is_a_declared_input(self):
        """So editing it reruns the step under --resume."""
        config, paths = self.build("warn", ["u1"])
        plan = s001_palmcore.plan(config, paths)
        self.assertIn("u_tax.tsv", [p.name for p in plan.inputs])

    def test_unquoted_yaml_off_means_off(self):
        """YAML 1.1 reads a bare `off` as False; the user meant "off"."""
        from virus_allostery.palmdb_taxonomy import normalise_mode
        self.assertEqual(normalise_mode(False), "off")
        self.assertEqual(normalise_mode(True), "warn")
        self.assertEqual(normalise_mode("error"), "error")

    def test_bad_mode_is_a_config_error(self):
        with self.assertRaises(_CE):
            self.build("sometimes", ["u1"])


class TestScript(unittest.TestCase):
    def run_script(self, *argv):
        import importlib.util
        spec = importlib.util.spec_from_file_location(
            "check_sotus",
            Path(__file__).resolve().parent.parent / "scripts" / "check_sotus.py")
        module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(module)
        out = io.StringIO()
        with contextlib.redirect_stdout(out):
            code = module.main(list(argv))
        return code, out.getvalue()

    def test_exit_status_reflects_conflicts(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            tax = write_taxonomy(root)
            (root / "good.txt").write_text("u1\nu2\n")
            (root / "bad.txt").write_text("u1\nu3\n")
            code, _ = self.run_script("--ids", str(root / "good.txt"),
                                      "--taxonomy", str(tax), "--expected", "Coronaviridae")
            self.assertEqual(code, 0)
            code, out = self.run_script("--ids", str(root / "bad.txt"),
                                        "--taxonomy", str(tax), "--expected", "Coronaviridae")
            self.assertEqual(code, 1)
            self.assertIn("u3", out)

    def test_reads_ids_from_a_csv_column(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            tax = write_taxonomy(root)
            (root / "s.csv").write_text("palmdb_sotu_id,other\nu1,x\nu2,y\n")
            code, out = self.run_script("--ids", str(root / "s.csv"),
                                        "--column", "palmdb_sotu_id",
                                        "--taxonomy", str(tax), "--expected", "Coronaviridae")
            self.assertEqual(code, 0)
            self.assertIn("2 ids checked", out)

    def test_missing_column_is_reported(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            tax = write_taxonomy(root)
            (root / "s.csv").write_text("a,b\n1,2\n")
            code, _ = self.run_script("--ids", str(root / "s.csv"), "--column", "nope",
                                      "--taxonomy", str(tax), "--expected", "x")
            self.assertEqual(code, 2)


if __name__ == "__main__":
    unittest.main()
