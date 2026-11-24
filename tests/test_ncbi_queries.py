"""Entrez query construction and the partner query-set fetcher.

Nothing here touches the network: query building and the length filter are
pure, and the fetcher is exercised through --dry-run.
"""

from __future__ import annotations

import contextlib
import io
import tempfile
import unittest
from pathlib import Path

from . import _path  # noqa: F401

from virus_allostery.errors import ValidationError
from virus_allostery.ncbi import build_query, filter_by_length
from virus_allostery.util import FastaRecord, read_fasta, write_fasta

REPO = Path(__file__).resolve().parent.parent


class TestQueryBuilding(unittest.TestCase):
    def test_single_protein_name(self):
        q = build_query("Coronaviridae", ["nsp7"])
        self.assertEqual(
            q, '"Coronaviridae"[Organism] AND ("nsp7"[Protein Name] OR "nsp7"[Title])')

    def test_names_are_or_ed(self):
        """The same subunit is spelled differently by different submitters."""
        q = build_query("Orthomyxoviridae", ["PA", "P3", "polymerase acidic"])
        self.assertIn('"PA"[Protein Name] OR "P3"[Protein Name]', q)
        self.assertIn('"polymerase acidic"[Protein Name]', q)
        self.assertIn('"polymerase acidic"[Title]', q)

    def test_a_name_is_matched_in_the_title_too(self):
        """'PB1' as a protein name found 332 of ~204,000 influenza PB1 records."""
        q = build_query("Orthomyxoviridae", ["PB1"])
        self.assertIn('"PB1"[Protein Name] OR "PB1"[Title]', q)

    def test_short_names_stay_protein_name_only(self):
        """'PA' is a word in unrelated titles."""
        self.assertNotIn("[Title]", build_query("X", ["PA", "P3"]))

    def test_length_range_appended(self):
        q = build_query("Coronaviridae", ["nsp8"], [180, 220])
        self.assertTrue(q.endswith("AND 180:220[Sequence Length]"))

    def test_multiword_names_are_quoted(self):
        """Unquoted, 'polymerase basic 2' would be three OR-ed terms."""
        q = build_query("X", ["polymerase basic 2"])
        self.assertIn('"polymerase basic 2"[Protein Name]', q)

    def test_extra_clause(self):
        q = build_query("X", ["p"], None, extra="refseq[filter]")
        self.assertTrue(q.endswith("AND (refseq[filter])"))

    def test_taxon_required(self):
        with self.assertRaises(ValidationError):
            build_query("", ["nsp7"])

    def test_protein_name_required(self):
        """Without one the query would return the taxon's whole proteome."""
        with self.assertRaises(ValidationError) as ctx:
            build_query("Coronaviridae", [])
        self.assertIn("every protein in the taxon", str(ctx.exception))


class TestLengthFilter(unittest.TestCase):
    def setUp(self):
        self._tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self._tmp.cleanup)
        self.path = Path(self._tmp.name) / "p.faa"
        write_fasta(self.path, [
            FastaRecord(id="a", seq="M" * 80),
            FastaRecord(id="b", seq="M" * 200),
            FastaRecord(id="c", seq="M" * 95),
        ])

    def test_drops_out_of_range_records(self):
        counts = filter_by_length(self.path, [70, 100])
        self.assertEqual((counts["before"], counts["after"], counts["dropped"]),
                         (3, 2, 1))
        self.assertEqual([r.id for r in read_fasta(self.path)], ["a", "c"])

    def test_no_range_is_a_no_op(self):
        counts = filter_by_length(self.path, None)
        self.assertEqual(counts["dropped"], 0)
        self.assertEqual(len(read_fasta(self.path)), 3)

    def test_filtering_everything_out_is_an_error(self):
        """A preset length_range that matches nothing must not yield an empty
        query set that step 006 would then search with."""
        with self.assertRaises(ValidationError) as ctx:
            filter_by_length(self.path, [5000, 6000])
        message = str(ctx.exception)
        self.assertIn("80-200 aa", message)
        self.assertIn("not verified", message)
        # the file is left untouched so nothing downstream reads an empty set
        self.assertEqual(len(read_fasta(self.path)), 3)


class TestPartnerFetcher(unittest.TestCase):
    def run_script(self, *argv):
        import importlib.util
        spec = importlib.util.spec_from_file_location(
            "fetch_partner_queries", REPO / "scripts" / "fetch_partner_queries.py")
        module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(module)
        out, err = io.StringIO(), io.StringIO()
        with contextlib.redirect_stdout(out), contextlib.redirect_stderr(err):
            code = module.main(list(argv))
        return code, out.getvalue() + err.getvalue()

    def scaffold(self, family, directory):
        import importlib.util
        spec = importlib.util.spec_from_file_location(
            "new_family", REPO / "scripts" / "new_family.py")
        module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(module)
        out = Path(directory) / f"{family.lower()}.yaml"
        with contextlib.redirect_stdout(io.StringIO()), \
             contextlib.redirect_stderr(io.StringIO()):
            module.main(["--family", family, "--out", str(out)])
        text = out.read_text()
        text = text.replace("  structure: TODO_PDB_ID", "  structure: 1abc").replace("  # anchor_resnum: TODO", "  anchor_resnum: 10")
        text = text.replace("  # sanity_check: {resnum: TODO, residue: TODO}",
                            "  sanity_check: {resnum: 1, residue: M}")
        out.write_text(text)
        return out

    def test_dry_run_prints_a_query_per_partner(self):
        code, text = self.run_script(
            "--config", str(REPO / "config" / "coronaviridae.yaml"), "--dry-run")
        self.assertEqual(code, 0)
        self.assertIn("nsp7", text)
        self.assertIn("nsp8", text)
        self.assertIn("70:100[Sequence Length]", text)
        self.assertIn("180:220[Sequence Length]", text)
        self.assertIn("nothing fetched", text)

    def test_monomeric_family_has_nothing_to_do(self):
        with tempfile.TemporaryDirectory() as tmp:
            config = self.scaffold("Togaviridae", tmp)
            code, text = self.run_script("--config", str(config), "--dry-run")
        self.assertEqual(code, 0)
        self.assertIn("modelled as a monomer", text)

    def test_segmented_family_builds_both_subunit_queries(self):
        with tempfile.TemporaryDirectory() as tmp:
            config = self.scaffold("Orthomyxoviridae", tmp)
            code, text = self.run_script("--config", str(config), "--dry-run")
        self.assertEqual(code, 0)
        self.assertIn('"PA"[Protein Name]', text)
        self.assertIn('"polymerase basic 2"[Protein Name]', text)

    def test_single_partner_selection(self):
        code, text = self.run_script(
            "--config", str(REPO / "config" / "coronaviridae.yaml"),
            "--partner", "nsp8", "--dry-run")
        self.assertEqual(code, 0)
        self.assertIn("nsp8", text)
        self.assertNotIn("-> ", text.split("nsp8")[0])   # nsp7 not listed first

    def test_unknown_partner_is_rejected(self):
        code, text = self.run_script(
            "--config", str(REPO / "config" / "coronaviridae.yaml"),
            "--partner", "nsp99", "--dry-run")
        self.assertEqual(code, 1)
        self.assertIn("nsp99", text)

    def test_email_required_for_a_real_fetch(self):
        """Dry runs need no address; a real fetch must not invent one."""
        import os
        saved = os.environ.pop("NCBI_EMAIL", None)
        try:
            with self.assertRaises(SystemExit):
                self.run_script("--config",
                                str(REPO / "config" / "coronaviridae.yaml"))
        finally:
            if saved is not None:
                os.environ["NCBI_EMAIL"] = saved


class ResolveEmailTests(unittest.TestCase):
    """The address is asked for, not invented, and never stored."""

    def _ask(self, answers, tty=True, given=None):
        import io, sys
        from unittest import mock
        from virus_allostery.ncbi import resolve_email
        fake_in = mock.Mock()
        fake_in.isatty.return_value = tty
        feed = iter(answers)
        with mock.patch.object(sys, "stdin", fake_in), \
             mock.patch("builtins.input", lambda prompt="": next(feed)), \
             mock.patch.object(sys, "stderr", io.StringIO()):
            return resolve_email(given)

    def test_a_given_address_is_used_without_asking(self):
        self.assertEqual(self._ask([], given="a@b.org"), "a@b.org")

    def test_asks_in_a_terminal(self):
        self.assertEqual(self._ask(["  me@lab.example  "]), "me@lab.example")

    def test_reasks_after_a_malformed_answer(self):
        self.assertEqual(self._ask(["nope", "me@lab.example"]), "me@lab.example")

    def test_gives_up_after_three_bad_answers(self):
        self.assertIsNone(self._ask(["x", "y", "z"]))

    def test_never_asks_without_a_terminal(self):
        self.assertIsNone(self._ask(["me@lab.example"], tty=False))


if __name__ == "__main__":
    unittest.main()


class TestSampleOffsets(unittest.TestCase):
    def test_everything_is_taken_when_the_genus_is_small(self):
        from virus_allostery.ncbi import sample_offsets
        blocks = sample_offsets(120, 300)
        self.assertEqual(sum(c for _, c in blocks), 120)
        self.assertEqual(blocks[0][0], 0)

    def test_a_large_genus_is_sampled_to_the_quota(self):
        from virus_allostery.ncbi import sample_offsets
        blocks = sample_offsets(179_668, 300)
        self.assertEqual(sum(c for _, c in blocks), 300)

    def test_blocks_are_spread_over_the_whole_list(self):
        """NCBI lists newest first; the first N would be one outbreak."""
        from virus_allostery.ncbi import sample_offsets
        blocks = sample_offsets(100_000, 300)
        starts = [s for s, _ in blocks]
        self.assertEqual(starts[0], 0)
        self.assertGreater(starts[-1], 90_000)
        self.assertEqual(starts, sorted(set(starts)))

    def test_blocks_stay_inside_the_list(self):
        from virus_allostery.ncbi import sample_offsets
        for total, quota in ((1000, 300), (301, 300), (51, 50), (7, 300)):
            for start, count in sample_offsets(total, quota):
                self.assertGreaterEqual(start, 0)
                self.assertLessEqual(start + count, total)

    def test_nothing_to_take(self):
        from virus_allostery.ncbi import sample_offsets
        self.assertEqual(sample_offsets(0, 300), [])
        self.assertEqual(sample_offsets(100, 0), [])


class TestStratumQuery(unittest.TestCase):
    def test_a_genus_restricts_the_base_query(self):
        from virus_allostery.ncbi import stratum_query
        q = stratum_query('"X"[Organism] AND PB1[Title]', "Betainfluenzavirus", [])
        self.assertEqual(q, '("X"[Organism] AND PB1[Title]) AND "Betainfluenzavirus"[Organism]')

    def test_the_remainder_excludes_every_listed_genus(self):
        from virus_allostery.ncbi import stratum_query
        q = stratum_query("base", None, ["A", "B"])
        self.assertEqual(q, '(base) NOT ("A"[Organism] OR "B"[Organism])')
