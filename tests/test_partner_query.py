"""Partner query taken from a chain of the reference structure; complex size warning."""

from __future__ import annotations

import logging
import tempfile
import unittest
from pathlib import Path
from unittest import mock

from . import _path  # noqa: F401
from .test_config import MINIMAL, write_config

from virus_allostery import s006_partners, s007_complex_fasta
from virus_allostery.config import load_config
from virus_allostery.errors import ConfigError, ValidationError
from virus_allostery.pdb_frame import Entity
from virus_allostery.util import read_fasta

PARTNER = "partners:\n    - {name: PA, copies: 1, %s}"


def config_text(partner_fields: str, structure: str = "7qtl") -> str:
    text = MINIMAL.replace("partners: []", PARTNER % partner_fields)
    text = text.replace("  layout:", "  layout:")  # layout defaults are fine
    return text.replace("reference:\n", f"reference:\n  structure: {structure}\n")


class TestQueryChainConfig(unittest.TestCase):
    def load(self, text):
        with tempfile.TemporaryDirectory() as tmp:
            return load_config(write_config(Path(tmp), text))

    def test_query_chain_alone_is_accepted(self):
        self.assertTrue(self.load(config_text("query_chain: A")).has_partners)

    def test_query_fasta_alone_is_still_accepted(self):
        self.assertTrue(self.load(config_text("query_fasta: q.faa")).has_partners)

    def test_neither_is_rejected(self):
        with self.assertRaises(ConfigError) as ctx:
            self.load(config_text("length_range: [1, 9]"))
        self.assertIn("query_chain", str(ctx.exception))

    def test_both_is_rejected(self):
        with self.assertRaises(ConfigError) as ctx:
            self.load(config_text("query_fasta: q.faa, query_chain: A"))
        self.assertIn("not both", str(ctx.exception))


class FakePaths:
    def resolve(self, p):
        return Path(p)


class TestPartnerQuery(unittest.TestCase):
    def test_sequence_comes_from_the_named_chain(self):
        config = self.load_config()
        entity = Entity(pdb_id="7qtl", entity_id=1, chain="A",
                        sequence="MEDFVRQCFNPMIVELAEK", molecule_name="Polymerase acidic protein")
        with tempfile.TemporaryDirectory() as tmp, \
                mock.patch("virus_allostery.pdb_frame.fetch_entity", return_value=entity) as fetch:
            path = s006_partners.partner_query(
                config, FakePaths(), {"name": "PA", "query_chain": "A"}, Path(tmp))
            records = read_fasta(path)
        fetch.assert_called_once_with("7qtl", "A")
        self.assertEqual([r.seq for r in records], ["MEDFVRQCFNPMIVELAEK"])
        self.assertEqual(records[0].id, "7qtl_A")

    def test_unset_structure_is_an_error(self):
        config = self.load_config(structure="TODO_PDB_ID")
        with tempfile.TemporaryDirectory() as tmp, self.assertRaises(ValidationError):
            s006_partners.partner_query(
                config, FakePaths(), {"name": "PA", "query_chain": "A"}, Path(tmp))

    def test_query_fasta_wins_and_must_exist(self):
        config = self.load_config()
        with tempfile.TemporaryDirectory() as tmp:
            missing = Path(tmp) / "nope.faa"
            with self.assertRaises(Exception):
                s006_partners.partner_query(
                    config, FakePaths(), {"name": "PA", "query_fasta": str(missing)}, Path(tmp))

    def load_config(self, structure="7qtl"):
        with tempfile.TemporaryDirectory() as tmp:
            return load_config(write_config(Path(tmp), config_text("query_chain: A", structure)),
                               validate_config=False)


class TestComplexLengthWarning(unittest.TestCase):
    def records(self):
        from virus_allostery.util import FastaRecord
        return [FastaRecord(id="short", seq="A" * 100 + ":" + "A" * 100),
                FastaRecord(id="long", seq="A" * 2000 + ":" + "A" * 1200)]

    def test_only_complexes_over_the_limit_are_reported(self):
        with self.assertLogs("virus_allostery.s007_complex_fasta", "WARNING"):
            self.assertEqual(s007_complex_fasta.warn_if_oversized(self.records(), 3000), ["long"])

    def test_chains_are_summed_not_the_joined_string(self):
        self.assertEqual(s007_complex_fasta.complex_length(self.records()[0]), 200)

    def test_zero_turns_it_off(self):
        self.assertEqual(s007_complex_fasta.warn_if_oversized(self.records(), 0), [])

    def test_nothing_over_the_limit_is_silent(self):
        self.assertEqual(s007_complex_fasta.warn_if_oversized(self.records(), 5000), [])


if __name__ == "__main__":
    unittest.main()
