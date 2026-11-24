"""Deriving the reference polymerase and palmcore instead of typing them.

No network: ``fetch_entity`` is replaced, and the sequences are synthetic.
"""

from __future__ import annotations

import json
import random
import tempfile
import unittest
from pathlib import Path
from unittest import mock

from . import _path  # noqa: F401

from virus_allostery import s002_rdrp
from virus_allostery.errors import PipelineError, ValidationError
from virus_allostery.pdb_frame import Entity
from virus_allostery.reference import organism_of
from virus_allostery.reference_resolve import (
    AUTO, effective_reference, is_auto, load_resolved, resolve_reference_palmcore,
    resolve_reference_polymerase, shortlist, similarity)
from virus_allostery.util import FastaRecord

AMINO = "ACDEFGHIKLMNPQRSTVWY"


def protein(seed: int, n: int = 300) -> str:
    rng = random.Random(seed)
    return "".join(rng.choice(AMINO) for _ in range(n))


def mutate(sequence: str, fraction: float, seed: int = 99) -> str:
    """Substitute ``fraction`` of the positions, deterministically."""
    rng = random.Random(seed)
    chars = list(sequence)
    for i in rng.sample(range(len(chars)), int(len(chars) * fraction)):
        chars[i] = rng.choice([a for a in AMINO if a != chars[i]])
    return "".join(chars)


def record(identifier: str, sequence: str, organism: str = "") -> FastaRecord:
    return FastaRecord(id=identifier, seq=sequence,
                       description=f"polymerase [{organism}]" if organism else "")


class FakeConfig:
    def __init__(self, **values):
        self.values = {k.replace("__", "."): v for k, v in values.items()}

    def get(self, key, default=None):
        return self.values.get(key, default)

    def require(self, key):
        return self.values[key]

    def set(self, key, value):
        self.values[key] = value


class FakePaths:
    def __init__(self, root):
        self.root = Path(root)
        self.run_dir = self.root

    def step_dir(self, number, create=True):
        path = self.root / f"s{number:03d}"
        if create:
            path.mkdir(parents=True, exist_ok=True)
        return path


class TestSimilarity(unittest.TestCase):
    def test_identical_sequences(self):
        s = protein(1)
        sim = similarity(s, s)
        self.assertEqual(sim.identity, 1.0)
        self.assertEqual(sim.coverage, 1.0)

    def test_point_mutations_lower_identity_by_that_fraction(self):
        s = protein(1)
        self.assertAlmostEqual(similarity(s, mutate(s, 0.10)).identity, 0.90, places=2)

    def test_a_fragment_is_judged_over_the_shorter_sequence(self):
        """A domain cut out of a polyprotein must not be penalised for its length."""
        s = protein(1, 500)
        sim = similarity(s, s[100:300])
        self.assertEqual(sim.identity, 1.0)
        self.assertAlmostEqual(sim.coverage, 0.4, places=2)

    def test_empty_sequence(self):
        self.assertEqual(similarity("", "AAAA").identity, 0.0)


class TestResolvePolymerase(unittest.TestCase):
    def setUp(self):
        self.structure = protein(7, 400)
        self.pool = [
            record("close", mutate(self.structure, 0.04, 1), "Virus A"),
            record("far", mutate(self.structure, 0.40, 2), "Virus B"),
            record("other", protein(8, 400), "Virus C"),
        ]

    def test_picks_the_closest_by_sequence(self):
        choice = resolve_reference_polymerase(
            self.structure, self.pool, organism_of=organism_of)
        self.assertEqual(choice.accession, "close")
        self.assertEqual(choice.organism, "Virus A")
        self.assertGreaterEqual(choice.identity, 0.95)

    def test_an_exact_copy_beats_a_close_one(self):
        pool = self.pool + [record("exact", self.structure, "Virus D")]
        self.assertEqual(
            resolve_reference_polymerase(self.structure, pool).accession, "exact")

    def test_a_weak_best_match_is_an_error_that_shows_the_candidates(self):
        pool = [record("far", mutate(self.structure, 0.40, 2), "Virus B"),
                record("other", protein(8, 400), "Virus C")]
        with self.assertRaises(ValidationError) as ctx:
            resolve_reference_polymerase(self.structure, pool,
                                         organism_of=organism_of)
        message = str(ctx.exception)
        self.assertIn("at least 90%", message)
        self.assertIn("far", message)
        self.assertIn("reference.rdrp_accession", message)

    def test_the_threshold_is_configurable(self):
        pool = [record("far", mutate(self.structure, 0.30, 2))]
        self.assertEqual(resolve_reference_polymerase(
            self.structure, pool, min_identity=0.6).accession, "far")

    def test_identical_records_resolve_the_same_way_every_time(self):
        pool = [record("b", self.structure), record("a", self.structure)]
        picks = {resolve_reference_polymerase(self.structure, pool[::step]).accession
                 for step in (1, -1)}
        self.assertEqual(picks, {"a"})

    def test_empty_pool(self):
        with self.assertRaises(ValidationError):
            resolve_reference_polymerase(self.structure, [])

    def test_the_shortlist_keeps_the_true_relative(self):
        pool = [record(f"decoy{i}", protein(100 + i, 400)) for i in range(80)]
        pool.append(record("relative", mutate(self.structure, 0.05, 3)))
        kept = [r.id for r in shortlist(self.structure, pool, 10)]
        self.assertIn("relative", kept)
        self.assertEqual(len(kept), 10)


def mapping_row(sotu, matched, pident, bits=100.0, core=""):
    return {"sotu_id": sotu, "matched_id": matched, "pident": pident,
            "bits": bits, "core_domain_seq": core}


class TestResolvePalmcore(unittest.TestCase):
    def test_the_palmcore_matched_to_the_reference_wins(self):
        rows = [mapping_row("u1", "other", 99), mapping_row("u2", "ref", 80),
                mapping_row("u3", "ref", 95)]
        choice = resolve_reference_palmcore(rows, "ref", "AAA")
        self.assertEqual((choice.sotu_id, choice.how, choice.n_candidates),
                         ("u3", "matched_to_reference", 2))
        self.assertEqual(choice.identity, 95.0)

    def test_ties_go_to_bitscore_then_lowest_id(self):
        rows = [mapping_row("u9", "ref", 90, 200), mapping_row("u2", "ref", 90, 200),
                mapping_row("u5", "ref", 90, 150)]
        self.assertEqual(resolve_reference_palmcore(rows, "ref", "A").sotu_id, "u2")

    def test_without_a_direct_match_the_most_similar_palmcore_is_used(self):
        reference = protein(5, 300)
        rows = [mapping_row("u1", "x", 90, core=protein(6, 150)),
                mapping_row("u2", "y", 90, core=reference[100:250])]
        choice = resolve_reference_palmcore(rows, "ref", reference)
        self.assertEqual((choice.sotu_id, choice.how), ("u2", "most_similar"))

    def test_unmatched_palmcores_cannot_be_the_reference(self):
        """Step 009 can only place a palmcore that matched a polymerase."""
        rows = [mapping_row("u1", "", 99), mapping_row("u2", "ref", 50)]
        self.assertEqual(resolve_reference_palmcore(rows, "ref", "A").sotu_id, "u2")

    def test_no_matched_palmcore_at_all(self):
        with self.assertRaises(ValidationError):
            resolve_reference_palmcore([mapping_row("u1", "", "")], "ref", "A")


class TestStepTwoResolution(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.paths = FakePaths(self.tmp.name)
        self.structure = protein(21, 400)
        self.ref = mutate(self.structure, 0.02, 4)
        self.rows = [
            {"sotu_id": "u10", "matched_id": "REF1", "pident": 97, "bits": 500,
             "organism": "Virus A", "annotation": "RdRp", "full_rdrp_seq": self.ref,
             "core_domain_seq": self.ref[100:250]},
            {"sotu_id": "u11", "matched_id": "REF1", "pident": 91, "bits": 400,
             "organism": "Virus A", "annotation": "RdRp", "full_rdrp_seq": self.ref,
             "core_domain_seq": self.ref[100:250]},
            {"sotu_id": "u12", "matched_id": "OTHER", "pident": 99, "bits": 600,
             "organism": "Virus B", "annotation": "RdRp",
             "full_rdrp_seq": mutate(self.structure, 0.5, 5),
             "core_domain_seq": protein(31, 150)},
        ]
        entity = Entity(pdb_id="1ABC", entity_id=1, chain="A", sequence=self.structure)
        patcher = mock.patch("virus_allostery.pdb_frame.fetch_entity",
                             return_value=entity)
        self.fetch = patcher.start()
        self.addCleanup(patcher.stop)

    def config(self, **extra):
        values = dict(reference__structure="1abc", reference__chain="A",
                      reference__species_string=AUTO, reference__palmcore_id=AUTO,
                      reference__anchor_resnum=10,
                      reference__sanity_check={"resnum": 1, "residue": "M"})
        values.update(extra)
        return FakeConfig(**values)

    def test_both_are_derived_and_recorded(self):
        config = self.config()
        out = s002_rdrp.resolve_references(config, self.paths, self.rows)
        data = json.loads(out.read_text())
        self.assertEqual(data["rdrp_accession"], "REF1")
        self.assertEqual(data["rdrp_how"], "structure")
        self.assertEqual(data["palmcore_id"], "u10")
        self.assertEqual(data["palmcore_how"], "matched_to_reference")
        self.assertGreater(data["identity_to_structure"], 97)
        self.assertEqual(effective_reference(config, self.paths), ("REF1", "u10"))

    def test_a_pinned_value_wins_and_is_not_overridden(self):
        config = self.config(reference__palmcore_id="u11")
        out = s002_rdrp.resolve_references(config, self.paths, self.rows)
        data = json.loads(out.read_text())
        self.assertEqual((data["palmcore_id"], data["palmcore_how"]), ("u11", "pinned"))
        self.assertEqual(effective_reference(config, self.paths), ("REF1", "u11"))

    def test_a_pinned_accession_skips_the_structure_and_the_network(self):
        config = self.config(reference__rdrp_accession="OTHER")
        out = s002_rdrp.resolve_references(config, self.paths, self.rows)
        self.fetch.assert_not_called()
        data = json.loads(out.read_text())
        self.assertEqual((data["rdrp_accession"], data["rdrp_how"]), ("OTHER", "pinned"))
        self.assertEqual(data["palmcore_id"], "u12")

    def test_the_species_string_still_works_when_set(self):
        config = self.config(reference__species_string="Virus B")
        out = s002_rdrp.resolve_references(config, self.paths, self.rows)
        self.fetch.assert_not_called()
        self.assertEqual(json.loads(out.read_text())["rdrp_accession"], "OTHER")

    def test_everything_pinned_derives_nothing(self):
        config = self.config(reference__rdrp_accession="REF1",
                             reference__palmcore_id="u10")
        self.assertIsNone(s002_rdrp.resolve_references(config, self.paths, self.rows))
        self.assertEqual(effective_reference(config, self.paths), ("REF1", "u10"))
        self.assertFalse((self.paths.step_dir(2, create=False) /
                          "reference_resolved.json").exists())

    def test_missing_structure_is_a_clear_error(self):
        config = self.config(reference__structure="TODO_PDB_ID")
        with self.assertRaises(ValidationError) as ctx:
            s002_rdrp.resolve_references(config, self.paths, self.rows)
        self.assertIn("reference.structure", str(ctx.exception))

    def test_later_steps_say_what_to_do_when_step_two_has_not_run(self):
        with self.assertRaises(PipelineError) as ctx:
            effective_reference(self.config(), self.paths)
        self.assertIn("step 002", str(ctx.exception))
        self.assertIn("pin", str(ctx.exception))

    def test_the_record_round_trips(self):
        config = self.config()
        s002_rdrp.resolve_references(config, self.paths, self.rows)
        resolved = load_resolved(self.paths)
        self.assertEqual(resolved.structure, "1abc")
        self.assertEqual(resolved.chain, "A")


class TestAutoSentinel(unittest.TestCase):
    def test_what_counts_as_auto(self):
        for value in (None, "", "  ", "auto", "AUTO", "Auto"):
            self.assertTrue(is_auto(value), value)
        for value in ("u944", "Severe acute respiratory syndrome coronavirus 2"):
            self.assertFalse(is_auto(value), value)


class TestConfigValidation(unittest.TestCase):
    def load(self, reference_lines):
        from virus_allostery.config import load_config
        text = f"""
run_name: t
taxon:
  name: Testviridae
  length_range: [100, 200]
reference:
{reference_lines}
  anchor_motif: GDD
  anchor_resnum: 10
  sanity_check: {{resnum: 5, residue: W}}
complex:
  layout: monomeric
  partners: []
"""
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "c.yaml"
            path.write_text(text)
            return load_config(path)

    def test_a_placeholder_structure_is_still_rejected(self):
        from virus_allostery.errors import ConfigError
        with self.assertRaises(ConfigError) as ctx:
            self.load("  structure: TODO_PDB_ID\n  species_string: auto\n  palmcore_id: auto")
        self.assertIn("reference.structure", str(ctx.exception))

    def test_auto_structure_and_frame_validate(self):
        """A family name is all that is needed: the structure is looked up."""
        self.load("  structure: auto\n  species_string: auto\n  palmcore_id: auto\n"
                  "  anchor_resnum: auto\n  sanity_check: auto")

    def test_no_structure_at_all_means_auto(self):
        self.load("  species_string: auto\n  palmcore_id: auto")

    def test_auto_with_a_structure_validates(self):
        self.load("  structure: 8tuf\n  species_string: auto\n  palmcore_id: auto")

    def test_the_fields_may_be_left_out(self):
        self.load("  structure: 8tuf")

    def test_a_pinned_accession_needs_no_structure(self):
        self.load("  rdrp_accession: YP_1.1\n  palmcore_id: u1")

    def test_the_identity_threshold_is_range_checked(self):
        from virus_allostery.errors import ConfigError
        for bad in ("0", "1.5", "high"):
            with self.assertRaises(ConfigError, msg=bad):
                self.load(f"  structure: 8tuf\n  min_structure_identity: {bad}")
        self.load("  structure: 8tuf\n  min_structure_identity: 0.8")

    def test_the_coronavirus_config_is_unchanged(self):
        from virus_allostery.config import load_config
        config = load_config(_path.ROOT / "config" / "coronaviridae.yaml")
        self.assertEqual(config.get("reference.species_string"),
                         "Severe acute respiratory syndrome coronavirus 2")
        self.assertEqual(config.get("reference.palmcore_id"), "u944")


if __name__ == "__main__":
    unittest.main()


class TestPalmcoreSupportTieBreak(unittest.TestCase):
    """Near-identical strains are equal stand-ins for the structure, not equal references."""

    def setUp(self):
        self.structure = protein(41, 400)
        self.records = [record("A", mutate(self.structure, 0.020, 1)),      # 98.0%
                        record("B", mutate(self.structure, 0.022, 2)),      # 97.8%
                        record("C", mutate(self.structure, 0.200, 3))]      # 80%

    def test_without_support_the_most_identical_wins(self):
        self.assertEqual(resolve_reference_polymerase(self.structure, self.records).accession, "A")

    def test_a_near_tie_goes_to_the_better_supported_one(self):
        choice = resolve_reference_polymerase(
            self.structure, self.records, support={"A": 40.0, "B": 98.8})
        self.assertEqual(choice.accession, "B")
        self.assertEqual(choice.tie_broken_from, "A")
        self.assertIn("A", [c.id for c in choice.runners_up])

    def test_a_clearly_worse_strain_is_never_chosen_for_its_support(self):
        choice = resolve_reference_polymerase(
            self.structure, self.records, support={"A": 40.0, "C": 100.0})
        self.assertEqual(choice.accession, "A")
        self.assertIsNone(choice.tie_broken_from)

    def test_when_support_agrees_nothing_changes(self):
        choice = resolve_reference_polymerase(
            self.structure, self.records, support={"A": 99.0, "B": 50.0})
        self.assertEqual((choice.accession, choice.tie_broken_from), ("A", None))
