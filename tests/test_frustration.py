"""Frustration: class-mapping verification, sequence validation, projection."""

from __future__ import annotations

import tempfile
import unittest
from pathlib import Path

from . import _path  # noqa: F401

from virus_allostery.errors import ValidationError
from virus_allostery.frustration import (load_frustration_csv,
                                         validate_against_sequences)
from virus_allostery.msa import Alignment
from virus_allostery.s013_frustration import column_frustration

HEADER = "id,residue,frustration_index,frustration_class,surprisal\n"


def write_csv(directory: Path, rows, name="frustration.csv") -> Path:
    path = directory / name
    with open(path, "w") as fh:
        fh.write(HEADER)
        for row in rows:
            fh.write(",".join(str(c) for c in row) + "\n")
    return path


class TestClassMapping(unittest.TestCase):
    """0 = highly frustrated is checked against the index, not trusted."""

    def test_consistent_mapping_loads(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = write_csv(Path(tmp), [
                ("s1", "A", -1.5, 0, 0.7),
                ("s1", "C", 0.1, 1, 0.1),
                ("s1", "D", 1.5, 2, 0.7),
            ])
            table = load_frustration_csv(path)
            self.assertEqual(len(table), 3)
            self.assertTrue(table.at("s1", 1).is_highly_frustrated)
            self.assertFalse(table.at("s1", 3).is_highly_frustrated)

    def test_inverted_labels_abort(self):
        """If class 0 has the highest index, the labels are the wrong way up."""
        with tempfile.TemporaryDirectory() as tmp:
            path = write_csv(Path(tmp), [
                ("s1", "A", 1.5, 0, 0.7),
                ("s1", "C", 0.1, 1, 0.1),
                ("s1", "D", -1.5, 2, 0.7),
            ])
            with self.assertRaises(ValidationError) as ctx:
                load_frustration_csv(path)
            self.assertIn("do not agree with the frustration index",
                          str(ctx.exception))

    def test_other_convention_can_be_declared(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = write_csv(Path(tmp), [
                ("s1", "A", 1.5, 0, 0.7),
                ("s1", "C", 0.1, 1, 0.1),
                ("s1", "D", -1.5, 2, 0.7),
            ])
            table = load_frustration_csv(path, lower_is_more_frustrated=False)
            self.assertEqual(len(table), 3)

    def test_unexpected_class_value(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = write_csv(Path(tmp), [("s1", "A", -1.5, 7, 0.7)])
            with self.assertRaises(ValidationError) as ctx:
                load_frustration_csv(path)
            self.assertIn("unexpected value", str(ctx.exception))

    def test_missing_column(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "bad.csv"
            path.write_text("id,residue\ns1,A\n")
            with self.assertRaises(ValidationError) as ctx:
                load_frustration_csv(path)
            self.assertIn("missing required column", str(ctx.exception))


class TestSequenceValidation(unittest.TestCase):
    """Concatenating `residue` per id must reproduce that sequence exactly."""

    def _table(self, tmp, residues):
        rows = [(seq_id, aa, -1.5 if i % 2 == 0 else 1.5,
                 0 if i % 2 == 0 else 2, 0.5)
                for seq_id, seq in residues.items()
                for i, aa in enumerate(seq)]
        return load_frustration_csv(write_csv(Path(tmp), rows))

    def test_matching_sequences_pass(self):
        with tempfile.TemporaryDirectory() as tmp:
            table = self._table(tmp, {"s1": "ACDE", "s2": "ACDE"})
            shared = validate_against_sequences(table, {"s1": "ACDE", "s2": "ACDE"})
            self.assertEqual(sorted(shared), ["s1", "s2"])

    def test_substitution_aborts(self):
        with tempfile.TemporaryDirectory() as tmp:
            table = self._table(tmp, {"s1": "ACDE"})
            with self.assertRaises(ValidationError) as ctx:
                validate_against_sequences(table, {"s1": "AGDE"})
            self.assertIn("first mismatch at position 2", str(ctx.exception))

    def test_length_mismatch_aborts(self):
        with tempfile.TemporaryDirectory() as tmp:
            table = self._table(tmp, {"s1": "ACDE"})
            with self.assertRaises(ValidationError) as ctx:
                validate_against_sequences(table, {"s1": "ACDEFG"})
            self.assertIn("has 4 residues", str(ctx.exception))

    def test_no_shared_ids_aborts(self):
        with tempfile.TemporaryDirectory() as tmp:
            table = self._table(tmp, {"s1": "ACDE"})
            with self.assertRaises(ValidationError) as ctx:
                validate_against_sequences(table, {"other": "ACDE"})
            self.assertIn("no id in the frustration table", str(ctx.exception))

    def test_sequences_without_frustration_are_allowed_but_noted(self):
        with tempfile.TemporaryDirectory() as tmp:
            table = self._table(tmp, {"s1": "ACDE"})
            shared = validate_against_sequences(
                table, {"s1": "ACDE", "s2": "ACDE"})
            self.assertEqual(shared, ["s1"])


class TestProjection(unittest.TestCase):
    """Splitting frustration by residue identity is the point of the step."""

    def _project(self, tmp, aligned, classes):
        """aligned: {id: gapped seq}; classes: {id: [class per ungapped residue]}"""
        rows = []
        for seq_id, seq in aligned.items():
            ungapped = seq.replace("-", "")
            for i, aa in enumerate(ungapped):
                cls = classes[seq_id][i]
                index = {0: -1.5, 1: 0.1, 2: 1.5}[cls]
                rows.append((seq_id, aa, index, cls, 0.5))
        table = load_frustration_csv(write_csv(Path(tmp), rows))
        alignment = Alignment(list(aligned), dict(aligned))
        maps = {i: alignment.column_to_position(i) for i in alignment.ids}
        return alignment, table, maps

    def test_frustration_belongs_to_the_residue(self):
        """Frustrated only where the consensus residue is present."""
        aligned = {"a": "K", "b": "K", "c": "K", "d": "R", "e": "R"}
        classes = {"a": [0], "b": [0], "c": [0], "d": [2], "e": [2]}
        with tempfile.TemporaryDirectory() as tmp:
            alignment, table, maps = self._project(tmp, aligned, classes)
            row = column_frustration(alignment, table, 0, maps)
        self.assertEqual(row["consensus"], "K")
        self.assertEqual(row["identity_pct"], 60.0)
        self.assertEqual(row["n_consensus"], 3)
        self.assertEqual(row["pct_consensus_highly"], 100.0)
        self.assertEqual(row["n_other"], 2)
        self.assertEqual(row["pct_other_highly"], 0.0)
        self.assertEqual(row["frustration_tracks_identity"], 1)

    def test_column_that_merely_averages_high_does_not_track(self):
        aligned = {"a": "K", "b": "K", "c": "K", "d": "R", "e": "R"}
        classes = {"a": [0], "b": [0], "c": [0], "d": [0], "e": [0]}
        with tempfile.TemporaryDirectory() as tmp:
            alignment, table, maps = self._project(tmp, aligned, classes)
            row = column_frustration(alignment, table, 0, maps)
        self.assertEqual(row["pct_highly_frustrated"], 100.0)
        self.assertEqual(row["pct_other_highly"], 100.0)
        self.assertEqual(row["frustration_tracks_identity"], 0)

    def test_universal_column(self):
        aligned = {"a": "K", "b": "K", "c": "K"}
        classes = {"a": [0], "b": [0], "c": [0]}
        with tempfile.TemporaryDirectory() as tmp:
            alignment, table, maps = self._project(tmp, aligned, classes)
            row = column_frustration(alignment, table, 0, maps)
        self.assertEqual(row["invariant"], 1)
        self.assertEqual(row["universal"], 1)

    def test_invariant_but_not_universally_frustrated(self):
        aligned = {"a": "K", "b": "K", "c": "K"}
        classes = {"a": [0], "b": [0], "c": [1]}
        with tempfile.TemporaryDirectory() as tmp:
            alignment, table, maps = self._project(tmp, aligned, classes)
            row = column_frustration(alignment, table, 0, maps)
        self.assertEqual(row["invariant"], 1)
        self.assertEqual(row["universal"], 0)
        self.assertAlmostEqual(row["pct_highly_frustrated"], 66.7, places=1)

    def test_gapped_sequences_shift_the_projection(self):
        """A gap must not make the projection read the wrong residue."""
        aligned = {"a": "KPR", "b": "K-R", "c": "KPR"}
        classes = {"a": [0, 2, 2], "b": [0, 2], "c": [0, 2, 2]}
        with tempfile.TemporaryDirectory() as tmp:
            alignment, table, maps = self._project(tmp, aligned, classes)
            last = column_frustration(alignment, table, 2, maps)
        self.assertEqual(last["consensus"], "R")
        self.assertEqual(last["coverage"], 3)
        self.assertEqual(last["pct_minimally_frustrated"], 100.0)

    def test_percentages_use_the_covering_denominator(self):
        aligned = {"a": "K", "b": "K", "c": "-", "d": "-"}
        classes = {"a": [0], "b": [0], "c": [], "d": []}
        with tempfile.TemporaryDirectory() as tmp:
            alignment, table, maps = self._project(tmp, aligned, classes)
            row = column_frustration(alignment, table, 0, maps)
        self.assertEqual(row["coverage"], 2)
        self.assertEqual(row["n_sequences"], 4)
        self.assertEqual(row["coverage_pct"], 50.0)
        self.assertEqual(row["pct_highly_frustrated"], 100.0)

    def test_sequence_without_frustration_data_is_not_counted(self):
        aligned = {"a": "K", "b": "K", "c": "K"}
        classes = {"a": [0], "b": [0], "c": [0]}
        with tempfile.TemporaryDirectory() as tmp:
            alignment, table, maps = self._project(tmp, aligned, classes)
            del table.by_id["c"]
            row = column_frustration(alignment, table, 0, maps)
        self.assertEqual(row["coverage"], 3)
        self.assertEqual(row["frustration_coverage"], 2)
        self.assertEqual(row["pct_highly_frustrated"], 100.0)


if __name__ == "__main__":
    unittest.main()
