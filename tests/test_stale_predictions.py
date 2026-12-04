"""A done marker must vouch for a sequence, not just for an accession.

ColabFold's ``<id>.done.txt`` records that *an* id finished, and the id is the
core accession. When s006 gives a core different partners the accession does
not change, so a resumed run skips it: it folds nothing, reports success, and
analyses the superseded model. On 2026-12-04 three cores changed partners --
two of them the PB1+PB2+PB2 chimeras the whole re-run existed to replace -- and
all three would have kept their old complexes.

The check compares the record against the model on disk rather than a sidecar
written at fold time, which is what lets it validate the 287 predictions that
were made before the check existed.
"""

from __future__ import annotations

import tempfile
import unittest
from pathlib import Path

from . import _path  # noqa: F401

from virus_allostery import s007_complex_fasta as s007
from virus_allostery.util import FastaRecord

#: One CA line per residue, which is all model_sequence reads.
ATOM = ("ATOM  {serial:5d}  CA  {res} {chain}{resnum:4d}"
        "      0.000   0.000   0.000  1.00 50.00           C  ")

THREE = {"M": "MET", "K": "LYS", "A": "ALA", "D": "ASP", "Q": "GLN",
         "T": "THR", "P": "PRO", "G": "GLY", "F": "PHE"}


def write_model(path: Path, chains) -> Path:
    """A ColabFold-shaped PDB: CA atoms only, no SEQRES, chains in order."""
    lines, serial = ["MODEL     1"], 1
    for chain_id, seq in zip("ABCDEFGH", chains):
        for i, aa in enumerate(seq, start=1):
            lines.append(ATOM.format(serial=serial, res=THREE[aa],
                                     chain=chain_id, resnum=i))
            serial += 1
        lines.append("TER")
    lines += ["ENDMDL", "END"]
    path.write_text("\n".join(lines) + "\n")
    return path


class Fixture(unittest.TestCase):
    def setUp(self):
        self._tmp = tempfile.TemporaryDirectory()
        self.out = Path(self._tmp.name) / "colabfold_out"
        self.work = self.out / "complex" / "00"
        self.work.mkdir(parents=True)
        self.addCleanup(self._tmp.cleanup)

    def finish(self, record_id, chains):
        """Pretend ColabFold folded ``chains`` for ``record_id``."""
        (self.work / f"{record_id}.done.txt").write_text("")
        return write_model(
            self.work / f"{record_id}_unrelaxed_rank_001_model_1_seed_000.pdb",
            chains)


class TestModelSequence(Fixture):
    def test_chains_are_joined_in_order_of_appearance(self):
        model = self.finish("c", ["MKA", "DQT", "PGF"])
        self.assertEqual(s007.model_sequence(model), "MKA:DQT:PGF")

    def test_a_monomer_has_no_separator(self):
        model = self.finish("c", ["MKADQT"])
        self.assertEqual(s007.model_sequence(model), "MKADQT")


class TestStaleDetection(Fixture):
    def test_a_changed_partner_marks_the_prediction_stale(self):
        self.finish("QGW43456.1", ["MKA", "DQT", "PGF"])
        stale = s007.stale_predictions(
            self.out, {"QGW43456.1": "MKK:DQT:PGF"})   # PA differs
        self.assertIn("QGW43456.1", stale)

    def test_an_unchanged_prediction_is_left_alone(self):
        self.finish("CAC19698.1", ["MKA", "DQT", "PGF"])
        stale = s007.stale_predictions(
            self.out, {"CAC19698.1": "MKA:DQT:PGF"})
        self.assertEqual(stale, {})

    def test_a_record_that_is_no_longer_wanted_is_not_touched(self):
        """Dropping a core from the run must not move its old model."""
        self.finish("gone", ["MKA"])
        self.assertEqual(s007.stale_predictions(self.out, {}), {})

    def test_a_marker_with_no_model_is_not_guessed_about(self):
        (self.work / "nomodel.done.txt").write_text("")
        self.assertEqual(
            s007.stale_predictions(self.out, {"nomodel": "MKA"}), {})


class TestUnknownResiduesAreNotAMismatch(Fixture):
    """ColabFold drops an X instead of modelling it, so the model is shorter.

    5 of the 290 records in the 2026-12 influenza run carry an X, and each
    model is exactly len(record) - count(X). Comparing position by position
    puts those out of frame, and because a re-fold reproduces the same
    mismatch they would be re-folded on every resume, for ever.
    """

    def test_a_record_with_x_is_not_called_stale(self):
        self.finish("u9987", ["MKADQT"])             # the model has no X
        stale = s007.stale_predictions(self.out, {"u9987": "MKXADQT"})
        self.assertEqual(stale, {})

    def test_several_x_in_one_chain_are_tolerated(self):
        self.finish("u237080", ["MKADQT"])
        stale = s007.stale_predictions(self.out, {"u237080": "XMKXADQTX"})
        self.assertEqual(stale, {})

    def test_an_x_in_one_chain_of_a_complex_is_tolerated(self):
        self.finish("UDY81312.1", ["MKA", "DQT", "PGF"])
        stale = s007.stale_predictions(
            self.out, {"UDY81312.1": "MKA:DQXT:PGF"})
        self.assertEqual(stale, {})

    def test_a_real_change_is_still_caught_next_to_an_x(self):
        self.finish("c", ["MKA", "DQT"])
        stale = s007.stale_predictions(self.out, {"c": "MKK:DQXT"})
        self.assertIn("c", stale)

    def test_a_chain_resplit_is_still_caught(self):
        """Separators are kept, so the same residues in other chains differ."""
        self.finish("c", ["MKA", "DQT"])
        stale = s007.stale_predictions(self.out, {"c": "MKAD:QT"})
        self.assertIn("c", stale)


class TestQuarantine(Fixture):
    def test_the_marker_leaves_so_colabfold_folds_again(self):
        self.finish("c", ["MKA"])
        stale = s007.stale_predictions(self.out, {"c": "MKK"})
        s007.quarantine_stale(self.out, stale)
        self.assertFalse((self.work / "c.done.txt").exists())
        self.assertEqual(s007.finished_predictions(self.out), set())

    def test_the_files_are_moved_not_deleted(self):
        self.finish("c", ["MKA"])
        stale = s007.stale_predictions(self.out, {"c": "MKK"})
        bucket = s007.quarantine_stale(self.out, stale)
        moved = sorted(p.name for p in bucket.rglob("c*"))
        self.assertIn("c.done.txt", moved)
        self.assertTrue(any(name.endswith(".pdb") for name in moved))

    def test_a_valid_neighbour_in_the_same_directory_survives(self):
        self.finish("keep", ["MKA"])
        self.finish("drop", ["MKA"])
        stale = s007.stale_predictions(
            self.out, {"keep": "MKA", "drop": "MKK"})
        s007.quarantine_stale(self.out, stale)
        self.assertTrue((self.work / "keep.done.txt").exists())
        self.assertFalse((self.work / "drop.done.txt").exists())

    def test_nothing_to_do_makes_no_directory(self):
        self.assertIsNone(s007.quarantine_stale(self.out, {}))
        self.assertFalse((self.out.parent / "superseded").exists())


class TestDropStale(Fixture):
    def test_a_stale_id_is_removed_from_the_finished_set(self):
        self.finish("c", ["MKA", "DQT"])
        done = s007.finished_predictions(self.out)
        self.assertEqual(done, {"c"})
        kept = s007._drop_stale(
            self.out, done, {"complex": [FastaRecord("c", "", "MKK:DQT")]})
        self.assertEqual(kept, set())

    def test_an_unchanged_id_stays_finished(self):
        self.finish("c", ["MKA", "DQT"])
        done = s007.finished_predictions(self.out)
        kept = s007._drop_stale(
            self.out, done, {"complex": [FastaRecord("c", "", "MKA:DQT")]})
        self.assertEqual(kept, {"c"})


if __name__ == "__main__":  # pragma: no cover
    unittest.main()
