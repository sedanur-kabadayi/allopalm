"""Step 008 must see this run's structures, and only this run's structures.

Two defects let a single core be counted four times.  ColabFold names a model
``..._unrelaxed_alphafold2_ptm_model_1_seed_000.pdb`` while the fold is still
running and renames it to ``..._rank_001_...`` when the sequence finishes, so
an unranked name is the residue of a fold that died mid-write.
:func:`select_structures` scored a missing rank as ``0``, which sorts *ahead*
of rank 1, so an interrupted fold of ``u3067`` left in one shard directory beat
the completed fold of the same core in another.  And both parsers read whatever
the output directory held, which is never cleared, so the three abandoned
models were parsed as well -- and since step 011 keys on ``model_id`` and
*unions* residues, ``u3067`` entered the conservation count with the union of
four models' pockets instead of one's.
"""

from __future__ import annotations

import tempfile
import unittest
from pathlib import Path

from . import _path  # noqa: F401

from virus_allostery.s008_parse_pockets import (parse_fpocket_dir,
                                                parse_p2rank_dir,
                                                select_structures)

#: What ColabFold leaves behind when a fold is interrupted: no ``_rank_``.
INTERRUPTED = "u3067_unrelaxed_alphafold2_ptm_model_{}_seed_000.pdb"

#: What it writes when the same sequence is folded through to the end.
COMPLETED = "u3067_unrelaxed_rank_{:03d}_alphafold2_ptm_model_4_seed_000.pdb"

CHAIN_MAP = {"u3067": {"model_set": "palmcore", "core_chain": "A"}}


class TestInterruptedFoldDoesNotWin(unittest.TestCase):

    def names(self, chosen):
        return [p.name for p in chosen]

    def test_a_completed_fold_beats_an_interrupted_one(self):
        """The real failure: both folds of u3067 were on disk at once."""
        pdbs = [Path("/out/palmcore/01") / INTERRUPTED.format(i) for i in (1, 2, 3)]
        pdbs += [Path("/out/palmcore/msa0") / COMPLETED.format(i) for i in range(1, 6)]
        chosen = select_structures(pdbs)
        self.assertEqual(len(chosen), 1)
        self.assertEqual(chosen[0].name, COMPLETED.format(1))
        self.assertEqual(chosen[0].parent.name, "msa0")

    def test_the_interrupted_directory_sorting_first_does_not_matter(self):
        """``01`` sorts before ``msa0`` and the unranked name before the ranked."""
        pdbs = [Path("/out/palmcore/01") / INTERRUPTED.format(1),
                Path("/out/palmcore/msa0") / COMPLETED.format(1)]
        self.assertEqual(self.names(select_structures(pdbs)), [COMPLETED.format(1)])
        # Same set, offered the other way round.
        self.assertEqual(self.names(select_structures(list(reversed(pdbs)))),
                         [COMPLETED.format(1)])

    def test_an_unranked_model_is_still_kept_when_it_is_all_there_is(self):
        """Imported structures carry no rank; they must not be thrown away."""
        pdbs = [Path("/out") / "handmade.pdb"]
        self.assertEqual(self.names(select_structures(pdbs)), ["handmade.pdb"])

    def test_passing_over_an_interrupted_fold_is_reported(self):
        pdbs = [Path("/out/palmcore/01") / INTERRUPTED.format(i) for i in (1, 2, 3)]
        pdbs += [Path("/out/palmcore/msa0") / COMPLETED.format(1)]
        with self.assertLogs("virus_allostery.s008_parse_pockets", "WARNING") as caught:
            select_structures(pdbs)
        message = "\n".join(caught.output)
        self.assertIn("3 structure(s) with no _rank_ label", message)
        self.assertIn(INTERRUPTED.format(1), message)

    def test_nothing_is_reported_when_every_name_is_unranked(self):
        """An import of hand-named structures is not an interrupted fold."""
        pdbs = [Path("/out") / "a.pdb", Path("/out") / "b.pdb"]
        with self.assertNoLogs("virus_allostery.s008_parse_pockets", "WARNING"):
            self.assertEqual(len(select_structures(pdbs)), 2)


class TestParsersHonourTheSelection(unittest.TestCase):
    """The output directory is never cleared, and submit mode fills it with more."""

    def fpocket_tree(self, root: Path, names):
        for name in names:
            out = root / f"{Path(name).stem}_out"
            (out / "pockets").mkdir(parents=True)
            (out / "pockets" / "pocket1_atm.pdb").write_text(
                "ATOM      1  CA  ALA A  12      0.0  0.0  0.0\n"
                "ATOM      2  CA  GLY A  13      0.0  0.0  0.0\n")

    def p2rank_tree(self, root: Path, names):
        for name in names:
            (root / f"{name}_predictions.csv").write_text(
                "rank,score,probability,residue_ids\n"
                "1,12.5,0.81,A_12 A_13\n")

    def test_fpocket_results_outside_the_selection_are_skipped(self):
        wanted = {Path(COMPLETED.format(1)).stem}
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            self.fpocket_tree(root, [INTERRUPTED.format(i) for i in (1, 2, 3)]
                              + [COMPLETED.format(1)])
            rows = parse_fpocket_dir(root, CHAIN_MAP, wanted=wanted)
        self.assertEqual({r["pdb"] for r in rows}, wanted)

    def test_p2rank_results_outside_the_selection_are_skipped(self):
        wanted = {COMPLETED.format(1)}
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            self.p2rank_tree(root, [INTERRUPTED.format(i) for i in (1, 2, 3)]
                             + [COMPLETED.format(1)])
            rows = parse_p2rank_dir(root, CHAIN_MAP, wanted=wanted)
        self.assertEqual({r["pdb"] for r in rows}, wanted)

    def test_one_core_folded_twice_yields_one_structure_end_to_end(self):
        """select_structures and the parser agree on which model that is."""
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            (root / "palmcore/01").mkdir(parents=True)
            (root / "palmcore/msa0").mkdir(parents=True)
            pdbs = [root / "palmcore/01" / INTERRUPTED.format(i) for i in (1, 2, 3)]
            pdbs += [root / "palmcore/msa0" / COMPLETED.format(i) for i in range(1, 6)]
            for pdb in pdbs:
                pdb.write_text("ATOM\n")
            chosen = select_structures(pdbs)

            detectors = root / "fpocket_out"
            detectors.mkdir()
            self.fpocket_tree(detectors, [p.name for p in pdbs])
            rows = parse_fpocket_dir(detectors, CHAIN_MAP,
                                     wanted={p.stem for p in chosen})
        self.assertEqual({r["pdb"] for r in rows},
                         {Path(COMPLETED.format(1)).stem})
        self.assertEqual({r["model_id"] for r in rows}, {"u3067"})

    def test_without_a_selection_everything_is_parsed(self):
        """Back-compatible: callers that pass no selection are unchanged."""
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            self.fpocket_tree(root, [INTERRUPTED.format(i) for i in (1, 2, 3)])
            rows = parse_fpocket_dir(root, CHAIN_MAP)
        self.assertEqual(len(rows), 3)


if __name__ == "__main__":
    unittest.main()
