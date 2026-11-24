"""Choosing the reference structure and the numbering frame from the family alone."""

from __future__ import annotations

import json
import tempfile
import unittest
from pathlib import Path
from unittest import mock

from . import _path  # noqa: F401
from .test_reference_resolve import (AUTO, FakeConfig, FakePaths, mutate, protein)

from virus_allostery import s002_rdrp, structure_pick
from virus_allostery.errors import PipelineError, ValidationError
from virus_allostery.pdb_frame import Entity, Residue
from virus_allostery.reference_resolve import apply_resolved_frame, load_resolved
from virus_allostery.structure_pick import (choose_sanity, effective_structure,
                                            pick_structure)

THREE = {"A": "ALA", "C": "CYS", "D": "ASP", "E": "GLU", "F": "PHE", "G": "GLY",
         "H": "HIS", "I": "ILE", "K": "LYS", "L": "LEU", "M": "MET", "N": "ASN",
         "P": "PRO", "Q": "GLN", "R": "ARG", "S": "SER", "T": "THR", "V": "VAL",
         "W": "TRP", "Y": "TYR"}


def entity(sequence, offset=0, missing=(), pdb="1ABC", chain="A"):
    """An Entity whose author numbers are seqres + ``offset``; ``missing`` unobserved."""
    residues = [Residue(seqres=i, author=i + offset, name=THREE[a])
                for i, a in enumerate(sequence, 1) if i not in missing]
    return Entity(pdb_id=pdb, entity_id=1, chain=chain, sequence=sequence,
                  molecule_name="polymerase", residues=residues)


def with_motif(seed, n=400, at=200, motif="GDD"):
    base = protein(seed, n).replace("GDD", "GAD")
    return base[:at - 1] + motif + base[at - 1 + len(motif):]


class TestPickStructure(unittest.TestCase):
    def pick(self, mols, family="Fam", motif="GDD", min_length=300):
        ents = {m["pdb"]: m for m in mols}
        return pick_structure(
            family, motif, min_length=min_length,
            candidates=lambda f, n: [(m["pdb"], m.get("entity", 1)) for m in mols],
            entities=lambda pdb: [{"entity_id": ents[pdb].get("entity", 1), "name": "RdRp",
                                   "chains": ["A"], "sequence": ents[pdb]["seq"]}],
            entity_fetch=lambda pdb, chain: entity(ents[pdb]["seq"], ents[pdb].get("offset", 0),
                                                   ents[pdb].get("missing", ()), pdb.upper()))

    def test_the_best_resolved_usable_chain_wins_and_the_rest_are_recorded(self):
        twice = with_motif(1) + with_motif(2, 100, 50)
        choice = self.pick([
            {"pdb": "1aaa", "seq": twice},                                  # motif twice
            {"pdb": "2bbb", "seq": with_motif(3), "missing": range(195, 210)},   # not modelled
            {"pdb": "3ccc", "seq": with_motif(4), "offset": 1},              # usable
            {"pdb": "4ddd", "seq": with_motif(5)},                           # never reached
        ])
        self.assertEqual((choice.pdb_id, choice.chain), ("3CCC", "A"))
        self.assertEqual(choice.seqres_position, 200)
        self.assertEqual(choice.anchor_resnum, 201)           # author number, not seqres
        reasons = " ".join(p["why"] for p in choice.passed_over)
        self.assertIn("occurs 2 times", reasons)
        self.assertIn("not modelled", reasons)

    def test_a_family_with_no_structure_says_so_and_what_to_do(self):
        with self.assertRaises(ValidationError) as ctx:
            pick_structure("Astroviridae", "GDD", min_length=300,
                           candidates=lambda f, n: [])
        self.assertIn("no PDB entry", str(ctx.exception))
        self.assertIn("by hand", str(ctx.exception))

    def test_candidates_without_a_usable_motif_give_the_reasons(self):
        with self.assertRaises(ValidationError) as ctx:
            self.pick([{"pdb": "1aaa", "seq": protein(9).replace("GDD", "GAD")}])
        self.assertIn("1aaa", str(ctx.exception))
        self.assertIn("occurs 0 times", str(ctx.exception))


class TestChooseSanity(unittest.TestCase):
    def setUp(self):
        self.seq = with_motif(7)
        self.entity = entity(self.seq, offset=1)       # author = seqres + 1
        self.anchor_seqres, self.anchor = 200, 201

    def test_a_residue_the_reference_agrees_on_is_chosen(self):
        resnum, letter = choose_sanity(self.entity, self.anchor_seqres, self.anchor,
                                       self.seq, "GDD")
        self.assertGreaterEqual(abs(resnum - self.anchor), 100)
        self.assertEqual(self.seq[resnum - 1 - 1].upper(), letter)   # offset +1

    def test_a_disagreeing_residue_is_skipped(self):
        reference = list(self.seq)
        first, _ = choose_sanity(self.entity, 200, 201, self.seq, "GDD")
        reference[first - 2] = "*"
        second, _ = choose_sanity(self.entity, 200, 201, "".join(reference), "GDD")
        self.assertNotEqual(first, second)

    def test_any_constant_offset_is_fine(self):
        """8TUF's author numbers are the sequence position + 1; that must work."""
        shifted = "MM" + self.seq        # the motif is two residues later in the reference
        resnum, letter = choose_sanity(self.entity, 200, 201, shifted, "GDD")
        self.assertEqual(shifted[resnum].upper(), letter)     # offset 0 in this reference

    def test_an_indel_on_one_side_does_not_hide_a_correct_frame(self):
        """Residues past an insertion disagree; the ones before it still agree."""
        reference = self.seq[:210] + "WWWWW" + self.seq[210:]      # inserted after the motif
        resnum, letter = choose_sanity(self.entity, 200, 201, reference, "GDD")
        self.assertLess(resnum, 201)          # an upstream residue was chosen
        self.assertEqual(reference[resnum - 2].upper(), letter)

    def test_unrelated_proteins_are_an_error(self):
        other = with_motif(8)
        with self.assertRaises(ValidationError):
            choose_sanity(self.entity, 200, 201, other, "GDD", tried=5)


class TestEffectiveStructure(unittest.TestCase):
    def test_a_pinned_structure_is_used_as_is(self):
        picker = mock.Mock()
        config = FakeConfig(reference__structure="8tuf", reference__chain="B")
        with tempfile.TemporaryDirectory() as tmp:
            self.assertEqual(effective_structure(config, FakePaths(tmp), picker=picker),
                             ("8tuf", "B"))
        picker.assert_not_called()

    def test_auto_is_chosen_once_and_cached(self):
        choice = structure_pick.StructureChoice(
            pdb_id="7QTL", chain="B", entity_id=2, molecule_name="PB1", length=757,
            seqres_position=444, anchor_resnum=444)
        picker = mock.Mock(return_value=choice)
        config = FakeConfig(reference__structure=AUTO, taxon__name="Orthomyxoviridae",
                            reference__anchor_motif="SDD", taxon__length_range=[650, 800])
        with tempfile.TemporaryDirectory() as tmp:
            paths = FakePaths(tmp)
            first = effective_structure(config, paths, picker=picker)
            second = effective_structure(config, paths, picker=picker)
            saved = json.loads((Path(tmp) / "reference_structure.json").read_text())
        self.assertEqual(first, second)
        self.assertEqual(first, ("7QTL", "B"))
        picker.assert_called_once_with("Orthomyxoviridae", "SDD", min_length=520)
        self.assertEqual(saved["anchor_resnum"], 444)


class TestFrameInStepTwo(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.paths = FakePaths(self.tmp.name)
        self.structure = with_motif(21, 400, 150)
        self.ref = mutate(self.structure, 0.02, 4)
        # keep the motif intact in the reference
        self.ref = self.ref[:149] + "GDD" + self.ref[152:]
        self.rows = [{"sotu_id": "u1", "matched_id": "REF1", "pident": 97, "bits": 500,
                      "organism": "Virus A", "annotation": "RdRp",
                      "full_rdrp_seq": self.ref, "core_domain_seq": self.ref[100:250]}]
        ent = entity(self.structure, offset=1, pdb="1ABC")
        for target in ("virus_allostery.pdb_frame.fetch_entity",):
            patcher = mock.patch(target, return_value=ent)
            patcher.start()
            self.addCleanup(patcher.stop)

    def config(self, **extra):
        values = dict(reference__structure="1abc", reference__chain="A",
                      reference__species_string=AUTO, reference__palmcore_id=AUTO,
                      reference__anchor_resnum=AUTO, reference__sanity_check=AUTO,
                      reference__anchor_motif="GDD")
        values.update(extra)
        return FakeConfig(**values)

    def test_anchor_and_sanity_are_read_from_the_structure_and_recorded(self):
        out = s002_rdrp.resolve_references(self.config(), self.paths, self.rows)
        data = json.loads(out.read_text())
        self.assertEqual(data["anchor_resnum"], 151)            # seqres 150, author +1
        self.assertGreaterEqual(abs(data["sanity_resnum"] - 151), 100)
        self.assertEqual(len(data["sanity_residue"]), 1)

    def test_step_eleven_gets_the_values_without_the_config_having_them(self):
        config = self.config()
        s002_rdrp.resolve_references(config, self.paths, self.rows)
        self.assertTrue(apply_resolved_frame(config, self.paths))
        self.assertEqual(config.get("reference.anchor_resnum"), 151)
        self.assertIn("resnum", config.get("reference.sanity_check"))

    def test_a_pinned_anchor_wins_and_is_not_overwritten(self):
        config = self.config(reference__anchor_resnum=151,
                             reference__sanity_check={"resnum": 1, "residue": "M"})
        s002_rdrp.resolve_references(config, self.paths, self.rows)
        self.assertFalse(apply_resolved_frame(config, self.paths))
        self.assertEqual(config.get("reference.sanity_check"), {"resnum": 1, "residue": "M"})

    def test_an_unrelated_reference_stops_the_run(self):
        self.rows[0]["full_rdrp_seq"] = with_motif(99, 400, 150)
        with self.assertRaises((ValidationError, PipelineError)):
            s002_rdrp.resolve_references(self.config(), self.paths, self.rows)


if __name__ == "__main__":
    unittest.main()
