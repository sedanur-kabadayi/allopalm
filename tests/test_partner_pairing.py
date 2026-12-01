"""Partners are paired to what the core *is*, not to the record that matched it.

An s005 row describes the record a core matched, which only has to clear
``hit_selection.min_identity_pct``.  Pairing on that record's organism built
four heterotrimers that do not exist: a Bourbon virus polymerase, an influenza
B polymerase and two fish/amphibian orthomyxovirus polymerases, each carrying
influenza A PA and PB2 from an H6N1 strain.
"""

from __future__ import annotations

import tempfile
import unittest
from pathlib import Path

from . import _path  # noqa: F401

from virus_allostery import s006_partners as s006
from virus_allostery.search_engine import Hit
from virus_allostery.util import write_table

#: What s002 recorded: these cores really are these viruses.
KNOWN = {
    "QCF29600.1": "Bourbon virus",
    "CAC19698.1": "Influenza A virus (A/chicken/Pakistan/2/1999(H9N2))",
}

#: The s005 row for the Bourbon core: matched an influenza A PB1 at 30.1%.
BOURBON_ROW = {
    "query": "QCF29600.1", "target": "CAC84913.1", "pident": "30.1",
    "organism": "Influenza A virus (A/pheasant/Hong Kong/NT261/00(H6N1))",
    "taxid": "",
}


def hit(target: str, organism: str, *, bits: float = 1000.0,
        evalue: float = 1e-99, tlen: int = 716) -> Hit:
    return Hit(query="7qtl_A", target=target, pident=99.0, alnlen=tlen,
               qstart=1, qend=tlen, tstart=1, tend=tlen, evalue=evalue,
               bits=bits, qlen=tlen, tlen=tlen,
               theader=f"{target} polymerase acidic protein [{organism}]",
               tseq="M" * tlen)


class TestResolveCoreOrganism(unittest.TestCase):
    def resolve(self, core_id="QCF29600.1", row=None, known=None):
        return s006.resolve_core_organism(
            core_id, dict(row or BOURBON_ROW),
            KNOWN if known is None else known)

    def test_the_cores_own_organism_wins_over_the_matched_record(self):
        organism, _, _ = self.resolve()
        self.assertEqual(organism, "Bourbon virus")

    def test_a_cross_species_match_is_called_out(self):
        _, _, note = self.resolve()
        self.assertIsNotNone(note)
        self.assertIn("Bourbon virus", note)
        self.assertIn("CAC84913.1", note)
        self.assertIn("30.1", note)

    def test_a_match_to_the_core_itself_is_not_called_out(self):
        row = {"query": "CAC19698.1", "target": "CAC19698.1", "pident": "100.0",
               "organism": KNOWN["CAC19698.1"], "taxid": "11320"}
        organism, taxid, note = self.resolve("CAC19698.1", row)
        self.assertEqual(organism, KNOWN["CAC19698.1"])
        self.assertEqual(taxid, "11320")
        self.assertIsNone(note)

    def test_a_distant_matchs_taxid_is_not_the_cores(self):
        """It names the other virus, so using it would reintroduce the bug."""
        row = dict(BOURBON_ROW, taxid="11320")
        _, taxid, _ = self.resolve(row=row)
        self.assertIsNone(taxid)

    def test_a_near_identical_record_may_stand_in_when_s002_recorded_nothing(self):
        """B60011 has no organism of its own but matched its own strain at 98.9%."""
        row = {"query": "B60011", "target": "CAC84862.1", "pident": "98.9",
               "organism": "Influenza A virus (A/duck/Hong Kong/3096/99(H6N2))",
               "taxid": ""}
        organism, _, note = self.resolve("B60011", row, known={})
        self.assertEqual(organism, row["organism"])
        self.assertIsNone(note)

    def test_a_distant_record_may_not_stand_in(self):
        """5D98 has no organism either, but its match is 33.7% -- another virus."""
        row = {"query": "5D98", "target": "WWP49489.1", "pident": "33.7",
               "organism": "Orthomyxoviridae sp.", "taxid": ""}
        organism, _, note = self.resolve("5D98", row, known={})
        self.assertEqual(organism, "")
        self.assertIn("too distant", note)

    def test_an_unparsable_pident_is_treated_as_distant(self):
        row = dict(BOURBON_ROW, pident="")
        organism, _, _ = self.resolve("5D98", row, known={})
        self.assertEqual(organism, "")


class FakePaths:
    def __init__(self, root: Path):
        self.root = root

    def step_dir(self, number: int, create: bool = True) -> Path:
        return self.root / f"s{number:03d}"


class TestCoreOrganisms(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.paths = FakePaths(Path(self.tmp.name))

    def write(self, rows):
        step = self.paths.step_dir(2)
        step.mkdir(parents=True, exist_ok=True)
        write_table(step / s006.IN_MAPPING, rows,
                    fieldnames=["sotu_id", "matched_id", "organism"])

    def test_it_reads_the_organism_of_each_core(self):
        self.write([{"sotu_id": "u1", "matched_id": "QCF29600.1",
                     "organism": "Bourbon virus"}])
        self.assertEqual(s006.core_organisms(self.paths),
                         {"QCF29600.1": "Bourbon virus"})

    def test_many_palmcores_may_share_one_core(self):
        """53 sOTUs matched one record in the real run; the organism is one."""
        self.write([{"sotu_id": f"u{i}", "matched_id": "UMO75734.1",
                     "organism": "Hainan orthomyxo-like virus 2"}
                    for i in range(5)])
        self.assertEqual(s006.core_organisms(self.paths),
                         {"UMO75734.1": "Hainan orthomyxo-like virus 2"})

    def test_a_blank_organism_is_not_recorded(self):
        self.write([{"sotu_id": "u1", "matched_id": "B60011", "organism": ""}])
        self.assertEqual(s006.core_organisms(self.paths), {})

    def test_a_missing_mapping_warns_rather_than_failing(self):
        with self.assertLogs(s006.log, "WARNING"):
            self.assertEqual(s006.core_organisms(self.paths), {})


class TestSegmentedPairing(unittest.TestCase):
    """The regression test for the chimeric complexes."""

    partner = {"name": "PA", "pair_by": ["organism", "strain", "taxid"]}

    def pair(self, hits):
        core_rows = {"QCF29600.1": dict(BOURBON_ROW)}
        identities = {"QCF29600.1": s006.resolve_core_organism(
            "QCF29600.1", dict(BOURBON_ROW), KNOWN)[:2]}
        return s006._pair_segmented(hits, core_rows, identities,
                                    self.partner, "PA")

    def test_the_partner_comes_from_the_cores_own_virus(self):
        paired, problems = self.pair([
            hit("CAC84869.1", "Influenza A virus (A/pheasant/Hong Kong/NT261/00(H6N1))"),
            hit("QJX12345.1", "Bourbon virus"),
        ])
        self.assertEqual(paired["QCF29600.1"]["source"], "QJX12345.1")
        self.assertEqual(problems, [])

    def test_a_partner_for_the_matched_record_is_not_accepted(self):
        """Previously this returned the H6N1 PA and built a chimera."""
        paired, problems = self.pair([
            hit("CAC84869.1", "Influenza A virus (A/pheasant/Hong Kong/NT261/00(H6N1))"),
        ])
        self.assertEqual(paired, {})
        self.assertEqual(len(problems), 1)
        self.assertIn("Bourbon virus", problems[0])

    def test_a_core_with_no_resolvable_organism_is_left_unpaired(self):
        core_rows = {"5D98": {"query": "5D98", "target": "WWP49489.1",
                              "pident": "33.7", "organism": "Orthomyxoviridae sp.",
                              "taxid": ""}}
        paired, problems = s006._pair_segmented(
            [hit("UBB38851.1", "Orthomyxoviridae sp.")],
            core_rows, {"5D98": ("", None)}, self.partner, "PA")
        self.assertEqual(paired, {})
        self.assertIn("unknown organism", problems[0])


if __name__ == "__main__":
    unittest.main()
