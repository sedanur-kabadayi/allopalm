"""Widening a domain cut so it can hold a palmcore.

The CDD catalytic domain can be shorter than the palmcore step 002 searches
with (Caliciviridae: 298-316 aa against a median 378), which leaves the end of
the palmcore with nothing to align to. ``margin`` adds residues around a
*domain* cut; a mature chain is already the whole protein and is not widened.
"""

from __future__ import annotations

import unittest

from . import _path  # noqa: F401

from virus_allostery.errors import ConfigError
from virus_allostery.genpept import Feature, PolyproteinRecord, extract_polymerase
from virus_allostery.reference_build import (FEW_MOTIFS, KEPT, OUTSIDE,
                                             ExtractionSettings, process_records)

SEQ = "".join("ACDEFGHIKLMNPQRSTVWY"[i % 20] for i in range(1000))


def record(*features, seq=SEQ, accession="P1"):
    return PolyproteinRecord(accession=accession, organism="Virus", description="",
                             sequence=seq, features=list(features))


def region(start, end):
    return Feature("Region", start, end, "Hepeviridae_RdRp RNA-dependent RNA polymerase")


def site(start, end, letter="A"):
    return Feature("Site", start, end, f"conserved polymerase motif {letter}")


class TestMargin(unittest.TestCase):
    def test_no_margin_is_the_old_behaviour(self):
        e = extract_polymerase(record(region(100, 300)))
        self.assertEqual((e.start, e.end), (100, 300))
        self.assertEqual((e.domain_start, e.domain_end), (100, 300))

    def test_the_margin_is_added_n_terminal_then_c_terminal(self):
        e = extract_polymerase(record(region(100, 300)), margin=(80, 20))
        self.assertEqual((e.start, e.end), (20, 320))
        self.assertEqual(e.length, 301)
        self.assertEqual(e.sequence, SEQ[19:320])
        self.assertEqual((e.domain_start, e.domain_end), (100, 300))
        self.assertEqual(e.warnings, [])

    def test_the_margin_is_clamped_by_the_polyprotein_ends_and_says_so(self):
        e = extract_polymerase(record(region(30, 990)), margin=(80, 20))
        self.assertEqual((e.start, e.end), (1, 1000))
        self.assertEqual(len(e.warnings), 1)
        self.assertIn("29 / 10", e.warnings[0])

    def test_a_mature_chain_is_never_widened(self):
        mature = Feature("mat_peptide", 100, 300, "3D polymerase", product="3D polymerase")
        e = extract_polymerase(record(mature), prefer="mature", mature_names=["3D"],
                               margin=(80, 20))
        self.assertEqual((e.start, e.end), (100, 300))

    def test_motifs_are_counted_in_the_widened_region(self):
        sites = [site(60, 62, "A"), site(150, 152, "B"), site(250, 252, "C")]
        plain = extract_polymerase(record(region(100, 300), *sites))
        wide = extract_polymerase(record(region(100, 300), *sites), margin=(80, 20))
        self.assertEqual(plain.motifs_inside, 2)
        self.assertEqual(wide.motifs_inside, 3)


class TestSettings(unittest.TestCase):
    def settings(self, **kw):
        s = ExtractionSettings(query="q", **kw)
        s.validate()
        return s

    def test_default_margin_is_zero(self):
        self.assertEqual(self.settings().margin, [0, 0])

    def test_bad_margins_are_rejected(self):
        for bad in ([1], [1, 2, 3], [-1, 0], [1.5, 2], ["a", "b"], [True, 1]):
            with self.assertRaises(ConfigError, msg=repr(bad)):
                self.settings(margin=bad)

    def test_the_length_range_applies_to_the_widened_length(self):
        """A 201-aa domain is outside [290, 330]; widened to 301 aa it is not."""
        records = [record(region(100, 300), site(120, 122), site(150, 152),
                          site(200, 202), accession="A")]
        bare = process_records(records, self.settings(length_range=[290, 330]))
        wide = process_records(records, self.settings(length_range=[290, 330],
                                                      margin=[80, 20]))
        self.assertEqual(bare.audit_rows[0]["decision"], OUTSIDE)
        self.assertEqual(wide.audit_rows[0]["decision"], KEPT)
        self.assertEqual(wide.audit_rows[0]["length"], 301)

    def test_the_audit_records_the_original_domain(self):
        result = process_records(
            [record(region(100, 300), site(120, 122), site(150, 152), site(200, 202))],
            self.settings(margin=[80, 20], min_motifs=3))
        row = result.audit_rows[0]
        self.assertEqual((row["start"], row["end"]), (20, 320))
        self.assertEqual((row["domain_start"], row["domain_end"]), (100, 300))
        self.assertEqual(row["decision"], KEPT)
        self.assertEqual(result.kept[0].id, "P1_20-320")

    def test_min_motifs_still_guards_completeness(self):
        result = process_records([record(region(100, 300), site(120, 122))],
                                 self.settings(margin=[80, 20], min_motifs=3))
        self.assertEqual(result.audit_rows[0]["decision"], FEW_MOTIFS)


if __name__ == "__main__":
    unittest.main()
