"""Hit selection: a fixed hit table in, a selected set and reasons out."""

from __future__ import annotations

import unittest

from . import _path  # noqa: F401

from virus_allostery.search_engine import Hit
from virus_allostery.selection import SelectionCriteria, select_hits

RDRP = "RNA-dependent RNA polymerase"


def make_hit(query="Q1", target="T1", *, pident=95.0, qlen=1000, qstart=1,
             qend=1000, tlen=1000, evalue=1e-60, bits=900.0, taxid="100",
             annotation=RDRP, organism="Test virus one"):
    return Hit(
        query=query, target=target, pident=pident, alnlen=qend - qstart + 1,
        qstart=qstart, qend=qend, tstart=1, tend=tlen, evalue=evalue, bits=bits,
        qlen=qlen, tlen=tlen,
        theader=f"{target} {annotation} [{organism}]",
        tseq="M" * tlen, extra={"taxid": taxid},
    )


DEFAULTS = dict(
    min_identity_pct=30, min_query_coverage_pct=70, max_evalue=1e-20,
    length_range=(800, 1000), require_annotation_any=(RDRP, "nsp12"),
    exclude_annotation_any=("partial", "hypothetical"),
    dedupe_by="taxid", keep="longest", max_per_taxid=1,
)


def criteria(**overrides):
    return SelectionCriteria(**{**DEFAULTS, **overrides})


class TestPurity(unittest.TestCase):
    def test_same_input_same_output(self):
        hits = [make_hit(query=f"Q{i}", target=f"T{i}", taxid=str(i))
                for i in range(5)]
        first = select_hits(hits, criteria())
        second = select_hits(hits, criteria())
        self.assertEqual([h.target for h in first.selected],
                         [h.target for h in second.selected])

    def test_input_order_does_not_change_the_result(self):
        hits = [make_hit(query="Q1", target="TA", bits=100.0, tlen=900, taxid="1"),
                make_hit(query="Q1", target="TB", bits=100.0, tlen=950, taxid="1")]
        forward = select_hits(hits, criteria())
        backward = select_hits(list(reversed(hits)), criteria())
        self.assertEqual([h.target for h in forward.selected],
                         [h.target for h in backward.selected])
        self.assertEqual([h.target for h in forward.selected], ["TB"])


class TestCriteria(unittest.TestCase):
    def test_evalue(self):
        hits = [make_hit(target="GOOD"), make_hit(query="Q2", target="BAD",
                                                  taxid="2", evalue=1e-5)]
        result = select_hits(hits, criteria())
        self.assertEqual([h.target for h in result.selected], ["GOOD"])
        self.assertEqual(result.counts["max_evalue"], 1)
        rejected = [r for r in result.rejections if r.target == "BAD"]
        self.assertEqual(rejected[0].criterion, "max_evalue")
        self.assertIn("1e-05", rejected[0].detail)

    def test_identity(self):
        hits = [make_hit(target="GOOD"),
                make_hit(query="Q2", target="LOWID", taxid="2", pident=12.0)]
        result = select_hits(hits, criteria())
        self.assertEqual([h.target for h in result.selected], ["GOOD"])
        self.assertEqual(result.counts["min_identity_pct"], 1)

    def test_query_coverage(self):
        hits = [make_hit(target="GOOD"),
                make_hit(query="Q2", target="SHORTALN", taxid="2", qend=200)]
        result = select_hits(hits, criteria())
        self.assertEqual([h.target for h in result.selected], ["GOOD"])
        self.assertEqual(result.counts["min_query_coverage_pct"], 1)

    def test_length_range(self):
        hits = [make_hit(target="GOOD"),
                make_hit(query="Q2", target="TOOLONG", taxid="2", tlen=7000)]
        result = select_hits(hits, criteria())
        self.assertEqual([h.target for h in result.selected], ["GOOD"])
        self.assertEqual(result.counts["length_range"], 1)

    def test_required_annotation(self):
        hits = [make_hit(target="GOOD"),
                make_hit(query="Q2", target="NOPE", taxid="2",
                         annotation="structural protein")]
        result = select_hits(hits, criteria())
        self.assertEqual([h.target for h in result.selected], ["GOOD"])
        self.assertEqual(result.counts["require_annotation_any"], 1)

    def test_excluded_annotation(self):
        hits = [make_hit(target="GOOD"),
                make_hit(query="Q2", target="PART", taxid="2",
                         annotation=f"{RDRP}, partial")]
        result = select_hits(hits, criteria())
        self.assertEqual([h.target for h in result.selected], ["GOOD"])
        self.assertEqual(result.counts["exclude_annotation_any"], 1)

    def test_excluded_taxid(self):
        hits = [make_hit(target="GOOD"),
                make_hit(query="Q2", target="BANNED", taxid="666")]
        result = select_hits(hits, criteria(exclude_taxids=("666",)))
        self.assertEqual([h.target for h in result.selected], ["GOOD"])
        self.assertEqual(result.counts["exclude_taxids"], 1)

    def test_first_failing_criterion_wins(self):
        """Counts must add up to the number of rejected hits."""
        hits = [make_hit(target="GOOD"),
                make_hit(query="Q2", target="BOTH", taxid="2", evalue=1e-3,
                         pident=1.0)]
        result = select_hits(hits, criteria())
        self.assertEqual(sum(result.counts.values()), len(result.rejections))
        self.assertEqual(result.counts["max_evalue"], 1)
        self.assertNotIn("min_identity_pct", result.counts)


class TestAnnotationFallback(unittest.TestCase):
    """nsp12 is coronavirus vocabulary; other families say NS5 or 3D."""

    def test_falls_back_when_no_hit_matches_the_keywords(self):
        hits = [make_hit(target="NS5A", annotation="nonstructural protein 5"),
                make_hit(query="Q2", target="NS5B", taxid="2",
                         annotation="nonstructural protein 5")]
        result = select_hits(hits, criteria(require_annotation_any=("nsp12",)))
        self.assertEqual(len(result.selected), 2)
        self.assertTrue(any("matched none" in note for note in result.notes))

    def test_fallback_can_be_switched_off(self):
        hits = [make_hit(target="NS5A", annotation="nonstructural protein 5")]
        result = select_hits(hits, criteria(require_annotation_any=("nsp12",),
                                            annotation_fallback=False))
        self.assertEqual(result.selected, [])
        self.assertEqual(result.counts["require_annotation_any"], 1)


class TestDeduplication(unittest.TestCase):
    """Where the human judgement actually was."""

    def test_same_taxid_collapses_keeping_longest(self):
        hits = [make_hit(query="Q1", target="SHORT", tlen=820, taxid="42"),
                make_hit(query="Q2", target="LONG", tlen=990, taxid="42")]
        result = select_hits(hits, criteria(keep="longest"))
        self.assertEqual([h.target for h in result.selected], ["LONG"])
        self.assertEqual(result.counts["duplicate"], 1)
        self.assertIn("same taxid/organism",
                      [r.detail for r in result.rejections][0])

    def test_keep_best_evalue(self):
        hits = [make_hit(query="Q1", target="LONGER", tlen=990, evalue=1e-30,
                         taxid="42"),
                make_hit(query="Q2", target="BETTER", tlen=820, evalue=1e-90,
                         taxid="42")]
        result = select_hits(hits, criteria(keep="best_evalue"))
        self.assertEqual([h.target for h in result.selected], ["BETTER"])

    def test_refseq_preferred_on_a_tie(self):
        hits = [make_hit(query="Q1", target="ABC12345.1", tlen=900, taxid="42"),
                make_hit(query="Q2", target="YP_000001.1", tlen=900, taxid="42")]
        result = select_hits(hits, criteria(keep="longest"))
        self.assertEqual([h.target for h in result.selected], ["YP_000001.1"])

    def test_keep_first_refseq(self):
        hits = [make_hit(query="Q1", target="ABC12345.1", tlen=999, taxid="42"),
                make_hit(query="Q2", target="NP_000002.1", tlen=801, taxid="42")]
        result = select_hits(hits, criteria(keep="first_refseq"))
        self.assertEqual([h.target for h in result.selected], ["NP_000002.1"])

    def test_organism_fallback_when_taxids_are_absent(self):
        hits = [make_hit(query="Q1", target="A", tlen=900, taxid="",
                         organism="Test virus one"),
                make_hit(query="Q2", target="B", tlen=950, taxid="",
                         organism="Test virus one")]
        result = select_hits(hits, criteria())
        self.assertEqual([h.target for h in result.selected], ["B"])
        self.assertTrue(any("organism string" in note for note in result.notes))

    def test_identity_clustering_uses_the_injected_clusterer(self):
        hits = [make_hit(query="Q1", target="A", tlen=900, taxid="1"),
                make_hit(query="Q2", target="B", tlen=950, taxid="2")]

        def cluster(group, threshold):
            self.assertAlmostEqual(threshold, 0.98)
            return {"A": "c1", "B": "c1"}

        result = select_hits(hits, criteria(dedupe_by="identity"),
                             cluster_fn=cluster)
        self.assertEqual([h.target for h in result.selected], ["B"])
        self.assertEqual(result.counts["duplicate"], 1)

    def test_identity_without_a_clusterer_says_so(self):
        hits = [make_hit(query="Q1", target="A", taxid="1")]
        result = select_hits(hits, criteria(dedupe_by="identity"))
        self.assertTrue(any("no clusterer" in note for note in result.notes))


class TestPerQueryAndCap(unittest.TestCase):
    def test_one_hit_per_query(self):
        hits = [make_hit(query="Q1", target="T1", tlen=900, taxid="1"),
                make_hit(query="Q1", target="T2", tlen=950, taxid="2")]
        result = select_hits(hits, criteria())
        self.assertEqual([h.target for h in result.selected], ["T2"])
        self.assertEqual(result.counts["not_best_for_query"], 1)

    def test_max_per_taxid_above_one(self):
        hits = [make_hit(query=f"Q{i}", target=f"T{i}", tlen=900 + i, taxid="7")
                for i in range(4)]
        result = select_hits(hits, criteria(max_per_taxid=2))
        # dedupe collapses to one representative before the cap applies
        self.assertEqual(len(result.selected), 1)


class TestWarnings(unittest.TestCase):
    def test_warns_when_one_criterion_rejects_most_hits(self):
        hits = [make_hit(query=f"Q{i}", target=f"T{i}", taxid=str(i),
                         pident=5.0) for i in range(10)]
        hits.append(make_hit(query="QX", target="KEEP", taxid="99"))
        result = select_hits(hits, criteria(warn_rejection_fraction=0.5))
        self.assertTrue(any("min_identity_pct" in w for w in result.warnings))

    def test_summary_lines_mention_counts(self):
        hits = [make_hit(target="GOOD"),
                make_hit(query="Q2", target="BAD", taxid="2", evalue=1.0)]
        result = select_hits(hits, criteria())
        text = "\n".join(result.summary_lines())
        self.assertIn("hits in       : 2", text)
        self.assertIn("hits selected : 1", text)
        self.assertIn("max_evalue", text)


if __name__ == "__main__":
    unittest.main()


class TestCollapseWarning(unittest.TestCase):
    """Grouping discards hits that passed; that must not be silent."""

    def warn(self, organisms, max_per_taxid=1):
        from virus_allostery.selection import SelectionCriteria, select_hits
        from virus_allostery.search_engine import Hit
        hits = [Hit(query=f"q{i}", target=f"t{i}", pident=90.0, alnlen=300,
                    qstart=1, qend=300, tstart=1, tend=300, evalue=1e-40,
                    bits=500.0, qlen=300, tlen=300,
                    theader=f"t{i} polymerase [{org}]")
                for i, org in enumerate(organisms)]
        criteria = SelectionCriteria(min_identity_pct=0, min_query_coverage_pct=0,
                                     max_evalue=1.0, max_per_taxid=max_per_taxid,
                                     min_selected=0)
        return select_hits(hits, criteria)

    def test_a_family_collapsing_to_one_organism_is_reported(self):
        result = self.warn(["Influenza A virus"] * 10)
        joined = " ".join(result.warnings)
        self.assertIn("of 10 polymerases", joined)

    def test_the_warning_says_they_passed_the_quality_filters(self):
        self.assertIn("passed every quality filter",
                      " ".join(self.warn(["Influenza A virus"] * 10).warnings))

    def test_it_names_deduplication_not_the_cap_when_dedupe_did_it(self):
        """Raising max_per_taxid does nothing if clustering already collapsed them."""
        joined = " ".join(self.warn(["Influenza A virus"] * 10, max_per_taxid=9).warnings)
        self.assertIn("clustered as duplicates", joined)
        self.assertIn("dedupe.by", joined)
        self.assertNotIn("Raise hit_selection.max_per_taxid", joined)

    def test_a_diverse_family_is_not_warned_about(self):
        result = self.warn([f"Virus {i}" for i in range(10)])
        self.assertEqual([w for w in result.warnings if "polymerases" in w], [])

    def test_a_single_query_is_never_warned_about(self):
        self.assertEqual([w for w in self.warn(["Virus A"]).warnings
                          if "polymerases" in w], [])
