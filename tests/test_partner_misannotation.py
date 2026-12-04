"""A mis-annotated record must not become a cofactor.

The 2026-12 influenza run paired both *Isavirus salaris* cores with
``CAD55812.1``, a 722 aa record deposited as "RNA-directed RNA polymerase
subunit P3" -- the PA slot -- that is 98-100% identical to the whole ISAV PB2
cluster, while every genuine ISAV PA in the pool is 566-578 aa. Both complexes
were therefore PB1+PB2+PB2. ColabFold did not refuse them: it returned models at
pLDDT 38/42 and ipTM 0.25/0.26, against 66-86 and 0.66-0.90 for the nine sound
complexes, and their pockets still supplied 18 of 198 consensus rows.

Three defences are tested here, outermost last:
  * ``typical_length`` picks a record of ordinary length for its own pool, so
    the single long interloper no longer wins by being longest;
  * ``exclude_annotation_any`` now works for partners, as it already did for
    the polymerase search;
  * ``_reject_duplicate_partners`` refuses a core whose two partners are the
    same protein, whatever let them through.
"""

from __future__ import annotations

import unittest

from . import _path  # noqa: F401

from virus_allostery import s006_partners as s006
from virus_allostery.search_engine import Hit
from virus_allostery.selection import pick_representative

#: The real sequences differ; what matters to every rule under test is that the
#: ISAV "P3" record is a PB2 and so matches the PB2 cluster, not the PA one.
PA_SEQ = "MDFPAPAPA"
PB2_SEQ = "MKTPB2PB2"


def record(target: str, organism: str, tlen: int, *, desc: str = "",
           seq: str = "") -> Hit:
    """A pool record: no alignment, which is the whole difficulty."""
    return Hit(query="", target=target, pident=0.0, alnlen=0, qstart=0, qend=0,
               tstart=1, tend=tlen, evalue=0.0, bits=0.0, qlen=0, tlen=tlen,
               theader=f"{target} {desc or 'PA protein'} [{organism}]",
               tseq=(seq or "A") * tlen)


def isav_pa_pool():
    """The ISAV PA pool as it really is: many ~578 aa, one 722 aa interloper."""
    pool = [record(f"ABG657{n:02d}.1", "Isavirus salaris", 578)
            for n in range(83, 97)]
    pool += [record(f"WVN622{n:02d}.1", "Isavirus salaris", 566,
                    desc="polymerase acidic protein, partial")
             for n in range(56, 63)]
    pool.append(record("CAD55812.1", "Isavirus salaris", 722,
                       desc="RNA-directed RNA polymerase subunit P3"))
    return pool


class TestTypicalLengthBeatsLongest(unittest.TestCase):
    def test_the_lone_long_interloper_does_not_win(self):
        chosen = pick_representative(isav_pa_pool(), "typical_length")
        self.assertNotEqual(chosen.target, "CAD55812.1")
        self.assertEqual(chosen.tlen, 578)

    def test_longest_would_have_picked_it(self):
        """The rule this replaces, so the regression is pinned to the cause."""
        chosen = pick_representative(isav_pa_pool(), "longest")
        self.assertEqual(chosen.target, "CAD55812.1")

    def test_a_truncated_record_does_not_win_either(self):
        """Why 'longest' was chosen originally; the median keeps that."""
        chosen = pick_representative(isav_pa_pool(), "typical_length")
        self.assertGreater(chosen.tlen, 566)

    def test_refseq_breaks_a_tie_between_equally_typical_records(self):
        pool = [record("AAA00001.1", "X virus", 578),
                record("YP_000001.1", "X virus", 578),
                record("AAA00002.1", "X virus", 578)]
        self.assertEqual(
            pick_representative(pool, "typical_length").target, "YP_000001.1")

    def test_a_single_record_is_returned_unchanged(self):
        pool = [record("AAA00001.1", "X virus", 500)]
        self.assertEqual(
            pick_representative(pool, "typical_length").target, "AAA00001.1")

    def test_an_even_sized_pool_uses_the_midpoint(self):
        pool = [record("A.1", "X virus", 100), record("B.1", "X virus", 200),
                record("C.1", "X virus", 300), record("D.1", "X virus", 2000)]
        # median of (100, 200, 300, 2000) is 250; 200 and 300 are equidistant,
        # and the accession breaks it. The 2000 aa outlier loses either way.
        self.assertIn(pick_representative(pool, "typical_length").target,
                      {"B.1", "C.1"})


class TestPartnerAnnotationExclusion(unittest.TestCase):
    def ok(self, partner, desc):
        return s006._annotation_ok(
            partner, record("X.1", "Isavirus salaris", 578, desc=desc))

    def test_partial_is_rejected_though_it_matches_the_requirement(self):
        partner = {"require_annotation_any": ["PA", "P3"],
                   "exclude_annotation_any": ["partial", "hypothetical"]}
        self.assertFalse(self.ok(partner, "polymerase acidic protein, partial"))

    def test_a_clean_record_still_passes(self):
        partner = {"require_annotation_any": ["PA", "P3"],
                   "exclude_annotation_any": ["partial", "hypothetical"]}
        self.assertTrue(self.ok(partner, "PA protein"))

    def test_exclusion_applies_even_with_no_requirement(self):
        partner = {"exclude_annotation_any": ["partial"]}
        self.assertFalse(self.ok(partner, "PA protein, partial"))

    def test_putative_is_deliberately_not_excluded(self):
        """Genuine orthomyxovirus cofactors are deposited as "putative".

        The ``search:`` section excludes the word for the polymerase, but
        applying it to partners would throw away real records -- which is the
        unreachable-cofactor bug 550ee1e fixed -- so the family preset omits it.
        """
        partner = {"require_annotation_any": ["PB2"],
                   "exclude_annotation_any": ["partial", "hypothetical"]}
        self.assertTrue(self.ok(partner, "putative RNA polymerase PB2 subunit"))

    def test_without_the_key_behaviour_is_unchanged(self):
        partner = {"require_annotation_any": ["PA"]}
        self.assertTrue(self.ok(partner, "PA protein, partial"))


def row(core_id, partner, accession, sequence):
    return {"core_id": core_id, "partner": partner,
            "source_accession": accession, "sequence": sequence}


class TestDuplicatePartnersAreRefused(unittest.TestCase):
    def test_a_core_whose_partners_are_one_protein_is_dropped(self):
        rows = [row("AAF72693.1", "PA", "CAD55812.1", PB2_SEQ),
                row("AAF72693.1", "PB2", "AAO12126.1", PB2_SEQ)]
        kept, problems = s006._reject_duplicate_partners(rows)
        self.assertEqual(kept, [])
        self.assertEqual(len(problems), 1)
        self.assertEqual(problems[0]["core_id"], "AAF72693.1")

    def test_the_message_names_both_records_and_the_identity(self):
        rows = [row("AAF72693.1", "PA", "CAD55812.1", PB2_SEQ),
                row("AAF72693.1", "PB2", "AAO12126.1", PB2_SEQ)]
        _, problems = s006._reject_duplicate_partners(rows)
        issue = problems[0]["issue"]
        for fragment in ("CAD55812.1", "AAO12126.1", "100%", "mis-annotated"):
            self.assertIn(fragment, issue)

    def test_two_real_subunits_are_kept(self):
        rows = [row("CAC19698.1", "PA", "CAC19699.1", PA_SEQ),
                row("CAC19698.1", "PB2", "CAC19697.1", PB2_SEQ)]
        kept, problems = s006._reject_duplicate_partners(rows)
        self.assertEqual(len(kept), 2)
        self.assertEqual(problems, [])

    def test_only_the_offending_core_is_dropped(self):
        rows = [row("AAF72693.1", "PA", "CAD55812.1", PB2_SEQ),
                row("AAF72693.1", "PB2", "AAO12126.1", PB2_SEQ),
                row("CAC19698.1", "PA", "CAC19699.1", PA_SEQ),
                row("CAC19698.1", "PB2", "CAC19697.1", PB2_SEQ)]
        kept, problems = s006._reject_duplicate_partners(rows)
        self.assertEqual({r["core_id"] for r in kept}, {"CAC19698.1"})
        self.assertEqual(len(problems), 1)

    def test_near_identity_counts_not_just_exact(self):
        """The real pair was 99.7%, not 100%."""
        almost = PB2_SEQ[:-1] + "Q"
        rows = [row("c", "PA", "A.1", PB2_SEQ), row("c", "PB2", "B.1", almost)]
        kept, _ = s006._reject_duplicate_partners(rows)
        self.assertEqual(kept, [])

    def test_background_similarity_is_not_flagged(self):
        """Different subunits agreed on 4.9-7.4% in the real run."""
        a = "ACDEFGHIKL" * 50
        b = "LKIHGFEDCA" * 50
        self.assertLess(s006._ungapped_identity_pct(a, b),
                        s006.SAME_PROTEIN_PCT)
        rows = [row("c", "PA", "A.1", a), row("c", "PB2", "B.1", b)]
        kept, problems = s006._reject_duplicate_partners(rows)
        self.assertEqual(len(kept), 2)
        self.assertEqual(problems, [])

    def test_an_empty_sequence_does_not_crash_or_flag(self):
        rows = [row("c", "PA", "A.1", ""), row("c", "PB2", "B.1", PB2_SEQ)]
        kept, problems = s006._reject_duplicate_partners(rows)
        self.assertEqual(len(kept), 2)
        self.assertEqual(problems, [])


class TestPoolSelectionEndToEnd(unittest.TestCase):
    """The pairing path as a whole picks a typical record from the pool."""

    def test_isav_core_gets_a_578_aa_pa_not_the_722_aa_record(self):
        partner = {"name": "PA",
                   "require_annotation_any": ["PA", "P3", "polymerase acidic"],
                   "exclude_annotation_any": ["partial", "hypothetical"],
                   "length_range": [500, 830],
                   "pair_by": ["organism", "strain", "taxid", "species"]}
        paired, problems = s006._pair_segmented(
            hits=[],
            core_rows={"AAF72693.1": {}},
            identities={"AAF72693.1": ("Isavirus salaris", None)},
            partner=partner, name="PA", pool=isav_pa_pool())
        self.assertEqual(problems, [])
        chosen = paired["AAF72693.1"]
        self.assertNotEqual(chosen["source"], "CAD55812.1")
        self.assertEqual(chosen["end"], 578)
        self.assertEqual(chosen["pairing"], "database")


if __name__ == "__main__":  # pragma: no cover
    unittest.main()
