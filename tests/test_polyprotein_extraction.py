"""Extracting a mature protein from a polyprotein record.

Two layers:

* pure tests of the aligned-region logic on constructed hits, and
* an end-to-end run of steps 004 -> 005 -> 006 on the **real** SARS-CoV-2
  RefSeq polyprotein (YP_009724389.1, 7096 aa) with its real mature products.
  The mature proteins are exact substrings of the polyprotein, so the expected
  coordinates are known: nsp7 3860-3942, nsp8 3943-4140, nsp12 4393-5324.

The end-to-end layer needs MMseqs2 and skips without it.
"""

from __future__ import annotations

import contextlib
import io
import logging
import shutil
import tempfile
import unittest
from pathlib import Path

from . import _path  # noqa: F401

from virus_allostery.config import load_config
from virus_allostery.errors import ConfigError, ValidationError
from virus_allostery.paths import RunPaths
from virus_allostery.search_engine import Hit
from virus_allostery.selection import (SelectionCriteria, length_function,
                                       select_hits)
from virus_allostery.util import configure_logging, read_fasta, read_table, run_cmd

FIXTURES = Path(__file__).resolve().parent / "data" / "polyprotein"
RDRP = "RNA-dependent RNA polymerase"


def make_hit(*, query="Q1", target="T1", tlen=7096, tstart=4393, tend=5324,
             qlen=932, evalue=1e-100, bits=900.0, pident=100.0, taxid="1",
             annotation="ORF1ab polyprotein", organism="Test virus"):
    return Hit(
        query=query, target=target, pident=pident, alnlen=tend - tstart + 1,
        qstart=1, qend=qlen, tstart=tstart, tend=tend, evalue=evalue, bits=bits,
        qlen=qlen, tlen=tlen, theader=f"{target} {annotation} [{organism}]",
        tseq="".join(chr(65 + (i % 20)) for i in range(tlen)),
        extra={"taxid": taxid})


def criteria(**kw):
    base = dict(min_identity_pct=30, min_query_coverage_pct=70, max_evalue=1e-20,
                length_range=(800, 1100), require_annotation_any=("polyprotein",),
                exclude_annotation_any=(), dedupe_by="taxid", keep="longest")
    base.update(kw)
    return SelectionCriteria(**base)


class TestHitRegion(unittest.TestCase):
    def test_span_is_one_based_inclusive(self):
        hit = make_hit(tstart=4393, tend=5324)
        self.assertEqual(hit.target_span, (4393, 5324))
        self.assertEqual(hit.region_length(), 932)

    def test_a_reversed_span_is_sorted(self):
        self.assertEqual(make_hit(tstart=5324, tend=4393).target_span, (4393, 5324))

    def test_sequence_is_cut_from_the_full_record(self):
        hit = make_hit(tlen=100, tstart=11, tend=20)
        self.assertEqual(hit.region_sequence(), hit.tseq[10:20])
        self.assertEqual(len(hit.region_sequence()), 10)

    def test_margin_widens_the_region_both_sides(self):
        hit = make_hit(tlen=100, tstart=11, tend=20)
        self.assertEqual(hit.region_bounds(5), (6, 25))
        self.assertEqual(hit.region_length(5), 20)

    def test_margin_is_clipped_to_the_record(self):
        hit = make_hit(tlen=100, tstart=3, tend=98)
        self.assertEqual(hit.region_bounds(50), (1, 100))

    def test_a_missing_span_falls_back_to_the_whole_record(self):
        hit = make_hit(tlen=500, tstart=0, tend=0)
        self.assertFalse(hit.has_span())
        self.assertEqual(hit.region_bounds(), (1, 500))
        self.assertEqual(hit.region_length(), 500)

    def test_the_hit_table_carries_the_region(self):
        row = make_hit().to_row()
        self.assertEqual((row["region_start"], row["region_end"],
                          row["region_length"]), (4393, 5324, 932))


class TestSelectionOnRegions(unittest.TestCase):
    """The failure this exists for: a polymerase inside a polyprotein."""

    def test_the_polyprotein_fails_the_bound_on_the_whole_record(self):
        result = select_hits([make_hit()], criteria())
        self.assertEqual(result.selected, [])
        self.assertEqual(result.counts["length_range"], 1)
        self.assertIn("target length 7096", result.rejections[0].detail)

    def test_the_same_hit_passes_on_its_aligned_region(self):
        result = select_hits([make_hit()], criteria(extract_aligned_region=True))
        self.assertEqual(len(result.selected), 1)
        self.assertEqual(result.counts.get("length_range", 0), 0)

    def test_a_wrong_sized_region_is_still_rejected_and_says_why(self):
        """Extraction relaxes nothing: the bound just applies to the region."""
        hit = make_hit(tstart=1, tend=300, qlen=932)
        result = select_hits([hit], criteria(extract_aligned_region=True,
                                             min_query_coverage_pct=0))
        self.assertEqual(result.selected, [])
        detail = result.rejections[0].detail
        self.assertIn("aligned region 300", detail)
        self.assertIn("of a 7096 aa record", detail)

    def test_margin_can_rescue_a_region_just_under_the_bound(self):
        hit = make_hit(tstart=1000, tend=1779)             # 780 aa
        loose = select_hits([hit], criteria(extract_aligned_region=True))
        self.assertEqual(loose.selected, [])
        wide = select_hits([hit], criteria(extract_aligned_region=True,
                                           region_margin=15))
        self.assertEqual(len(wide.selected), 1)            # 780 + 30 = 810

    def test_longest_prefers_the_longer_region_not_the_longer_record(self):
        """pp1ab must not beat pp1a just for being the bigger polyprotein."""
        pp1ab = make_hit(target="pp1ab", tlen=7096, tstart=4393, tend=5324, taxid="9")
        pp1a_big = make_hit(target="pp1a", tlen=9000, tstart=100, tend=900, taxid="9")
        by_record = select_hits([pp1ab, pp1a_big],
                                criteria(length_range=None))
        self.assertEqual(by_record.selected[0].target, "pp1a")     # bigger record
        by_region = select_hits([pp1ab, pp1a_big],
                                criteria(length_range=None, extract_aligned_region=True))
        self.assertEqual(by_region.selected[0].target, "pp1ab")    # bigger region

    def test_the_option_changes_the_cache_key(self):
        """Otherwise --resume would reuse a selection made the other way."""
        off = criteria().as_parameters()
        on = criteria(extract_aligned_region=True).as_parameters()
        self.assertNotEqual(off, on)
        self.assertNotEqual(on, criteria(extract_aligned_region=True,
                                         region_margin=10).as_parameters())

    def test_length_function_follows_the_option(self):
        hit = make_hit()
        self.assertEqual(length_function(criteria())(hit), 7096)
        self.assertEqual(length_function(criteria(extract_aligned_region=True))(hit), 932)


class TestConfigValidation(unittest.TestCase):
    BASE = """
run_name: x
taxon: {{name: X}}
reference:
  species_string: "x"
  anchor_motif: SDD
  anchor_resnum: 10
  sanity_check: {{resnum: 1, residue: M}}
search: {{database: db{extra_search}}}
hit_selection:
{hit}
"""

    def load(self, hit="  length_range: [1, 2]", extra_search=""):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "c.yaml"
            path.write_text(self.BASE.format(hit=hit, extra_search=extra_search))
            return load_config(path)

    def test_valid_options_are_accepted(self):
        config = self.load("  extract_aligned_region: true\n  region_margin: 20")
        self.assertTrue(config.get("hit_selection.extract_aligned_region"))

    def test_extract_must_be_a_boolean(self):
        with self.assertRaises(ConfigError) as ctx:
            self.load("  extract_aligned_region: sometimes")
        self.assertIn("true or false", str(ctx.exception))

    def test_negative_margin_rejected(self):
        with self.assertRaises(ConfigError):
            self.load("  region_margin: -1")

    def test_source_query_must_not_be_blank(self):
        with self.assertRaises(ConfigError):
            self.load(extra_search=", ncbi_query: '  '")


# ---------------------------------------------------------------------------
# end to end, on the real SARS-CoV-2 polyprotein
# ---------------------------------------------------------------------------

CONFIG = """
run_name: polyprotein_test
taxon: {{name: Coronaviridae}}
reference:
  species_string: "Severe acute respiratory syndrome coronavirus 2"
  anchor_motif: SDD
  anchor_resnum: 759
  sanity_check: {{resnum: 618, residue: D}}
complex:
  layout: same_polyprotein
  partners:
    - {{name: nsp7, copies: 1, retrieval: mmseqs2, query_fasta: nsp7.faa, length_range: [70, 100]}}
    - {{name: nsp8, copies: 2, retrieval: mmseqs2, query_fasta: nsp8.faa, length_range: [180, 220]}}
search: {{engine: mmseqs2, database: pp_db, sensitivity: 7.5, evalue: 1.0e-10}}
hit_selection:
  min_identity_pct: 30
  min_query_coverage_pct: 70
  max_evalue: 1.0e-20
  length_range: [800, 1100]
  extract_aligned_region: {extract}
  require_annotation_any: ["polyprotein"]
"""


@unittest.skipUnless(shutil.which("mmseqs"), "MMseqs2 is not installed")
class TestRealPolyprotein(unittest.TestCase):
    def build(self, extract: bool):
        configure_logging(logging.CRITICAL)
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        root = Path(tmp.name)
        for name in ("pp1ab", "nsp7", "nsp8", "nsp12"):
            shutil.copy(FIXTURES / f"{name}.faa", root / f"{name}.faa")
        run_cmd(["mmseqs", "createdb", str(root / "pp1ab.faa"), str(root / "pp_db")])

        (root / "config.yaml").write_text(
            CONFIG.format(extract="true" if extract else "false"))
        config = load_config(root / "config.yaml")
        paths = RunPaths(root, config.run_name)

        # what step 003 would have left behind: the mature polymerase as a query
        queries = paths.step_dir(3) / "queries"
        queries.mkdir(parents=True, exist_ok=True)
        nsp12 = read_fasta(root / "nsp12.faa")[0]
        (queries / f"{nsp12.id}.fasta").write_text(f">{nsp12.id}\n{nsp12.seq}\n")
        (paths.step_dir(3) / "query_index.tsv").write_text(
            "accession\tlength\tpalmcore_rows\tfasta\n"
            f"{nsp12.id}\t{len(nsp12.seq)}\t1\t"
            f"{paths.rel(queries / (nsp12.id + '.fasta'))}\n")
        return config, paths, root

    def run_steps(self, config, paths, *steps):
        from virus_allostery import s004_search, s005_select_hits, s006_partners
        modules = {4: s004_search, 5: s005_select_hits, 6: s006_partners}
        results = {}
        with contextlib.redirect_stdout(io.StringIO()):
            for step in steps:
                results[step] = modules[step].run(config, paths)
        return results

    def test_without_extraction_the_polyprotein_is_rejected(self):
        """The original failure, reproduced on real data."""
        config, paths, _ = self.build(extract=False)
        with self.assertRaises(ValidationError) as ctx:
            self.run_steps(config, paths, 4, 5)
        message = str(ctx.exception)
        self.assertIn("returned nothing", message)
        self.assertIn("length_range", message)

    def test_extraction_recovers_nsp12_exactly(self):
        config, paths, root = self.build(extract=True)
        self.run_steps(config, paths, 4, 5)
        regions = read_fasta(paths.step_dir(5, create=False) / "selected_regions.faa")
        self.assertEqual(len(regions), 1)
        region = regions[0]
        self.assertEqual(region.id, "YP_009724389.1_4393-5324")
        expected = read_fasta(root / "nsp12.faa")[0].seq
        self.assertEqual(len(region.seq), 932)
        self.assertEqual(region.seq, expected,
                         "the extracted region is not exactly nsp12")

    def test_the_whole_record_is_kept_for_the_partner_step(self):
        config, paths, _ = self.build(extract=True)
        self.run_steps(config, paths, 4, 5)
        sources = read_fasta(paths.step_dir(5, create=False) / "selected_sources.faa")
        self.assertEqual(len(sources[0].seq), 7096)

    def test_the_selection_table_records_the_region(self):
        config, paths, _ = self.build(extract=True)
        self.run_steps(config, paths, 4, 5)
        row = read_table(paths.step_dir(5, create=False) / "s005_hits_selected.tsv")[0]
        self.assertEqual((int(row["region_start"]), int(row["region_end"]),
                          int(row["region_length"])), (4393, 5324, 932))
        self.assertEqual(int(row["tlen"]), 7096)

    def test_partners_are_found_inside_the_polyprotein_at_their_true_coordinates(self):
        config, paths, root = self.build(extract=True)
        self.run_steps(config, paths, 4, 5, 6)
        rows = {r["partner"]: r for r in
                read_table(paths.step_dir(6, create=False) / "partner_sequences.tsv")}
        self.assertEqual(sorted(rows), ["nsp7", "nsp8"])

        nsp7, nsp8 = rows["nsp7"], rows["nsp8"]
        self.assertEqual((int(nsp7["start"]), int(nsp7["end"])), (3860, 3942))
        self.assertEqual((int(nsp8["start"]), int(nsp8["end"])), (3943, 4140))
        self.assertEqual(nsp7["sequence"], read_fasta(root / "nsp7.faa")[0].seq)
        self.assertEqual(nsp8["sequence"], read_fasta(root / "nsp8.faa")[0].seq)
        self.assertEqual((int(nsp7["copies"]), int(nsp8["copies"])), (1, 2))

    def test_the_core_and_both_partners_are_complete(self):
        config, paths, _ = self.build(extract=True)
        results = self.run_steps(config, paths, 4, 5, 6)
        self.assertEqual(results[6].counts["cores_complete"], 1)
        self.assertEqual(results[6].counts["cores_incomplete"], 0)


# ---------------------------------------------------------------------------
# the database build, the budget guard, and what the scaffolder writes
# ---------------------------------------------------------------------------

REPO = Path(__file__).resolve().parent.parent


def _load_script(name):
    import importlib.util
    import sys
    spec = importlib.util.spec_from_file_location(name, REPO / "scripts" / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    # a dataclass defined in the script resolves its annotations through
    # sys.modules, so the module has to be registered before it runs
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


class TestDatabasePlan(unittest.TestCase):
    """Two different record sets were being conflated into one database."""

    BASE = """
run_name: db_plan
taxon:
  name: Testviridae
  ncbi_query: 'Testviridae[Organism] AND (pol[Protein Name])'
  reference_fasta: data/ref.faa
reference:
  species_string: x
  anchor_motif: GDD
  anchor_resnum: 10
  sanity_check: {{resnum: 1, residue: M}}
complex:
  layout: {layout}
  partners: {partners}
{search}
"""

    def jobs(self, *, layout="monomeric", partners="[]", search=""):
        module = _load_script("build_database")
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            (root / "c.yaml").write_text(self.BASE.format(
                layout=layout, partners=partners, search=search))
            config = load_config(root / "c.yaml")
            return module.plan_jobs(config, RunPaths(root, config.run_name)), root

    PARTNER = "[{name: P, copies: 1, query_fasta: q.faa}]"

    def test_a_monomer_fetches_the_reference_set_and_builds_no_database(self):
        jobs, _ = self.jobs()
        self.assertEqual([j.role for j in jobs], ["reference"])
        self.assertIsNone(jobs[0].index)

    def test_segmented_partners_are_fetched_into_the_database(self):
        """A database of the polymerase alone has nothing for step 006 to find.

        Partners of a segmented family are separate records, so each is fetched
        with its own query and indexed beside the polymerase.
        """
        jobs, _ = self.jobs(layout="segmented", partners=self.PARTNER,
                            search="search: {database: data/db/x}")
        self.assertEqual([j.role for j in jobs], ["reference", "partner:P", "source"])
        self.assertIsNone(jobs[0].index)
        self.assertEqual(jobs[-1].index.name, "x")

    def test_same_polyprotein_partners_without_a_source_query_index_the_reference_set(self):
        """Unchanged: nothing to fetch separately when partners are cut from one polyprotein."""
        jobs, _ = self.jobs(layout="same_polyprotein", partners=self.PARTNER,
                            search="search: {database: data/db/x}")
        self.assertEqual([j.role for j in jobs], ["reference"])
        self.assertEqual(jobs[0].index.name, "x")

    def test_a_source_query_gets_its_own_fasta_and_the_index(self):
        """The fix: partners are searched for in polyproteins, not nsp12 records."""
        jobs, root = self.jobs(
            layout="same_polyprotein", partners=self.PARTNER,
            search="search:\n  database: data/db/x\n  ncbi_query: 'poly[Protein Name]'")
        self.assertEqual([j.role for j in jobs], ["reference", "source"])
        reference, source = jobs
        self.assertIsNone(reference.index, "the reference set must not be the index")
        self.assertEqual(source.index.name, "x")
        self.assertTrue(source.fasta.name.endswith(".source.faa"))
        self.assertNotEqual(reference.query, source.query)

    def test_the_source_query_needs_a_database_to_go_in(self):
        with self.assertRaises(ConfigError) as ctx:
            self.jobs(search="search:\n  ncbi_query: 'poly[Protein Name]'")
        self.assertIn("search.database", str(ctx.exception))

    def test_dry_run_touches_nothing_and_needs_no_email(self):
        module = _load_script("build_database")
        out = io.StringIO()
        with contextlib.redirect_stdout(out):
            code = module.main(["--config", str(REPO / "config" / "coronaviridae.yaml"),
                                "--dry-run"])
        text = out.getvalue()
        self.assertEqual(code, 0)
        self.assertIn("reference", text)
        self.assertIn("source", text)
        self.assertIn("srcdb_refseq[Properties]", text)
        self.assertIn("nothing fetched", text)


class TestRecordBudget(unittest.TestCase):
    QUERY = '"Coronaviridae"[Organism] AND "ORF1ab polyprotein"[Protein Name]'

    def test_the_four_million_record_query_is_refused(self):
        from virus_allostery.ncbi import check_record_budget
        with self.assertRaises(ValidationError) as ctx:
            check_record_budget(4_167_891, 5000, self.QUERY)
        message = str(ctx.exception)
        self.assertIn("4,167,891", message)
        self.assertIn("srcdb_refseq[Properties]", message)

    def test_the_refseq_sized_query_passes(self):
        from virus_allostery.ncbi import check_record_budget
        check_record_budget(59, 5000, self.QUERY)

    def test_no_limit_means_no_check(self):
        """The reference set is deliberately uncapped."""
        from virus_allostery.ncbi import check_record_budget
        check_record_budget(10_000_000, None, self.QUERY)


class TestScaffoldShapes(unittest.TestCase):
    def scaffold(self, family):
        module = _load_script("new_family")
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp) / f"{family.lower()}.yaml"
            with contextlib.redirect_stdout(io.StringIO()), \
                 contextlib.redirect_stderr(io.StringIO()):
                module.main(["--family", family, "--out", str(out)])
            text = out.read_text()
        return text

    @staticmethod
    def fill(text):
        return (text.replace("  structure: TODO_PDB_ID", "  structure: 1abc").replace("  # anchor_resnum: TODO", "  anchor_resnum: 10")
                .replace("  # sanity_check: {resnum: TODO, residue: TODO}",
                         "  sanity_check: {resnum: 1, residue: M}"))

    def load(self, text):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "c.yaml"
            path.write_text(self.fill(text))
            return load_config(path)

    def test_polyprotein_partner_family_gets_sources_and_region_extraction(self):
        text = self.scaffold("Coronaviridae")
        self.assertIn("extract_aligned_region: true", text)
        self.assertIn("srcdb_refseq", text)
        self.assertIn("replicase polyprotein 1ab", text)
        config = self.load(text)
        self.assertTrue(config.get("hit_selection.extract_aligned_region"))
        self.assertIn("polyprotein",
                      config.get("hit_selection.require_annotation_any"))

    def test_monomeric_family_gets_no_database_and_no_extraction(self):
        text = self.scaffold("Picornaviridae")
        self.assertNotIn("database: data/db", text)
        self.assertNotIn("extract_aligned_region", text)
        config = self.load(text)
        self.assertIsNone(config.get("search.database", None))

    def test_segmented_family_keeps_a_database_but_no_polyprotein_sources(self):
        text = self.scaffold("Orthomyxoviridae")
        self.assertIn("database: data/db/orthomyxoviridae_nr", text)
        self.assertNotIn("srcdb_refseq", text)
        self.assertNotIn("extract_aligned_region", text)

    def test_shipped_coronavirus_config_uses_polyprotein_sources(self):
        config = load_config(REPO / "config" / "coronaviridae.yaml")
        self.assertTrue(config.get("hit_selection.extract_aligned_region"))
        self.assertIn("srcdb_refseq[Properties]",
                      " ".join(str(config.get("search.ncbi_query")).split()))
        # the reference set and the search set are different queries
        self.assertNotEqual(config.get("taxon.ncbi_query"),
                            config.get("search.ncbi_query"))


class TestPresetCounts(unittest.TestCase):
    def test_polyprotein_families_carry_a_dated_count(self):
        from virus_allostery.family_presets import get_preset
        for family in ("Picornaviridae", "Flaviviridae", "Hepeviridae",
                       "Astroviridae", "Caliciviridae"):
            m = get_preset(family).ncbi_mature
            self.assertIsNotNone(m, family)
            self.assertEqual(m["counted"], "2026-11-23")
            self.assertGreater(m["polyprotein_named"], 0)

    def test_hepeviridae_standalone_set_is_flagged_as_nearly_empty(self):
        """4 standalone records for 153 sOTUs -- and the note now says what
        fills the gap instead of declaring the family unrunnable."""
        from virus_allostery.family_presets import get_preset
        notes = " ".join(get_preset("Hepeviridae").warnings())
        self.assertIn("at most 4 distinct full-length sequences", notes)
        self.assertIn("taxon.polyprotein_extraction", notes)
        self.assertNotIn("Not runnable in practice", notes)

    def test_the_unsupported_claim_is_gone(self):
        """NCBI does not 'usually store the polyprotein' for every one of these:
        Astroviridae has 456 mature records against 152 polyproteins."""
        from virus_allostery.family_presets import get_preset
        for family in ("Picornaviridae", "Astroviridae"):
            notes = " ".join(get_preset(family).warnings())
            self.assertNotIn("usually stores the whole polyprotein", notes)
            self.assertNotIn("rejects every hit", notes)
        astro = " ".join(get_preset("Astroviridae").warnings())
        self.assertIn("456", astro)
        self.assertIn("152", astro)
        # 456 mature records for 523 sOTUs: still fewer, and it says so
        self.assertIn("at most 456 distinct full-length sequences for 523", astro)
        # ...whereas Picornaviridae has more records than sOTUs, so no such caveat
        pico = " ".join(get_preset("Picornaviridae").warnings())
        self.assertNotIn("distinct full-length sequences for", pico)

    def test_coronaviridae_records_its_polyprotein_sources(self):
        from virus_allostery.family_presets import get_preset
        p = get_preset("Coronaviridae")
        self.assertIn("ORF1ab polyprotein", p.source_names)
        self.assertEqual(p.source_filter, "srcdb_refseq[Properties]")
        self.assertEqual(p.source_records["count"], 59)


class TestPlan(unittest.TestCase):
    def test_regions_are_a_declared_output_only_when_enabled(self):
        from virus_allostery import s005_select_hits
        for extract, expected in ((False, False), (True, True)):
            with tempfile.TemporaryDirectory() as tmp:
                root = Path(tmp)
                (root / "c.yaml").write_text(CONFIG.format(extract=str(extract).lower()))
                config = load_config(root / "c.yaml")
                plan = s005_select_hits.plan(config, RunPaths(root, config.run_name))
                names = [p.name for p in plan.outputs]
                self.assertEqual("selected_regions.faa" in names, expected)


if __name__ == "__main__":
    unittest.main()
