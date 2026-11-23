"""Cutting a polymerase out of annotated polyproteins, on real GenPept.

The fixtures in ``tests/data/genpept/`` are NCBI GenPept records fetched for the
five polyprotein families (RefSeq polyproteins, three per family). The expected
coordinates below are read off those records' own annotation, so a test failing
means the extractor disagrees with NCBI, not with a number I made up.
"""

from __future__ import annotations

import contextlib
import io
import re
import sys
import tempfile
import unittest
from pathlib import Path

from . import _path  # noqa: F401

from virus_allostery.config import load_config
from virus_allostery.errors import ConfigError
from virus_allostery.genpept import (Feature, PolyproteinRecord, _has_token,
                                     extract_polymerase, parse_genpept,
                                     region_id, summarise, to_fasta_records)
from virus_allostery.paths import RunPaths
from virus_allostery.reference import organism_of
from virus_allostery.reference_build import (DUPLICATE, FEW_MOTIFS, KEPT,
                                             NOT_EXTRACTED, OUTSIDE, ExtractionSettings,
                                             is_extracted_id, merge_reference,
                                             process_genpept)
from virus_allostery.util import FastaRecord, read_fasta, read_table

REPO = Path(__file__).resolve().parent.parent
DATA = Path(__file__).resolve().parent / "data" / "genpept"


def load(family):
    return {r.accession: r for r in parse_genpept((DATA / f"{family}.gp").read_text())}


PICORNA = load("Picornaviridae")
FLAVI = load("Flaviviridae")
HEPE = load("Hepeviridae")
ASTRO = load("Astroviridae")
CALICI = load("Caliciviridae")


class TestRecordCounting(unittest.TestCase):
    """build_database trusts count_records to tell it a GenPept fetch worked."""

    def test_the_counter_agrees_with_the_parser_on_every_real_file(self):
        from virus_allostery.ncbi import count_records
        for family in ("Picornaviridae", "Flaviviridae", "Hepeviridae",
                       "Astroviridae", "Caliciviridae"):
            path = DATA / f"{family}.gp"
            self.assertEqual(count_records(path, "gp"),
                             len(parse_genpept(path.read_text())), family)

    def test_fasta_counting_is_unchanged(self):
        from virus_allostery.ncbi import count_records
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "x.faa"
            path.write_text(">a\nMK\n>b\nGG\n")
            self.assertEqual(count_records(path, "fasta"), 2)


class TestParsing(unittest.TestCase):
    def test_every_fixture_record_parses(self):
        for family, records in (("Picornaviridae", PICORNA), ("Flaviviridae", FLAVI),
                                ("Hepeviridae", HEPE), ("Astroviridae", ASTRO),
                                ("Caliciviridae", CALICI)):
            self.assertGreaterEqual(len(records), 2, family)

    def test_record_basics(self):
        rec = PICORNA["YP_009118268.1"]
        self.assertEqual(len(rec.sequence), 2335)
        self.assertEqual(rec.organism, "rabovirus A1")
        self.assertTrue(rec.features)

    def test_features_are_one_based_inclusive(self):
        mat = [f for f in PICORNA["YP_009118268.1"].features
               if f.type == "mat_peptide" and f.label.strip() == "3D"]
        self.assertEqual((mat[0].start, mat[0].end), (1877, 2335))
        self.assertEqual(mat[0].length, 459)


class TestExtractionGroundTruth(unittest.TestCase):
    """Coordinates are NCBI's own annotation."""

    def test_core_region_of_a_picornavirus(self):
        e = extract_polymerase(PICORNA["YP_009118268.1"], prefer="core")
        self.assertTrue(e.ok)
        self.assertEqual((e.source_type, e.start, e.end), ("Region", 1975, 2335))
        self.assertEqual(e.length, 361)

    def test_the_mature_chain_where_it_is_annotated(self):
        e = extract_polymerase(PICORNA["YP_009118268.1"], prefer="mature",
                               mature_names=["3D"])
        self.assertEqual((e.source_type, e.start, e.end), ("mat_peptide", 1877, 2335))

    def test_the_two_definitions_differ_and_nest(self):
        """A mature chain is longer than the catalytic domain inside it."""
        rec = PICORNA["YP_009118268.1"]
        core = extract_polymerase(rec, prefer="core")
        mature = extract_polymerase(rec, prefer="mature", mature_names=["3D"])
        self.assertGreater(mature.length, core.length)
        self.assertIn(core.sequence, mature.sequence)

    def test_the_sequence_is_exactly_the_polyprotein_slice(self):
        for rec in PICORNA.values():
            e = extract_polymerase(rec, prefer="core")
            self.assertEqual(e.sequence, rec.sequence[e.start - 1:e.end])
            self.assertEqual(len(e.sequence), e.length)

    def test_every_record_in_every_family_yields_a_core(self):
        for records in (PICORNA, FLAVI, HEPE, ASTRO, CALICI):
            for rec in records.values():
                self.assertTrue(extract_polymerase(rec, prefer="core").ok, rec.accession)

    def test_known_core_spans(self):
        expected = {
            ("Zika", "YP_002790881.1"): (FLAVI, 2837, 3402),
            ("HEV rat", "YP_009506650.1"): (HEPE, 1259, 1532),
            ("astrovirus", "YP_009480536.1"): (ASTRO, 926, 1164),
            ("Nebraska", "NP_663315.1"): (CALICI, 1301, 1616),
        }
        for (name, accession), (family, start, end) in expected.items():
            e = extract_polymerase(family[accession], prefer="core")
            self.assertEqual((e.start, e.end), (start, end), name)

    def test_the_motif_sites_fall_inside_every_extracted_region(self):
        """The independent check: polymerase motifs A/B/C must be in the cut."""
        for records in (PICORNA, FLAVI, HEPE, ASTRO, CALICI):
            for rec in records.values():
                e = extract_polymerase(rec, prefer="core")
                self.assertGreater(e.motifs_total, 0, rec.accession)
                self.assertEqual(e.motifs_inside, e.motifs_total, rec.accession)
                self.assertFalse(any("outside" in w for w in e.warnings))

    def test_the_catalytic_triad_is_at_motif_c(self):
        """Motif C carries GDD (or SDD, GDN) -- read at the annotated site, not
        guessed from a position."""
        rec = PICORNA["YP_009118268.1"]
        site = next(f for f in rec.features
                    if f.type == "Site" and "motif C" in f.label)
        self.assertEqual((site.start, site.end), (2195, 2209))
        segment = rec.sequence[site.start - 1:site.end]
        self.assertRegex(segment, r"[GS]D[DN]")
        e = extract_polymerase(rec, prefer="core")
        self.assertIn(segment, e.sequence)

    def test_flavivirus_picks_the_rdrp_domain_not_the_whole_ns5(self):
        """Banzi virus carries a Region for the whole NS5 (905 aa, methyltransferase
        included) and one for the RdRp domain (567 aa). This is the NS5/NS5B
        split: the domain is the same thing across genera, NS5 is not."""
        rec = FLAVI["YP_009222007.1"]
        ns5 = [f for f in rec.features if f.type == "Region" and f.label.strip() == "NS5"]
        self.assertEqual(ns5[0].length, 905)
        e = extract_polymerase(rec, prefer="core")
        self.assertEqual((e.start, e.end), (2809, 3375))
        self.assertEqual(e.length, 567)

    def test_nested_domains_take_the_outer_one_and_say_so(self):
        """A hepe-like virus has a 396-aa RdRP_2 Region around a 160-aa core."""
        e = extract_polymerase(HEPE["YP_009553211.1"], prefer="core")
        self.assertEqual((e.start, e.end), (1426, 1821))
        self.assertEqual(e.n_candidates, 2)
        self.assertTrue(any("2 candidate" in w for w in e.warnings))

    def test_an_unrelated_polymerase_region_is_not_mistaken_for_the_rdrp(self):
        """One calicivirus record carries 'DNA polymerase III, delta prime'."""
        rec = CALICI["YP_010790303.1"]
        self.assertTrue(any("DNA polymerase III" in f.label for f in rec.features))
        e = extract_polymerase(rec, prefer="core")
        self.assertEqual((e.start, e.end), (1374, 1683))


class TestPreferences(unittest.TestCase):
    def test_mature_alone_skips_records_without_one(self):
        e = extract_polymerase(HEPE["YP_009506650.1"], prefer="mature",
                               mature_names=["3D", "RNA-dependent RNA polymerase"])
        self.assertFalse(e.ok)
        self.assertEqual(e.status, "no_mature_peptide")

    def test_mature_then_core_falls_back_and_records_which(self):
        names = ["3D", "3Dpol"]
        a = extract_polymerase(PICORNA["YP_009118268.1"], prefer="mature_then_core",
                               mature_names=names)
        b = extract_polymerase(PICORNA["YP_010796745.1"], prefer="mature_then_core",
                               mature_names=names)
        self.assertEqual(a.source_type, "mat_peptide")
        self.assertEqual(b.source_type, "Region")

    def test_a_mixed_set_is_reported_as_mixed(self):
        results = [extract_polymerase(r, prefer="mature_then_core",
                                      mature_names=["3D"]) for r in PICORNA.values()]
        self.assertTrue(summarise(results)["mixed_sources"])
        core_only = [extract_polymerase(r, prefer="core") for r in PICORNA.values()]
        self.assertFalse(summarise(core_only)["mixed_sources"])

    def test_unknown_preference_rejected(self):
        with self.assertRaises(ConfigError):
            extract_polymerase(next(iter(PICORNA.values())), prefer="longest")

    def test_mature_needs_names(self):
        with self.assertRaises(ConfigError) as ctx:
            extract_polymerase(next(iter(PICORNA.values())), prefer="mature")
        self.assertIn("mature_names", str(ctx.exception))


class TestNameMatching(unittest.TestCase):
    def test_ns5_does_not_match_ns5a(self):
        self.assertTrue(_has_token("NS5", "NS5"))
        self.assertTrue(_has_token("RNA-directed RNA polymerase NS5B", "NS5B"))
        self.assertFalse(_has_token("NS5A", "NS5"))
        self.assertFalse(_has_token("NS5B", "NS5"))

    def test_3d_does_not_match_3dpol_by_accident(self):
        self.assertTrue(_has_token("3D polymerase", "3D"))
        self.assertFalse(_has_token("3Dpol", "3D"))
        self.assertTrue(_has_token("3Dpol", "3Dpol"))

    def test_case_insensitive(self):
        self.assertTrue(_has_token("rna-dependent rna polymerase",
                                   "RNA-dependent RNA polymerase"))


class TestOutput(unittest.TestCase):
    def test_ids_are_safe_as_filenames(self):
        """A slash would make a subdirectory wherever an id becomes a path, and
        step 007 hands ids to ColabFold as job names."""
        self.assertEqual(region_id("YP_009118268.1", 1975, 2335),
                         "YP_009118268.1_1975-2335")
        self.assertNotIn("/", region_id("A", 1, 2))
        self.assertNotIn(":", region_id("A", 1, 2))

    def test_the_organism_survives_as_a_trailing_bracket(self):
        """Reference selection reads the organism from the bracket."""
        e = extract_polymerase(FLAVI["YP_002790881.1"], prefer="core")
        record = to_fasta_records([e])[0]
        self.assertEqual(organism_of(record.description), "Zika virus")

    def test_only_successful_extractions_become_records(self):
        failed = extract_polymerase(HEPE["YP_009506650.1"], prefer="mature",
                                    mature_names=["3D"])
        self.assertEqual(to_fasta_records([failed]), [])

    def test_extracted_ids_are_recognisable(self):
        self.assertTrue(is_extracted_id("YP_009118268.1_1975-2335"))
        self.assertFalse(is_extracted_id("YP_009725307.1"))


class TestReferenceBuild(unittest.TestCase):
    TEXT = (DATA / "Picornaviridae.gp").read_text()

    def settings(self, **kw):
        base = dict(query="x", prefer="core")
        base.update(kw)
        s = ExtractionSettings(**base)
        s.validate()
        return s

    def test_everything_is_kept_without_a_length_bound(self):
        result = process_genpept(self.TEXT, self.settings())
        self.assertEqual(result.summary["kept"], 3)
        self.assertEqual({r["decision"] for r in result.audit_rows}, {KEPT})

    def test_the_length_bound_drops_fragments_and_says_so(self):
        result = process_genpept(self.TEXT, self.settings(length_range=[440, 480]))
        by_acc = {r["accession"]: r["decision"] for r in result.audit_rows}
        self.assertEqual(by_acc["YP_009118268.1"], OUTSIDE)    # 361 aa
        self.assertEqual(by_acc["YP_009021568.1"], KEPT)        # 462 aa
        self.assertEqual(result.summary["by_decision"][OUTSIDE], 1)

    def test_min_motifs_drops_a_region_missing_motif_sites(self):
        """A truncated domain loses motif sites. The hepe-like virus here has
        two of the three annotated, so asking for three drops it and asking for
        two keeps it -- where a length bound could not tell either way."""
        text = (DATA / "Hepeviridae.gp").read_text()
        s3 = process_genpept(text, self.settings(min_motifs=3))
        by_acc = {r["accession"]: r["decision"] for r in s3.audit_rows}
        self.assertEqual(by_acc["YP_009553211.1"], FEW_MOTIFS)      # 2 of 2 sites
        self.assertEqual(by_acc["YP_009506650.1"], KEPT)            # 3 of 3
        s2 = process_genpept(text, self.settings(min_motifs=2))
        self.assertEqual({r["decision"] for r in s2.audit_rows}, {KEPT})

    def test_a_short_complete_core_is_not_a_fragment(self):
        """Both are complete; the motifs, not the length, say so."""
        for accession, family in (("YP_009118268.1", PICORNA),):
            e = extract_polymerase(family[accession], prefer="core")
            self.assertEqual(e.length, 361)
            self.assertEqual(e.motifs_inside, 4)

    def test_negative_min_motifs_rejected(self):
        with self.assertRaises(ConfigError):
            ExtractionSettings(query="x", min_motifs=-1).validate()

    def test_identical_sequences_are_kept_once(self):
        rec = next(iter(PICORNA.values()))
        twin = PolyproteinRecord(accession="TWIN.1", organism=rec.organism,
                                 description="", sequence=rec.sequence,
                                 features=list(rec.features))
        from virus_allostery.reference_build import process_records
        result = process_records([rec, twin], self.settings())
        self.assertEqual(result.summary["kept"], 1)
        self.assertEqual([r["decision"] for r in result.audit_rows], [KEPT, DUPLICATE])

    def test_unextractable_records_are_audited_not_dropped_silently(self):
        bare = PolyproteinRecord(accession="BARE.1", organism="x", description="",
                                 sequence="M" * 500, features=[])
        from virus_allostery.reference_build import process_records
        result = process_records([bare], self.settings())
        self.assertEqual(result.audit_rows[0]["decision"], NOT_EXTRACTED)
        self.assertEqual(result.audit_rows[0]["status"], "no_core_region")
        self.assertTrue(any("nothing was kept" in n for n in result.notes))

    def test_a_mixed_set_is_flagged(self):
        result = process_genpept(self.TEXT, self.settings(
            prefer="mature_then_core", mature_names=["3D"]))
        self.assertTrue(any("mixes two definitions" in n for n in result.notes))

    def test_the_summary_is_readable(self):
        text = "\n".join(process_genpept(self.TEXT, self.settings()).summary_lines())
        self.assertIn("polymerase located", text)
        self.assertIn("kept length", text)

    def test_audit_rows_carry_every_column(self):
        from virus_allostery.reference_build import AUDIT_FIELDS
        row = process_genpept(self.TEXT, self.settings()).audit_rows[0]
        self.assertEqual(set(row), set(AUDIT_FIELDS))


class TestMerge(unittest.TestCase):
    A = FastaRecord(id="A", seq="MKTAY")
    B = FastaRecord(id="B", seq="GGGGG")
    A_COPY = FastaRecord(id="A_1-5", seq="MKTAY")

    def test_add_keeps_both_and_drops_a_duplicate_sequence(self):
        merged = merge_reference([self.A], [self.A_COPY, self.B], "add")
        self.assertEqual([r.id for r in merged], ["A", "B"])

    def test_the_standalone_record_wins_a_duplicate(self):
        merged = merge_reference([self.A], [self.A_COPY], "add")
        self.assertEqual([r.id for r in merged], ["A"])

    def test_only_discards_the_standalone_set(self):
        """Right where the two definitions are incompatible: NS5 deposited whole
        carries the methyltransferase, the extracted RdRp domain does not."""
        merged = merge_reference([self.A], [self.B], "only")
        self.assertEqual([r.id for r in merged], ["B"])

    def test_unknown_mode_rejected(self):
        with self.assertRaises(ConfigError):
            merge_reference([], [], "replace")


class TestSettingsValidation(unittest.TestCase):
    def test_query_required(self):
        with self.assertRaises(ConfigError) as ctx:
            ExtractionSettings(query="  ").validate()
        self.assertIn("query is required", str(ctx.exception))

    def test_bad_combine(self):
        with self.assertRaises(ConfigError):
            ExtractionSettings(query="x", combine="merge").validate()

    def test_mature_needs_names(self):
        with self.assertRaises(ConfigError):
            ExtractionSettings(query="x", prefer="mature_then_core").validate()

    def test_config_accepts_a_valid_block_and_reports_a_bad_one(self):
        base = """
run_name: x
taxon:
  name: X
  polyprotein_extraction:
{block}
reference:
  species_string: x
  anchor_motif: GDD
  anchor_resnum: 10
  sanity_check: {{resnum: 1, residue: M}}
"""
        def load_with(block):
            with tempfile.TemporaryDirectory() as tmp:
                path = Path(tmp) / "c.yaml"
                path.write_text(base.format(block=block))
                return load_config(path)
        good = load_with("    query: 'x'\n    prefer: core\n    length_range: [440, 480]")
        self.assertEqual(good.get("taxon.polyprotein_extraction.prefer"), "core")
        with self.assertRaises(ConfigError) as ctx:
            load_with("    query: 'x'\n    prefer: sometimes")
        self.assertIn("prefer", str(ctx.exception))
        with self.assertRaises(ConfigError):
            load_with("    query: 'x'\n    length_range: [500, 400]")


def _load_script(name):
    import importlib.util
    spec = importlib.util.spec_from_file_location(name, REPO / "scripts" / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


class TestBuildDatabaseWithExtraction(unittest.TestCase):
    """The offline half of the build: plan, extract, merge, audit."""

    CONFIG = """
run_name: extract_build
taxon:
  name: Picornaviridae
  ncbi_query: 'Picornaviridae[Organism] AND (3D[Protein Name])'
  reference_fasta: data/ref.faa
  polyprotein_extraction:
    query: 'Picornaviridae[Organism] AND polyprotein[Protein Name]'
    prefer: core
    combine: {combine}
    length_range: [350, 480]
reference:
  species_string: x
  anchor_motif: GDD
  anchor_resnum: 10
  sanity_check: {{resnum: 1, residue: M}}
"""

    def build(self, combine="add"):
        module = _load_script("build_database")
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        root = Path(tmp.name)
        (root / "c.yaml").write_text(self.CONFIG.format(combine=combine))
        config = load_config(root / "c.yaml")
        paths = RunPaths(root, config.run_name)
        jobs = module.plan_jobs(config, paths)
        settings = ExtractionSettings.from_config(config)
        return module, config, paths, jobs, settings, root

    def test_the_plan_for_combine_add(self):
        _, _, _, jobs, _, _ = self.build("add")
        self.assertEqual([j.role for j in jobs], ["standalone", "polyproteins", "reference"])
        self.assertEqual(jobs[1].rettype, "gp")
        self.assertTrue(jobs[2].derived)
        self.assertTrue(jobs[0].fasta.name.endswith(".standalone.faa"))

    def test_combine_only_fetches_no_standalone_set(self):
        _, _, _, jobs, _, _ = self.build("only")
        self.assertEqual([j.role for j in jobs], ["polyproteins", "reference"])

    def test_extract_and_merge_end_to_end(self):
        module, config, paths, jobs, settings, root = self.build("add")
        by_role = {j.role: j for j in jobs}
        by_role["polyproteins"].fasta.parent.mkdir(parents=True, exist_ok=True)
        by_role["polyproteins"].fasta.write_text((DATA / "Picornaviridae.gp").read_text())
        (by_role["standalone"].fasta).write_text(
            ">STAND_1 3D polymerase [Test virus]\n" + "M" * 460 + "\n")

        with contextlib.redirect_stdout(io.StringIO()):
            info = module.extract_and_merge(config, paths, jobs, settings)

        final = read_fasta(by_role["reference"].fasta)
        ids = [r.id for r in final]
        self.assertEqual(ids[0], "STAND_1")                      # standalone first
        self.assertIn("YP_009118268.1_1975-2335", ids)            # 361 aa, in range
        self.assertEqual(info["standalone_records"], 1)
        self.assertEqual(info["kept"], 3)
        self.assertEqual(info["reference_records"], 4)

        audit = read_table(Path(str(by_role["reference"].fasta) + ".extraction.tsv"))
        self.assertEqual(len(audit), 3)
        self.assertEqual({r["decision"] for r in audit}, {KEPT})
        # the organism still reads out of the merged headers
        extracted = next(r for r in final if r.id.startswith("YP_009118268"))
        self.assertEqual(organism_of(extracted.description), "rabovirus A1")

    def test_an_empty_result_fails_loudly_and_points_at_the_audit(self):
        from virus_allostery.errors import PipelineError
        module, config, paths, jobs, settings, _ = self.build("only")
        by_role = {j.role: j for j in jobs}
        by_role["polyproteins"].fasta.parent.mkdir(parents=True, exist_ok=True)
        # a length bound that excludes every extracted region
        settings.length_range = [5000, 6000]
        by_role["polyproteins"].fasta.write_text((DATA / "Picornaviridae.gp").read_text())
        with contextlib.redirect_stdout(io.StringIO()):
            with self.assertRaises(PipelineError) as ctx:
                module.extract_and_merge(config, paths, jobs, settings)
        self.assertIn("extraction.tsv", str(ctx.exception))

    def test_dry_run_shows_both_sets(self):
        module = _load_script("build_database")
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            (root / "c.yaml").write_text(self.CONFIG.format(combine="add"))
            out = io.StringIO()
            with contextlib.redirect_stdout(out):
                code = module.main(["--config", str(root / "c.yaml"), "--dry-run"])
        text = out.getvalue()
        self.assertEqual(code, 0)
        self.assertIn("standalone", text)
        self.assertIn("polyproteins", text)
        self.assertIn("(derived)", text)
        self.assertIn("nothing fetched", text)


# ---------------------------------------------------------------------------
# presets, the scaffold, the survey, and the frame guard
# ---------------------------------------------------------------------------

POLYPROTEIN_FAMILIES = ("Picornaviridae", "Flaviviridae", "Hepeviridae",
                        "Astroviridae", "Caliciviridae")


class TestPresetExtraction(unittest.TestCase):
    def preset(self, family):
        from virus_allostery.family_presets import get_preset
        return get_preset(family)

    def test_every_polyprotein_family_carries_a_valid_extraction_block(self):
        for family in POLYPROTEIN_FAMILIES:
            x = self.preset(family).extraction
            self.assertIsNotNone(x, family)
            ExtractionSettings(query="x", prefer=x["prefer"], combine=x["combine"],
                               length_range=x["length_range"],
                               min_motifs=x["min_motifs"]).validate()
            lo, hi = x["length_range"]
            self.assertLess(lo, hi, family)

    def test_the_measured_numbers_are_internally_consistent(self):
        for family in POLYPROTEIN_FAMILIES:
            m = self.preset(family).extraction["measured"]
            self.assertLessEqual(m["refseq_kept"], m["refseq_records"], family)
            self.assertLessEqual(m["full_length_with_core"], m["full_length_records"], family)
            self.assertLessEqual(m["full_length_records"], m["genbank_sampled"], family)
            self.assertEqual(m["counted"], "2026-11-23")

    def test_flaviviridae_alone_discards_the_whole_ns5_records(self):
        x = self.preset("Flaviviridae").extraction
        self.assertEqual(x["combine"], "only")
        self.assertIn("methyltransferase", x["combine_reason"])
        for family in POLYPROTEIN_FAMILIES:
            if family != "Flaviviridae":
                self.assertEqual(self.preset(family).extraction["combine"], "add", family)

    def test_calicivirus_coverage_is_reported_as_low(self):
        notes = " ".join(self.preset("Caliciviridae").warnings())
        self.assertIn("That is low", notes)
        self.assertIn("37%", notes)

    def test_the_note_says_the_core_is_not_the_mature_chain(self):
        notes = " ".join(self.preset("Picornaviridae").warnings())
        self.assertIn("NOT the mature chain", notes)

    def test_the_old_blocker_is_no_longer_asserted(self):
        for family in POLYPROTEIN_FAMILIES:
            notes = " ".join(self.preset(family).warnings())
            self.assertNotIn("needs boundaries this pipeline does not have", notes)


class TestExtractionScaffold(unittest.TestCase):
    def scaffold(self, family):
        module = _load_script("new_family")
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp) / "c.yaml"
            with contextlib.redirect_stdout(io.StringIO()), \
                 contextlib.redirect_stderr(io.StringIO()):
                module.main(["--family", family, "--out", str(out)])
            text = out.read_text()
            filled = (text.replace("  structure: TODO_PDB_ID", "  structure: 1abc").replace("  # anchor_resnum: TODO", "  anchor_resnum: 10")
                      .replace("  # sanity_check: {resnum: TODO, residue: TODO}",
                               "  sanity_check: {resnum: 1, residue: M}"))
            path = Path(tmp) / "filled.yaml"
            path.write_text(filled)
            return text, load_config(path)

    def test_the_scaffold_validates_once_the_frame_is_filled(self):
        for family in POLYPROTEIN_FAMILIES:
            _, config = self.scaffold(family)
            self.assertTrue(config.get("taxon.polyprotein_extraction.query"), family)

    def test_refseq_restriction_follows_the_preset(self):
        text, config = self.scaffold("Picornaviridae")
        self.assertIn("srcdb_refseq[Properties]", config.get("taxon.polyprotein_extraction.query"))
        _, hepe = self.scaffold("Hepeviridae")
        self.assertNotIn("srcdb_refseq", hepe.get("taxon.polyprotein_extraction.query"))

    def test_the_reference_filter_admits_both_kinds_of_record_when_adding(self):
        """Standalone 3D records are 440-500 aa, extracted cores 300-480; the
        step-002 length filter must accept both."""
        _, config = self.scaffold("Picornaviridae")
        self.assertEqual(config.get("taxon.length_range"), [300, 500])

    def test_combine_only_uses_the_extraction_range_alone(self):
        _, config = self.scaffold("Flaviviridae")
        self.assertEqual(config.get("taxon.polyprotein_extraction.combine"), "only")
        self.assertEqual(config.get("taxon.length_range"), [450, 600])

    def test_the_motif_requirement_is_written(self):
        _, config = self.scaffold("Astroviridae")
        self.assertEqual(config.get("taxon.polyprotein_extraction.min_motifs"), 3)

    def test_a_family_without_a_preset_block_gets_none(self):
        text, _ = self.scaffold("Togaviridae")
        self.assertNotIn("polyprotein_extraction", text)

    def test_the_build_plan_for_a_scaffolded_family(self):
        module = _load_script("build_database")
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            scaffold = _load_script("new_family")
            out = root / "c.yaml"
            with contextlib.redirect_stdout(io.StringIO()), \
                 contextlib.redirect_stderr(io.StringIO()):
                scaffold.main(["--family", "Hepeviridae", "--out", str(out)])
            out.write_text(out.read_text()
                           .replace("  structure: TODO_PDB_ID", "  structure: 1abc").replace("  # anchor_resnum: TODO", "  anchor_resnum: 10")
                           .replace("  # sanity_check: {resnum: TODO, residue: TODO}",
                                    "  sanity_check: {resnum: 1, residue: M}"))
            config = load_config(out)
            jobs = module.plan_jobs(config, RunPaths(root, config.run_name))
        self.assertEqual([j.role for j in jobs], ["standalone", "polyproteins", "reference"])
        self.assertEqual(jobs[1].max_records, 5000)


class TestCoverageReport(unittest.TestCase):
    def report(self, **kw):
        from virus_allostery.reference_build import coverage_report
        from virus_allostery.genpept import parse_genpept
        records = parse_genpept((DATA / "Picornaviridae.gp").read_text())
        settings = ExtractionSettings(query="x", prefer="core", min_motifs=3)
        return coverage_report(records, settings, full_length_aa=kw.get("full", 2000))

    def test_records_split_at_the_full_length_threshold(self):
        report = self.report(full=2400)
        # the three fixtures are 2335, 2864 and 2324 aa
        self.assertEqual(report["full_length"]["records"], 1)
        self.assertEqual(report["shorter"]["records"], 2)

    def test_coverage_is_a_fraction_of_each_group(self):
        report = self.report()
        self.assertEqual(report["full_length"]["coverage"], 1.0)

    def test_the_suggested_range_is_loose_and_contains_what_was_seen(self):
        report = self.report()
        lo, hi = report["suggested_length_range"]
        lengths = report["full_length"]["lengths"]
        self.assertLessEqual(lo, lengths[0])
        self.assertGreaterEqual(hi, lengths[-1])
        self.assertLess(lo, lengths[0] * 0.95)      # genuinely wider than the data

    def test_no_full_length_record_means_no_suggestion(self):
        report = self.report(full=100000)
        self.assertIsNone(report["suggested_length_range"])

    def test_the_survey_reports_and_warns_about_low_coverage(self):
        survey = _load_script("survey_polyproteins")
        report = {"full_length_aa": 1800, "suggested_length_range": [270, 340],
                  "full_length": {"records": 75, "extracted": 28, "coverage": 28 / 75,
                                  "lengths": [303, 310, 316]},
                  "shorter": {"records": 0, "extracted": 0, "coverage": None, "lengths": []}}
        settings = ExtractionSettings(query="x", prefer="core", min_motifs=3)
        text = "\n".join(survey.format_report(report, settings))
        self.assertIn("37%", text)
        self.assertIn("not a random sample", text)
        self.assertIn("396-aa", text)                 # the sample caveat

    def test_the_survey_dry_run_needs_no_email(self):
        survey = _load_script("survey_polyproteins")
        with tempfile.TemporaryDirectory() as tmp:
            module = _load_script("new_family")
            out = Path(tmp) / "c.yaml"
            with contextlib.redirect_stdout(io.StringIO()), \
                 contextlib.redirect_stderr(io.StringIO()):
                module.main(["--family", "Astroviridae", "--out", str(out)])
            buffer = io.StringIO()
            with contextlib.redirect_stdout(buffer):
                code = survey.main(["--config", str(out), "--full-length-aa", "1100",
                                    "--dry-run"])
        self.assertEqual(code, 0)
        self.assertIn("nothing fetched", buffer.getvalue())


class TestDeriveFrameWithAnExtractedReference(unittest.TestCase):
    """+1 is the offset of a mature protein; a cut-out region is not one."""

    def run_derive(self, reference_id):
        derive = _load_script("derive_frame")
        from virus_allostery.pdb_frame import Entity, Residue
        sequence = "".join(["A"] * 200 + ["S", "D", "D"] + ["A"] * 300)
        names = {"A": "ALA", "S": "SER", "D": "ASP"}
        entity = Entity(pdb_id="0tst", entity_id=1, chain="A", sequence=sequence,
                        molecule_name="test",
                        residues=[Residue(i + 1, i + 1, names[a])
                                  for i, a in enumerate(sequence)])
        derive.fetch_entity = lambda pdb, chain: entity
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            (root / "ref.faa").write_text(f">{reference_id} test [Test virus]\n"
                                          + "A" * 50 + "SDD" + "A" * 50 + "\n")
            (root / "c.yaml").write_text(f"""
run_name: x
taxon: {{name: X, reference_fasta: ref.faa}}
reference:
  structure: 0TST
  chain: A
  anchor_motif: SDD
  rdrp_accession: {reference_id}
""")
            out = io.StringIO()
            with contextlib.redirect_stdout(out):
                code = derive.main(["--config", str(root / "c.yaml")])
        return code, out.getvalue()

    def test_a_mature_reference_is_checked_and_a_wrong_offset_fails(self):
        code, text = self.run_derive("MATURE.1")
        self.assertEqual(code, 1)                       # SDD is at 201 vs 51 in the reference
        self.assertIn("CROSS-CHECK FAILED", text)

    def test_an_extracted_region_is_not_failed_for_having_a_different_offset(self):
        code, text = self.run_derive("YP_009118268.1_1975-2335")
        self.assertEqual(code, 0)
        self.assertIn("NOT cross-checked", text)
        self.assertIn("cut out of a polyprotein", text)
        self.assertNotIn("CROSS-CHECK FAILED", text)


if __name__ == "__main__":
    unittest.main()
