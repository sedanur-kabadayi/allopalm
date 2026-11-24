"""Family presets, Serratus alignment reading, and the config scaffolder."""

from __future__ import annotations

import contextlib
import io
import tempfile
import unittest
from pathlib import Path

from . import _path  # noqa: F401

from virus_allostery.config import PAIRED_BY_ORGANISM, VALID_LAYOUTS, load_config
from virus_allostery.errors import ConfigError, PipelineError, ValidationError
from virus_allostery.family_presets import (DATA_FILE, get_preset, list_families,
                                            load_table, metadata)
from virus_allostery.serratus import read_clade_ids, read_clade_names

REPO = Path(__file__).resolve().parent.parent


class TestPresetTable(unittest.TestCase):
    def test_ships_with_the_package(self):
        self.assertTrue(DATA_FILE.exists(), f"missing package data: {DATA_FILE}")

    def test_metadata_records_the_releases(self):
        meta = metadata()
        self.assertEqual(meta["serratus_release"], "2021-07-01")
        self.assertEqual(meta["palmdb_release"], "2021-03-14")

    def test_every_entry_uses_a_valid_layout(self):
        for name in list_families():
            self.assertIn(get_preset(name).layout, VALID_LAYOUTS, name)

    def test_monomeric_families_declare_no_partners(self):
        for name in list_families():
            preset = get_preset(name)
            if preset.layout == "monomeric":
                self.assertEqual(preset.partners, [], f"{name} is monomeric")

    def test_families_with_partners_are_not_monomeric(self):
        for name in list_families():
            preset = get_preset(name)
            if preset.partners:
                self.assertNotEqual(preset.layout, "monomeric", name)

    def test_every_motif_is_an_amino_acid_triad(self):
        for name in list_families():
            motif = get_preset(name).anchor_motif
            self.assertRegex(motif, r"^[ACDEFGHIKLMNPQRSTVWY]{3}$", name)

    def test_every_entry_records_motif_provenance(self):
        for name in list_families():
            self.assertTrue(get_preset(name).provenance, f"{name} has no provenance")

    def test_length_ranges_are_ordered(self):
        for name in list_families():
            lo, hi = get_preset(name).length_range
            self.assertLess(lo, hi, name)


class TestMeasuredValues(unittest.TestCase):
    """The three fields that were measured rather than looked up."""

    def test_coronaviridae_matches_the_run_that_exists(self):
        preset = get_preset("Coronaviridae")
        self.assertEqual(preset.anchor_motif, "SDD")
        self.assertEqual(preset.n_sotus, 81)
        self.assertEqual(preset.serratus_clade, "Coronaviridae")
        self.assertEqual([p["name"] for p in preset.partners], ["nsp7", "nsp8"])
        self.assertEqual([p["copies"] for p in preset.partners], [1, 2])

    def test_renamed_clades_point_at_the_2021_name(self):
        for family, clade in (("Fiersviridae", "Leviviridae"),
                              ("Sedoreoviridae", "Reoviridae"),
                              ("Spinareoviridae", "Reoviridae")):
            preset = get_preset(family)
            self.assertEqual(preset.serratus_clade, clade)
            self.assertTrue(preset.renamed)
            self.assertEqual(preset.msa_filename(), f"{clade}.fasta")

    def test_families_without_an_alignment_are_unsupported(self):
        for family in ("Birnaviridae", "Pneumoviridae"):
            preset = get_preset(family)
            self.assertFalse(preset.has_alignment)
            self.assertFalse(preset.supported)
            self.assertRaises(PipelineError, preset.msa_filename)

    def test_large_families_are_flagged(self):
        self.assertTrue(get_preset("Fiersviridae").is_large)
        self.assertFalse(get_preset("Coronaviridae").is_large)
        self.assertTrue(any("29,108" in w for w in get_preset("Fiersviridae").warnings()))

    def test_polyprotein_families_warn_about_the_length_filter(self):
        for family in ("Picornaviridae", "Hepeviridae", "Flaviviridae"):
            preset = get_preset(family)
            self.assertFalse(preset.polyprotein_cleaved, family)
            self.assertTrue(any("polyprotein" in w for w in preset.warnings()), family)


class TestLookup(unittest.TestCase):
    def test_case_insensitive(self):
        self.assertEqual(get_preset("coronaviridae").name, "Coronaviridae")

    def test_unlisted_family_falls_back_and_says_so(self):
        preset = get_preset("Tombusviridae")
        self.assertTrue(preset.is_fallback)
        self.assertEqual(preset.anchor_motif, "GDD")
        self.assertTrue(any("not in the preset table" in w for w in preset.warnings()))

    def test_private_keys_are_not_families(self):
        self.assertNotIn("_default", list_families())
        self.assertNotIn("_meta", list_families())

    def test_empty_name_rejected(self):
        self.assertRaises(ConfigError, get_preset, "  ")

    def test_bad_table_rejected(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "x.yaml"
            path.write_text("- not\n- a mapping\n")
            self.assertRaises(ConfigError, load_table, path)


class TestSerratusReader(unittest.TestCase):
    FASTA = (">u944|Severe acute respiratory syndrome-related coronavirus\n"
             "MGWDYPKC--DRA\n"
             ">u16828\n"
             "VGWDYPKCDRS--\n"
             ">u944|duplicate\n"
             "MGWDYPKC--DRA\n")

    def setUp(self):
        self._tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self._tmp.cleanup)
        self.path = Path(self._tmp.name) / "Clade.fasta"
        self.path.write_text(self.FASTA)

    def test_ids_come_from_before_the_pipe(self):
        self.assertEqual(read_clade_ids(self.path), ["u944", "u16828"])

    def test_duplicates_are_dropped_not_duplicated(self):
        self.assertEqual(len(read_clade_ids(self.path)), 2)

    def test_names_only_for_headers_that_carry_one(self):
        names = read_clade_names(self.path)
        self.assertIn("u944", names)
        self.assertNotIn("u16828", names)

    def test_missing_file_is_a_clear_error(self):
        self.assertRaises(PipelineError, read_clade_ids, self.path.parent / "nope.fasta")

    def test_headerless_file_rejected(self):
        path = Path(self._tmp.name) / "empty.fasta"
        path.write_text("ACDE\n")
        self.assertRaises(ValidationError, read_clade_ids, path)


class TestLayoutVocabulary(unittest.TestCase):
    BASE = """
run_name: layout_test
taxon: {{name: X}}
reference:
  species_string: "x"
  anchor_motif: GDD
  anchor_resnum: 10
  sanity_check: {{resnum: 1, residue: M}}
search: {{database: db}}
complex:
  layout: {layout}
  partners: {partners}
"""

    def load(self, layout, partners="[]"):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "c.yaml"
            path.write_text(self.BASE.format(layout=layout, partners=partners))
            return load_config(path)

    def test_all_four_layouts_accepted(self):
        for layout in sorted(VALID_LAYOUTS):
            partners = "[]" if layout == "monomeric" else (
                "[{name: P, copies: 1, query_fasta: q.faa}]")
            self.assertEqual(self.load(layout, partners).get("complex.layout"), layout)

    def test_monomeric_with_partners_is_rejected(self):
        with self.assertRaises(ConfigError) as ctx:
            self.load("monomeric", "[{name: P, copies: 1, query_fasta: q.faa}]")
        self.assertIn("monomeric", str(ctx.exception))

    def test_separate_genes_pairs_by_organism(self):
        self.assertIn("separate_genes", PAIRED_BY_ORGANISM)
        self.assertNotIn("same_polyprotein", PAIRED_BY_ORGANISM)


class TestScaffolder(unittest.TestCase):
    def run_script(self, *argv):
        import importlib.util
        spec = importlib.util.spec_from_file_location(
            "new_family", REPO / "scripts" / "new_family.py")
        module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(module)
        out, err = io.StringIO(), io.StringIO()
        with contextlib.redirect_stdout(out), contextlib.redirect_stderr(err):
            code = module.main(list(argv))
        return code, out.getvalue() + err.getvalue()

    def test_a_generated_config_needs_nothing_filled_in(self):
        """Structure, numbering and reference are 'auto'; a family name is enough."""
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp) / "f.yaml"
            code, text = self.run_script("--family", "Flaviviridae", "--out", str(out))
            self.assertEqual(code, 0)
            config = load_config(out)
            for key in ("structure", "anchor_resnum", "sanity_check",
                        "species_string", "palmcore_id"):
                self.assertEqual(config.get(f"reference.{key}"), "auto", key)
            self.assertIn("nothing needs filling in", text)

    def test_filling_the_frame_makes_it_valid(self):
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp) / "f.yaml"
            self.run_script("--family", "Flaviviridae", "--out", str(out))
            t = out.read_text()
            t = t.replace("  structure: TODO_PDB_ID", "  structure: 1abc").replace("  # anchor_resnum: TODO", "  anchor_resnum: 664")
            t = t.replace("  # sanity_check: {resnum: TODO, residue: TODO}",
                          "  sanity_check: {resnum: 1, residue: M}")
            out.write_text(t)
            config = load_config(out)
            self.assertEqual(config.run_name, "flaviviridae_2026")
            self.assertEqual(config.partners, [])

    def test_segmented_family_renders_partners_and_pair_by(self):
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp) / "f.yaml"
            self.run_script("--family", "Orthomyxoviridae", "--out", str(out))
            text = out.read_text()
            self.assertIn("layout: segmented", text)
            self.assertIn("name: PA", text)
            self.assertIn("name: PB2", text)
            self.assertIn("pair_by:", text)

    def test_unsupported_family_is_refused_without_force(self):
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp) / "f.yaml"
            code, text = self.run_script("--family", "Birnaviridae", "--out", str(out))
            self.assertEqual(code, 1)
            self.assertFalse(out.exists())
            self.assertIn("NOT RUNNABLE", text)

    def test_unsupported_family_can_be_forced(self):
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp) / "f.yaml"
            code, _ = self.run_script("--family", "Birnaviridae", "--out",
                                      str(out), "--force")
            self.assertEqual(code, 0)
            self.assertTrue(out.exists())

    def test_existing_file_is_not_overwritten(self):
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp) / "f.yaml"
            out.write_text("keep me\n")
            code, _ = self.run_script("--family", "Flaviviridae", "--out", str(out))
            self.assertEqual(code, 1)
            self.assertEqual(out.read_text(), "keep me\n")

    def test_list_names_every_family(self):
        code, text = self.run_script("--list")
        self.assertEqual(code, 0)
        for family in ("Coronaviridae", "Fiersviridae", "Birnaviridae"):
            self.assertIn(family, text)
        self.assertIn("Leviviridae", text)       # the 2021 name is shown too
        self.assertIn("unsupported", text)

    def test_unverified_fields_are_marked_in_the_output(self):
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp) / "f.yaml"
            self.run_script("--family", "Picornaviridae", "--out", str(out))
            text = out.read_text()
            self.assertIn("UNVERIFIED", text)
            self.assertIn("verified:", text)     # the motif carries its provenance


if __name__ == "__main__":
    unittest.main()


class TestRdrpSpellings(unittest.TestCase):
    def test_either_spelling_brings_the_other(self):
        from virus_allostery.family_presets import with_rdrp_synonyms
        self.assertEqual(with_rdrp_synonyms(["PB1", "RNA-dependent RNA polymerase"]),
                         ["PB1", "RNA-dependent RNA polymerase", "RNA-directed RNA polymerase"])
        self.assertEqual(with_rdrp_synonyms(["RNA-directed RNA polymerase"]),
                         ["RNA-directed RNA polymerase", "RNA-dependent RNA polymerase"])

    def test_nothing_is_added_when_neither_is_listed(self):
        from virus_allostery.family_presets import with_rdrp_synonyms
        self.assertEqual(with_rdrp_synonyms(["VP1"]), ["VP1"])

    def test_no_duplicates_when_both_are_listed(self):
        from virus_allostery.family_presets import with_rdrp_synonyms
        both = ["RNA-dependent RNA polymerase", "rna-directed rna polymerase"]
        self.assertEqual(with_rdrp_synonyms(both), both)

    def test_a_preset_carries_both(self):
        from virus_allostery.family_presets import get_preset
        names = get_preset("Orthomyxoviridae").require_annotation_any
        self.assertIn("RNA-directed RNA polymerase", names)
