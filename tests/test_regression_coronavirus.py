"""Regression test against the real coronavirus run.

This is the test that answers "did the refactor change a result?".

It runs in **tiers**, because the intermediates of the original run are not all
still on disk. Each tier activates on its own as soon as its inputs exist, so
the test is useful now rather than only once everything is reconstructed.

    tier 1  ranking          s012 from the real consensus_pocket_residues.csv,
                             asserted against the seven ranked regions.
                             Needs: consensus_pocket_residues.csv,
                                    expected_regions.csv
    tier 2  conservation     s010 -> s012, which additionally needs the pocket
                             CSVs, the residue mapping and the two MSAs.
    tier 3  frustration      s013 on top, which needs the FrustrAI-Seq CSV.

Fixture directory: ``tests/data/coronavirus/`` — **gitignored**. It holds
unpublished research results and this repository is public, so nothing in it is
committed. `scripts/make_regression_fixture.py` assembles it.

    tests/data/coronavirus/
        config.yaml                      # copy of config/coronaviridae.yaml
        consensus_pocket_residues.csv    # tier 1  (step 011 output)
        expected_regions.csv             # tier 1  (step 012 output as it is now)
        frustration.csv                  # tier 3
        expected_universal_columns.txt   # tier 3, optional
        results/<run_name>/              # tier 2
            s002_rdrp/palmcore_rdrp_mapping.csv
            s007_complex_fasta/chain_map.tsv
            s008_parse_pockets/{fpocket,p2rank}_residues.csv
            s009_align/residue_mapping.csv
            s009_align/pairwise_blocks.csv
            s009_align/{rdrp,palmcore}_msa.fasta

**Tier 2 has never run.** The fixture has only ever been built to tier 1b, so
``test_conserved_residue_set_is_reproduced`` has never compared anything. The
stored ``consensus_pocket_residues.csv`` it would compare against was produced
by the affine palmcore-to-polymerase projection that the 2026-12 counting-space
fix removed, so it is not a valid expectation any more: rebuild the fixture
from a run made after that fix before trusting a tier-2 pass.
"""

from __future__ import annotations

import logging
import shutil
import tempfile
import unittest
from pathlib import Path

from . import _path  # noqa: F401

from virus_allostery.config import load_config
from virus_allostery.paths import RunPaths
from virus_allostery.util import configure_logging, read_table

FIXTURES = Path(__file__).resolve().parent / "data" / "coronavirus"
CONSERVED = FIXTURES / "consensus_pocket_residues.csv"
EXPECTED = FIXTURES / "expected_regions.csv"
CONFIG = FIXTURES / "config.yaml"
FRUSTRATION = FIXTURES / "frustration.csv"

HOW_TO = (f"see {Path(__file__).name}'s docstring, or run "
          "scripts/make_regression_fixture.py")


def _tier2_inputs(run_dir: Path):
    return [
        run_dir / "s002_rdrp" / "palmcore_rdrp_mapping.csv",
        run_dir / "s007_complex_fasta" / "chain_map.tsv",
        run_dir / "s008_parse_pockets" / "fpocket_residues.csv",
        run_dir / "s008_parse_pockets" / "p2rank_residues.csv",
        run_dir / "s009_align" / "residue_mapping.csv",
        run_dir / "s009_align" / "pairwise_blocks.csv",
        run_dir / "s009_align" / "rdrp_msa.fasta",
        run_dir / "s009_align" / "palmcore_msa.fasta",
    ]


def _cells(row: dict) -> dict:
    """Row with every cell whitespace-normalised, for exact comparison.

    Every column is compared exactly, ``amino_acids`` included: step 012 writes
    it space-separated, matching the published file.
    """
    return {k: " ".join(str(v).split()) for k, v in row.items()}


class CoronavirusFixture(unittest.TestCase):
    """Copies the fixture to a temp directory so a test never writes into it."""

    @classmethod
    def setUpClass(cls):
        if not (CONSERVED.exists() and EXPECTED.exists() and CONFIG.exists()):
            raise unittest.SkipTest(
                f"no coronavirus fixture at {FIXTURES} ({HOW_TO})")
        configure_logging(logging.CRITICAL)
        cls._tmp = tempfile.TemporaryDirectory()
        cls.root = Path(cls._tmp.name) / "project"
        shutil.copytree(FIXTURES, cls.root)
        cls.config = load_config(cls.root / "config.yaml")
        cls.paths = RunPaths(cls.root, cls.config.run_name,
                             cls.config.get("results_root", "results"))
        cls.expected = read_table(cls.root / "expected_regions.csv")

    @classmethod
    def tearDownClass(cls):
        if hasattr(cls, "_tmp"):
            cls._tmp.cleanup()


class TestTier1Ranking(CoronavirusFixture):
    """s012 from the real step 011 output, against the seven regions."""

    @classmethod
    def setUpClass(cls):
        super().setUpClass()
        from virus_allostery.s012_rank_pockets import rank_regions

        cls.rows = read_table(cls.root / "consensus_pocket_residues.csv")
        cls.actual = rank_regions(cls.rows, cls.config)

    def test_input_is_the_full_conserved_residue_set(self):
        self.assertEqual(len(self.rows), 308,
                         "the fixture is not the 308-residue table the original "
                         "step 011 produced")

    def test_seven_regions(self):
        self.assertEqual(len(self.actual), len(self.expected))
        self.assertEqual(len(self.actual), 7)

    def test_same_regions_in_the_same_order(self):
        self.assertEqual([r["residue_range"] for r in self.actual],
                         [r["residue_range"] for r in self.expected])

    def test_ranks_match(self):
        for actual, expected in zip(self.actual, self.expected):
            self.assertEqual(str(actual["rank"]), str(expected["rank"]),
                             f"rank changed for {expected['residue_range']}")

    def test_every_numeric_column_matches(self):
        columns = ["n_residues", "avg_rdrp_pct", "avg_palm_pct", "avg_cons",
                   "pct_100_cons", "combined_score"]
        for actual, expected in zip(self.actual, self.expected):
            for column in columns:
                self.assertAlmostEqual(
                    float(actual[column]), float(expected[column]), places=4,
                    msg=f"{column} changed for {expected['residue_range']}: "
                        f"{actual[column]} != {expected[column]}")

    def test_residue_lists_match(self):
        for actual, expected in zip(self.actual, self.expected):
            self.assertEqual(actual["residues"].split(),
                             expected["residues"].split(),
                             f"residues changed for {expected['residue_range']}")

    def test_amino_acid_strings_match(self):
        for actual, expected in zip(self.actual, self.expected):
            self.assertEqual(_cells(actual)["amino_acids"],
                             _cells(expected)["amino_acids"],
                             f"amino acids changed for {expected['residue_range']}")

    def test_one_letter_per_residue(self):
        for region in self.actual:
            self.assertEqual(len(region["amino_acids"].split()),
                             len(region["residues"].split()),
                             f"{region['residue_range']} has a letter count that "
                             "does not line up with its residue list")

    def test_every_column_matches_cell_for_cell(self):
        """The whole table, not just the columns singled out above."""
        for actual, expected in zip(self.actual, self.expected):
            a, e = _cells(actual), _cells(expected)
            for column in e:
                if column in {"n_residues", "avg_rdrp_pct", "avg_palm_pct",
                              "avg_cons", "pct_100_cons", "combined_score"}:
                    self.assertAlmostEqual(
                        float(a[column]), float(e[column]), places=4,
                        msg=f"{column} changed for {e['residue_range']}")
                else:
                    self.assertEqual(
                        a[column], e[column],
                        f"{column} changed for {e['residue_range']}")

    def test_the_rounding_boundary_case(self):
        """avg_cons for D_574-D_588 is exactly 94.55 before rounding.

        round() disagrees between numpy and plain Python there: numpy gives
        94.6, Python 94.5. The original used np.mean, so step 012 still does.
        This asserts the published value, and will fail loudly if someone
        'simplifies' np.mean away again.
        """
        region = next(r for r in self.actual if r["residue_range"] == "D_574-D_588")
        self.assertEqual(float(region["avg_cons"]), 94.6)

    def test_catalytic_region_is_found(self):
        """D_615-D_621 spans D618, the config's sanity-check residue."""
        ranges = [r["residue_range"] for r in self.actual]
        self.assertIn("D_615-D_621", ranges)


class TestTier1bNumberingFrame(CoronavirusFixture):
    """The derived frame, against the real reference sequence.

    Needs only the step 002 mapping table, which carries the full-length
    polymerase sequences. This is the check that the config's SDD@759 and the
    D618 sanity residue are expressed in the same numbering -- the thing that,
    if wrong, shifts every residue number downstream in complete silence.
    """

    @classmethod
    def setUpClass(cls):
        super().setUpClass()
        mapping = (cls.paths.step_dir(2, create=False)
                   / "palmcore_rdrp_mapping.csv")
        if not mapping.exists():
            raise unittest.SkipTest(
                f"tier 1b needs {mapping.name} ({HOW_TO})")
        from virus_allostery.reference import pick_reference
        from virus_allostery.s011_conserved import reference_records

        cls.mapping_rows = read_table(mapping)
        cls.records = reference_records(cls.mapping_rows)
        cls.reference = pick_reference(cls.records, cls.config)

    def test_run_shape(self):
        """72 palmcore sequences collapsing to 39 distinct polymerases."""
        self.assertEqual(len(self.mapping_rows), 72)
        self.assertEqual(len(self.records), 39)

    def test_reference_is_sars_cov_2(self):
        self.assertEqual(self.reference.id, "YP_009725307.1")

    def test_species_string_resolves_to_exactly_one_sequence(self):
        """The config pins the accession; this checks the species string would
        have found the same one on its own."""
        from virus_allostery.reference import find_reference_record

        found = find_reference_record(
            self.records, self.config.require("reference.species_string"))
        self.assertEqual(found.id, self.reference.id)

    def test_truncated_species_string_would_not_resolve(self):
        """The 229E trap, on the real sequence set."""
        from virus_allostery.errors import ValidationError
        from virus_allostery.reference import find_reference_record

        with self.assertRaises(ValidationError):
            find_reference_record(self.records, "coronavirus 2")

    def test_anchor_motif_is_unique_in_the_reference(self):
        from virus_allostery.reference import find_motif_positions

        positions = find_motif_positions(self.reference.seq, "SDD")
        self.assertEqual(positions, [758],
                         "SDD is not at the expected single position")

    def test_frame_derives_to_offset_one_and_passes_the_sanity_check(self):
        from virus_allostery.reference import frame_from_config

        frame = frame_from_config(self.reference.seq, self.config,
                                  source_id=self.reference.id)
        self.assertEqual(frame.anchor_index, 758)
        self.assertEqual(frame.offset, 1)
        self.assertEqual(frame.resnum(frame.anchor_index), 759)
        self.assertEqual(self.reference.seq[frame.index(618)], "D")

    def test_a_wrong_anchor_number_is_caught_by_the_sanity_check(self):
        """What the sanity check is for: an anchor off by the nsp12 start."""
        from virus_allostery.errors import ValidationError
        from virus_allostery.reference import derive_frame

        with self.assertRaises(ValidationError) as ctx:
            derive_frame(self.reference.seq, anchor_motif="SDD",
                         anchor_resnum=4852,   # SDD in ORF1ab numbering
                         sanity_check={"resnum": 618, "residue": "D"})
        self.assertIn("numbering frame check failed", str(ctx.exception))


class TestTier2Conservation(CoronavirusFixture):
    """s010 -> s012 end to end, when the upstream intermediates exist."""

    @classmethod
    def setUpClass(cls):
        super().setUpClass()
        missing = [p.name for p in _tier2_inputs(cls.paths.run_dir)
                   if not p.exists()]
        if missing:
            raise unittest.SkipTest(
                f"tier 2 needs {len(missing)} more file(s): "
                f"{', '.join(sorted(missing))} ({HOW_TO})")

        from virus_allostery import (s010_consensus, s011_conserved,
                                     s012_rank_pockets)
        s010_consensus.run(cls.config, cls.paths)
        cls.r011 = s011_conserved.run(cls.config, cls.paths)
        s012_rank_pockets.run(cls.config, cls.paths)
        cls.conserved = read_table(cls.paths.step_dir(11, create=False)
                                   / "consensus_pocket_residues.csv")
        cls.ranked = read_table(cls.paths.step_dir(12, create=False)
                                / "pocket_region_ranking.csv")

    def test_conserved_residue_set_is_reproduced(self):
        expected = {r["rdrp_residue"] for r in
                    read_table(self.root / "consensus_pocket_residues.csv")}
        self.assertEqual({r["rdrp_residue"] for r in self.conserved}, expected)

    def test_pocket_percentages_are_reproduced(self):
        expected = {r["rdrp_residue"]: r for r in
                    read_table(self.root / "consensus_pocket_residues.csv")}
        for row in self.conserved:
            want = expected[row["rdrp_residue"]]
            for column in ("rdrp_pocket_pct", "palmcore_pocket_pct",
                           "avg_seq_conservation"):
                self.assertAlmostEqual(
                    float(row[column]), float(want[column]), places=1,
                    msg=f"{column} changed for {row['rdrp_residue']}")

    def test_numbering_frame_was_checked(self):
        self.assertIn("SDD@759", self.r011.parameters["numbering_frame"])

    def test_same_regions_from_the_full_chain(self):
        self.assertEqual([r["residue_range"] for r in self.ranked],
                         [r["residue_range"] for r in self.expected])


class TestTier3Frustration(CoronavirusFixture):
    """s013 on top of the full chain."""

    @classmethod
    def setUpClass(cls):
        super().setUpClass()
        if not FRUSTRATION.exists():
            raise unittest.SkipTest(f"tier 3 needs frustration.csv ({HOW_TO})")
        missing = [p.name for p in _tier2_inputs(cls.paths.run_dir)
                   if not p.exists()]
        if missing:
            raise unittest.SkipTest(
                f"tier 3 needs tier 2's inputs as well ({HOW_TO})")

        from virus_allostery import (s010_consensus, s011_conserved,
                                     s012_rank_pockets, s013_frustration)
        s010_consensus.run(cls.config, cls.paths)
        s011_conserved.run(cls.config, cls.paths)
        s012_rank_pockets.run(cls.config, cls.paths)
        cls.r013 = s013_frustration.run(cls.config, cls.paths)
        cls.columns = read_table(cls.paths.step_dir(13, create=False)
                                 / "s013_columns.csv")

    def test_ranking_order_survives_the_annotation(self):
        annotated = read_table(self.paths.step_dir(13, create=False)
                               / "pocket_region_ranking_frustration.csv")
        self.assertEqual([r["residue_range"] for r in annotated],
                         [r["residue_range"] for r in self.expected])

    def test_exactly_two_universal_columns(self):
        """One in the catalytic site, found blind as a positive control, and
        one in the chosen target region."""
        universal = [r for r in self.columns if r["universal"] == "1"]
        self.assertEqual(len(universal), 2,
                         f"expected 2 universal columns, got {len(universal)}: "
                         + ", ".join(f"{r['consensus']}{r['resnum']}"
                                     for r in universal))

    def test_named_universal_columns(self):
        expected_file = FIXTURES / "expected_universal_columns.txt"
        if not expected_file.exists():
            self.skipTest("no expected_universal_columns.txt in the fixture")
        wanted = sorted(line.strip() for line in
                        expected_file.read_text().splitlines()
                        if line.strip() and not line.startswith("#"))
        found = sorted(f"{r['consensus']}{r['resnum']}" for r in self.columns
                       if r["universal"] == "1")
        self.assertEqual(found, wanted)

    def test_k577_tracks_residue_identity(self):
        """Every covering sequence has lysine and every one is frustrated."""
        rows = {r["resnum"]: r for r in self.columns if r["resnum"]}
        if "577" not in rows:
            self.skipTest("residue 577 is not covered by the palmcore reference")
        row = rows["577"]
        self.assertEqual(row["consensus"], "K")
        self.assertEqual(float(row["identity_pct"]), 100.0)
        self.assertEqual(float(row["pct_highly_frustrated"]), 100.0)


if __name__ == "__main__":
    unittest.main()
