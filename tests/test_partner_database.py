"""The search database of a segmented family must hold its partners too."""

from __future__ import annotations

import tempfile
import unittest
from pathlib import Path

from . import _path  # noqa: F401
from .test_polyprotein_extraction import _load_script

from virus_allostery.config import load_config
from virus_allostery.stepbase import RunPaths
from virus_allostery.util import FastaRecord, read_fasta, write_fasta

REPO = Path(__file__).resolve().parent.parent


class TestPartnerJobs(unittest.TestCase):
    def jobs(self):
        module = _load_script("build_database")
        config = load_config(REPO / "config" / "orthomyxoviridae.yaml")
        return module, module.plan_jobs(config, RunPaths(REPO, config.run_name))

    def test_each_partner_is_fetched_and_the_set_is_indexed(self):
        _, jobs = self.jobs()
        self.assertEqual([j.role for j in jobs],
                         ["reference", "partner:PA", "partner:PB2", "source"])
        source = jobs[-1]
        self.assertTrue(source.derived)
        self.assertIsNotNone(source.index)

    def test_a_partner_query_uses_its_own_names_and_length(self):
        _, jobs = self.jobs()
        pa = next(j for j in jobs if j.role == "partner:PA").query
        self.assertIn('"polymerase acidic"[Title]', pa)
        self.assertIn('"PA"[Title]', pa)           # short, but length-bounded
        self.assertIn("500:830[Sequence Length]", pa)
        self.assertNotIn("PB2", pa)

    def test_the_polymerase_job_is_not_indexed_alone(self):
        _, jobs = self.jobs()
        self.assertIsNone(next(j for j in jobs if j.role == "reference").index)

    def test_a_monomeric_family_is_unchanged(self):
        module = _load_script("build_database")
        config = load_config(REPO / "config" / "caliciviridae.yaml")
        jobs = module.plan_jobs(config, RunPaths(REPO, config.run_name))
        self.assertFalse(any(j.role.startswith("partner:") for j in jobs))


class TestMergeSource(unittest.TestCase):
    def test_records_are_combined_and_deduplicated_by_id(self):
        module, jobs = TestPartnerJobs().jobs()
        with tempfile.TemporaryDirectory() as tmp:
            for job, ids in zip(jobs[:3], (["pb1_a", "dup"], ["pa_a", "dup"], ["pb2_a"])):
                job.fasta = Path(tmp) / f"{job.role.replace(':', '_')}.faa"
                write_fasta(job.fasta, [FastaRecord(id=i, seq="MKV") for i in ids])
            jobs[3].fasta = Path(tmp) / "source.faa"
            n = module.merge_source(jobs)
            ids = [r.id for r in read_fasta(jobs[3].fasta)]
        self.assertEqual(n, 4)
        self.assertEqual(ids, ["pb1_a", "dup", "pa_a", "pb2_a"])


if __name__ == "__main__":
    unittest.main()
