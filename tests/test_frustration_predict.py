"""Step 013 predicts its own frustration table instead of demanding one."""

from __future__ import annotations

import tempfile
import unittest
from pathlib import Path
from unittest import mock

from . import _path  # noqa: F401
from .test_prepare import project

from virus_allostery import s013_frustration as s013
from virus_allostery.errors import PipelineError
from virus_allostery.util import read_fasta

SEQS = {"u7564": "MKVLATRGDD", "u944": "MKWWATRGDE"}
#: A complete stub: a row for every sequence in SEQS, as the real tool writes.
CSV = ("id,residue,frustration_index,frustration_class,surprisal\n"
       "u7564,M,0.1,1,0.3\n"
       "u944,M,0.2,1,0.4\n")
#: What an interrupted run leaves behind: the file exists but is short.
PARTIAL_CSV = "id,residue,frustration_index,frustration_class,surprisal\nu7564,M,0.1,1,0.3\n"


class TestObtainFrustrationCsv(unittest.TestCase):
    def setUp(self):
        self.tmp, self.root, self.config, self.paths = project()
        self.addCleanup(self.tmp.cleanup)
        self.step_dir = self.paths.step_dir(13)
        self.configured = self.paths.resolve(self.config.get("frustration.csv"))

    def predict(self, sequences=None, writes=CSV):
        calls = []

        def fake_run(cmd, **kw):
            calls.append([str(c) for c in cmd])
            out = Path(cmd[cmd.index("-o") + 1])
            out.parent.mkdir(parents=True, exist_ok=True)
            if writes is not None:
                out.write_text(writes)
        with mock.patch.object(s013, "require_tool"), \
             mock.patch.object(s013, "run_cmd", fake_run):
            path = s013.obtain_frustration_csv(
                self.config, self.paths, self.step_dir, sequences or SEQS)
        return path, calls

    def test_it_predicts_a_table_and_writes_it_where_the_config_says(self):
        self.assertFalse(self.configured.exists())
        path, calls = self.predict()
        self.assertEqual(path, self.configured)
        self.assertTrue(self.configured.exists())
        self.assertIn("frustration_index", self.configured.read_text())
        self.assertEqual(len(calls), 1)

    def test_it_is_given_the_palmcore_sequences_it_will_be_checked_against(self):
        """Feeding step 001's FASTA would include palmcores absent from the MSA."""
        _, calls = self.predict()
        fasta = Path(calls[0][calls[0].index("-i") + 1])
        got = {r.id: r.seq for r in read_fasta(fasta)}
        self.assertEqual(got, SEQS)

    def test_the_command_is_a_frustraiseq_prediction(self):
        _, calls = self.predict()
        self.assertEqual(calls[0][:2], ["frustraiseq", "predict"])
        self.assertIn("-i", calls[0])
        self.assertIn("-o", calls[0])

    def test_an_existing_table_is_reused_and_nothing_is_predicted(self):
        self.configured.parent.mkdir(parents=True, exist_ok=True)
        self.configured.write_text(CSV)
        path, calls = self.predict()
        self.assertEqual(path, self.configured)
        self.assertEqual(calls, [], "a GPU prediction must not be repeated")

    def test_a_tool_that_writes_nothing_is_an_error_not_a_silent_pass(self):
        with self.assertRaises(PipelineError):
            self.predict(writes=None)

    def test_a_table_missing_sequences_is_an_error_not_a_silent_pass(self):
        """An interrupted run leaves a real file that is simply short."""
        with self.assertRaises(PipelineError) as caught:
            self.predict(writes=PARTIAL_CSV)
        self.assertIn("u944", str(caught.exception))

    def test_extra_arguments_are_passed_through(self):
        self.config.set("external", {"frustraiseq": {
            "mode": "run", "args": ["--batch-size", "4"]}})
        _, calls = self.predict()
        self.assertIn("--batch-size", calls[0])
        self.assertIn("4", calls[0])


class TestRemoteBody(unittest.TestCase):
    def test_the_remote_command_uses_the_gpu_and_the_shared_placeholders(self):
        tmp, root, config, paths = project()
        self.addCleanup(tmp.cleanup)
        captured = {}

        def fake_obtain(cfg, pths, req):
            captured["req"] = req
            out = Path(req.step_dir) / req.out_dirname
            out.mkdir(parents=True, exist_ok=True)
            (out / s013.FRUSTRAI_CSV).write_text(CSV)
            return out
        with mock.patch.object(s013, "obtain_results", fake_obtain):
            s013.obtain_frustration_csv(config, paths, paths.step_dir(13), SEQS)
        body = captured["req"].remote_body
        self.assertIn("frustraiseq predict", body)
        self.assertIn("--accelerator cuda", body)
        self.assertIn("{inputs}/palmcore.faa", body)
        self.assertIn("{results}/", body)
        self.assertEqual(captured["req"].tool, "frustraiseq")


if __name__ == "__main__":
    unittest.main()
