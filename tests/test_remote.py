"""Running ColabFold on a GPU machine over SSH, tested against a fake machine."""

from __future__ import annotations

import subprocess
import tempfile
import unittest
from pathlib import Path

from . import _path  # noqa: F401
from .test_config import MINIMAL, write_config

from virus_allostery import remote
from virus_allostery.config import load_config
from virus_allostery.errors import ConfigError, PipelineError, PipelineStop
from virus_allostery.external import has_files
from virus_allostery.remote import (RemoteSettings, gpu_assignment, job_script,
                                    remote_path, run_remote)


def completed(out="", code=0, err=""):
    return subprocess.CompletedProcess([], code, out, err)


class FakeMachine:
    """Stands in for ssh + rsync. ``states`` is what successive status reads see."""

    def __init__(self, states, pid="alive", log="predicting 12/46"):
        self.states = list(states)
        self.pid, self.log = pid, log
        self.commands, self.pushed, self.pulled, self.script = [], [], [], None

    def ssh(self, host, command):
        self.commands.append(command)
        if ".status 2>/dev/null || echo none" in command:
            state = self.states.pop(0) if len(self.states) > 1 else self.states[0]
            return completed(state + "\n")
        if "kill -0" in command or "-f ." in command and ".pid" in command:
            return completed(self.pid + "\n")
        if "__ALLOSTERY_JOB__" in command:
            self.script = command
            return completed()
        if "tail -n" in command:
            return completed(self.log + "\n")
        return completed("ok\n")

    def push(self, local, host, remote_dir):
        self.pushed.append((str(local), host, remote_dir))

    def pull(self, host, remote_dir, local):
        self.pulled.append((host, remote_dir, str(local)))
        (Path(local) / "complex").mkdir(parents=True, exist_ok=True)
        (Path(local) / "complex" / "m.pdb").write_text("ATOM\n")


def settings(**kw):
    return RemoteSettings(host="gpuhost", remote_dir="~/runs/x", **kw)


def run(machine, **kw):
    with tempfile.TemporaryDirectory() as tmp:
        inp, out = Path(tmp) / "in", Path(tmp) / "out"
        inp.mkdir()
        (inp / "complex.fasta").write_text(">a\nMKV\n")
        result = run_remote(
            kw.pop("settings", settings(poll_seconds=0)), tool="colabfold", step=7,
            input_dir=inp, out_dir=out, body="colabfold_batch inputs/complex.fasta results/complex",
            is_complete=has_files("*.pdb"), transport=machine, sleep=lambda s: None, **kw)
        return result, sorted(p.name for p in out.rglob("*.pdb"))


class TestScript(unittest.TestCase):
    def test_script_records_its_state_and_runs_the_body(self):
        s = job_script("colabfold", "colabfold_batch a b", settings(setup=["source x.sh"]))
        self.assertIn("echo running > .colabfold.status", s)
        self.assertIn("echo done > .colabfold.status", s)
        self.assertIn("failed:$rc", s)
        self.assertIn("echo $$ > .colabfold.pid", s)
        self.assertLess(s.index("source x.sh"), s.index("colabfold_batch a b"))

    def test_no_nounset_because_conda_activate_needs_it_off(self):
        self.assertNotIn("set -euo", job_script("t", "x", settings()))
        self.assertIn("set -eo pipefail", job_script("t", "x", settings()))

    def test_one_worker_per_listed_gpu_each_pinned_and_parallel(self):
        s = job_script("colabfold", "colabfold_batch in.$n.fasta out/$n",
                       settings(gpus=[2, 3, 5]))
        self.assertIn("WORKERS=3", s)
        self.assertIn("GPU_LIST=(2 3 5)", s)
        self.assertIn('export CUDA_VISIBLE_DEVICES="$gpu"', s)
        self.assertIn("pids+=($!)", s)                      # started in the background
        self.assertIn('for p in "${pids[@]}"; do wait "$p" || rc=1; done', s)
        self.assertTrue(s.rstrip().endswith('exit "$rc"'))   # fails if any worker does

    def test_the_body_is_indented_into_the_worker_subshell(self):
        s = job_script("colabfold", "colabfold_batch a b\ncolabfold_batch c d", settings())
        self.assertIn("    colabfold_batch a b\n    colabfold_batch c d", s)

    def test_workers_can_be_fewer_than_the_gpus_allowed(self):
        s = job_script("t", "x", settings(gpus=[0, 1, 2, 3], workers=2))
        self.assertIn("WORKERS=2", s)
        self.assertIn("GPU_LIST=(0 1)", s)


class TestGpuAssignment(unittest.TestCase):
    def test_listed_gpus_are_used_in_order(self):
        self.assertIn("GPU_LIST=(2 3)", gpu_assignment([2, 3], 2))

    def test_without_a_list_the_least_loaded_are_discovered(self):
        sh = gpu_assignment(None, 4)
        self.assertIn("nvidia-smi", sh)
        self.assertIn("sort -t, -k2 -n", sh)                # by memory used, ascending
        self.assertIn('head -n "$WORKERS"', sh)

    def test_the_list_is_padded_so_no_shard_is_ever_skipped(self):
        """A short GPU list must slow the job down, not drop part of the work."""
        for sh in (gpu_assignment(None, 4), gpu_assignment([1], 1)):
            self.assertIn('while [ "${#GPU_LIST[@]}" -lt "$WORKERS" ]; '
                          'do GPU_LIST+=(""); done', sh)

    def test_a_single_default_worker_needs_no_gpu_at_all(self):
        s = job_script("t", "x", settings())
        self.assertIn("WORKERS=1", s)
        self.assertIn('if [ -n "$gpu" ]; then export CUDA_VISIBLE_DEVICES', s)


class TestWorkerCount(unittest.TestCase):
    def test_default_is_one_per_listed_gpu(self):
        self.assertEqual(settings(gpus=[1, 2, 3]).worker_count, 3)
        self.assertEqual(settings().worker_count, 1)

    def test_an_explicit_count_never_exceeds_the_gpus_allowed(self):
        self.assertEqual(settings(gpus=[1, 2], workers=8).worker_count, 2)
        self.assertEqual(settings(gpus=[1, 2, 3], workers=2).worker_count, 2)

    def test_without_a_gpu_list_the_count_is_taken_as_given(self):
        self.assertEqual(settings(workers=4).worker_count, 4)


class TestRun(unittest.TestCase):
    def test_a_fresh_job_is_pushed_started_waited_for_and_pulled(self):
        m = FakeMachine(["none", "running", "running", "done"])
        _, pdbs = run(m)
        self.assertEqual(len(m.pushed), 1)
        self.assertIn("colabfold_batch inputs/complex.fasta", m.script)
        self.assertTrue(any("setsid nohup" in c for c in m.commands))
        self.assertEqual(len(m.pulled), 1)
        self.assertEqual(pdbs, ["m.pdb"])

    def test_a_running_job_is_not_started_twice(self):
        m = FakeMachine(["running", "running", "done"])
        run(m)
        self.assertEqual(m.pushed, [])
        self.assertIsNone(m.script)
        self.assertEqual(len(m.pulled), 1)

    def test_a_finished_job_is_only_fetched(self):
        m = FakeMachine(["done"])
        run(m)
        self.assertEqual(m.pushed, [])
        self.assertEqual(len(m.pulled), 1)

    def test_a_failed_job_reports_the_log_and_resume_restarts_it(self):
        m = FakeMachine(["none", "failed:1"], log="CUDA out of memory")
        with self.assertRaises(PipelineError) as ctx:
            run(m)
        self.assertIn("CUDA out of memory", str(ctx.exception))
        self.assertIn("--resume", str(ctx.exception))
        again = FakeMachine(["failed:1", "none", "done"])
        run(again)
        self.assertEqual(len(again.pushed), 1)

    def test_a_job_whose_process_vanished_counts_as_failed(self):
        m = FakeMachine(["running"], pid="gone")
        with self.assertRaises(PipelineError) as ctx:
            run(m)
        self.assertIn("failed:lost", str(ctx.exception))

    def test_waiting_has_a_limit_and_the_job_keeps_running(self):
        m = FakeMachine(["running"])
        import itertools
        ticks = itertools.chain([0], itertools.repeat(10 ** 7))
        with self.assertRaises(PipelineStop) as ctx:
            run(m, settings=settings(poll_seconds=0, timeout_hours=1), clock=lambda: next(ticks))
        self.assertIn("keeps running", str(ctx.exception))

    def test_results_that_are_not_usable_are_an_error(self):
        m = FakeMachine(["done"])
        m.pull = lambda host, rd, local: Path(local).mkdir(parents=True, exist_ok=True)
        with self.assertRaises(PipelineError):
            run(m)


class TestConfig(unittest.TestCase):
    def load(self, extra):
        text = MINIMAL + "external:\n  colabfold:\n" + extra
        with tempfile.TemporaryDirectory() as tmp:
            return load_config(write_config(Path(tmp), text))

    def test_remote_needs_a_host(self):
        with self.assertRaises(ConfigError) as ctx:
            self.load("    mode: remote\n")
        self.assertIn("host", str(ctx.exception))

    def test_remote_with_a_host_loads_and_gets_a_run_specific_directory(self):
        config = self.load("    mode: remote\n    host: gpubox\n    gpus: [2, 3]\n")
        s = RemoteSettings.from_config(config, "colabfold")
        self.assertEqual((s.host, s.gpus, s.worker_count), ("gpubox", [2, 3], 2))
        self.assertIn("unit_test", s.remote_dir)

    def test_workers_is_read_from_the_config(self):
        config = self.load("    mode: remote\n    host: h\n    gpus: [0,1,2]\n    workers: 2\n")
        self.assertEqual(RemoteSettings.from_config(config, "colabfold").worker_count, 2)

    def test_negative_workers_is_rejected(self):
        with self.assertRaises(ConfigError):
            self.load("    mode: remote\n    host: h\n    workers: -1\n")

    def test_gpus_must_be_indices(self):
        with self.assertRaises(ConfigError):
            self.load("    mode: remote\n    host: h\n    gpus: [two]\n")


if __name__ == "__main__":
    unittest.main()
