"""`--prepare`: fetch what a run needs, once, and say what cannot be fetched."""

from __future__ import annotations

import io
import json
import tarfile
import tempfile
import unittest
from pathlib import Path
from unittest import mock

from . import _path  # noqa: F401

from virus_allostery import cli, prepare as prep
from virus_allostery.config import load_config
from virus_allostery.errors import PipelineError
from virus_allostery.paths import RunPaths
from virus_allostery.scaffold import main as scaffold
from virus_allostery.steps import should_skip, step_by_number


def project(family="Caliciviridae", **overrides):
    tmp = tempfile.TemporaryDirectory()
    root = Path(tmp.name)
    out = root / "config" / "f.yaml"
    import contextlib
    with contextlib.redirect_stdout(io.StringIO()):
        scaffold(["--family", family, "--out", str(out),
                  "--serratus-dir", str(root / "data" / "serratus")])
    config = load_config(out, overrides=overrides or None)
    return tmp, root, config, RunPaths(root, config.run_name)


def fake_structure(config, paths):
    """Stands in for the RCSB lookup, and writes the cache file the real one writes."""
    from virus_allostery.structure_pick import structure_file
    path = structure_file(paths)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps({"pdb_id": "3BSO", "chain": "A"}))
    return "3BSO", "A"


def fake_runner(root, config, calls):
    """Pretends to be the fetch scripts: records the call and creates their outputs."""
    def run(cmd):
        calls.append(Path(cmd[1]).name)
        script = Path(cmd[1]).name
        pd = config.get("taxon.palmdb_filter")
        make = []
        if script == "fetch_serratus_trees.py":
            make = [pd["serratus_msa"]]
        elif script == "fetch_palmdb.py" and "--palmcores" in cmd:
            make = [pd["palmcore_fasta"]]
        elif script == "fetch_palmdb.py":
            make = [pd["label_sotu_tsv"]]
        elif script == "build_database.py":
            make = [config.get("taxon.reference_fasta")]
        for rel in make:
            path = root / rel
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text(">x\nMKV\n")
    return run


class TestPrepare(unittest.TestCase):
    def setUp(self):
        self.tmp, self.root, self.config, self.paths = project()
        self.addCleanup(self.tmp.cleanup)
        for name in ("mmseqs", "mafft", "fpocket", "prank"):
            pass
        patcher = mock.patch("virus_allostery.prepare.shutil.which", return_value="/bin/x")
        patcher.start()
        self.addCleanup(patcher.stop)
        # the reference structure would be a network lookup
        patcher = mock.patch("virus_allostery.structure_pick.effective_structure",
                             side_effect=fake_structure)
        patcher.start()
        self.addCleanup(patcher.stop)

    def status(self, report):
        return {r["name"]: r["status"] for r in report.rows}

    def test_a_dry_run_lists_what_is_missing_and_runs_nothing(self):
        calls = []
        report = prep.prepare(self.config, self.paths, email="a@b.org", dry_run=True,
                              runner=fake_runner(self.root, self.config, calls))
        self.assertEqual(calls, [])
        s = self.status(report)
        for name in ("serratus_alignment", "palmdb_labels", "palmcores",
                     "reference_structure", "ncbi_sequences"):
            self.assertEqual(s[name], prep.MISSING, name)
        self.assertIn("4.9 GB", " ".join(r["note"] for r in report.rows))

    def test_everything_is_fetched_in_order_and_a_second_run_does_nothing(self):
        calls = []
        runner = fake_runner(self.root, self.config, calls)
        report = prep.prepare(self.config, self.paths, email="a@b.org", runner=runner)
        self.assertEqual(calls, ["fetch_serratus_trees.py", "fetch_palmdb.py",
                                 "fetch_palmdb.py", "build_database.py"])
        self.assertEqual(report.blocked, [])
        calls.clear()
        again = prep.prepare(self.config, self.paths, email="a@b.org", runner=runner)
        self.assertEqual(calls, [])
        self.assertEqual({r["status"] for r in again.rows if r["name"] != "frustration_csv"},
                         {prep.DONE})

    def test_the_email_is_asked_for_only_when_a_fetch_needs_it(self):
        asked = []
        runner = fake_runner(self.root, self.config, [])
        prep.prepare(self.config, self.paths, email=lambda: asked.append(1) or "a@b.org",
                     runner=runner)
        self.assertEqual(len(asked), 1)             # once, for the NCBI step
        asked.clear()
        prep.prepare(self.config, self.paths, email=lambda: asked.append(1) or "a@b.org",
                     runner=runner)
        self.assertEqual(asked, [])                  # nothing left to fetch

    def test_without_an_email_the_ncbi_step_is_reported_not_attempted(self):
        calls = []
        report = prep.prepare(self.config, self.paths, email=None,
                              runner=fake_runner(self.root, self.config, calls))
        self.assertNotIn("build_database.py", calls)
        row = next(r for r in report.rows if r["name"] == "ncbi_sequences")
        self.assertEqual(row["status"], prep.MANUAL)
        self.assertIn("email", row["note"])
        self.assertTrue(report.blocked)

    def test_a_failed_fetch_stops_the_rest(self):
        def boom(cmd):
            raise PipelineError("network down")
        report = prep.prepare(self.config, self.paths, email="a@b.org", runner=boom)
        self.assertEqual(report.rows[-1]["status"], prep.FAILED)
        self.assertEqual(len(report.blocked), 1)
        self.assertEqual(report.rows[-1]["name"], "serratus_alignment")

    def test_a_missing_frustration_table_is_reported_but_never_blocks(self):
        """Step 013 can predict it; either way it must not stop the run."""
        runner = fake_runner(self.root, self.config, [])
        report = prep.prepare(self.config, self.paths, email="a@b.org", runner=runner)
        row = next(r for r in report.rows
                   if r["name"] in ("tool:frustraiseq", "frustration_table"))
        self.assertTrue(row["optional"])
        self.assertEqual(report.blocked, [])


class TestTools(unittest.TestCase):
    def test_a_missing_tool_is_reported_with_how_to_install_it(self):
        tmp, root, config, paths = project()
        self.addCleanup(tmp.cleanup)
        with mock.patch("virus_allostery.prepare.shutil.which", return_value=None):
            tasks = {t.name: t for t in prep.build_tasks(config, paths)}
        self.assertIn("bioconda", tasks["tool:mmseqs"].manual)
        self.assertIsNone(tasks["tool:mmseqs"].run)
        self.assertIsNotNone(tasks["tool:prank"].run)         # P2Rank is installed for you

    def test_p2rank_is_installed_when_missing(self):
        tmp, root, config, paths = project()
        self.addCleanup(tmp.cleanup)
        with mock.patch("virus_allostery.prepare.shutil.which",
                        side_effect=lambda n: None if n == "prank" else "/bin/x"), \
             mock.patch("virus_allostery.prepare.install_p2rank") as install, \
             mock.patch("virus_allostery.structure_pick.effective_structure",
                        side_effect=fake_structure):
            prep.prepare(config, paths, email="a@b.org",
                         runner=fake_runner(root, config, []))
        install.assert_called_once_with(paths.project_root)

    def test_an_unreachable_gpu_host_blocks_with_what_to_fix(self):
        tmp, root, config, paths = project(
            external={"colabfold": {"mode": "remote", "host": "gpubox"}})
        self.addCleanup(tmp.cleanup)
        with mock.patch("virus_allostery.prepare.shutil.which", return_value="/bin/x"), \
             mock.patch("virus_allostery.prepare.ssh_reachable", return_value=False):
            tasks = {t.name: t for t in prep.build_tasks(config, paths)}
        self.assertFalse(tasks["ssh:gpubox"].done())
        self.assertIn("password", tasks["ssh:gpubox"].manual)


class TestInstallP2Rank(unittest.TestCase):
    def archive(self, member="p2rank_2.5.1/prank"):
        buf = io.BytesIO()
        with tarfile.open(fileobj=buf, mode="w:gz") as tar:
            data = b"#!/bin/sh\n"
            info = tarfile.TarInfo(member)
            info.size = len(data)
            tar.addfile(info, io.BytesIO(data))
        return buf.getvalue()

    def opener(self, payload):
        release = {"tag_name": "2.5.1", "assets": [{
            "name": "p2rank_2.5.1.tar.gz", "size": len(payload),
            "browser_download_url": "https://example.test/p2rank_2.5.1.tar.gz"}]}

        def open_(url, timeout=0):
            body = json.dumps(release).encode() if "api.github" in url else payload
            return io.BytesIO(body)
        return open_

    def test_it_unpacks_and_links_prank(self):
        with tempfile.TemporaryDirectory() as tmp, \
             mock.patch("virus_allostery.prepare.java_major", return_value=17):
            binary = prep.install_p2rank(Path(tmp), opener=self.opener(self.archive()))
            launcher = Path(tmp) / "tools" / "bin" / "prank"
            self.assertTrue(launcher.exists())
            self.assertFalse(launcher.is_symlink(), "a symlink breaks P2Rank's BASH_SOURCE")
            self.assertIn(str(binary.resolve()), launcher.read_text())
            self.assertFalse((Path(tmp) / "tools" / "p2rank_2.5.1.tar.gz").exists())

    def test_old_java_is_refused_before_anything_is_downloaded(self):
        opener = mock.Mock()
        with tempfile.TemporaryDirectory() as tmp, \
             mock.patch("virus_allostery.prepare.java_major", return_value=11):
            with self.assertRaises(PipelineError) as ctx:
                prep.install_p2rank(Path(tmp), opener=opener)
        self.assertIn("Java 17", str(ctx.exception))
        opener.assert_not_called()

    def test_an_archive_that_escapes_its_folder_is_refused(self):
        with tempfile.TemporaryDirectory() as tmp, \
             mock.patch("virus_allostery.prepare.java_major", return_value=17):
            with self.assertRaises(PipelineError):
                prep.install_p2rank(Path(tmp), opener=self.opener(self.archive("../evil")))


class TestStepThirteenIsOptional(unittest.TestCase):
    def test_it_is_skipped_only_when_no_table_can_be_had(self):
        tmp, root, config, paths = project()
        self.addCleanup(tmp.cleanup)
        spec = step_by_number(13)
        with mock.patch("shutil.which", return_value=None):
            reason = should_skip(spec, config, paths)
        self.assertIn("frustraiseq is not installed", reason)

    def test_an_existing_table_means_it_runs(self):
        tmp, root, config, paths = project()
        self.addCleanup(tmp.cleanup)
        csv = root / config.get("frustration.csv")
        csv.parent.mkdir(parents=True, exist_ok=True)
        csv.write_text("id\n")
        with mock.patch("shutil.which", return_value=None):
            self.assertIsNone(should_skip(step_by_number(13), config, paths))

    def test_an_installed_frustraiseq_means_it_runs_and_predicts_one(self):
        tmp, root, config, paths = project()
        self.addCleanup(tmp.cleanup)
        with mock.patch("shutil.which", return_value="/usr/bin/frustraiseq"):
            self.assertIsNone(should_skip(step_by_number(13), config, paths))

    def test_a_remote_gpu_also_means_it_runs(self):
        tmp, root, config, paths = project(
            external={"frustraiseq": {"mode": "remote", "host": "gpubox"}})
        self.addCleanup(tmp.cleanup)
        with mock.patch("shutil.which", return_value=None):
            self.assertIsNone(should_skip(step_by_number(13), config, paths))

    def test_required_means_it_runs_and_fails_loudly(self):
        tmp, root, config, paths = project(frustration={"required": True})
        self.addCleanup(tmp.cleanup)
        self.assertIsNone(should_skip(step_by_number(13), config, paths))

    def test_without_paths_it_is_assumed_to_run(self):
        tmp, root, config, paths = project()
        self.addCleanup(tmp.cleanup)
        self.assertIsNone(should_skip(step_by_number(13), config))


class TestFamilyCommand(unittest.TestCase):
    def args(self, **kw):
        ns = cli.build_parser().parse_args(["--family", "Caliciviridae"])
        for k, v in kw.items():
            setattr(ns, k, v)
        return ns

    def test_the_gpu_flags_become_a_remote_override(self):
        o = cli._overrides(self.args(gpu_host="gpubox", gpus="2,3"))
        self.assertEqual(o["external"]["colabfold"],
                         {"mode": "remote", "host": "gpubox", "gpus": [2, 3]})
        self.assertIsNone(cli._overrides(self.args()))

    def test_bad_gpu_indices_are_an_error(self):
        with self.assertRaises(PipelineError):
            cli._overrides(self.args(gpu_host="h", gpus="two"))

    def test_the_family_config_is_written_once_and_then_reused(self):
        import contextlib
        with tempfile.TemporaryDirectory() as tmp:
            args = self.args(project_root=Path(tmp))
            with contextlib.redirect_stdout(io.StringIO()):
                first = cli._config_for_family(args)
                first.write_text(first.read_text() + "\n# edited by hand\n")
                second = cli._config_for_family(args)
            self.assertEqual(first, second)
            self.assertIn("edited by hand", second.read_text())
            self.assertEqual(first.name, "caliciviridae.yaml")

    def test_a_family_run_with_no_config_flag_is_accepted(self):
        with self.assertRaises(SystemExit):
            cli.main([])                                    # neither --family nor --config


if __name__ == "__main__":
    unittest.main()


class TestPrankWrapper(unittest.TestCase):
    """P2Rank finds its jars via BASH_SOURCE, so it cannot be reached by symlink."""

    def test_the_launcher_is_a_wrapper_not_a_symlink(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            real = root / "tools" / "p2rank_2.5.1" / "prank"
            real.parent.mkdir(parents=True)
            real.write_text("#!/bin/sh\n")
            wrapper = prep.link_prank(root, real)
            self.assertFalse(wrapper.is_symlink())
            self.assertIn(str(real.resolve()), wrapper.read_text())

    def test_the_wrapper_leaves_p2rank_able_to_find_its_own_directory(self):
        """The failure this guards against: ClassNotFoundException from a symlink."""
        import subprocess
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            real = root / "tools" / "p2rank_2.5.1" / "prank"
            real.parent.mkdir(parents=True)
            # stands in for P2Rank: reports the directory it thinks it lives in
            real.write_text('#!/bin/bash\ndirname "${BASH_SOURCE[0]}"\n')
            real.chmod(0o755)
            wrapper = prep.link_prank(root, real)
            seen = subprocess.run([str(wrapper)], capture_output=True, text=True).stdout.strip()
        self.assertEqual(Path(seen).name, "p2rank_2.5.1")

    def test_an_existing_launcher_is_replaced(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            real = root / "tools" / "p2rank_2.5.1" / "prank"
            real.parent.mkdir(parents=True)
            real.write_text("#!/bin/sh\n")
            stale = prep.tools_bin(root) / "prank"
            stale.parent.mkdir(parents=True)
            stale.symlink_to(real)
            wrapper = prep.link_prank(root, real)
            self.assertFalse(wrapper.is_symlink())


class TestGpuFlagsChooseTheMode(unittest.TestCase):
    """Naming GPUs must actually fold on them, not stop at step 007."""

    def args(self, **kw):
        ns = cli.build_parser().parse_args(["--config", "x.yaml"])
        for k, v in kw.items():
            setattr(ns, k, v)
        return ns

    def mode(self, **kw):
        o = cli._overrides(self.args(**kw)) or {}
        return o.get("external", {}).get("colabfold", {}).get("mode")

    def test_gpus_without_a_host_folds_locally(self):
        self.assertEqual(self.mode(gpus="0,1"), "run")

    def test_workers_without_a_host_folds_locally(self):
        self.assertEqual(self.mode(workers=2), "run")

    def test_a_host_still_means_remote(self):
        self.assertEqual(self.mode(gpu_host="gpubox", gpus="2,3"), "remote")

    def test_neither_flag_leaves_the_config_alone(self):
        self.assertIsNone(cli._overrides(self.args()))

    def test_the_gpu_list_is_passed_either_way(self):
        for kw in ({"gpus": "2,3"}, {"gpu_host": "h", "gpus": "2,3"}):
            o = cli._overrides(self.args(**kw))
            self.assertEqual(o["external"]["colabfold"]["gpus"], [2, 3])
