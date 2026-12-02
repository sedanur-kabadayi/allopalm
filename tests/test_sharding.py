"""Splitting the ColabFold work across GPUs: one shard per worker."""

from __future__ import annotations

import tempfile
import unittest
from pathlib import Path
from unittest import mock

from . import _path  # noqa: F401

from virus_allostery import s007_complex_fasta as s007
from virus_allostery.util import FastaRecord, balanced_shards, read_fasta


def records(*lengths):
    return [FastaRecord(id=f"r{i}", seq="A" * n) for i, n in enumerate(lengths)]


class FakeConfig:
    def __init__(self, **values):
        self.values = {k.replace("__", "."): v for k, v in values.items()}

    def get(self, key, default=None):
        return self.values.get(key, default)


class TestBalancedShards(unittest.TestCase):
    def test_every_record_lands_in_exactly_one_shard(self):
        recs = records(*range(100, 140))
        shards = balanced_shards(recs, 4)
        flat = [r.id for s in shards for r in s]
        self.assertEqual(sorted(flat), sorted(r.id for r in recs))
        self.assertEqual(len(flat), len(set(flat)))

    def test_shard_i_always_exists_even_with_too_few_records(self):
        shards = balanced_shards(records(10, 20), 5)
        self.assertEqual(len(shards), 5)
        self.assertEqual(sum(len(s) for s in shards), 2)

    def test_long_sequences_are_spread_not_piled_onto_one_worker(self):
        """A worker must not get every 2,000 aa complex while another gets none."""
        shards = balanced_shards(records(2000, 2000, 2000, 2000, 300, 300, 300, 300), 4)
        for shard in shards:
            self.assertEqual(sum(1 for r in shard if len(r.seq) == 2000), 1)

    def test_cost_is_balanced_within_the_longest_single_job(self):
        recs = records(*(400 + 37 * i for i in range(50)))
        cost = [sum(len(r.seq) ** 2 for r in s) for s in balanced_shards(recs, 6)]
        worst = max(len(r.seq) ** 2 for r in recs)
        self.assertLess(max(cost) - min(cost), worst)

    def test_one_shard_is_everything(self):
        recs = records(10, 20, 30)
        self.assertEqual(len(balanced_shards(recs, 1)[0]), 3)

    def test_zero_shards_is_an_error(self):
        with self.assertRaises(ValueError):
            balanced_shards(records(10), 0)


class TestWorkerCount(unittest.TestCase):
    def count(self, **kw):
        return s007.worker_count(FakeConfig(**kw))

    def test_one_worker_by_default(self):
        self.assertEqual(self.count(), 1)

    def test_one_per_listed_gpu(self):
        self.assertEqual(self.count(external__colabfold__gpus=[2, 3, 4]), 3)

    def test_an_explicit_count_is_capped_by_the_gpus_allowed(self):
        self.assertEqual(self.count(external__colabfold__gpus=[2, 3],
                                    external__colabfold__workers=9), 2)

    def test_a_count_without_a_gpu_list_is_taken_as_given(self):
        self.assertEqual(self.count(external__colabfold__workers=3), 3)


class TestWriteShards(unittest.TestCase):
    def test_both_model_sets_are_sharded_separately_and_named_by_worker(self):
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp)
            s007.write_shards(out, {"complex": records(*[2000] * 6),
                                    "palmcore": records(*[380] * 30)}, 3)
            names = sorted(p.name for p in (out / s007.SHARD_DIR).glob("*.fasta"))
        self.assertEqual(names, ["complex.00.fasta", "complex.01.fasta", "complex.02.fasta",
                                 "palmcore.00.fasta", "palmcore.01.fasta",
                                 "palmcore.02.fasta"])

    def test_each_worker_gets_a_share_of_both_sets(self):
        """Balanced per set, so no worker folds only complexes and another only palmcores."""
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp)
            s007.write_shards(out, {"complex": records(*[2000] * 6),
                                    "palmcore": records(*[380] * 30)}, 3)
            for index in range(3):
                for name, expected in (("complex", 2), ("palmcore", 10)):
                    shard = out / s007.SHARD_DIR / f"{name}.{index:02d}.fasta"
                    self.assertEqual(len(read_fasta(shard)), expected, shard.name)

    def test_nothing_is_lost(self):
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp)
            recs = records(*range(300, 340))
            s007.write_shards(out, {"complex": recs}, 7)
            back = [r.id for p in (out / s007.SHARD_DIR).glob("complex.*.fasta")
                    for r in read_fasta(p)]
        self.assertEqual(sorted(back), sorted(r.id for r in recs))


class TestLocalParallelRunner(unittest.TestCase):
    """Local `run` mode on a multi-GPU box: one process per GPU, pinned.

    These cover the inline path, where each worker builds its own MSAs, so
    they pin ``split_msa`` off; the two-phase path is covered by
    :class:`TestSplitMsaRunner`.
    """

    def jobs_for(self, **kw):
        kw.setdefault("external__colabfold__split_msa", False)
        seen = {}

        def fake(jobs, extra):
            seen["jobs"] = jobs
            seen["extra"] = extra
        config = FakeConfig(**kw)
        with tempfile.TemporaryDirectory() as tmp:
            inp, out = Path(tmp) / "in", Path(tmp) / "out"
            (inp / s007.SHARD_DIR).mkdir(parents=True)
            for name in ("complex", "palmcore"):
                for i in range(2):
                    # distinct ids: one record cannot belong to two shards
                    (inp / s007.SHARD_DIR / f"{name}.{i:02d}.fasta").write_text(
                        f">{name}{i}\nMKV\n")
            with mock.patch.object(s007, "require_tool"), \
                 mock.patch.object(s007, "_run_colabfold_jobs", fake):
                s007._colabfold_runner(config, None)(inp, out)
        return seen

    def test_each_shard_is_pinned_to_its_own_gpu(self):
        seen = self.jobs_for(external__colabfold__gpus=[4, 5])
        pins = {job[0].name: job[2] for job in seen["jobs"]}
        self.assertEqual(pins, {"complex.00.fasta": 4, "complex.01.fasta": 5,
                                "palmcore.00.fasta": 4, "palmcore.01.fasta": 5})

    def test_results_go_to_one_directory_per_set_and_shard(self):
        seen = self.jobs_for(external__colabfold__gpus=[4, 5])
        out = {job[0].name: job[1].parts[-2:] for job in seen["jobs"]}
        self.assertEqual(out["complex.01.fasta"], ("complex", "01"))
        self.assertEqual(out["palmcore.00.fasta"], ("palmcore", "00"))

    def test_colabfold_arguments_are_passed_through(self):
        seen = self.jobs_for(external__colabfold__gpus=[0, 1],
                             external__colabfold__args=["--num-models", "1"])
        self.assertEqual(seen["extra"], ["--num-models", "1"])

    def test_a_single_worker_still_folds_the_whole_file_sequentially(self):
        calls = []
        config = FakeConfig(external__colabfold__split_msa=False)
        with tempfile.TemporaryDirectory() as tmp:
            inp, out = Path(tmp) / "in", Path(tmp) / "out"
            (inp / s007.SHARD_DIR).mkdir(parents=True)
            for name in ("complex", "palmcore"):
                (inp / f"{name}.fasta").write_text(">a\nMKV\n")
                (inp / s007.SHARD_DIR / f"{name}.00.fasta").write_text(">a\nMKV\n")
            with mock.patch.object(s007, "require_tool"), \
                 mock.patch.object(s007, "run_cmd", lambda cmd, **kw: calls.append(cmd)):
                s007._colabfold_runner(config, None)(inp, out)
        used = [Path(c[-2]).name for c in calls]
        self.assertEqual(sorted(used), ["complex.fasta", "palmcore.fasta"])


class TestSplitMsaRunner(unittest.TestCase):
    """The two-phase path: build every MSA once, then fold from the a3m files."""

    RECORDS = {"complex": ["c0", "c1", "c2"], "palmcore": ["p0", "p1"]}

    def _inputs(self, tmp, with_msas=True):
        inp = Path(tmp) / "in"
        inp.mkdir(parents=True)
        for name, ids in self.RECORDS.items():
            (inp / f"{name}.fasta").write_text(
                "".join(f">{i}\nMKV\n" for i in ids))
            if with_msas:
                msa_dir = inp / s007.MSA_DIR / name
                msa_dir.mkdir(parents=True)
                for i in ids:
                    # the suffix ColabFold adds in env MSA mode
                    (msa_dir / f"{i}_env.a3m").write_text(f"#3\t1\n>{i}\nMKV\n")
        return inp

    def test_msa_pass_runs_once_over_the_missing_records_only(self):
        calls = []
        with tempfile.TemporaryDirectory() as tmp:
            inp = self._inputs(tmp, with_msas=False)
            # one record already has its alignment
            done = inp / s007.MSA_DIR / "complex"
            done.mkdir(parents=True)
            (done / "c0.a3m").write_text("#3\t1\n>c0\nMKV\n")
            with mock.patch.object(s007, "run_cmd",
                                   lambda cmd, **kw: calls.append(cmd)):
                try:
                    s007._build_msas(inp, FakeConfig())
                except Exception:
                    pass  # the fake run_cmd writes nothing, so the check trips
        self.assertTrue(all("--msa-only" in c for c in calls), calls)
        submitted = sorted(Path(c[-2]).name for c in calls)
        self.assertEqual(submitted, ["complex.fasta", "palmcore.fasta"])
        # c0 already had an alignment, so only c1 and c2 were resubmitted
        complex_fasta = [c for c in calls if Path(c[-2]).name == "complex.fasta"][0]
        text = Path(complex_fasta[-2]).read_text() if Path(complex_fasta[-2]).exists() else ""
        self.assertNotIn(">c0\n", text)

    def test_msa_args_go_to_the_msa_pass_not_the_fold(self):
        calls = []
        with tempfile.TemporaryDirectory() as tmp:
            inp = self._inputs(tmp, with_msas=False)
            config = FakeConfig(external__colabfold__msa_args=["--pair-mode", "paired"])
            with mock.patch.object(s007, "run_cmd", lambda cmd, **kw: calls.append(cmd)):
                try:
                    s007._build_msas(inp, config)
                except Exception:
                    pass
        self.assertTrue(calls)
        self.assertIn("--pair-mode", calls[0])
        self.assertIn("paired", calls[0])

    def test_shards_are_directories_of_a3m_named_after_the_record(self):
        with tempfile.TemporaryDirectory() as tmp:
            inp = self._inputs(tmp)
            records = {name: [s007.FastaRecord(i, "MKV") for i in ids]
                       for name, ids in self.RECORDS.items()}
            s007.write_msa_shard_plan(inp, records, 2)
            built = s007.link_msa_shards(inp)
            # every record is linked exactly once, and nowhere else
            linked = sorted(p.name for d, _, _ in built for p in d.iterdir())
            dirs = sorted(d.name for d, _, _ in built)
        expected = sorted(f"{i}.a3m" for ids in self.RECORDS.values() for i in ids)
        self.assertEqual(linked, expected)
        # shard directories are named <set>.<NN>, and empty ones are not made
        for name in dirs:
            model_set, _, index = name.rpartition(".")
            self.assertIn(model_set, self.RECORDS)
            self.assertRegex(index, r"^\d{2}$")

    def test_links_drop_the_colabfold_suffix_so_models_keep_the_record_id(self):
        with tempfile.TemporaryDirectory() as tmp:
            inp = self._inputs(tmp)
            records = {"complex": [s007.FastaRecord(i, "MKV")
                                   for i in self.RECORDS["complex"]]}
            s007.write_msa_shard_plan(inp, records, 1)
            built = s007.link_msa_shards(inp)
            linked = sorted(p.name for p in built[0][0].iterdir())
        # the files on disk were <id>_env.a3m; ColabFold must still name the
        # prediction <id>, because covers() looks for <id>_unrelaxed_*.pdb
        self.assertEqual(linked, ["c0.a3m", "c1.a3m", "c2.a3m"])

    def test_a_missing_alignment_is_an_error_not_a_silent_gap(self):
        with tempfile.TemporaryDirectory() as tmp:
            inp = self._inputs(tmp)
            (inp / s007.MSA_DIR / "complex" / "c1_env.a3m").unlink()
            records = {"complex": [s007.FastaRecord(i, "MKV")
                                   for i in self.RECORDS["complex"]]}
            s007.write_msa_shard_plan(inp, records, 1)
            with self.assertRaises(Exception) as ctx:
                s007.link_msa_shards(inp)
        self.assertIn("c1", str(ctx.exception))

    def test_finished_predictions_are_not_folded_again(self):
        seen = {}
        with tempfile.TemporaryDirectory() as tmp:
            inp = self._inputs(tmp)
            out = Path(tmp) / "out"
            (out / "complex" / "00").mkdir(parents=True)
            (out / "complex" / "00" / "c0.done.txt").write_text("")
            with mock.patch.object(s007, "require_tool"), \
                 mock.patch.object(s007, "_run_colabfold_jobs",
                                   lambda jobs, extra: seen.update(jobs=jobs)):
                s007._colabfold_runner(FakeConfig(), None)(inp, out)
            folded = sorted(p.name for d, _, _ in
                            [(j[0], None, None) for j in seen["jobs"]]
                            for p in d.iterdir())
        self.assertNotIn("c0.a3m", folded)
        self.assertIn("c1.a3m", folded)

    def test_the_fold_command_never_contains_msa_only(self):
        seen = {}
        with tempfile.TemporaryDirectory() as tmp:
            inp = self._inputs(tmp)
            out = Path(tmp) / "out"
            with mock.patch.object(s007, "require_tool"), \
                 mock.patch.object(s007, "_run_colabfold_jobs",
                                   lambda jobs, extra: seen.update(extra=extra)):
                s007._colabfold_runner(FakeConfig(), None)(inp, out)
        self.assertNotIn("--msa-only", seen["extra"])


class TestShardScriptMatchesPython(unittest.TestCase):
    """The shell script and link_msa_shards must lay out the same thing.

    The remote machine runs the script and this machine runs the Python, so a
    divergence would mean the two produce different shards from one plan.
    """

    def test_shell_and_python_agree(self):
        import subprocess
        records = {"complex": [s007.FastaRecord(i, "MKV") for i in ("c0", "c1", "c2")],
                   "palmcore": [s007.FastaRecord(i, "MKV") for i in ("p0", "p1")]}
        layouts = []
        for use_shell in (False, True):
            with tempfile.TemporaryDirectory() as tmp:
                inp = Path(tmp)
                for name, recs in records.items():
                    msa = inp / s007.MSA_DIR / name
                    msa.mkdir(parents=True)
                    for r in recs:
                        (msa / f"{r.id}_env.a3m").write_text(f"#3\t1\n>{r.id}\nMKV\n")
                s007.write_msa_shard_plan(inp, records, 2)
                script = s007.write_msa_shard_script(inp)
                if use_shell:
                    done = subprocess.run(["bash", str(script)], cwd=inp,
                                          capture_output=True, text=True)
                    self.assertEqual(done.returncode, 0, done.stderr)
                else:
                    s007.link_msa_shards(inp)
                root = inp / s007.MSA_SHARD_DIR
                layouts.append(sorted(
                    str(f.relative_to(root)) for f in root.rglob("*.a3m")))
        self.assertEqual(layouts[0], layouts[1])
        self.assertEqual(len(layouts[0]), 5)

    def test_shell_script_fails_loudly_on_a_missing_alignment(self):
        import subprocess
        records = {"complex": [s007.FastaRecord(i, "MKV") for i in ("c0", "c1")]}
        with tempfile.TemporaryDirectory() as tmp:
            inp = Path(tmp)
            msa = inp / s007.MSA_DIR / "complex"
            msa.mkdir(parents=True)
            (msa / "c0_env.a3m").write_text("#3\t1\n>c0\nMKV\n")
            s007.write_msa_shard_plan(inp, records, 1)
            script = s007.write_msa_shard_script(inp)
            done = subprocess.run(["bash", str(script)], cwd=inp,
                                  capture_output=True, text=True)
        self.assertNotEqual(done.returncode, 0)
        self.assertIn("c1", done.stderr)


class TestSplitMsaScripts(unittest.TestCase):
    """The commands handed to a machine that is not this one."""

    def test_setup_body_builds_both_sets_then_the_shards(self):
        body = s007._setup_body(FakeConfig())
        self.assertEqual(body.count("--msa-only"), 2)
        self.assertIn(s007.MSA_SHARD_SCRIPT, body)
        self.assertLess(body.index("--msa-only"), body.index(s007.MSA_SHARD_SCRIPT))

    def test_setup_body_is_empty_when_inline(self):
        self.assertEqual(
            s007._setup_body(FakeConfig(external__colabfold__split_msa=False)), "")

    def test_remote_body_folds_directories_when_split(self):
        body = s007._remote_body(FakeConfig())
        self.assertIn(s007.MSA_SHARD_DIR + "/complex.$n", body)
        self.assertNotIn(".fasta", body)

    def test_remote_body_keeps_fasta_shards_when_inline(self):
        body = s007._remote_body(FakeConfig(external__colabfold__split_msa=False))
        self.assertIn(s007.SHARD_DIR + "/complex.$n.fasta", body)


if __name__ == "__main__":
    unittest.main()


class TestShardedResultsAreStillAttributed(unittest.TestCase):
    """Sharding nests ColabFold output one level deeper; step 008 must not care."""

    def fpocket_tree(self, root: Path, layout):
        for relative, model in layout:
            out = root / relative / f"{model}_unrelaxed_rank_001_model_1_out"
            (out / "pockets").mkdir(parents=True)
            (out / "pockets" / "pocket1_atm.pdb").write_text(
                "ATOM      1  CA  ALA A  12      0.0  0.0  0.0\n"
                "ATOM      2  CA  GLY A  13      0.0  0.0  0.0\n")

    def test_models_under_shard_directories_keep_their_model_set(self):
        from virus_allostery.s008_parse_pockets import parse_fpocket_dir
        chain_map = {"BFF46955.1": {"model_set": "complex", "core_chain": "A"},
                     "u7564": {"model_set": "palmcore", "core_chain": "A"}}
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            self.fpocket_tree(root, [("complex/00", "BFF46955.1"),
                                     ("palmcore/02", "u7564")])
            rows = parse_fpocket_dir(root, chain_map)
        found = {r["model_id"]: r["model_set"] for r in rows}
        self.assertEqual(found, {"BFF46955.1": "complex", "u7564": "palmcore"})
        self.assertTrue(all(r["n_residues"] == 2 for r in rows))

    def test_the_unsharded_layout_still_works(self):
        from virus_allostery.s008_parse_pockets import parse_fpocket_dir
        chain_map = {"u7564": {"model_set": "palmcore", "core_chain": "A"}}
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            self.fpocket_tree(root, [("palmcore", "u7564")])
            rows = parse_fpocket_dir(root, chain_map)
        self.assertEqual([r["model_set"] for r in rows], ["palmcore"])


class TestModelIdFromFilename(unittest.TestCase):
    """ColabFold decorates the id; an NCBI accession carries a version dot."""

    KNOWN = ["BFF46955.1", "YP_009725307.1", "u7564", "u944", "u9442"]

    def match(self, name):
        from virus_allostery.s008_parse_pockets import model_id_from_filename
        return model_id_from_filename(name, self.KNOWN)

    def test_a_dotted_accession_is_matched(self):
        """The version dot is not a file extension."""
        self.assertEqual(
            self.match("BFF46955.1_unrelaxed_rank_001_alphafold2_ptm_model_1_seed_000"),
            "BFF46955.1")
        self.assertEqual(
            self.match("YP_009725307.1_unrelaxed_rank_001_alphafold2_multimer_v3_seed_000"),
            "YP_009725307.1")

    def test_a_dotted_accession_is_matched_with_the_pdb_extension_too(self):
        self.assertEqual(self.match("BFF46955.1_unrelaxed_rank_001_model_1.pdb"),
                         "BFF46955.1")

    def test_an_undotted_palmcore_id_still_matches(self):
        self.assertEqual(self.match("u7564_unrelaxed_rank_001_model_1_seed_000"), "u7564")

    def test_the_longest_matching_id_wins(self):
        """u944 and u9442 both prefix the name; the specific one is right."""
        self.assertEqual(self.match("u9442_unrelaxed_rank_001_model_1"), "u9442")

    def test_an_unknown_name_matches_nothing(self):
        self.assertIsNone(self.match("somethingelse_unrelaxed_rank_001"))


class TestSelectStructures(unittest.TestCase):
    """ColabFold writes five models per sequence; the thresholds assume one."""

    def paths(self, *names):
        return [Path("/out") / n for n in names]

    def five_models(self, model):
        return self.paths(*[f"{model}_unrelaxed_rank_{i:03d}_alphafold2_ptm_"
                            f"model_{i}_seed_000.pdb" for i in range(1, 6)])

    def select(self, pdbs, keep="rank_001"):
        from virus_allostery.s008_parse_pockets import select_structures
        return [p.name for p in select_structures(pdbs, keep)]

    def test_only_the_top_ranked_model_of_each_sequence_is_kept(self):
        pdbs = self.five_models("BFF46955.1") + self.five_models("u7564")
        kept = self.select(pdbs)
        self.assertEqual(len(kept), 2)
        self.assertTrue(all("_rank_001_" in n for n in kept), kept)

    def test_all_keeps_every_model(self):
        pdbs = self.five_models("BFF46955.1")
        self.assertEqual(len(self.select(pdbs, "all")), 5)

    def test_a_relaxed_and_an_unrelaxed_copy_are_not_counted_twice(self):
        """--amber writes both; they are the same prediction."""
        pdbs = self.paths("u944_unrelaxed_rank_001_model_1_seed_000.pdb",
                          "u944_relaxed_rank_001_model_1_seed_000.pdb")
        kept = self.select(pdbs)
        self.assertEqual(kept, ["u944_relaxed_rank_001_model_1_seed_000.pdb"])

    def test_a_dotted_accession_groups_correctly(self):
        kept = self.select(self.five_models("YP_009725307.1"))
        self.assertEqual(len(kept), 1)
        self.assertTrue(kept[0].startswith("YP_009725307.1_"))

    def test_sharded_directories_do_not_split_a_sequence(self):
        from virus_allostery.s008_parse_pockets import select_structures
        pdbs = [Path("/out/complex/00") / p.name for p in self.five_models("u7564")]
        self.assertEqual(len(select_structures(pdbs)), 1)

    def test_a_structure_with_no_rank_in_its_name_is_kept(self):
        self.assertEqual(self.select(self.paths("handmade.pdb")), ["handmade.pdb"])

    def test_an_unknown_setting_is_an_error(self):
        from virus_allostery.errors import ValidationError
        with self.assertRaises(ValidationError):
            self.select(self.paths("a.pdb"), "best")


class TestFpocketInvocation(unittest.TestCase):
    """fpocket takes SIGTRAP on a path over ~170 characters, so keep it short."""

    def invoke(self):
        from virus_allostery import s008_parse_pockets as s008
        calls = []
        with tempfile.TemporaryDirectory() as tmp:
            inp, out = Path(tmp) / "in", Path(tmp) / "out"
            inp.mkdir(); out.mkdir()
            pdb = inp / "ABV64756.2_unrelaxed_rank_001_model_3_seed_000.pdb"
            pdb.write_text("ATOM\n")
            with mock.patch.object(s008, "require_tool"), \
                 mock.patch.object(s008, "run_cmd",
                                   lambda cmd, **kw: calls.append((cmd, kw))):
                s008._fpocket_runner(FakeConfig(), [pdb])(inp, out)
        return calls, out

    def test_fpocket_is_given_a_bare_filename_from_its_own_directory(self):
        calls, _ = self.invoke()
        (cmd, kw), = calls
        self.assertEqual(cmd[:2], ["fpocket", "-f"])
        self.assertEqual(cmd[2], "ABV64756.2_unrelaxed_rank_001_model_3_seed_000.pdb")
        self.assertNotIn("/", cmd[2], "a long path is what crashes fpocket")
        self.assertIsNotNone(kw.get("cwd"), "without cwd the bare name resolves nowhere")

    def test_the_argument_stays_short_however_deep_the_project_is(self):
        calls, _ = self.invoke()
        (cmd, _kw), = calls
        self.assertLess(len(cmd[2]), 170)


class TestCoreChainLabel(unittest.TestCase):
    """Residue labels must name the chain the polymerase is actually on."""

    class Paths:
        def __init__(self, root):
            self.root = Path(root)

        def step_dir(self, n, create=True):
            d = self.root / f"s{n:03d}"
            if create:
                d.mkdir(parents=True, exist_ok=True)
            return d

    def chain_map(self, rows):
        from virus_allostery.s011_conserved import core_chain
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        paths = self.Paths(tmp.name)
        d = paths.step_dir(7)
        header = "model_set\tmodel_id\tn_chains\tchain_order\tcore_chain\n"
        body = "".join(f"{s}\t{i}\t1\tA=core\t{c}\n" for s, i, c in rows)
        (d / "chain_map.tsv").write_text(header + body)
        return core_chain(paths)

    def test_a_monomeric_family_is_chain_a(self):
        self.assertEqual(self.chain_map([("complex", "ABV64756.2", "A"),
                                         ("palmcore", "u7564", "A")]), "A")

    def test_a_four_chain_coronavirus_complex_is_chain_d(self):
        self.assertEqual(self.chain_map([("complex", "YP_009725307.1", "D")]), "D")

    def test_the_palmcore_rows_do_not_decide_the_polymerase_chain(self):
        self.assertEqual(self.chain_map([("complex", "x", "D"),
                                         ("palmcore", "u1", "A")]), "D")

    def test_a_missing_chain_map_falls_back_to_a(self):
        from virus_allostery.s011_conserved import core_chain
        with tempfile.TemporaryDirectory() as tmp:
            self.assertEqual(core_chain(self.Paths(tmp)), "A")

    def test_disagreeing_models_warn_rather_than_guess(self):
        with self.assertLogs("virus_allostery.s011_conserved", "WARNING"):
            self.assertEqual(self.chain_map([("complex", "a", "A"),
                                             ("complex", "b", "D")]), "A")


class TestResidueRangeChain(unittest.TestCase):
    """The range and the residue list beside it must name the same chain."""

    def range_for(self, labels):
        from virus_allostery.s012_rank_pockets import score_cluster
        cluster = [{"rdrp_residue": l, "resnum": l.rsplit("_", 1)[1], "amino_acid": "A",
                    "rdrp_pocket_pct": "40", "palmcore_pocket_pct": "20",
                    "avg_seq_conservation": "95"} for l in labels]
        return score_cluster(cluster, {"avg_rdrp": 1, "avg_palm": 2, "avg_cons": 1})

    def test_a_monomeric_family_reports_chain_a(self):
        out = self.range_for(["A_165", "A_166", "A_168"])
        self.assertEqual(out["residue_range"], "A_165-A_168")

    def test_a_coronavirus_complex_still_reports_chain_d(self):
        out = self.range_for(["D_676", "D_690"])
        self.assertEqual(out["residue_range"], "D_676-D_690")

    def test_the_range_matches_the_residue_list(self):
        from virus_allostery.s012_rank_pockets import score_cluster
        labels = ["A_113", "A_127"]
        cluster = [{"rdrp_residue": l, "resnum": l.rsplit("_", 1)[1], "amino_acid": "A",
                    "rdrp_pocket_pct": "40", "palmcore_pocket_pct": "20",
                    "avg_seq_conservation": "95"} for l in labels]
        out = score_cluster(cluster, {"avg_rdrp": 1, "avg_palm": 2, "avg_cons": 1})
        self.assertEqual(out["residue_range"].split("-")[0].split("_")[0],
                         out["residues"].split()[0].split("_")[0])


class TestCrossSetBalance(unittest.TestCase):
    """The two model sets must be balanced together, not one at a time."""

    def setUp(self):
        from virus_allostery.util import balanced_shards_by_set
        self.split = balanced_shards_by_set

    def influenza_like(self):
        """6 complexes of ~2,200 aa and 279 palmcores of ~380 aa, as a real run."""
        return {
            "complex": [FastaRecord(id=f"c{i}", seq="A" * 2232) for i in range(6)],
            "palmcore": [FastaRecord(id=f"p{i}", seq="A" * 380) for i in range(279)],
        }

    def cost(self, shards, worker):
        return sum(len(r.seq) ** 2
                   for per_set in shards.values()
                   for r in per_set[worker])

    def test_every_record_lands_in_exactly_one_shard_of_its_own_set(self):
        shards = self.split(self.influenza_like(), 4)
        for name, records_in in self.influenza_like().items():
            flat = [r.id for shard in shards[name] for r in shard]
            self.assertEqual(sorted(flat), sorted(r.id for r in records_in))
            self.assertEqual(len(flat), len(set(flat)))

    def test_a_worker_holding_two_complexes_gets_fewer_palmcores(self):
        shards = self.split(self.influenza_like(), 4)
        by_worker = [(len(shards["complex"][w]), len(shards["palmcore"][w]))
                     for w in range(4)]
        heavy = [p for c, p in by_worker if c == 2]
        light = [p for c, p in by_worker if c == 1]
        self.assertTrue(heavy and light, f"expected a 2/2/1/1 split, got {by_worker}")
        self.assertLess(max(heavy), min(light))

    def test_total_cost_is_balanced_within_one_complex(self):
        """What the old per-set split got wrong: totals, not per-set counts."""
        shards = self.split(self.influenza_like(), 4)
        costs = [self.cost(shards, w) for w in range(4)]
        self.assertLess(max(costs) - min(costs), 2232 ** 2)

    def test_beats_balancing_each_set_separately(self):
        sets = self.influenza_like()
        joint = [self.cost(self.split(sets, 4), w) for w in range(4)]
        apart = [0] * 4
        for records_in in sets.values():
            for w, shard in enumerate(balanced_shards(records_in, 4)):
                apart[w] += sum(len(r.seq) ** 2 for r in shard)
        self.assertLess(max(joint), max(apart))

    def test_shard_i_exists_for_every_set_even_when_empty(self):
        shards = self.split({"complex": records(2000), "palmcore": records(*[380] * 9)}, 4)
        self.assertEqual(len(shards["complex"]), 4)
        self.assertEqual(sum(len(s) for s in shards["complex"]), 1)

    def test_zero_shards_is_an_error(self):
        with self.assertRaises(ValueError):
            self.split({"complex": records(10)}, 0)


class TestFinishedPredictions(unittest.TestCase):
    """A resumed run must not refold what is already on disk."""

    def test_markers_are_found_across_every_worker_directory(self):
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp)
            (out / "palmcore" / "00").mkdir(parents=True)
            (out / "palmcore" / "02").mkdir(parents=True)
            (out / "palmcore" / "00" / "AVM87635.1.done.txt").touch()
            (out / "palmcore" / "02" / "QCF29600.1.done.txt").touch()
            found = s007.finished_predictions(out)
            self.assertEqual(found, {"AVM87635.1", "QCF29600.1"})

    def test_the_version_dot_of_an_accession_survives(self):
        """``Path.stem`` would turn 'BFF46955.1' into 'BFF46955'."""
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp)
            out.mkdir(exist_ok=True)
            (out / "BFF46955.1.done.txt").touch()
            self.assertEqual(s007.finished_predictions(out), {"BFF46955.1"})

    def test_a_missing_directory_is_simply_nothing_done(self):
        with tempfile.TemporaryDirectory() as tmp:
            self.assertEqual(s007.finished_predictions(Path(tmp) / "nope"), set())


class TestColabfoldCompleteness(unittest.TestCase):
    """The bug that let a half-folded run count as finished."""

    def setUp(self):
        from virus_allostery.external import covers
        self.covers = covers
        self.templates = ("{id}.done.txt", "{id}_unrelaxed_rank_001*.pdb")

    def test_a_partial_run_is_not_complete(self):
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp)
            (out / "a.done.txt").touch()
            check = self.covers(["a", "b", "c"], self.templates)
            ok, reason = check(out)
            self.assertFalse(ok)
            self.assertIn("2 of 3", reason)
            self.assertIn("b", reason)

    def test_a_full_run_is_complete(self):
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp)
            for name in ("a", "b", "c"):
                (out / f"{name}.done.txt").touch()
            ok, _ = self.covers(["a", "b", "c"], self.templates)(out)
            self.assertTrue(ok)

    def test_imported_results_without_done_markers_still_count(self):
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp)
            (out / "a_unrelaxed_rank_001_model_3_seed_000.pdb").touch()
            ok, _ = self.covers(["a"], self.templates)(out)
            self.assertTrue(ok)

    def test_a_missing_directory_is_not_complete(self):
        ok, reason = self.covers(["a"], self.templates)(Path("/nonexistent-xyz"))
        self.assertFalse(ok)
        self.assertIn("does not exist", reason)


class TestResumeRebalances(unittest.TestCase):
    """On a resumed run the work that is LEFT must be spread evenly."""

    def build(self, tmp, done_ids):
        """A run part-way through: 6 complexes folded, 109 of 279 palmcores."""
        shards = Path(tmp) / "in" / s007.SHARD_DIR
        shards.mkdir(parents=True)
        sets = {
            "complex": [FastaRecord(id=f"c{i}", seq="A" * 2232) for i in range(6)],
            "palmcore": [FastaRecord(id=f"p{i}", seq="A" * 380) for i in range(279)],
        }
        from virus_allostery.util import balanced_shards_by_set, write_fasta
        for name, per_worker in balanced_shards_by_set(sets, 4).items():
            for index, shard in enumerate(per_worker):
                write_fasta(shards / f"{name}.{index:02d}.fasta", shard)
        out = Path(tmp) / "out"
        out.mkdir()
        for ident in done_ids:
            (out / f"{ident}.done.txt").touch()
        return Path(tmp) / "in", out

    def test_remaining_work_is_split_evenly_not_inherited_from_the_old_split(self):
        done = [f"c{i}" for i in range(6)] + [f"p{i}" for i in range(109)]
        with tempfile.TemporaryDirectory() as tmp:
            input_dir, out = self.build(tmp, done)
            jobs, skipped = s007._remaining_jobs(input_dir, out, 4, [0, 1, 2, 3])
            self.assertEqual(skipped, 115)
            counts = sorted(len(read_fasta(f)) for f, _, _ in jobs)
            self.assertEqual(sum(counts), 170)
            # Trimming the old split gave 24/29/55/62; an even split is 42/43.
            self.assertLessEqual(max(counts) - min(counts), 1)

    def test_nothing_left_means_no_jobs(self):
        done = [f"c{i}" for i in range(6)] + [f"p{i}" for i in range(279)]
        with tempfile.TemporaryDirectory() as tmp:
            input_dir, out = self.build(tmp, done)
            jobs, skipped = s007._remaining_jobs(input_dir, out, 4, [0, 1, 2, 3])
            self.assertEqual(jobs, [])
            self.assertEqual(skipped, 285)

    def test_a_fresh_run_folds_everything(self):
        with tempfile.TemporaryDirectory() as tmp:
            input_dir, out = self.build(tmp, [])
            jobs, skipped = s007._remaining_jobs(input_dir, out, 4, [0, 1, 2, 3])
            self.assertEqual(skipped, 0)
            self.assertEqual(sum(len(read_fasta(f)) for f, _, _ in jobs), 285)

    def test_trimmed_shards_are_not_mistaken_for_shards_on_the_next_pass(self):
        done = [f"c{i}" for i in range(6)]
        with tempfile.TemporaryDirectory() as tmp:
            input_dir, out = self.build(tmp, done)
            s007._remaining_jobs(input_dir, out, 4, [0, 1, 2, 3])
            again, skipped = s007._remaining_jobs(input_dir, out, 4, [0, 1, 2, 3])
            self.assertEqual(skipped, 6)
            self.assertEqual(sum(len(read_fasta(f)) for f, _, _ in again), 279)

    def test_each_shard_keeps_its_own_gpu_and_output_directory(self):
        with tempfile.TemporaryDirectory() as tmp:
            input_dir, out = self.build(tmp, [])
            jobs, _ = s007._remaining_jobs(input_dir, out, 4, [5, 6, 7, 8])
            for fasta, target, gpu in jobs:
                index = int(fasta.stem.split(".")[1])
                self.assertEqual(gpu, [5, 6, 7, 8][index])
                self.assertEqual(target.name, f"{index:02d}")
                self.assertEqual(target.parent.name, fasta.stem.split(".")[0])



class TestWorkerCountChange(unittest.TestCase):
    """Re-running with fewer workers must not fold anything twice.

    ``write_shards`` names a shard after the worker that folds it, so a run
    with four workers leaves ``complex.02`` and ``complex.03`` behind when the
    next one asks for two.  ``_remaining_jobs`` globs the whole directory, so
    those records were read a second time: --workers 2 after --workers 4 gave
    both workers the same three complexes to fold.
    """

    SETS = {
        "complex": [FastaRecord(id=f"c{i}", seq="A" * 2232) for i in range(5)],
        "palmcore": [FastaRecord(id=f"p{i}", seq="A" * 380) for i in range(40)],
    }

    def shard_dir(self, tmp):
        return Path(tmp) / "in" / s007.SHARD_DIR

    def test_a_smaller_split_replaces_the_larger_one(self):
        with tempfile.TemporaryDirectory() as tmp:
            s007.write_shards(Path(tmp) / "in", self.SETS, 4)
            self.assertEqual(
                sorted(p.name for p in self.shard_dir(tmp).glob("complex.*.fasta")),
                ["complex.00.fasta", "complex.01.fasta",
                 "complex.02.fasta", "complex.03.fasta"])
            s007.write_shards(Path(tmp) / "in", self.SETS, 2)
            self.assertEqual(
                sorted(p.name for p in self.shard_dir(tmp).glob("complex.*.fasta")),
                ["complex.00.fasta", "complex.01.fasta"],
                "shards 02 and 03 are from the old split and must not survive")

    def test_every_record_is_still_present_after_the_change(self):
        with tempfile.TemporaryDirectory() as tmp:
            s007.write_shards(Path(tmp) / "in", self.SETS, 4)
            s007.write_shards(Path(tmp) / "in", self.SETS, 2)
            ids = [r.id for f in sorted(self.shard_dir(tmp).glob("*.fasta"))
                   for r in read_fasta(f)]
            self.assertEqual(len(ids), 45)
            self.assertEqual(len(set(ids)), 45)

    def test_a_stale_shard_does_not_make_a_record_fold_twice(self):
        """Belt and braces: a leftover from any other source is ignored too."""
        with tempfile.TemporaryDirectory() as tmp:
            s007.write_shards(Path(tmp) / "in", self.SETS, 2)
            # put a shard from an older, wider split back by hand
            from virus_allostery.util import write_fasta
            write_fasta(self.shard_dir(tmp) / "complex.03.fasta",
                        self.SETS["complex"][:3])
            out = Path(tmp) / "out"
            out.mkdir()
            jobs, skipped = s007._remaining_jobs(Path(tmp) / "in", out, 2, [0, 1])
            folded = [r.id for f, _, _ in jobs for r in read_fasta(f)]
            self.assertEqual(skipped, 0)
            self.assertEqual(sorted(folded), sorted({r.id for r in self.SETS["complex"]}
                                                    | {r.id for r in self.SETS["palmcore"]}))
            self.assertEqual(len(folded), len(set(folded)), "nothing folded twice")

    def test_todo_shards_from_the_previous_run_are_cleared(self):
        with tempfile.TemporaryDirectory() as tmp:
            s007.write_shards(Path(tmp) / "in", self.SETS, 4)
            out = Path(tmp) / "out"
            out.mkdir()
            s007._remaining_jobs(Path(tmp) / "in", out, 4, [0, 1, 2, 3])
            todo = self.shard_dir(tmp) / s007.TODO_DIR
            self.assertEqual(len(list(todo.glob("complex.*.fasta"))), 4)
            for ident in (r.id for r in self.SETS["complex"][:4]):
                (out / f"{ident}.done.txt").touch()
            s007._remaining_jobs(Path(tmp) / "in", out, 1, [0])
            self.assertEqual(
                sorted(p.name for p in todo.glob("complex.*.fasta")),
                ["complex.00.fasta"],
                "todo shards from the four-worker pass must not survive")


class TestDetectorCompleteness(unittest.TestCase):
    """fpocket and P2Rank had the same 'any output means finished' gate."""

    def setUp(self):
        from virus_allostery.external import covers
        self.covers = covers
        self.names = [f"{i}_unrelaxed_rank_001_model_3_seed_000.pdb"
                      for i in ("CAC19698.1", "QTJ15472.1", "u5885")]

    def test_fpocket_one_result_is_not_all_of_them(self):
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp)
            (out / f"{Path(self.names[0]).stem}_out").mkdir()
            check = self.covers([Path(n).stem for n in self.names],
                                ("{id}_out",), directories=True, label="fpocket result")
            ok, reason = check(out)
            self.assertFalse(ok)
            self.assertIn("2 of 3", reason)

    def test_fpocket_every_result_present(self):
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp)
            for name in self.names:
                (out / f"{Path(name).stem}_out").mkdir()
            ok, _ = self.covers([Path(n).stem for n in self.names],
                                ("{id}_out",), directories=True)(out)
            self.assertTrue(ok)

    def test_fpocket_does_not_accept_a_file_where_a_directory_is_required(self):
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp)
            for name in self.names:
                (out / f"{Path(name).stem}_out").touch()
            ok, _ = self.covers([Path(n).stem for n in self.names],
                                ("{id}_out",), directories=True)(out)
            self.assertFalse(ok)

    def test_p2rank_uses_the_name_including_the_pdb_suffix(self):
        """P2Rank writes '<file>.pdb_predictions.csv', suffix and all."""
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp)
            for name in self.names:
                (out / f"{name}_predictions.csv").touch()
            ok, _ = self.covers(self.names, ("{id}_predictions.csv",))(out)
            self.assertTrue(ok)

    def test_p2rank_partial_run_is_caught(self):
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp)
            (out / f"{self.names[0]}_predictions.csv").touch()
            ok, reason = self.covers(self.names, ("{id}_predictions.csv",),
                                     label="p2rank result")(out)
            self.assertFalse(ok)
            self.assertIn("p2rank result", reason)


class TestFrustrationTableCompleteness(unittest.TestCase):
    """FrustrAI-Seq writes one table, so the check has to read it."""

    def setUp(self):
        from virus_allostery.external import table_covers
        self.table_covers = table_covers

    def write(self, directory, ids, name="frustration.csv"):
        rows = ["id,residue,index"]
        for ident in ids:
            rows += [f"{ident},M,0.1", f"{ident},K,0.2"]
        (directory / name).write_text("\n".join(rows) + "\n")

    def test_a_truncated_table_is_not_complete(self):
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp)
            self.write(out, ["u1", "u2"])
            ok, reason = self.table_covers(["u1", "u2", "u3"], "frustration.csv",
                                           label="palmcore")(out)
            self.assertFalse(ok)
            self.assertIn("u3", reason)
            self.assertIn("palmcore", reason)

    def test_a_full_table_is_complete(self):
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp)
            self.write(out, ["u1", "u2", "u3"])
            ok, _ = self.table_covers(["u1", "u2", "u3"], "frustration.csv")(out)
            self.assertTrue(ok)

    def test_some_other_csv_does_not_count(self):
        """The old check was has_files('*.csv', minimum=1)."""
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp)
            self.write(out, ["u1"], name="something_else.csv")
            ok, reason = self.table_covers(["u1"], "frustration.csv")(out)
            self.assertFalse(ok)
            self.assertIn("missing", reason)

    def test_a_missing_directory_is_not_complete(self):
        ok, reason = self.table_covers(["u1"], "frustration.csv")(Path("/nonexistent-xyz"))
        self.assertFalse(ok)
        self.assertIn("does not exist", reason)
