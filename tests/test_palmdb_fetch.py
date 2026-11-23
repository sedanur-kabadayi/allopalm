"""Streaming a family's palmcores out of the PalmDB release tarball.

The archive is synthetic but laid out like the real one (checked by listing the
live file): a ``label_sotu.tsv`` under ``final/``, and the sequences in
``<release>/palmcore/<source>.palmcore.faa``.
"""

from __future__ import annotations

import io
import tarfile
import tempfile
import unittest
from pathlib import Path

from . import _path  # noqa: F401

from virus_allostery.errors import ValidationError
from virus_allostery.palmdb_fetch import (PALMCORE_MEMBER, CountingReader,
                                          stream_palmcores, wanted_accessions)


def build_tar(members) -> bytes:
    """``members``: {path: text}; returns a .tar.gz as bytes."""
    buffer = io.BytesIO()
    with tarfile.open(fileobj=buffer, mode="w:gz") as tar:
        for path, text in members.items():
            data = text.encode()
            info = tarfile.TarInfo(path)
            info.size = len(data)
            tar.addfile(info, io.BytesIO(data))
    return buffer.getvalue()


MEMBERS = {
    "./2023-04-24/final/label_sotu.tsv": "x\ty\n",
    "./2023-04-24/palmcore/wolf2018.palmcore.faa":
        ">wolf2018.A desc\nMKTAY\nIAKQR\n>wolf2018.B\nGGGG\n",
    "./2023-04-24/palmcore/edgar2023.palmcore.faa":
        ">edgar2023.C\nAAAA\n>edgar2023.D\nCCCC\nDDDD\n>edgar2023.E\nEEEE\n",
    "./2023-04-24/sotus.palmprint.faa": ">edgar2023.C\nSHOULDNOTBEREAD\n",
}


class TestStreaming(unittest.TestCase):
    def run_stream(self, wanted, members=MEMBERS, **kw):
        return stream_palmcores(io.BytesIO(build_tar(members)), wanted, **kw)

    def test_finds_wanted_records_across_members(self):
        found, scanned = self.run_stream(["wolf2018.B", "edgar2023.D"])
        self.assertEqual(found, {"wolf2018.B": "GGGG", "edgar2023.D": "CCCCDDDD"})
        self.assertEqual(len(scanned), 2)

    def test_multiline_sequences_are_joined_and_descriptions_ignored(self):
        found, _ = self.run_stream(["wolf2018.A"])
        self.assertEqual(found["wolf2018.A"], "MKTAYIAKQR")

    def test_only_palmcore_members_are_read(self):
        found, scanned = self.run_stream(["edgar2023.C", "edgar2023.E"])
        self.assertEqual(found["edgar2023.C"], "AAAA")
        self.assertTrue(all("palmcore/" in name for name in scanned))

    def test_stops_once_everything_is_found(self):
        _, scanned = self.run_stream(["wolf2018.A"])
        self.assertEqual([n.rsplit("/", 1)[-1] for n in scanned],
                         ["wolf2018.palmcore.faa"])

    def test_unknown_ids_are_simply_absent(self):
        found, scanned = self.run_stream(["wolf2018.A", "nope"])
        self.assertEqual(set(found), {"wolf2018.A"})
        self.assertEqual(len(scanned), 2)       # had to read to the end

    def test_a_substring_of_an_id_is_not_a_match(self):
        found, _ = self.run_stream(["wolf2018"])
        self.assertEqual(found, {})

    def test_nothing_requested_is_an_error(self):
        with self.assertRaises(ValidationError):
            self.run_stream([])

    def test_progress_callback_reports_each_member(self):
        seen = []
        self.run_stream(["wolf2018.A", "edgar2023.E"],
                        progress=lambda name, new, total: seen.append((name, new, total)))
        self.assertEqual([(n.rsplit("/", 1)[-1], new, total) for n, new, total in seen],
                         [("wolf2018.palmcore.faa", 1, 1), ("edgar2023.palmcore.faa", 1, 2)])

    def test_member_pattern_matches_the_real_layout(self):
        for name in ("./2023-04-24/palmcore/edgar2023.palmcore.faa",
                     "2023-04-24/palmcore/wolf2018.palmcore.faa"):
            self.assertTrue(PALMCORE_MEMBER.search(name), name)
        for name in ("./2023-04-24/final/sotus.palmprint.faa",
                     "./2021-03-14/serratus.fa", "./2023-04-24/palmcore/"):
            self.assertFalse(PALMCORE_MEMBER.search(name), name)

    def test_counting_reader_counts_and_reports(self):
        calls = []
        reader = CountingReader(io.BytesIO(b"x" * 1000), calls.append, every=300)
        while reader.read(100):
            pass
        self.assertEqual(reader.count, 1000)
        self.assertEqual(len(calls), 3)


class TestWantedAccessions(unittest.TestCase):
    def test_uses_step_001s_first_occurrence_rule(self):
        class Cfg:
            def __init__(self, label, ids):
                self.v = {"taxon.palmdb_filter.label_sotu_tsv": label,
                          "taxon.palmdb_filter.sotu_ids_file": ids}
            def get(self, key, default=None):
                return self.v.get(key, default)
            def require(self, key):
                return self.v[key]

        class Paths:
            def resolve(self, p):
                return Path(p)

        with tempfile.TemporaryDirectory() as tmp:
            label = Path(tmp) / "label.tsv"
            label.write_text("accA\tu1\naccB\tu1\naccC\tu2\naccD\tu9\n")
            ids = Path(tmp) / "ids.txt"
            ids.write_text("u1\nu2\nu3\n")
            reps, absent = wanted_accessions(Cfg(str(label), str(ids)), Paths())
        self.assertEqual(reps, {"u1": "accA", "u2": "accC"})
        self.assertEqual(absent, ["u3"])

    def test_a_missing_label_file_says_how_to_get_it(self):
        class Cfg:
            def require(self, key):
                return "/nonexistent/label.tsv"
        class Paths:
            def resolve(self, p):
                return Path(p)
        with self.assertRaises(ValidationError) as ctx:
            wanted_accessions(Cfg(), Paths())
        self.assertIn("fetch_palmdb.py", str(ctx.exception))


if __name__ == "__main__":
    unittest.main()
