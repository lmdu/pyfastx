import gc
import gzip
import os
import sys
import tempfile
import unittest
from pathlib import Path

import pyfastx


class KeysLifetimeTest(unittest.TestCase):
    @staticmethod
    def _inputs(directory):
        for suffix, cls, text in [
            (".fa", pyfastx.Fasta, ">a\nACGT\n>b\nTGCA\n"),
            (".fq", pyfastx.Fastq, "@a\nACGT\n+\n!!!!\n@b\nTGCA\n+\n!!!!\n"),
        ]:
            for compressed in (False, True):
                path = Path(directory) / ("test" + suffix + (".gz" if compressed else ""))
                if compressed:
                    with gzip.open(path, "wt") as fh:
                        fh.write(text)
                else:
                    path.write_text(text)
                yield cls, str(path)

    def test_keys_own_and_release_parent(self):
        with tempfile.TemporaryDirectory() as directory:
            for cls, path in self._inputs(directory):
                with self.subTest(path=path):
                    parent = cls(path)
                    refs = sys.getrefcount(parent)
                    first = parent.keys()
                    second = parent.keys()
                    refs_with_keys = sys.getrefcount(parent)
                    del first
                    refs_after_one = sys.getrefcount(parent)
                    del second
                    self.assertEqual(sys.getrefcount(parent), refs)
                    self.assertEqual(refs_with_keys, refs + 2)
                    self.assertEqual(refs_after_one, refs + 1)

    def test_keys_work_after_parent_is_deleted(self):
        with tempfile.TemporaryDirectory() as directory:
            for cls, path in self._inputs(directory):
                with self.subTest(path=path):
                    keys = cls(path).keys()
                    self.assertEqual(len(keys), 2)
                    self.assertEqual(keys[0], "a")
                    self.assertIn("b", keys)
                    self.assertNotIn("c", keys)
                    self.assertEqual(list(keys), ["a", "b"])
                    self.assertEqual(list(keys), ["a", "b"])
                    del keys

    @unittest.skipUnless(os.path.isdir("/proc/self/fd"), "requires procfs file descriptors")
    def test_index_handle_closed_after_last_keys_object(self):
        def open_index_handles(path):
            target = os.path.realpath(path + ".fxi")
            return sum(
                os.path.realpath("/proc/self/fd/" + fd) == target
                for fd in os.listdir("/proc/self/fd")
            )

        with tempfile.TemporaryDirectory() as directory:
            for cls, path in self._inputs(directory):
                with self.subTest(path=path):
                    parent = cls(path)
                    first = parent.keys()
                    second = parent.keys()
                    del parent
                    self.assertEqual(open_index_handles(path), 1)
                    self.assertEqual(list(first), ["a", "b"])
                    del first
                    self.assertEqual(open_index_handles(path), 1)
                    self.assertEqual(list(second), ["a", "b"])
                    del second
                    gc.collect()
                    self.assertEqual(open_index_handles(path), 0)
