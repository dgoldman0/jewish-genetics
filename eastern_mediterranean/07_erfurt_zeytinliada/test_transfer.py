"""Offline tests for the archive transfer rules. No calls to ENA."""
import hashlib
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch
from types import SimpleNamespace

import prepare


class TransferTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        work = Path(tmp.name)
        self.enterContext(patch.object(prepare,"WORK",work))
        self.enterContext(patch.object(prepare.time,"sleep"))
        self.proc = self.enterContext(patch.object(prepare.subprocess,"run"))
        self.payload = b"example payload"
        self.row = dict(url="https://ftp.sra.ebi.ac.uk/vol1/run/example.bam",
                        size_bytes=len(self.payload),md5=hashlib.md5(self.payload).hexdigest())
        self.final,self.part,self.state = [work/("example.bam"+k) for k in ("",".part",".part.aria2")]

    def test_resume_after_interruption(self):
        def stop(cmd,check):
            self.assertEqual(cmd[1:5],["-x","4","-s","4"])
            self.assertIn("--continue=true",cmd)
            self.assertEqual(cmd[-1],self.row["url"].replace("https:","http:"))
            self.part.write_bytes(self.payload[:5])
            self.state.write_bytes(b"progress")
            raise KeyboardInterrupt
        self.proc.side_effect = stop
        with self.assertRaises(KeyboardInterrupt):
            prepare.transfer(self.row)
        def finish(cmd,check):
            self.assertEqual(self.part.read_bytes(),self.payload[:5])
            self.assertEqual(self.state.read_bytes(),b"progress")
            self.part.write_bytes(self.payload)
            self.state.unlink()
            return SimpleNamespace(returncode=0)
        self.proc.side_effect = finish
        r = prepare.transfer(self.row)
        self.assertEqual(r["sha256"],hashlib.sha256(self.payload).hexdigest())
        self.assertEqual(self.final.read_bytes(),self.payload)
        self.assertEqual(prepare.transfer(self.row),r)
        self.assertEqual(self.proc.call_count,2)

    def test_control_survives_apparent_success(self):
        self.part.write_bytes(self.payload)
        self.state.write_bytes(b"progress")
        self.proc.return_value = SimpleNamespace(returncode=0)
        with self.assertRaises(RuntimeError):
            prepare.transfer(self.row)
        self.assertEqual(self.proc.call_count,12)
        self.assertTrue(self.part.exists() and self.state.exists() and not self.final.exists())

    def test_failed_process_cannot_promote(self):
        self.part.write_bytes(self.payload)
        self.proc.return_value = SimpleNamespace(returncode=1)
        with self.assertRaises(RuntimeError):
            prepare.transfer(self.row)
        self.assertFalse(self.final.exists())

    def test_bad_digest_or_size_cannot_promote(self):
        self.proc.return_value = SimpleNamespace(returncode=0)
        for bad in (self.payload[:-1],self.payload[::-1]):
            self.part.write_bytes(bad)
            with self.assertRaises(ValueError):
                prepare.transfer(self.row)
            self.assertEqual(self.part.read_bytes(),bad)
            self.assertFalse(self.final.exists())


if __name__=="__main__":
    unittest.main()
