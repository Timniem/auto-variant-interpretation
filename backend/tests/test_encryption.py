"""API keys and saved jobs are encrypted on disk."""

import json
import os
import tempfile
import unittest
from pathlib import Path
from unittest import mock

import tests.test_agents_skills  # noqa: F401  (sets VARIANT_INTERPRETER_SETTINGS_PATH)

import history
import settings


class EncryptedKeyTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        d = Path(self.tmp.name)
        self.patches = [mock.patch.object(settings, "SETTINGS_PATH", d / "settings.json"),
                        mock.patch.object(settings, "KEY_PATH", d / "secret.key"), mock.patch.dict(os.environ, {}, clear=False),
                        mock.patch.object(history, "HISTORY_DIR", d / "history")]
        for p in self.patches:
            p.start()
        os.environ.pop("VARIANT_INTERPRETER_SECRET_KEY", None)
        settings._fernet_cache.clear()

    def tearDown(self):
        for p in self.patches:
            p.stop()
        settings._fernet_cache.clear()
        self.tmp.cleanup()

    def test_keys_are_encrypted_at_rest(self):
        settings.save({"secrets": {"BIOHUB_API_KEY": "bh-secret-123"}})
        raw = settings.SETTINGS_PATH.read_text()
        self.assertNotIn("bh-secret-123", raw)
        self.assertTrue(json.loads(raw)["secrets"]["BIOHUB_API_KEY"].startswith("enc:v1:"))
        self.assertEqual(settings.get_secret("BIOHUB_API_KEY"), "bh-secret-123")
        self.assertEqual(oct(settings.KEY_PATH.stat().st_mode & 0o777), "0o600")
        self.assertEqual(oct(settings.SETTINGS_PATH.stat().st_mode & 0o777), "0o600")

    def test_plain_keys_from_before_are_encrypted_and_a_lost_key_reads_as_unset(self):
        settings.SETTINGS_PATH.write_text(json.dumps({"secrets": {"NCBI_API_KEY": "plain-old"}}))
        self.assertEqual(settings.get_secret("NCBI_API_KEY"), "plain-old")  # still readable
        self.assertEqual(settings.encrypt_stored(), 1)
        self.assertNotIn("plain-old", settings.SETTINGS_PATH.read_text())
        self.assertEqual(settings.get_secret("NCBI_API_KEY"), "plain-old")
        with mock.patch.dict(os.environ, {"VARIANT_INTERPRETER_SECRET_KEY": "a different passphrase"}):
            with self.assertLogs("variant_interpreter.settings", "WARNING"):
                self.assertIsNone(settings.get_secret("NCBI_API_KEY"))

    def test_saved_jobs_are_encrypted_at_rest(self):
        job = {"id": "0123456789ab", "kind": "vcf", "input": "patient7.vcf", "status": "done", "created_at": 1,
               "results": [{"variant": {"variant_id": "17-43045712-G-A"}, "annotations": {"gene": "BRCA1"}}]}
        history.save(job)
        path = history.HISTORY_DIR / "0123456789ab.json"
        raw = path.read_text()
        self.assertTrue(raw.startswith("enc:v1:"))
        self.assertNotIn("BRCA1", raw)
        self.assertNotIn("patient7", raw)
        self.assertEqual(oct(path.stat().st_mode & 0o777), "0o600")
        self.assertEqual(history.load("0123456789ab")["results"][0]["annotations"]["gene"], "BRCA1")
        self.assertEqual([e["input"] for e in history.listing()], ["patient7.vcf"])
        with mock.patch.dict(os.environ, {"VARIANT_INTERPRETER_SECRET_KEY": "a different passphrase"}):
            with self.assertLogs("variant_interpreter.history", "WARNING"):
                self.assertIsNone(history.load("0123456789ab"))

    def test_plain_saved_jobs_from_before_are_encrypted(self):
        history.HISTORY_DIR.mkdir(parents=True)
        (history.HISTORY_DIR / "aaaaaaaaaaaa.json").write_text(json.dumps({"id": "aaaaaaaaaaaa", "input": "old.vcf"}))
        (history.HISTORY_DIR / "notes.json").write_text("{}")  # not a job: left alone
        self.assertEqual(history.encrypt_stored(), 1)
        self.assertNotIn("old.vcf", (history.HISTORY_DIR / "aaaaaaaaaaaa.json").read_text())
        self.assertEqual(history.load("aaaaaaaaaaaa")["input"], "old.vcf")
        self.assertEqual(history.encrypt_stored(), 0)


if __name__ == "__main__":
    unittest.main()
