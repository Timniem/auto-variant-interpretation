import asyncio
import io
import json
import logging
import os
import sys
import tempfile
import unittest
import urllib.error
from pathlib import Path
from unittest import mock

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import httpx

import request_log
from normalization import remote
from skills import _retry


class Capture(logging.Handler):
    def __init__(self):
        super().__init__()
        self.lines = []

    def emit(self, record):
        self.lines.append((record.levelname, record.getMessage()))


class RequestLogTests(unittest.TestCase):
    def setUp(self):
        self.capture = Capture()
        self.saved = request_log.logger.handlers[:]  # keep test lines out of the real terminal and log file
        for h in self.saved:
            request_log.logger.removeHandler(h)
        request_log.logger.addHandler(self.capture)
        request_log.logger.disabled = False
        request_log.logger.setLevel(logging.INFO)

    def tearDown(self):
        request_log.logger.removeHandler(self.capture)
        for h in self.saved:
            request_log.logger.addHandler(h)

    def test_redacts_keys_and_tokens(self):
        url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=clinvar&api_key=SECRET&term=BRCA1&access_token=T"
        out = request_log.redact(url)
        self.assertNotIn("SECRET", out)
        self.assertNotIn("=T", out)
        self.assertIn("api_key=***", out)
        self.assertIn("term=BRCA1", out)
        self.assertEqual(request_log.service_for(url), "ncbi")

    def test_httpx_retry_is_one_line_with_attempts(self):
        calls = iter([503, 200])
        inner = httpx.MockTransport(lambda req: httpx.Response(next(calls), json={}))

        async def go():
            async with httpx.AsyncClient(transport=_retry.RetryTransport(inner)) as http:
                return await http.get("https://rest.ensembl.org/sequence/id/ENST1?type=cds&api_key=K")

        with mock.patch.object(_retry, "DELAYS", (0.0, 0.0)):
            response = asyncio.run(go())
        self.assertEqual(response.status_code, 200)
        self.assertEqual(len(self.capture.lines), 1)
        level, line = self.capture.lines[0]
        self.assertEqual(level, "WARNING")  # retried calls stand out
        self.assertIn("ensembl", line)
        self.assertIn(" 200 ", line)
        self.assertIn("retries=1 (503 > 200)", line)
        self.assertIn("ms", line)
        self.assertNotIn("api_key=K", line)

    def test_httpx_connect_error_is_logged_and_raised(self):
        def fail(req):
            raise httpx.ConnectError("no route", request=req)

        async def go():
            async with httpx.AsyncClient(transport=_retry.RetryTransport(httpx.MockTransport(fail))) as http:
                await http.get("https://gnomad.broadinstitute.org/api")

        with mock.patch.object(_retry, "DELAYS", (0.0, 0.0)), self.assertRaises(httpx.ConnectError):
            asyncio.run(go())
        level, line = self.capture.lines[-1]
        self.assertIn("gnomad", line)
        self.assertIn("retries=2", line)
        self.assertIn("error=ConnectError: no route", line)

    def test_urllib_get_json_logs_retries_and_status(self):
        ok = mock.MagicMock()
        ok.__enter__.return_value = ok
        ok.status = 200
        ok.read.return_value = json.dumps({"a": 1}).encode()
        busy = urllib.error.HTTPError("https://rest.variantvalidator.org/x", 503, "busy", {}, io.BytesIO(b""))
        with mock.patch.object(remote, "RETRY_DELAYS", (0.0, 0.0)), \
                mock.patch.object(remote.urllib.request, "urlopen", side_effect=[busy, ok]):
            self.assertEqual(remote._get_json("https://rest.variantvalidator.org/x", 5), {"a": 1})
        level, line = self.capture.lines[-1]
        self.assertIn("variantvalidator", line)
        self.assertIn("retries=1 (503 > 200)", line)

    def test_urllib_failure_logs_error(self):
        busy = urllib.error.HTTPError("https://rest.ensembl.org/x", 404, "Not Found", {}, io.BytesIO(b""))
        with mock.patch.object(remote.urllib.request, "urlopen", side_effect=[busy]), \
                self.assertRaises(urllib.error.HTTPError):
            remote._get_json("https://rest.ensembl.org/x", 5)
        level, line = self.capture.lines[-1]
        self.assertEqual(level, "WARNING")
        self.assertIn(" 404 ", line)
        self.assertIn("error=HTTPError", line)

    def test_levels(self):
        request_log.configure("WARNING")
        request_log.log_call("GET", "https://rest.ensembl.org/ok", 200, 12)
        request_log.log_call("GET", "https://rest.ensembl.org/bad", 500, 12)
        self.assertEqual([line for _, line in self.capture.lines if "ok" in line], [])
        self.assertEqual(len([1 for _, line in self.capture.lines if "/bad" in line]), 1)
        request_log.configure("OFF")
        request_log.log_call("GET", "https://rest.ensembl.org/bad2", 500, 12)
        self.assertFalse(any("/bad2" in line for _, line in self.capture.lines))
        request_log.configure("INFO")

    def test_writes_rotating_file(self):
        with tempfile.TemporaryDirectory() as tmp:
            request_log.logger.removeHandler(self.capture)
            try:
                with mock.patch.object(request_log, "LOG_DIR", Path(tmp)), \
                        mock.patch.object(request_log.sys, "stdout", io.StringIO()):
                    request_log.configure("INFO")
                    request_log.log_call("GET", "https://genome.ucsc.edu/getData/sequence?genome=hg38", 200, 40)
                    for h in request_log.logger.handlers:
                        h.flush()
                text = (Path(tmp) / "requests.log").read_text()
                self.assertIn("ucsc", text)
                self.assertIn("genome=hg38", text)
                self.assertTrue(any(isinstance(h, request_log.RotatingFileHandler) for h in request_log.logger.handlers))
            finally:
                for h in request_log.logger.handlers[:]:
                    request_log.logger.removeHandler(h)
                    h.close()
                request_log.logger.addHandler(self.capture)

    def test_bare_assert_gets_a_location(self):
        try:
            assert isinstance(1, str)
        except AssertionError as exc:
            text = request_log.describe_error(exc)
        self.assertTrue(text.startswith("AssertionError (no message) at "), text)
        self.assertIn("test_request_log.py", text)
        self.assertEqual(request_log.describe_error(ValueError("bad")), "ValueError: bad")

    def test_llm_sdk_calls_work_and_are_logged(self):
        # Regression: a plain-httpx transport inside the SDK's own httpx fork failed with a bare AssertionError.
        try:
            import openai
        except ImportError:
            self.skipTest("openai not installed")
        http = request_log.sdk_http_client(openai)
        httpmod = sys.modules[type(http._transport).__module__.split(".")[0]]  # httpx or the SDK's fork
        body = {"id": "x", "object": "chat.completion", "created": 0, "model": "m",
                "choices": [{"index": 0, "finish_reason": "stop", "message": {"role": "assistant", "content": "hi"}}]}
        http._transport = httpmod.MockTransport(lambda req: httpmod.Response(200, json=body))
        client = openai.AsyncOpenAI(api_key="sk-secret", base_url="http://llm.local/v1", http_client=http)

        async def go():
            return await client.chat.completions.create(model="m", messages=[{"role": "user", "content": "hi"}])

        reply = asyncio.run(go())
        self.assertEqual(reply.choices[0].message.content, "hi")
        line = self.capture.lines[-1][1]
        self.assertIn("POST", line)
        self.assertIn(" 200 ", line)
        self.assertIn("http://llm.local/v1/chat/completions", line)
        self.assertNotIn("sk-secret", line)

    def test_level_from_env_wins(self):
        with mock.patch.dict(os.environ, {"VARIANT_INTERPRETER_LOG_LEVEL": "debug"}):
            self.assertEqual(request_log.level_name(), "DEBUG")


if __name__ == "__main__":
    unittest.main()
