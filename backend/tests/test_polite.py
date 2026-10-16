"""Terms of use of the public services (skills/_polite.py): User-Agent, request rate per host, cached answers."""

import asyncio
import os
import tempfile
import unittest
from pathlib import Path
from unittest import mock

import httpx

from skills import _polite, _retry


class RateTests(unittest.TestCase):
    def setUp(self):
        _polite._sent.clear()

    def test_lovd_at_most_five_per_second_spread_out(self):
        waits = [_polite.real_reserve("databases.lovd.nl", now=100.0) for _ in range(11)]
        gap = 1.0 * _polite.SPACING / 5
        for i, w in enumerate(waits):
            self.assertAlmostEqual(w, i * gap)
        # Any 1-second window holds at most 5, with room to spare for network jitter.
        self.assertGreater(waits[5] - waits[0], 1.0)

    def test_per_minute_budget_allows_a_burst(self):
        waits = [_polite.real_reserve("gnomad.broadinstitute.org", now=0.0) for _ in range(11)]
        self.assertEqual(waits[:10], [0.0] * 10)
        self.assertAlmostEqual(waits[10], 60.0 * _polite.SPACING)

    def test_a_429_holds_the_whole_host(self):
        _polite._blocked_until.clear()
        _polite.back_off("eutils.ncbi.nlm.nih.gov", 2.0, now=50.0)
        self.assertAlmostEqual(_polite.real_reserve("eutils.ncbi.nlm.nih.gov", now=50.5), 1.5)
        self.assertEqual(_polite.real_reserve("databases.lovd.nl", now=50.5), 0.0)
        _polite._blocked_until.clear()

    def test_per_service_limits(self):
        self.assertEqual(_polite.policy("databases.lovd.nl"), (5, 1.0))
        self.assertEqual(_polite.policy("grch37.rest.ensembl.org"), (15, 1.0))
        self.assertEqual(_polite.policy("gnomad.broadinstitute.org"), (10, 60.0))
        self.assertEqual(_polite.policy("api.genome.ucsc.edu"), (1, 1.0))
        self.assertEqual(_polite.policy("api.mavedb.org"), (2, 1.0))
        self.assertEqual(_polite.policy("example.org"), _polite.DEFAULT_RATE)
        with mock.patch.object(_polite, "_has_ncbi_key", lambda: False):
            self.assertEqual(_polite.policy("eutils.ncbi.nlm.nih.gov"), (3, 1.0))
        with mock.patch.object(_polite, "_has_ncbi_key", lambda: True):
            self.assertEqual(_polite.policy("eutils.ncbi.nlm.nih.gov"), (10, 1.0))

    def test_user_agent_names_the_app_and_contact(self):
        with mock.patch.dict(os.environ, {"VARIANT_INTERPRETER_CONTACT": "lab@example.org"}):
            self.assertEqual(_polite.user_agent(), _polite.APP + " contact: lab@example.org")


class TimeoutTests(unittest.TestCase):
    def test_waiting_for_a_slot_does_not_count_against_the_timeout(self):
        from skills import registry

        async def skill_body():
            async with httpx.AsyncClient(transport=_retry.RetryTransport(httpx.MockTransport(lambda r: httpx.Response(200)))) as http:
                await http.get("https://databases.lovd.nl/x")
                return "done"

        async def slow_work():
            await asyncio.sleep(0.3)

        with mock.patch.object(_polite, "reserve", lambda host, now=None: 0.3), \
                mock.patch.dict(os.environ, {"VARIANT_INTERPRETER_HTTP_CACHE_HOURS": "0"}):
            self.assertEqual(asyncio.run(registry._within_timeout(skill_body(), 0.2)), "done")
        with self.assertRaises(asyncio.TimeoutError):  # real work still times out
            asyncio.run(registry._within_timeout(slow_work(), 0.1))


class EnvTests(unittest.TestCase):
    def test_new_prefix_and_old_one_still_read(self):
        from appenv import env
        with mock.patch.dict(os.environ, {"AVI_LOG_DIR": "/old"}):
            self.assertEqual(env("LOG_DIR"), "/old")
            with mock.patch.dict(os.environ, {"VARIANT_INTERPRETER_LOG_DIR": "/new"}):
                self.assertEqual(env("LOG_DIR"), "/new")


class SettingsTests(unittest.TestCase):
    def test_contact_and_cache_hours_from_settings(self):
        stored = {"contact_email": "lab@example.org", "http_cache_hours": 24}
        with mock.patch.object(_polite, "_setting", stored.get), mock.patch.dict(os.environ, {}, clear=False):
            for k in ("VARIANT_INTERPRETER_CONTACT", "AVI_CONTACT", "VARIANT_INTERPRETER_HTTP_CACHE_HOURS", "AVI_HTTP_CACHE_HOURS"):
                os.environ.pop(k, None)
            self.assertTrue(_polite.user_agent().endswith("contact: lab@example.org"))
            self.assertEqual(_polite.cache_hours(), 24.0)


class CacheTests(unittest.TestCase):
    def setUp(self):
        self.calls = []
        self.cache = _polite.Cache(Path(tempfile.mkdtemp()) / "cache.sqlite")

    def fake(self, request):
        self.calls.append(request)
        status = {"/found": 200, "/missing": 404}.get(request.url.path, 500)
        return httpx.Response(status, json={"path": request.url.path})

    def get(self, path, **kw):
        async def go():
            async with httpx.AsyncClient(transport=_retry.RetryTransport(httpx.MockTransport(self.fake))) as http:
                return await http.get(f"https://databases.lovd.nl{path}", **kw)
        with mock.patch.object(_polite, "cache", self.cache), mock.patch.object(_retry, "DELAYS", (0, 0)), \
                mock.patch.dict(os.environ, {"VARIANT_INTERPRETER_HTTP_CACHE_HOURS": "4"}):
            return asyncio.run(go())

    def test_found_and_not_found_are_not_asked_again(self):
        for path, status in (("/found", 200), ("/missing", 404)):
            first, second = self.get(path), self.get(path)
            self.assertEqual((first.status_code, second.status_code), (status, status))
            self.assertEqual(second.json(), {"path": path})
        self.assertEqual([r.url.path for r in self.calls], ["/found", "/missing"])
        self.assertTrue(self.calls[0].headers["User-Agent"].startswith("auto-variant-interpreter/"))

    def test_errors_are_not_cached_and_keys_are_hashed(self):
        self.get("/broken"), self.get("/broken")
        self.assertEqual(len(self.calls), 2)  # a 500 is asked again next time
        self.get("/found", params={"api_key": "SECRET"})
        self.assertNotIn(b"SECRET", self.cache.path.read_bytes())

    def test_expired_answers_are_asked_again(self):
        self.get("/found")
        with mock.patch.object(_polite.time, "time", lambda: 1e12):
            self.get("/found")
        self.assertEqual(len(self.calls), 2)


if __name__ == "__main__":
    unittest.main()
