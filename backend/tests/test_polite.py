"""Terms of use of the public services (skills/_polite.py): User-Agent, request rate per host, cached answers,
and skipping a host that stopped answering."""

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


class HostDownTests(unittest.TestCase):
    """A host that does not answer is skipped for an hour instead of every variant waiting for its timeout."""

    def setUp(self):
        _polite.reset_down()
        self.calls = []
        self.env = mock.patch.dict(os.environ, {"VARIANT_INTERPRETER_HOST_DOWN_MINUTES": "60"})
        self.env.start()
        self.addCleanup(self.env.stop)
        self.addCleanup(_polite.reset_down)

    def get(self, url, outcome):
        def fake(request):
            self.calls.append(str(request.url))
            if isinstance(outcome, Exception):
                raise outcome
            return httpx.Response(outcome)

        async def go():
            async with httpx.AsyncClient(transport=_retry.RetryTransport(httpx.MockTransport(fake))) as http:
                return await http.get(url)
        with mock.patch.object(_retry, "DELAYS", (0, 0)):
            return asyncio.run(go())

    def test_no_connection_skips_the_host_for_an_hour(self):
        with self.assertRaises(httpx.ConnectError):
            self.get("https://databases.lovd.nl/a", httpx.ConnectError("refused"))
        self.assertEqual(len(self.calls), 3)  # the usual retries, once
        with self.assertRaises(_polite.HostDown) as caught:
            self.get("https://databases.lovd.nl/b", 200)
        self.assertEqual(len(self.calls), 3)  # not sent
        self.assertRegex(str(caught.exception), r"databases\.lovd\.nl unreachable since \d\d:\d\d \(ConnectError\), "
                                                r"skipped \(retry after \d\d:\d\d\)")
        self.assertEqual(self.get("https://rest.ensembl.org/x", 200).status_code, 200)  # other hosts are not affected
        self.assertEqual([d["host"] for d in _polite.down_hosts()], ["databases.lovd.nl"])

    def test_a_timeout_counts_but_an_answer_does_not(self):
        for status in (404, 400, 500, 503):
            self.assertEqual(self.get("https://databases.lovd.nl/a", status).status_code, status)
        self.assertEqual(_polite.down_hosts(), [])
        with self.assertRaises(httpx.ReadTimeout):
            self.get("https://databases.lovd.nl/a", httpx.ReadTimeout("slow"))
        self.assertEqual(_polite.down_hosts()[0]["reason"], "ReadTimeout")

    def test_a_slow_post_is_a_large_query_not_a_host_down(self):
        async def go():
            def fake(request):
                raise httpx.ReadTimeout("slow")
            async with httpx.AsyncClient(transport=_retry.RetryTransport(httpx.MockTransport(fake))) as http:
                await http.post("https://rest.ensembl.org/vep/homo_sapiens/region", json={"variants": []})
        with self.assertRaises(httpx.ReadTimeout):
            asyncio.run(go())
        self.assertEqual(_polite.down_hosts(), [])

    def test_slow_query_while_the_host_answers_others_is_not_down(self):
        _polite.mark_up("databases.lovd.nl", now=200.0)  # another request got its answer after this one was sent
        _polite.mark_down("databases.lovd.nl", "ReadTimeout", sent=100.0, now=230.0)
        self.assertEqual(_polite.down_hosts(), [])

    def test_after_the_hour_one_request_tries_again(self):
        _polite.mark_down("databases.lovd.nl", "ConnectError", now=0.0)
        with self.assertRaises(_polite.HostDown):
            _polite.check_host("databases.lovd.nl", now=3599.0)
        _polite.check_host("databases.lovd.nl", now=3601.0)  # this one goes out
        with self.assertRaises(_polite.HostDown):  # the others wait for its outcome
            _polite.check_host("databases.lovd.nl", now=3602.0)
        _polite.mark_up("databases.lovd.nl")
        _polite.check_host("databases.lovd.nl", now=3603.0)

    def test_turned_off_and_reset(self):
        with mock.patch.dict(os.environ, {"VARIANT_INTERPRETER_HOST_DOWN_MINUTES": "0"}):
            _polite.mark_down("databases.lovd.nl", "ConnectError")
        self.assertEqual(_polite.down_hosts(), [])
        _polite.mark_down("databases.lovd.nl", "ConnectError")
        _polite.reset_down("databases.lovd.nl")
        _polite.check_host("databases.lovd.nl")
        with mock.patch.dict(os.environ, {}, clear=False):
            for k in ("VARIANT_INTERPRETER_HOST_DOWN_MINUTES", "AVI_HOST_DOWN_MINUTES"):
                os.environ.pop(k, None)
            with mock.patch.object(_polite, "_setting", {"host_down_minutes": 15}.get):
                self.assertEqual(_polite.down_minutes(), 15.0)
            with mock.patch.object(_polite, "_setting", {}.get):
                self.assertEqual(_polite.down_minutes(), 60.0)

    def test_a_request_hanging_until_the_skill_times_out_marks_the_host(self):
        from skills import registry

        async def hang(request):
            await asyncio.sleep(10)

        async def skill_body():
            async with httpx.AsyncClient(transport=_retry.RetryTransport(httpx.MockTransport(hang))) as http:
                await http.get("https://databases.lovd.nl/x")

        with mock.patch.object(_polite, "HANG_SECONDS", 0.05):
            with self.assertRaises(asyncio.TimeoutError):
                asyncio.run(registry._within_timeout(skill_body(), 0.1))
        self.assertEqual(_polite.down_hosts()[0]["host"], "databases.lovd.nl")

    def test_a_cancelled_request_that_did_not_time_out_does_not_count(self):
        async def hang(request):
            await asyncio.sleep(10)

        async def go():
            async with httpx.AsyncClient(transport=_retry.RetryTransport(httpx.MockTransport(hang))) as http:
                task = asyncio.ensure_future(http.get("https://databases.lovd.nl/x"))
                await asyncio.sleep(0.1)
                task.cancel()  # the user stopped the job
                with self.assertRaises(asyncio.CancelledError):
                    await task

        with mock.patch.object(_polite, "HANG_SECONDS", 0.0):
            asyncio.run(go())
        self.assertEqual(_polite.down_hosts(), [])

    def test_lovd_skill_says_it_was_skipped(self):
        from tests.test_lovd import ANN, BRCA1, FakeLovd
        from skills import CaseContext, registry

        def run(fake):
            real = httpx.AsyncClient
            client = lambda **kw: real(transport=_retry.RetryTransport(httpx.MockTransport(fake)))  # noqa: E731
            with mock.patch.object(registry.httpx, "AsyncClient", client), mock.patch.object(_retry, "DELAYS", (0, 0)):
                return asyncio.run(registry.run("lovd", CaseContext(variant=BRCA1, annotations=dict(ANN))))

        first = run(FakeLovd(down=True))
        self.assertEqual(first.error, "LOVD unreachable: Global Variome shared LOVD: unreachable")
        fake = FakeLovd()
        second = run(fake)
        self.assertFalse(second.ok)
        self.assertEqual(fake.calls, [])
        self.assertIn("databases.lovd.nl unreachable since", second.error)
        self.assertIn("skipped (retry after", second.error)


if __name__ == "__main__":
    unittest.main()
