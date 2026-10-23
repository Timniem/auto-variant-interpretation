"""A VCF's variants asked of Ensembl VEP and gnomAD in batches (skills/_batch.py), then used by the skills."""

import asyncio
import copy
import json
import os
import tempfile
import unittest
from pathlib import Path
from unittest import mock

import httpx

from tests.test_agents_skills import BRCA1, VEP_JSON, GNOMAD_FOUND, run

from skills import CaseContext, _batch, _polite, _retry, registry
from skills.ensembl_vep import vep_input


class BatchTests(unittest.TestCase):
    def setUp(self):
        self.calls = []
        self.variants = [BRCA1, BRCA1.model_copy(update={"pos": 43045800, "ref": "C", "alt": "T"}),
                         BRCA1.model_copy(update={"pos": 43045700, "ref": "GA", "alt": "G"})]
        self.refused = BRCA1.model_copy(update={"pos": 43045900, "ref": "T", "alt": "C"})

    def fake(self, request):
        url, body = str(request.url), json.loads(request.content or b"{}")
        self.calls.append((url, body))
        if "rest.ensembl.org/vep" in url and any(" 43045900 " in line for line in body["variants"]):
            return httpx.Response(400, json={"error": "Could not parse line"})  # one line VEP refuses
        if "rest.ensembl.org/vep" in url:
            rows = []
            for line in body["variants"]:
                row = copy.deepcopy(VEP_JSON[0])
                row["input"] = line
                rows.append(row)
            return httpx.Response(200, json=rows)
        if "gnomad" in url:
            data = {"v0": GNOMAD_FOUND["data"]["variant"], "v1": None, "v2": None}
            errors = [{"message": "Variant not found", "path": ["v1"]}, {"message": "Variant not found", "path": ["v2"]}]
            return httpx.Response(200, json={"data": data, "errors": errors})
        return httpx.Response(404)

    def preload(self, cases):
        with mock.patch.object(_batch, "RetryTransport", lambda: _retry.RetryTransport(httpx.MockTransport(self.fake))):
            asyncio.run(_batch.preload(cases))

    def test_one_request_each_then_the_skills_use_the_answers(self):
        cases = [CaseContext(variant=v) for v in self.variants]
        self.preload(cases)
        vep = [b for u, b in self.calls if "vep" in u]
        gnomad = [b for u, b in self.calls if "gnomad" in u]
        self.assertEqual(len(vep), 1)
        self.assertEqual(vep[0]["variants"], [vep_input(v) for v in self.variants])
        self.assertEqual(len(gnomad), 1)
        self.assertEqual(gnomad[0]["query"].count("variant(variantId:"), 3)
        self.assertTrue(all({"ensembl_vep", "gnomad"} <= set(c.preloaded) for c in cases))

        real = httpx.AsyncClient  # the skills must not call the services again: every call would fail
        with mock.patch.object(registry.httpx, "AsyncClient", lambda **kw: real(transport=httpx.MockTransport(lambda r: httpx.Response(500)))):
            vep = run(registry.run("ensembl_vep", cases[0]))
            found = run(registry.run("gnomad", cases[0]))
            absent = run(registry.run("gnomad", cases[1]))
        self.assertTrue(vep.ok, vep.error)
        self.assertEqual(cases[0].annotations["gene"], "BRCA1")
        self.assertTrue(found.evidence[0].data.get("found", True))
        self.assertEqual(absent.evidence[0].data, {"found": False, "af": 0.0})
        self.assertEqual(cases[0].preloaded, {})  # used once; a rerun asks again

    def test_a_failed_batch_leaves_the_skills_to_ask_alone(self):
        cases = [CaseContext(variant=v) for v in self.variants]
        with mock.patch.object(_retry, "DELAYS", (0, 0)), mock.patch.object(_batch, "RetryTransport", lambda: _retry.RetryTransport(
                httpx.MockTransport(lambda r: httpx.Response(503)))):
            asyncio.run(_batch.preload(cases))
        self.assertTrue(all(c.preloaded == {} for c in cases))

    def test_a_variant_vep_refuses_costs_only_itself(self):
        variants = self.variants + [self.refused] + [BRCA1.model_copy(update={"pos": 43046000 + i}) for i in range(4)]
        cases = [CaseContext(variant=v) for v in variants]
        self.preload(cases)
        refused = cases[3]
        self.assertNotIn("ensembl_vep", refused.preloaded)  # its skill asks alone and reports VEP's answer
        self.assertTrue(all("ensembl_vep" in c.preloaded for c in cases if c is not refused))
        vep = [b for u, b in self.calls if "vep" in u]
        self.assertLess(len(vep), len(variants) * 2)  # halving, not one request (with and without plugins) per variant

    def test_a_slow_plugin_request_is_asked_in_halves(self):
        variants = [BRCA1.model_copy(update={"pos": 43046000 + i}) for i in range(40)]
        cases = [CaseContext(variant=v) for v in variants]

        def slow(request):  # with the plugins, more than 10 variants take too long
            body = json.loads(request.content or b"{}")
            if "rest.ensembl.org/vep" in str(request.url) and "REVEL" in body and len(body["variants"]) > 10:
                raise httpx.ReadTimeout("timed out", request=request)
            return self.fake(request)

        with mock.patch.object(_batch, "RetryTransport", lambda: _retry.RetryTransport(httpx.MockTransport(slow))):
            problems = asyncio.run(_batch.preload(cases))
        self.assertEqual(problems, [])
        self.assertTrue(all(c.preloaded["ensembl_vep"]["plugins_status"] is None for c in cases))  # plugins kept
        sizes = sorted(len(b["variants"]) for u, b in self.calls if "vep" in u and "REVEL" in b)
        self.assertEqual(sizes, [10, 10, 10, 10])

    def test_a_failed_batch_is_reported(self):
        cases = [CaseContext(variant=v) for v in self.variants]
        with mock.patch.object(_retry, "DELAYS", (0, 0)), mock.patch.object(_batch, "RetryTransport", lambda: _retry.RetryTransport(
                httpx.MockTransport(lambda r: httpx.Response(503)))):
            problems = asyncio.run(_batch.preload(cases))
        self.assertEqual(len(problems), 1)
        self.assertIn("could not answer 3 of 3 variants in batches (HTTP 503, also in VEP's own format)", problems[0])

    def test_when_ensembl_refuses_all_batches_it_stops_early_and_says_why(self):
        variants = [BRCA1.model_copy(update={"pos": 43046000 + i}) for i in range(100)]
        cases = [CaseContext(variant=v) for v in variants]

        def broken(request):  # a server error for every request with more than one variant
            body = json.loads(request.content or b"{}")
            if "rest.ensembl.org/vep" in str(request.url) and len(body["variants"]) > 1:
                self.calls.append((str(request.url), body))
                return httpx.Response(500, json={"error": "Something went wrong in VEP"})
            return self.fake(request)

        with mock.patch.object(_batch, "RetryTransport", lambda: _retry.RetryTransport(httpx.MockTransport(broken))):
            problems = asyncio.run(_batch.preload(cases))
        vep = [b for u, b in self.calls if "vep" in u]
        self.assertEqual(len(vep), 3)  # with the plugins, without, in VEP's own format; then no more batches
        self.assertEqual(problems, ["Ensembl VEP could not answer 100 of 100 variants in batches (HTTP 500: Something went "
                                    "wrong in VEP, also in VEP's own format); they were asked one by one. Ensembl answered a batch without the plugins "
                                    "with a server error too, so no more batches were sent."])
        self.assertTrue(all("ensembl_vep" not in c.preloaded for c in cases))

    def test_vcf_style_batches_failing_switch_to_veps_own_format(self):
        variants = self.variants + [BRCA1.model_copy(update={"pos": 43046000, "ref": "C", "alt": "CGT"})]
        cases = [CaseContext(variant=v) for v in variants]

        def picky(request):  # several VCF-style lines in one request: a server error
            body = json.loads(request.content or b"{}")
            if "rest.ensembl.org/vep" in str(request.url) and len(body["variants"]) > 1 and " . " in body["variants"][0]:
                self.calls.append((str(request.url), body))
                return httpx.Response(500, json={"error": "Something went wrong in VEP"})
            return self.fake(request)

        with mock.patch.object(_batch, "RetryTransport", lambda: _retry.RetryTransport(httpx.MockTransport(picky))):
            problems = asyncio.run(_batch.preload(cases))
        self.assertEqual(len(problems), 1)
        self.assertIn("sent in VEP's own input format", problems[0])
        self.assertTrue(all(c.preloaded["ensembl_vep"]["plugins_status"] is None for c in cases))  # plugins kept
        lines = [b["variants"] for u, b in self.calls if "vep" in u][-1]
        self.assertEqual(lines, ["17 43045712 43045712 G/A 1", "17 43045800 43045800 C/T 1", "17 43045701 43045701 A/- 1",
                                 "17 43046001 43046000 -/GT 1"])

    def test_plugins_too_slow_keeps_the_plain_answer(self):
        cases = [CaseContext(variant=v) for v in self.variants]

        def slow(request):
            body = json.loads(request.content or b"{}")
            if "rest.ensembl.org/vep" in str(request.url) and "REVEL" in body:
                return httpx.Response(500, json={"error": "plugin timed out"})
            return self.fake(request)

        with mock.patch.object(_batch, "RetryTransport", lambda: _retry.RetryTransport(httpx.MockTransport(slow))):
            problems = asyncio.run(_batch.preload(cases))
        self.assertEqual(len(problems), 1)
        self.assertIn("3 variants came back without CADD", problems[0])
        self.assertTrue(all(c.preloaded["ensembl_vep"]["plugins_status"] == 500 for c in cases))

    def test_batch_answers_are_cached_per_variant(self):
        cache = _polite.Cache(Path(tempfile.mkdtemp()) / "cache.sqlite")
        with mock.patch.object(_polite, "cache", cache), mock.patch.dict(os.environ, {"VARIANT_INTERPRETER_HTTP_CACHE_HOURS": "4"}):
            self.preload([CaseContext(variant=v) for v in self.variants])
            # the skill alone, for one of them: answered from the cache, no request
            real = httpx.AsyncClient
            with mock.patch.object(registry.httpx, "AsyncClient", lambda **kw: real(
                    timeout=kw.get("timeout"), transport=_retry.RetryTransport(httpx.MockTransport(lambda r: httpx.Response(500))))):
                vep = run(registry.run("ensembl_vep", CaseContext(variant=self.variants[1])))
            self.assertTrue(vep.ok, vep.error)
            # the next VCF with the same variants and one new one: only the new one is asked
            self.calls.clear()
            new = BRCA1.model_copy(update={"pos": 43047000})
            cases = [CaseContext(variant=v) for v in self.variants + [new]]
            self.preload(cases)
            vep = [b for u, b in self.calls if "vep" in u]
            self.assertEqual([b["variants"] for b in vep], [[vep_input(new)]])
            self.assertTrue(all("ensembl_vep" in c.preloaded for c in cases))

    def test_the_step_says_the_answer_came_from_the_batch(self):
        from agents.chain import ChainSpec, run_chain

        cases = [CaseContext(variant=v) for v in self.variants]
        self.preload(cases)
        self.calls.clear()
        events = []

        async def emit(type_, data):
            events.append((type_, data))

        real = httpx.AsyncClient
        with mock.patch.object(registry.httpx, "AsyncClient", lambda **kw: real(transport=httpx.MockTransport(self.fake))):
            run(run_chain(ChainSpec(name="t", prefetch=["ensembl_vep"]), cases[0], emit))
            run(run_chain(ChainSpec(name="t", prefetch=["ensembl_vep"]), CaseContext(variant=self.refused), emit))
        self.assertEqual([d["from_batch"] for t, d in events if t == "tool_call"], [True, False])
        asked = [b["variants"] for u, b in self.calls if "vep" in u]
        self.assertTrue(asked and all(lines == [vep_input(self.refused)] for lines in asked))  # only the one not in the batch

    def test_single_variant_is_not_batched(self):
        cases = [CaseContext(variant=BRCA1)]
        self.preload(cases)
        self.assertEqual(self.calls, [])


if __name__ == "__main__":
    unittest.main()
