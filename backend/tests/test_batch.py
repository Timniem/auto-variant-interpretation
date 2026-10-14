"""A VCF's variants asked of Ensembl VEP and gnomAD in batches (skills/_batch.py), then used by the skills."""

import asyncio
import copy
import json
import unittest
from unittest import mock

import httpx

from tests.test_agents_skills import BRCA1, VEP_JSON, GNOMAD_FOUND, run

from skills import CaseContext, _batch, _retry, registry
from skills.ensembl_vep import vep_input


class BatchTests(unittest.TestCase):
    def setUp(self):
        self.calls = []
        self.variants = [BRCA1, BRCA1.model_copy(update={"pos": 43045800, "ref": "C", "alt": "T"}),
                         BRCA1.model_copy(update={"pos": 43045900, "ref": "GA", "alt": "G"})]

    def fake(self, request):
        url, body = str(request.url), json.loads(request.content or b"{}")
        self.calls.append((url, body))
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

    def test_single_variant_is_not_batched(self):
        cases = [CaseContext(variant=BRCA1)]
        self.preload(cases)
        self.assertEqual(self.calls, [])


if __name__ == "__main__":
    unittest.main()
