"""Sources on every criterion (release and access time) and the HTML report (services/report.py)."""

import asyncio
import os
import time
import unittest
from unittest import mock

import httpx

from tests.test_agents_skills import BRCA1, patched_http  # also sets VARIANT_INTERPRETER_SETTINGS_PATH

from services import report
from services.acmg_rules import apply_rules
from skills import CaseContext, SkillResult, _versions, registry
from skills.base import Evidence, Score


def result(skill, data=None, scores=(), links=(), version="rel 1", accessed="2026-10-09T10:00:00Z"):
    return SkillResult(skill=skill, ok=True, evidence=[Evidence(source=skill, summary="", data=data or {}, scores=list(scores),
                                                                links=list(links), version=version, accessed=accessed)])


class CriterionSourceTests(unittest.TestCase):
    def test_each_criterion_names_its_records(self):
        ctx = CaseContext(variant=BRCA1, annotations={"consequence": ["missense_variant"], "gene": "BRCA1",
                                                      "gene_context": {"moi": ["AD"]}})
        record = {"id": "123", "accession": "VCV000000123", "classification": "Pathogenic",
                  "review_status": "criteria provided, multiple submitters, no conflicts", "title": "p.Thr1667Ile"}
        results = [
            result("gnomad", {"found": False}, links=["https://gnomad.broadinstitute.org/variant/x"], version="gnomAD v4.1"),
            result("ensembl_vep", {}, [Score(tool="REVEL", name="s", value=0.95, display="0.95")],
                   links=["https://www.ensembl.org/x"], version="Ensembl release 115 (GRCh38)"),
            result("clinvar", {"match": "residue", "same_change_plp": [record]}, links=["https://www.ncbi.nlm.nih.gov/clinvar/"],
                   version="ClinVar, updated 2026-10-07"),
        ]
        papers = [{"pmid": "111", "stance": "pathogenic", "functional": "damaging", "link": "https://pubmed.ncbi.nlm.nih.gov/111/",
                   "title": "Assay", "accessed": "2026-10-09T10:01:00Z"}]
        out = {c["code"]: c for c in apply_rules(ctx, results, papers)["criteria"]}
        self.assertEqual(out["PM2"]["sources"], [{"name": "gnomAD", "url": "https://gnomad.broadinstitute.org/variant/x",
                                                  "version": "gnomAD v4.1", "accessed": "2026-10-09T10:00:00Z"}])
        self.assertEqual(out["PP3"]["sources"][0]["version"], "Ensembl release 115 (GRCh38)")
        self.assertEqual(out["PS1"]["sources"][0]["url"], "https://www.ncbi.nlm.nih.gov/clinvar/variation/123/")
        self.assertEqual(out["PS1"]["sources"][0]["version"], "ClinVar, updated 2026-10-07")
        self.assertEqual(out["PS3"]["sources"][0]["url"], "https://pubmed.ncbi.nlm.nih.gov/111/")
        self.assertEqual(out["PS3"]["sources"][0]["accessed"], "2026-10-09T10:01:00Z")

    def test_registry_stamps_access_time_and_release(self):
        ctx = CaseContext(variant=BRCA1)
        with patched_http():
            r = asyncio.run(registry.run("gnomad", ctx))
        self.assertTrue(r.ok, r.error)
        self.assertEqual(r.evidence[0].version, "gnomAD v4.1 (gnomad_r4)")
        self.assertRegex(r.evidence[0].accessed or "", r"^\d{4}-\d\d-\d\dT\d\d:\d\d:\d\dZ$")

    def test_release_lookups(self):
        def fake(request):
            if request.url.path.endswith("/info/data"):
                return httpx.Response(200, json={"releases": [115]})
            if "einfo" in request.url.path:
                return httpx.Response(200, json={"einforesult": {"dbinfo": [{"lastupdate": "2026/10/07 05:12"}]}})
            return httpx.Response(404)

        async def go():
            async with httpx.AsyncClient(transport=httpx.MockTransport(fake)) as http:
                return await _versions.ensembl_release(http, "GRCh38"), await _versions.clinvar_release(http)

        with mock.patch.dict(_versions._cache, clear=True):
            self.assertEqual(asyncio.run(go()), ("Ensembl release 115 (GRCh38)", "ClinVar, updated 2026-10-07"))

        async def down():
            async with httpx.AsyncClient(transport=httpx.MockTransport(lambda r: httpx.Response(503))) as http:
                return await _versions.ensembl_release(http)

        with mock.patch.dict(_versions._cache, clear=True):
            self.assertIsNone(asyncio.run(down()))  # the report then says "not reported"
            self.assertEqual(_versions._cache, {})  # and the next job tries again


class ReportTests(unittest.TestCase):
    RESULT = {
        "variant": {"chrom": "17", "pos": 43045712, "ref": "G", "alt": "A", "build": "GRCh38", "input": "x",
                    "variant_id": "17-43045712-G-A"},
        "annotations": {"gene": "BRCA1", "hgvsc": "NM_007294.4:c.5000C>T", "mane_select": "NM_007294.4",
                        "transcript_basis": "MANE Select"},
        "acmg_by_framework": {fw: {"classification": "Likely pathogenic", "points": 7, "criteria": [
            {"code": "PM2", "strength": "supporting", "rationale": "Absent <script>alert(1)</script>", "source": "gnomAD v4",
             "ref": "ACMG 2015 PM2", "sources": [{"name": "gnomAD", "url": "https://gnomad.broadinstitute.org/variant/x",
                                                   "version": "gnomAD v4.1", "accessed": "2026-10-09T10:00:00Z"}]},
            {"code": "PP3", "strength": "moderate", "rationale": "REVEL", "sources": [{"name": "bad", "url": "javascript:alert(1)"}]},
        ]} for fw in ("clingen", "clingen_table5", "acmg2015")},
        "literature": [{"pmid": "111", "title": "Assay", "link": "https://pubmed.ncbi.nlm.nih.gov/111/", "stance": "pathogenic"}],
        "scores": [], "evidence": [],
    }

    def test_render(self):
        page = report.render(self.RESULT, rule_set="acmg2015")
        self.assertIn('href="https://gnomad.broadinstitute.org/variant/x"', page)
        self.assertIn("gnomAD v4.1 · accessed 2026-10-09 10:00 UTC", page)
        self.assertNotIn("<script>alert(1)", page)  # text is escaped
        self.assertNotIn('href="javascript:', page)  # only http(s) links
        self.assertEqual(page.count('role="tab"'), 3)
        self.assertIn('data-fw="acmg2015" aria-selected="true"', page)
        self.assertIn("Print / PDF", page)
        sources = report.all_sources(self.RESULT)
        self.assertEqual(sources[0]["used_for"], ["PM2"])

    def test_endpoint(self):
        from fastapi.testclient import TestClient

        import jobs
        import main

        with patched_http(), mock.patch.object(jobs, "normalize", lambda text, build=None, **kw: [BRCA1]), \
                mock.patch.dict(os.environ, {"ANTHROPIC_API_KEY": ""}), TestClient(main.app) as client:
            job_id = client.post("/jobs", json={"variant": "NM_007294.4:c.5000C>T"}).json()["job_id"]
            for _ in range(200):
                if client.get(f"/jobs/{job_id}").json()["status"] != "running":
                    break
                time.sleep(0.05)
            page = client.get(f"/jobs/{job_id}/variants/{BRCA1.variant_id}/report")
            self.assertEqual(page.status_code, 200)
            self.assertIn("text/html", page.headers["content-type"])
            self.assertIn("All sources", page.text)
            self.assertIn("gnomAD v4.1 (gnomad_r4)", page.text)
            download = client.get(f"/jobs/{job_id}/variants/{BRCA1.variant_id}/report?download=true")
            self.assertIn("attachment", download.headers["content-disposition"])
            self.assertEqual(client.get(f"/jobs/{job_id}/variants/1-1-A-G/report").status_code, 404)


if __name__ == "__main__":
    unittest.main()
