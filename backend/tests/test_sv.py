"""Inversions, insertions, breakends and complex SVs: parsing (normalization/sv.py), the breakpoint skill
(skills/sv_breakpoints.py), gnomAD-SV matching and the breakpoint rules (services/sv_rules.py), against the
mocked services of tests/test_cnv.py. Run from backend/: python -m unittest tests.test_sv"""

import time
import unittest
from unittest import mock

import httpx

from tests import test_cnv as fx  # mocked Ensembl, ClinGen, gnomAD and ClinVar
from tests.test_agents_skills import BRCA1, run

from agents.chain import load_chain, run_chain  # noqa: E402
from normalization.sv import is_cnv, is_sv, normalize_sv, structural_chain  # noqa: E402
from skills import CaseContext, gene_context, registry  # noqa: E402
from skills.sv_breakpoints import breakpoint_effect  # noqa: E402

COMMON_INV = {"variant_id": "INV_CHR3_1", "type": "INV", "chrom": "3", "chrom2": None, "pos": 2000100, "end": 2049900,
              "af": 0.05, "ac": 50, "an": 1000, "filters": ["PASS"], "length": 49800}


def score_sv(text):
    v = normalize_sv(text, allow_remote=False)[0]
    ctx = CaseContext(variant=v)
    real = httpx.AsyncClient

    async def emit(*_):
        pass

    with mock.patch.object(registry.httpx, "AsyncClient", lambda **kw: real(transport=httpx.MockTransport(fx.fake))), \
            mock.patch.dict(fx.GNOMAD_SVS, {"3": fx.GNOMAD_SVS["3"] + [COMMON_INV]}):
        result = run(run_chain(load_chain(structural_chain(v)), ctx, emit))
    return ctx, result


class ParsingTests(unittest.TestCase):
    def test_types(self):
        inv = normalize_sv("2 1000 . N <INV> . PASS SVTYPE=INV;END=50000")[0]
        self.assertEqual((inv.variant_id, inv.kind, inv.breakpoints()), ("2-1001-50000-INV", "sv", [("2", 1001), ("2", 50000)]))
        ins = normalize_sv("3 1000 . A <INS:ME:ALU> . PASS SVTYPE=INS;SVLEN=300")[0]
        self.assertEqual((ins.variant_id, ins.subtype, ins.svlen), ("3-1000-INS-ALU-300", "ALU", 300))
        cpx = normalize_sv("1 5000 . N <CPX> . PASS SVTYPE=CPX;END=90000;CPX_TYPE=dupINVdup")[0]
        self.assertEqual((cpx.variant_id, cpx.subtype), ("1-5001-90000-CPX", "dupINVdup"))
        tra = normalize_sv("9 5000 . N <TRA> . PASS SVTYPE=TRA;CHR2=4;END=100")[0]
        self.assertEqual(tra.variant_id, "4-100-9-5000-BND")  # lower side first
        self.assertEqual(normalize_sv("chr7:1000-80000 inv")[0].sv_type, "INV")
        self.assertEqual(normalize_sv("NC_000007.14:g.117480025_117668665inv")[0].sv_type, "INV")
        self.assertIsNone(normalize_sv("NC_000007.14:g.117480025_117480030inv"))  # small: sequence-variant path
        big_ins = normalize_sv("7\t100\t.\tA\tA" + "C" * 1200)[0]
        self.assertEqual((big_ins.sv_type, big_ins.svlen), ("INS", 1200))

    def test_breakend_mates_are_one_event(self):
        a = normalize_sv("2\t321681\tbnd_W\tG\tG]17:198982]\t.\tPASS\tSVTYPE=BND;MATEID=bnd_Y")[0]
        b = normalize_sv("17\t198982\tbnd_Y\tA\tA]2:321681]\t.\tPASS\tSVTYPE=BND;MATEID=bnd_W")[0]
        self.assertEqual(a.variant_id, b.variant_id)
        self.assertEqual(a.breakpoints(), [("2", 321681), ("17", 198982)])
        single = normalize_sv("5 200 . G G. . PASS SVTYPE=BND")[0]
        self.assertEqual(single.breakpoints(), [("5", 200)])
        self.assertIn("Single breakend", single.warnings[0])

    def test_kinds_and_chains(self):
        dele, inv = normalize_sv("5:2900-5200 del")[0], normalize_sv("5:2900-5200 inv")[0]
        self.assertTrue(is_cnv(dele) and is_sv(dele) and is_sv(inv) and not is_cnv(inv))
        self.assertEqual((structural_chain(dele), structural_chain(inv), structural_chain(BRCA1)), ("cnv", "sv", None))
        ctx = CaseContext(variant=inv)
        self.assertIsNone(registry.not_applicable(registry.get("sv_breakpoints"), ctx))
        self.assertIsNone(registry.not_applicable(registry.get("gnomad_sv"), ctx))
        self.assertIsNotNone(registry.not_applicable(registry.get("cnv_genes"), ctx))
        self.assertIsNotNone(registry.not_applicable(registry.get("gnomad"), ctx))
        self.assertIsNotNone(registry.not_applicable(registry.get("sv_breakpoints"), CaseContext(variant=dele)))
        again = CaseContext.model_validate(ctx.model_dump(mode="json"))
        self.assertEqual(again.variant.variant_id, inv.variant_id)

    def test_breakpoint_effect(self):
        self.assertEqual(breakpoint_effect(fx.HIG1, fx.HIG1_TX, 6000)["where"], "intron")
        e = breakpoint_effect(fx.HIG1, fx.HIG1_TX, 6000)
        self.assertEqual((e["number"], e["in_cds_span"], e["part"]), (3, True, "between coding exons"))
        self.assertEqual(breakpoint_effect(fx.HIG1, fx.HIG1_TX, 3050)["part"], "coding exon")
        self.assertEqual(breakpoint_effect(fx.HIG1, fx.HIG1_TX, 1020)["part"], "5' of the coding sequence")


class ScoringTests(unittest.TestCase):
    def setUp(self):
        gene_context._cache.clear()

    def test_translocation_splitting_a_haploinsufficient_gene(self):
        ctx, result = score_sv("5\t6000\tbnd1\tN\tN]17:15000000]\t.\tPASS\tSVTYPE=BND")
        got = {c["code"]: c["points"] for c in result["acmg"]["criteria"]}
        self.assertEqual(got["2E"], 0.9)
        self.assertIn("PE", got)  # PMP22 (TS 3) lies within 1 Mb of the chr17 breakpoint
        self.assertEqual(result["acmg"]["framework"], "sv")
        self.assertEqual(result["acmg"]["classification"], "Likely pathogenic")
        self.assertEqual(ctx.annotations["gene"], "HIG1")

    def test_inversion_inside_one_intron_does_not_split_the_gene(self):
        _, result = score_sv("5:5300-7000 inv")
        got = {c["code"] for c in result["acmg"]["criteria"]}
        self.assertNotIn("2E", got)
        self.assertTrue(any("same intron" in n for n in result["acmg"]["notes"]))

    def test_mobile_element_in_a_coding_exon(self):
        _, result = score_sv("5 3050 . A <INS:ME:ALU> . PASS SVTYPE=INS;SVLEN=300")
        self.assertEqual({c["code"]: c["points"] for c in result["acmg"]["criteria"]}["2E"], 0.9)
        _, intronic = score_sv("5 6000 . A <INS:ME:ALU> . PASS SVTYPE=INS;SVLEN=300")
        self.assertNotIn("2E", {c["code"] for c in intronic["acmg"]["criteria"]})

    def test_intergenic_common_inversion_is_benign(self):
        _, result = score_sv("3:2000000-2050000 inv")
        got = {c["code"]: c["points"] for c in result["acmg"]["criteria"]}
        self.assertEqual((got["1B"], got["4O"]), (-0.6, -1.0))
        self.assertEqual(result["acmg"]["classification"], "Benign")


class JobTests(unittest.TestCase):
    def setUp(self):
        gene_context._cache.clear()

    def test_vcf_keeps_file_order_and_interprets_every_sv_type(self):
        from fastapi.testclient import TestClient

        import jobs
        import main

        def normalize(line, build=None, **kw):
            return normalize_sv(line, allow_remote=False) or [BRCA1.model_copy(update={"pos": int(line.split("\t")[1])})]

        rows = [
            "5\t6000\tbnd1\tN\tN]17:15000000]\t.\tPASS\tSVTYPE=BND;MATEID=bnd2",
            "17\t43045712\t.\tG\tA",
            "5\t5299\t.\tN\t<INV>\t.\tPASS\tSVTYPE=INV;END=7000",
            "17\t15000000\tbnd2\tN\tN]5:6000]\t.\tPASS\tSVTYPE=BND;MATEID=bnd1",  # the mate: same event
            "22\t18912230\t.\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=21465672",
            "5\t3050\t.\tA\t<INS:ME:ALU>\t.\tPASS\tSVTYPE=INS;SVLEN=300",
            "17\t43045800\t.\tG\tA",
        ]
        vcf = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n" + "\n".join(rows) + "\n"
        real = httpx.AsyncClient
        with mock.patch.object(jobs, "normalize", normalize), \
                mock.patch.object(registry.httpx, "AsyncClient", lambda **kw: real(transport=httpx.MockTransport(fx.fake))), \
                TestClient(main.app) as client:
            job_id = client.post("/jobs/vcf", files={"file": ("sv.vcf", vcf)}, data={"build": "GRCh38", "max_variants": "4"}).json()["job_id"]
            for _ in range(200):
                job = client.get(f"/jobs/{job_id}").json()
                if job["status"] != "running":
                    break
                time.sleep(0.05)
        self.assertEqual(job["status"], "done")
        # The first 4 distinct variants in file order: the mate record repeats the translocation.
        taken = [v["variant_id"] for e in job["events"] if e["type"] == "normalized" for v in e["variants"]]
        self.assertEqual(taken, ["5-6000-17-15000000-BND", "17-43045712-G-A", "5-5300-7000-INV", "22-18912231-21465672-DEL"])
        frameworks = {r["variant"]["variant_id"]: r["acmg"]["framework"] for r in job["results"]}
        self.assertEqual(frameworks["5-6000-17-15000000-BND"], "sv")
        self.assertEqual(frameworks["5-5300-7000-INV"], "sv")
        self.assertEqual(frameworks["22-18912231-21465672-DEL"], "cnv")
        self.assertNotIn(frameworks["17-43045712-G-A"], ("sv", "cnv"))
        self.assertFalse(any(e["type"] == "normalization_error" for e in job["events"]))


if __name__ == "__main__":
    unittest.main()
