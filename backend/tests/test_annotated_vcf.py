import os
import re
import sys
import time
import unittest
from unittest import mock

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from services import annotated_vcf  # noqa: E402


def result(vid, cls="Likely pathogenic", scores=(), criteria=(("PM2", "supporting"), ("PP3", "strong")), **acmg):
    return {
        "variant": {"variant_id": vid, "chrom": vid.split("-")[0], "pos": int(vid.split("-")[1]),
                    "ref": vid.split("-")[2], "alt": vid.split("-")[3]},
        "annotations": {"gene": "BRCA1", "hgvsc": "NM_007294.4:c.5000C>T", "hgvsp": "NP_009225.1:p.(Ala1667Val)",
                        "consequence": ["missense_variant"]},
        "scores": [{"tool": t, "name": n, "value": v, "display": str(v), "threshold": th} for t, n, v, th in scores],
        "failed_tools": [{"skill": "spliceai", "error": "timeout"}],
        "acmg": {"classification": cls, "criteria": [{"code": c, "strength": s} for c, s in criteria], "points": 5,
                 "framework": "clingen", "classified_by": "rules", "rules_classification": cls, **acmg},
        "acmg_by_framework": {"acmg2015": {"classification": "Uncertain significance", "criteria": [], "framework": "acmg2015"}},
    }


def info(line):
    return dict(f.split("=", 1) for f in line.split("\t")[7].split(";") if "=" in f)


def declared(text):
    return {m.group(1): m.group(2) for m in re.finditer(r"##INFO=<ID=([^,]+),Number=[^,]+,Type=([^,]+)", text)}


class AnnotatedVcfTests(unittest.TestCase):
    def test_records_are_kept_and_annotated_per_allele(self):
        vcf = {
            "header": ["##fileformat=VCFv4.2", "##contig=<ID=17>", "##INFO=<ID=DP,Number=1,Type=Integer,Description=\"Depth\">",
                       '##INFO=<ID=VI_OLD,Number=A,Type=String,Description="from an earlier run">'],
            "columns": "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1",
            "records": ["17\t100\trs1\tG\tA\t50\tPASS\tDP=10;VI_OLD=x\tGT\t0/1",
                        "17\t200\t.\tC\tT,*,G\t.\t.\t.\tGT\t1/2",
                        "17\t300\t.\tA\tC\t.\t.\tDP=3\tGT\t0/1"],
            "ids": {"1": ["17-100-G-A"], "2": ["17-200-C-T", "17-200-C-G"], "3": ["17-300-A-C"]},
        }
        results = [
            result("17-100-G-A", scores=[("REVEL", "missense score", 0.91, ">= 0.932 supports PP3 strong"),
                                         ("SIFT", "prediction", "deleterious (0.01)", None),
                                         ("gnomAD v4", "allele count", 3, None)]),
            result("17-200-C-G", cls="Benign", scores=[("REVEL", "missense score", 0.1, None)], criteria=[("BA1", "stand_alone")]),
        ]
        text = annotated_vcf.build({"vcf": vcf, "input": "cohort.vcf"}, results)
        lines = text.splitlines()
        body = [l for l in lines if not l.startswith("#")]

        # The original records, in order, with their own INFO and samples; old VI_ fields and their header lines replaced.
        self.assertEqual([l.split("\t")[:7] for l in body], [r.split("\t")[:7] for r in vcf["records"]])
        self.assertEqual([l.split("\t")[8:] for l in body], [r.split("\t")[8:] for r in vcf["records"]])
        self.assertNotIn("VI_OLD", text)
        self.assertEqual(lines[0], "##fileformat=VCFv4.2")
        self.assertEqual(lines[-4], vcf["columns"])

        first = info(body[0])
        self.assertEqual(first["DP"], "10")
        self.assertEqual(first["VI_ACMG_CLASS"], "Likely_pathogenic")
        self.assertEqual(first["VI_ACMG_CRITERIA"], "PM2_supporting|PP3_strong")
        self.assertEqual(first["VI_REVEL_missense_score"], "0.91")
        self.assertEqual(first["VI_SIFT_prediction"], "deleterious_(0.01)")
        self.assertEqual(first["VI_FAILED_TOOLS"], "spliceai")
        self.assertEqual(first["VI_VARIANT"], "17-100-G-A")

        # Number=A: one value per ALT; '*' and the allele with no result are '.'.
        second = info(body[1])
        self.assertEqual(second["VI_ACMG_CLASS"], ".,.,Benign")
        self.assertEqual(second["VI_REVEL_missense_score"], ".,.,0.1")
        self.assertNotIn("VI_SIFT_prediction", second)
        self.assertEqual(body[2].split("\t")[7], "DP=3")  # no result: unchanged

        # Every added field is declared once, with a type that fits its values.
        types = declared(text)
        for line in body:
            for key in info(line):
                self.assertIn(key, types)
        self.assertEqual(types["VI_REVEL_missense_score"], "Float")
        self.assertEqual(types["VI_gnomAD_v4_allele_count"], "Integer")
        self.assertEqual(types["VI_SIFT_prediction"], "String")
        self.assertIn('Description="REVEL: missense score (>= 0.932 supports PP3 strong)"', text)
        self.assertEqual(sum(l.startswith("##INFO=<ID=VI_ACMG_CLASS,") for l in lines), 1)

    def test_rule_set_picks_the_framework(self):
        text = annotated_vcf.build({"vcf": None}, [result("17-100-G-A")], "acmg2015")
        self.assertEqual(info(text.splitlines()[-1])["VI_ACMG_CLASS"], "Uncertain_significance")

    def test_reserved_characters_are_encoded(self):
        self.assertEqual(annotated_vcf.encode("a;b=c,d%"), "a%3Bb%3Dc%2Cd%25")
        self.assertEqual(annotated_vcf.encode(2.1e-06), "2.1e-06")

    def test_a_vcf_job_saved_without_its_records_gets_its_variants(self):
        text = annotated_vcf.build({"vcf": None, "input": "NM_007294.4:c.5000C>T"}, [result("17-43045712-G-A")])
        record = text.splitlines()[-1].split("\t")
        self.assertEqual(record[:5], ["17", "43045712", ".", "G", "A"])
        self.assertIn("##reference=GRCh38", text)

    def test_structural_variants(self):
        genes = [{"symbol": f"G{i}", "biotype": "protein_coding"} for i in range(120)] + [{"symbol": "LNC1", "biotype": "lncRNA"}]
        cnv = {
            "variant": {"variant_id": "22-18912231-21465672-DEL", "chrom": "22", "pos": 18912231, "end": 21465672, "ref": "N",
                        "alt": "<DEL>", "kind": "cnv", "sv_type": "DEL"},
            "annotations": {"cnv_genes": genes, "protein_coding_genes": 120, "omim_morbid_genes": ["G3", "G7"]},
            "evidence": [{"source": "clingen_cnv", "summary": "Established haploinsufficient region: 22q11.2 (whole); pLI \u2265 0.9."},
                         {"source": "gnomad_sv", "summary": "No gnomAD-SV v4 deletions overlap this 2.55 Mb loss."}],
            "scores": [],
            "acmg": {"classification": "Pathogenic", "framework": "cnv", "points": 1.9,
                     "criteria": [{"code": "2A", "points": 1.0}, {"code": "3C", "points": 0.9}]},
        }
        vcf = {"header": ["##fileformat=VCFv4.2"], "records": ["22\t18912230\t.\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=21465672"],
               "ids": {"1": ["22-18912231-21465672-DEL"]}}
        text = annotated_vcf.build({"vcf": vcf}, [cnv])
        fields = info(text.splitlines()[-1])
        self.assertEqual((fields["SVTYPE"], fields["END"]), ("DEL", "21465672"))
        self.assertEqual(fields["VI_ACMG_CRITERIA"], "2A(+1)|3C(+0.9)")
        self.assertEqual(fields["VI_SV_GENE_COUNT"], "120")
        self.assertTrue(fields["VI_SV_GENES"].endswith("|G99|+20_more"))
        self.assertEqual(fields["VI_OMIM_MORBID_GENES"], "G3|G7")
        self.assertEqual(fields["VI_clingen_cnv_summary"], "Established_haploinsufficient_region:_22q11.2_(whole)%3B_pLI_>%3D_0.9.")
        self.assertIn("VI_gnomad_sv_summary", declared(text))
        text.encode("ascii")  # every reader accepts it

        # A job saved before its VCF was kept: the SV is written as a VCF SV record.
        record = annotated_vcf.build({"vcf": None}, [cnv]).splitlines()[-1].split("\t")
        self.assertEqual(record[:5], ["22", "18912230", ".", "N", "<DEL>"])
        self.assertTrue(record[7].startswith("SVTYPE=DEL;END=21465672;"))

    def test_tandem_repeat_reads_back(self):
        from normalization.sv import normalize_any

        tr = {"variant": {"variant_id": "4-3074877-3074933-TR-CAG-45", "chrom": "4", "pos": 3074877, "end": 3074933, "ref": "C",
                          "alt": "<TR:HTT>", "kind": "tr", "sv_type": "TR", "motif": "CAG", "repeat_count": 45.0},
              "annotations": {"repeat_locus": "HTT"}, "evidence": [], "scores": [],
              "acmg": {"classification": "Pathogenic", "framework": "tr", "criteria": []}}
        text = annotated_vcf.build({"vcf": None}, [tr])
        self.assertTrue(text.startswith("##fileformat=VCFv4.4"))
        record = text.splitlines()[-1]
        self.assertEqual(record.split("\t")[:5], ["4", "3074876", ".", "C", "<CNV:TR>"])
        self.assertEqual(info(record)["RUC"], "45")
        self.assertEqual(info(record)["VI_REPEAT_LOCUS"], "HTT")
        # The app (and other readers) read the exported repeat back as the same variant.
        self.assertEqual([v.variant_id for v in normalize_any(record, build="GRCh38", trust_vcf=True)], [tr["variant"]["variant_id"]])


class AnnotatedVcfApiTests(unittest.TestCase):
    def test_vcf_job_download(self):
        from fastapi.testclient import TestClient

        import jobs
        import main
        from test_agents_skills import BRCA1

        def normalize(line, build=None, **kw):
            return [BRCA1.model_copy(update={"pos": int(line.split("\t")[1]), "alt": a}) for a in line.split("\t")[4].split(",")]

        async def fake_chain(chain, ctx, emit, keep=None):
            return result(ctx.variant.variant_id, scores=[("CADD", "PHRED", 27.3, None)])

        async def no_batch(cases):
            return None

        vcf = ("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
               "17\t1000\t.\tG\tA\t.\tPASS\tDP=5\n17\t1001\t.\tG\tA,C\t.\tPASS\t.\n")
        with mock.patch.object(jobs, "normalize", normalize), mock.patch.object(jobs, "run_chain", fake_chain), \
                mock.patch.object(jobs._batch, "preload", no_batch), TestClient(main.app) as client:
            job_id = client.post("/jobs/vcf", files={"file": ("cohort.vcf.gz", vcf)}).json()["job_id"]
            for _ in range(200):
                if client.get(f"/jobs/{job_id}").json()["status"] != "running":
                    break
                time.sleep(0.05)
            jobs._jobs.clear()  # reopened from the history
            response = client.get(f"/jobs/{job_id}/annotated.vcf")
            client.delete(f"/history/{job_id}")
        self.assertEqual(response.status_code, 200)
        self.assertIn('filename="cohort.annotated.vcf"', response.headers["content-disposition"])
        body = [l for l in response.text.splitlines() if not l.startswith("#")]
        self.assertEqual(info(body[0])["DP"], "5")
        self.assertEqual(info(body[0])["VI_CADD_PHRED"], "27.3")
        self.assertEqual(info(body[1])["VI_ACMG_CLASS"], "Likely_pathogenic,Likely_pathogenic")

    def test_single_variant_jobs_have_no_annotated_vcf(self):
        from fastapi.testclient import TestClient

        import jobs
        import main

        job = jobs._new_job("variant", "default", "17-43045712-G-A")
        job.results = [result("17-43045712-G-A")]
        job.status = "done"
        with TestClient(main.app) as client:
            self.assertEqual(client.get(f"/jobs/{job.id}/annotated.vcf").status_code, 409)
        jobs._jobs.pop(job.id, None)


if __name__ == "__main__":
    unittest.main()
