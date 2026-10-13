"""CNVs: parsing and normalization (normalization/sv.py), the CNV skills against mocked Ensembl,
ClinGen, gnomAD and ClinVar responses, and the ACMG/ClinGen CNV points (services/cnv_rules.py).
Run from backend/: python -m unittest tests.test_cnv"""

import json
import unittest
from unittest import mock

import httpx

import tests.test_agents_skills  # noqa: F401  (sets VARIANT_INTERPRETER_SETTINGS_PATH)
from tests.test_agents_skills import run

from agents.chain import load_chain, run_chain  # noqa: E402
from normalization import NormalizationError  # noqa: E402
from normalization.sv import NormalizedSV, is_sv, normalize_any, normalize_sv  # noqa: E402
from services.cnv_rules import classify_cnv, intragenic_pvs1  # noqa: E402
from skills import CaseContext, gene_context, registry  # noqa: E402
from skills._cnv import coverage, reciprocal, relation  # noqa: E402
from skills.cnv_genes import exon_effect  # noqa: E402


def gene(gid, sym, start, end, strand=1, biotype="protein_coding"):
    return {"id": gid, "gene_id": gid, "external_name": sym, "biotype": biotype, "start": start, "end": end,
            "strand": strand, "canonical_transcript": f"{gid}T.1"}


def tsv(header, rows):
    return "#ClinGen dosage list\n#" + "\t".join(header) + "\n" + "\n".join("\t".join(r) for r in rows) + "\n"


GENE_HEADER = ["Gene Symbol", "Gene ID", "cytoBand", "Genomic Location", "Haploinsufficiency Score", "Triplosensitivity Score"]
REGION_HEADER = ["ISCA ID", "ISCA Region Name", "cytoBand", "Genomic Location", "Haploinsufficiency Score", "Triplosensitivity Score"]

# 22q11.2 deletion (DiGeorge): 45 protein-coding genes including TBX1, the recurrent ClinGen HI region.
DGS = (18912231, 21465672)
DGS_GENES = [gene(f"ENSG22{i:03d}", f"G22_{i}", 18950000 + i * 50000, 18960000 + i * 50000) for i in range(44)] + \
    [gene("ENSG00000184058", "TBX1", 19756703, 19783593)]
# An exon-level deletion inside the haploinsufficient gene HIG1 (exons 2-3, frameshift).
HIG1 = gene("ENSGHIG1", "HIG1", 1000, 20000)
HIG1_TX = {"id": "ENSTHIG1", "is_canonical": 1, "Translation": {"start": 1050, "end": 19100},
           "Exon": [{"start": s, "end": e} for s, e in [(1000, 1100), (3000, 3100), (5000, 5149), (8000, 8200), (12000, 12100), (19000, 20000)]]}

GENES_TSV = tsv(GENE_HEADER, [
    ["TBX1", "6997", "22q11.21", "chr22:19756703-19783593", "2", "1"],
    ["HIG1", "1", "5p15", "chr5:1000-20000", "3", "1"],
    ["PMP22", "5376", "17p12", "chr17:15229777-15265326", "40", "3"],
])
REGIONS_TSV = tsv(REGION_HEADER, [
    ["ISCA-37446", "22q11.2 recurrent (DGS/VCFS) region (proximal, A-D)", "22q11.21", "chr22:18912231-21465672", "3", "1"],
    ["ISCA-37406", "Charcot-Marie-Tooth syndrome type 1A (CMT1A) region", "17p12", "chr17:14194598-15567589", "40", "3"],
    ["ISCA-BENIGN", "Benign deletion region", "3p26", "chr3:100000-900000", "40", "40"],
])
BENIGN_GENES = [gene("ENSG3A", "OR3A", 300000, 310000)]
GNOMAD_SVS = {
    "3": [{"variant_id": "DEL_CHR3_1", "type": "DEL", "chrom": "3", "chrom2": None, "pos": 200000, "end": 610000,
           "af": 0.12, "ac": 100, "an": 800, "filters": ["PASS"], "length": 410000}],
    "22": [{"variant_id": "DEL_CHR22_1", "type": "DEL", "chrom": "22", "chrom2": None, "pos": 19000000, "end": 19010000,
            "af": 0.0001, "ac": 1, "an": 10000, "filters": ["PASS"], "length": 10000}],
}
CLINVAR = {
    "1001": {"accession": "VCV000001001", "title": "GRCh38/hg38 22q11.21(chr22:18900000-21500000)x1",
             "obj_type": "copy number loss",
             "germline_classification": {"description": "Pathogenic", "review_status": "criteria provided, single submitter",
                                         "trait_set": [{"trait_name": "DiGeorge syndrome"}]},
             "variation_set": [{"variant_type": "copy number loss", "variation_loc": [
                 {"status": "current", "assembly_name": "GRCh38", "chr": "22", "start": "18900000", "stop": "21500000"}]}]},
}


def fake(request: httpx.Request) -> httpx.Response:
    url = str(request.url)
    if "/overlap/region/human/" in url:
        region = url.split("/overlap/region/human/")[1].split("?")[0]
        chrom, span = region.split(":")
        s, e = (int(x) for x in span.split("-"))
        pool = {"22": DGS_GENES, "5": [HIG1], "3": BENIGN_GENES, "17": [gene("ENSGPMP22", "PMP22", 15229777, 15265326)]}.get(chrom, [])
        return httpx.Response(200, json=[g for g in pool if g["start"] <= e and s <= g["end"]])
    if url.endswith("/lookup/id"):
        ids = json.loads(request.content)["ids"]
        return httpx.Response(200, json={i: {"Transcript": [HIG1_TX]} for i in ids if i == "ENSGHIG1"})
    if "ClinGen_gene_curation_list" in url:
        return httpx.Response(200, text=GENES_TSV)
    if "ClinGen_region_curation_list" in url:
        return httpx.Response(200, text=REGIONS_TSV)
    if "gnomad.broadinstitute.org/api" in url:
        body = json.loads(request.content)
        if "structural_variants" in body["query"]:
            chrom = body["variables"]["chrom"]
            return httpx.Response(200, json={"data": {"region": {"structural_variants": GNOMAD_SVS.get(chrom, [])}}})
        aliases = [line.split(":")[0].strip() for line in body["query"].splitlines() if "gene(" in line]
        return httpx.Response(200, json={"data": {a: {"symbol": a, "gnomad_constraint": {"pli": 0.99, "oe_lof_upper": 0.2}}
                                                  for a in aliases}})
    if "esearch.fcgi" in url:
        term = request.url.params.get("term", "")
        ids = ["1001"] if term.startswith("22[chr]") and "copy number loss" in term else []
        return httpx.Response(200, json={"esearchresult": {"idlist": ids}})
    if "esummary.fcgi" in url:
        ids = request.url.params.get("id", "").split(",")
        return httpx.Response(200, json={"result": {"uids": ids, **{i: CLINVAR[i] for i in ids if i in CLINVAR}}})
    return httpx.Response(404, json={})


def score(text):
    v = normalize_sv(text, allow_remote=False)[0]
    ctx = CaseContext(variant=v)
    real = httpx.AsyncClient

    async def emit(*_):
        pass

    with mock.patch.object(registry.httpx, "AsyncClient", lambda **kw: real(transport=httpx.MockTransport(fake))):
        result = run(run_chain(load_chain("cnv"), ctx, emit))
    return ctx, result


def codes(result):
    return {c["code"]: c["points"] for c in result["acmg"]["criteria"]}


class ParsingTests(unittest.TestCase):
    def test_symbolic_vcf_record(self):
        v = normalize_sv("7\t117480024\tsv1\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=117668665;CIPOS=-100,100;CIEND=-50,50\tGT:CN\t0/1:1")[0]
        self.assertEqual((v.chrom, v.pos, v.end, v.sv_type, v.copy_number), ("7", 117480025, 117668665, "DEL", 1))
        self.assertEqual((v.outer_start, v.inner_start, v.inner_end, v.outer_end), (117479925, 117480125, 117668615, 117668715))
        self.assertFalse(v.precise)
        self.assertEqual(v.variant_id, "7-117480025-117668665-DEL")

    def test_cnv_allele_uses_copy_number(self):
        self.assertEqual(normalize_sv("22 18912231 . T <CNV> . PASS SVTYPE=CNV;END=21465672 GT:CN ./.:3")[0].sv_type, "DUP")
        self.assertEqual(normalize_sv("22 18912231 . T <CN0> . PASS END=21465672")[0].sv_type, "DEL")
        self.assertEqual(normalize_sv("22 18912231 . T <DEL> . PASS SVLEN=-1000")[0].end, 18913231)
        with self.assertRaises(NormalizationError):
            normalize_sv("22 18912231 . T <CNV> . PASS END=21465672")  # no CN

    def test_other_notations(self):
        iscn = normalize_sv("arr[GRCh38] 22q11.21(18912231_21465672)x1")[0]
        self.assertEqual((iscn.variant_id, iscn.input_format), ("22-18912231-21465672-DEL", "iscn"))
        self.assertEqual(normalize_sv("chr17:14,194,598-15,567,589 dup")[0].variant_id, "17-14194598-15567589-DUP")
        self.assertEqual(normalize_sv("DEL 7:117480025-117668665")[0].sv_type, "DEL")
        self.assertEqual(normalize_sv("7:117480025-117668665 x3")[0].sv_type, "DUP")
        h = normalize_sv("NC_000007.14:g.(117470000_117480025)_(117668665_?)del")[0]
        self.assertEqual((h.pos, h.end, h.outer_start, h.outer_end), (117480025, 117668665, 117470000, None))
        self.assertEqual(normalize_sv("NC_000007.14:g.117480025_117668665dup")[0].sv_type, "DUP")

    def test_large_sequence_deletion_and_small_variants(self):
        v = normalize_sv("1\t1000\t.\tA" + "C" * 1500 + "\tA")[0]
        self.assertEqual((v.pos, v.end, v.sv_type), (1001, 2500, "DEL"))
        for small in ("NC_000007.14:g.117480025_117480030del", "17-43045712-G-A", "1 100 . A G", "rs80357906"):
            self.assertIsNone(normalize_sv(small), small)

    def test_unsupported_and_incomplete(self):
        for text in ("2 1000 . N <FOO> . PASS SVTYPE=FOO;END=5000", "2 1000 . N <INV> . PASS SVTYPE=INV",
                     "7:1-100", "7:117480025-117668665 x2"):
            with self.assertRaises(NormalizationError, msg=text):
                normalize_sv(text)

    def test_normalize_any_keeps_small_variants(self):
        small = normalize_any("17-43045712-G-A", allow_remote=False)[0]
        self.assertFalse(is_sv(small))
        self.assertTrue(is_sv(normalize_any("chr17:14194598-15567589 dup", allow_remote=False)[0]))

    def test_case_round_trip_keeps_the_cnv(self):
        ctx = CaseContext(variant=normalize_sv("arr[GRCh38] 22q11.21(18912231_21465672)x1")[0])
        again = CaseContext.model_validate(ctx.model_dump(mode="json"))
        self.assertIsInstance(again.variant, NormalizedSV)
        small = CaseContext.model_validate({"variant": normalize_any("17-43045712-G-A", allow_remote=False)[0].model_dump()})
        self.assertNotIsInstance(small.variant, NormalizedSV)


class IntervalTests(unittest.TestCase):
    def test_overlap_helpers(self):
        self.assertEqual(relation(100, 200, 120, 150), "contained")
        self.assertEqual(relation(100, 200, 50, 250), "contains")
        self.assertEqual(relation(100, 200, 150, 250), "partial")
        self.assertIsNone(relation(100, 200, 201, 300))
        self.assertAlmostEqual(reciprocal(1, 100, 51, 150), 0.5)
        self.assertAlmostEqual(coverage(1, 100, [(1, 30), (20, 50), (91, 200)]), 0.6)

    def test_exon_effect_and_pvs1(self):
        eff = exon_effect(HIG1, HIG1_TX, 2900, 5200)
        self.assertEqual(eff["exons_hit"], [2, 3])
        self.assertEqual(eff["coding_bases_hit"], 251)
        self.assertFalse(eff["in_frame"])
        self.assertTrue(eff["nmd_expected"])
        self.assertEqual(intragenic_pvs1(eff, "DEL")[0], "very_strong")
        last = exon_effect(HIG1, HIG1_TX, 18000, 19050)
        self.assertTrue(last["only_last_exon"])
        self.assertFalse(last["nmd_expected"])

    def test_class_thresholds(self):
        self.assertEqual([classify_cnv(x) for x in (1.0, 0.9, 0.0, -0.9, -1.0)],
                         ["Pathogenic", "Likely pathogenic", "Uncertain significance", "Likely benign", "Benign"])


class ScoringTests(unittest.TestCase):
    def setUp(self):
        gene_context._cache.clear()

    def test_22q11_deletion_is_pathogenic(self):
        ctx, result = score("arr[GRCh38] 22q11.21(18912231_21465672)x1")
        got = codes(result)
        self.assertEqual(got["2A"], 1.0)
        self.assertEqual(got["3C"], 0.9)  # 45 protein-coding genes
        self.assertNotIn("2H", got)  # 2A already met
        self.assertNotIn("4O", got)  # only a rare overlapping deletion
        self.assertEqual(result["acmg"]["classification"], "Pathogenic")
        self.assertEqual(result["acmg"]["clinvar"]["accession"], "VCV000001001")
        self.assertEqual(result["acmg"]["clinvar"]["agreement"], "agrees")
        self.assertEqual(result["acmg_by_framework"], {"cnv": result["acmg"]})
        self.assertEqual(ctx.annotations["protein_coding_genes"], 45)

    def test_intragenic_frameshift_deletion(self):
        _, result = score("5:2900-5200 del")
        got = codes(result)
        self.assertEqual(got["2E"], 0.9)
        self.assertEqual(result["acmg"]["classification"], "Likely pathogenic")

    def test_benign_region_and_common_deletion(self):
        _, result = score("3:300000-600000 del")
        got = codes(result)
        self.assertEqual(got["2F"], -1.0)
        self.assertEqual(got["4O"], -1.0)
        self.assertEqual(result["acmg"]["classification"], "Benign")

    def test_cmt1a_duplication(self):
        _, result = score("chr17:14194598-15567589 dup")
        got = codes(result)
        self.assertEqual(got["2A"], 1.0)  # triplosensitive region; PMP22's HI score (40) does not count for a gain
        self.assertEqual(result["acmg"]["classification"], "Pathogenic")

    def test_small_variant_skills_do_not_apply_to_cnvs(self):
        ctx = CaseContext(variant=normalize_sv("5:2900-5200 del")[0])
        self.assertIsNotNone(registry.not_applicable(registry.get("gnomad"), ctx))
        self.assertIsNone(registry.not_applicable(registry.get("cnv_genes"), ctx))
        small = CaseContext(variant=normalize_any("17-43045712-G-A", allow_remote=False)[0])
        self.assertIsNotNone(registry.not_applicable(registry.get("cnv_genes"), small))


class JobTests(unittest.TestCase):
    def setUp(self):
        gene_context._cache.clear()

    def test_mixed_vcf_routes_cnvs_to_the_cnv_chain(self):  # other SVs: tests/test_sv.py
        import time

        from fastapi.testclient import TestClient

        import jobs
        import main
        from tests.test_agents_skills import BRCA1

        def normalize(line, build=None, **kw):
            return normalize_sv(line, allow_remote=False) or [BRCA1]

        vcf = ("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
               "17\t43045712\t.\tG\tA\t.\tPASS\t.\tGT\t0/1\n"
               "22\t18912230\tcnv1\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=21465672\tGT:CN\t0/1:1\n")
        real = httpx.AsyncClient
        with mock.patch.object(jobs, "normalize", normalize), \
                mock.patch.object(registry.httpx, "AsyncClient", lambda **kw: real(transport=httpx.MockTransport(fake))), \
                TestClient(main.app) as client:
            self.assertNotIn("cnv", [c["name"] for c in client.get("/chains").json()])
            job_id = client.post("/jobs/vcf", files={"file": ("mixed.vcf", vcf)}, data={"build": "GRCh38"}).json()["job_id"]
            for _ in range(200):
                job = client.get(f"/jobs/{job_id}").json()
                if job["status"] != "running":
                    break
                time.sleep(0.05)
        self.assertEqual(job["status"], "done")
        by_id = {r["variant"]["variant_id"]: r for r in job["results"]}
        self.assertEqual(set(by_id), {"17-43045712-G-A", "22-18912231-21465672-DEL"})
        self.assertEqual(by_id["22-18912231-21465672-DEL"]["acmg"]["framework"], "cnv")
        self.assertEqual(by_id["22-18912231-21465672-DEL"]["acmg"]["classification"], "Pathogenic")
        self.assertNotEqual(by_id["17-43045712-G-A"]["acmg"]["framework"], "cnv")
        tools = {e["skill"] for e in job["events"] if e["type"] == "tool_call" and e["variant_id"].endswith("DEL")}
        self.assertEqual(tools, {"cnv_genes", "clingen_cnv", "cnv_constraint", "gnomad_sv", "colorsdb", "dgv_gs", "decipher_cnv", "clinvar_cnv"})


if __name__ == "__main__":
    unittest.main()
