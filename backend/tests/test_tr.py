"""Tandem repeats: parsing (<CNV:TR>, ExpansionHunter <STRn>, TRGT), the STRchive locus skill (skills/repeat_loci.py)
and classification by repeat count (services/tr_rules.py), against a mocked STRchive catalog.
Run from backend/: python -m unittest tests.test_tr"""

import json
import re
import time
import unittest
from unittest import mock

import httpx

from tests import test_cnv as fx
from tests.test_agents_skills import BRCA1, run

from agents.chain import load_chain, run_chain  # noqa: E402
from normalization.models import NormalizationError  # noqa: E402
from normalization.sv import is_sv, is_tr, normalize_sv, structural_chain  # noqa: E402
from skills import CaseContext, gene_context, registry  # noqa: E402
from skills import trexplorer  # noqa: E402
from skills.repeat_loci import CATALOG, motif_key  # noqa: E402

# HTT, FMR1 and RFC1 as STRchive lists them (fields the app reads; RFC1's unknown motifs shortened).
STRCHIVE = [{'id': 'FXS_FMR1',
  'gene': 'FMR1',
  'disease': 'Fragile X syndrome (FXS), fragile X-associated tremor/ataxia syndrome (FXTAS), and fragile '
             'X-associated primary ovarian insufficiency FXPOI/POF1',
  'disease_id': 'FXS, FXTAS, POF1',
  'inheritance': ['XD'],
  'evidence': ['Definitive'],
  'chrom': 'chrX',
  'start_hg38': 147912049,
  'stop_hg38': 147912111,
  'start_hg19': 146993567,
  'stop_hg19': 146993629,
  'location_in_gene': "5' UTR",
  'motif_len': 3,
  'ref_copies': 20.6667,
  'pathogenic_motif_reference_orientation': ['CGG'],
  'benign_motif_reference_orientation': [],
  'unknown_motif_reference_orientation': [],
  'reference_motif_reference_orientation': ['CGG'],
  'locus_tags': ['somatic_instability',
                 'anticipation',
                 'maternal_expansion',
                 'length_affects_onset',
                 'length_affects_penetrance',
                 'length_affects_phenotype',
                 'length_affects_severity',
                 'motif_affects_instability'],
  'genereviews': ['NBK1384'],
  'benign_min': 5,
  'benign_max': 44,
  'intermediate_min': 45,
  'intermediate_max': 200,
  'pathogenic_min': 201,
  'pathogenic_max': 2000},
 {'id': 'HD_HTT',
  'gene': 'HTT',
  'disease': 'Huntington disease',
  'disease_id': 'HD',
  'inheritance': ['AD'],
  'evidence': ['Definitive'],
  'chrom': 'chr4',
  'start_hg38': 3074876,
  'stop_hg38': 3074933,
  'start_hg19': 3076603,
  'stop_hg19': 3076660,
  'location_in_gene': 'Coding Exon 1',
  'motif_len': 3,
  'ref_copies': 21.3,
  'pathogenic_motif_reference_orientation': ['CAG'],
  'benign_motif_reference_orientation': [],
  'unknown_motif_reference_orientation': [],
  'reference_motif_reference_orientation': ['CAG'],
  'locus_tags': ['somatic_instability',
                 'anticipation',
                 'paternal_expansion',
                 'length_affects_onset',
                 'length_affects_penetrance',
                 'length_affects_phenotype',
                 'length_affects_severity',
                 'motif_affects_instability',
                 'motif_affects_onset',
                 'motif_affects_penetrance',
                 'proposed_modifier'],
  'genereviews': ['NBK1305'],
  'benign_min': 6,
  'benign_max': 26,
  'intermediate_min': 27,
  'intermediate_max': 35,
  'pathogenic_min': 36,
  'pathogenic_max': 250},
 {'id': 'CANVAS_RFC1',
  'gene': 'RFC1',
  'disease': 'Cerebellar ataxia, neuropathy, and vestibular areflexia syndrome',
  'disease_id': 'CANVAS',
  'inheritance': ['AR'],
  'evidence': ['Definitive'],
  'chrom': 'chr4',
  'start_hg38': 39348424,
  'stop_hg38': 39348483,
  'start_hg19': 39350044,
  'stop_hg19': 39350103,
  'location_in_gene': 'Intron 2',
  'motif_len': 5,
  'ref_copies': 11.8,
  'pathogenic_motif_reference_orientation': ['AAGGG', 'ACAGG', 'AAAGG', 'CAGGG'],
  'benign_motif_reference_orientation': ['AAAAG', 'AAAGGG'],
  'unknown_motif_reference_orientation': ['AAAAA', 'AAAAC', 'AACGG'],
  'reference_motif_reference_orientation': ['AAAAG'],
  'locus_tags': ['motif_affects_penetrance', 'length_affects_onset', 'length_affects_severity'],
  'genereviews': ['NBK564656'],
  'benign_min': 0,
  'benign_max': 11,
  'intermediate_min': 11,
  'intermediate_max': 200,
  'pathogenic_min': 400,
  'pathogenic_max': 2750}]


# gnomAD STR: HTT only (FMR1 in the list without details is never matched here; RFC1 is absent, so STRchive is used).
GNOMAD_STR_LIST = [
    {"id": "HTT", "gene": {"symbol": "HTT"}, "reference_repeat_unit": "CAG",
     "main_reference_region": {"reference_genome": "GRCh38", "chrom": "chr4", "start": 3074877, "stop": 3074933}},
    {"id": "FMR1", "gene": {"symbol": "FMR1"}, "reference_repeat_unit": "CGG",
     "main_reference_region": {"reference_genome": "GRCh38", "chrom": "chrX", "start": 147912051, "stop": 147912110}},
]
GNOMAD_HTT = {
    **GNOMAD_STR_LIST[0], "gene": {"symbol": "HTT", "ensembl_id": "ENSG00000197386"}, "stripy_id": "HTT", "strchive_id": "HD_HTT",
    "associated_diseases": [{"name": "Huntington disease", "symbol": "HD", "omim_id": "143100", "inheritance_mode": "Autosomal dominant",
                             "notes": None, "repeat_size_classifications": [
                                 {"classification": "Normal", "min": None, "max": 26},
                                 {"classification": "Intermediate", "min": 27, "max": 35},
                                 {"classification": "Reduced penetrance", "min": 36, "max": 39},
                                 {"classification": "Pathogenic", "min": 40, "max": None}]}],
    "repeat_units": [{"repeat_unit": "CAG", "classification": "pathogenic"}],
    "allele_size_distribution": [
        {"ancestry_group": "afr", "sex": "XX", "repunit": "CAG",
         "distribution": [{"repunit_count": 17, "frequency": 500}, {"repunit_count": 19, "frequency": 400}, {"repunit_count": 42, "frequency": 1}]},
        {"ancestry_group": "nfe", "sex": "XY", "repunit": "CAG",
         "distribution": [{"repunit_count": 17, "frequency": 600}, {"repunit_count": 21, "frequency": 299}]},
    ],
}
# TRExplorer rows: the RBCK1 TG repeat from the VIP example (common lengths) and an AC repeat with no long alleles.
TREX_ROWS = {
    20: [{"LocusId": "20-417395-417423-TG", "ReferenceRegion": "chr20:417395-417423", "start_0based": 417395, "end_1based": 417423,
          "ReferenceMotif": "TG", "CanonicalMotif": "AC", "NumRepeatsInReference": 14, "KnownDiseaseAssociatedLocus": None,
          "ManeGeneName": "RBCK1", "ManeGeneRegion": "intron", "TenK10K_AlleleHistogram": "12x:100,13x:400,14x:2500,15x:600,16x:200,18x:50",
          "HPRC256_AlleleHistogram": "14x:300,15x:150,16x:62", "AoU1027_Median": 14, "AoU1027_99thPercentile": 17,
          "AoU1027_MaxAllele": 19, "AoU1027_NumCalledAlleles": 2054}],
    1: [{"LocusId": "1-999999-1000030-AC", "ReferenceRegion": "chr1:999999-1000030", "start_0based": 999999, "end_1based": 1000030,
         "ReferenceMotif": "AC", "CanonicalMotif": "AC", "NumRepeatsInReference": 15, "KnownDiseaseAssociatedLocus": None,
         "ManeGeneName": None, "ManeGeneRegion": None, "TenK10K_AlleleHistogram": "15x:3800,16x:50",
         "HPRC256_AlleleHistogram": None, "AoU1027_Median": None, "AoU1027_99thPercentile": None, "AoU1027_MaxAllele": None,
         "AoU1027_NumCalledAlleles": None}],
}
TREX_TABLE = {"id": trexplorer.TABLE}


def fake(request: httpx.Request) -> httpx.Response:
    url = str(request.url)
    if url == CATALOG:
        return httpx.Response(200, json=STRCHIVE)
    if url == trexplorer.QUERY_URL:
        sql = json.loads(request.content)["sql"]
        if TREX_TABLE["id"] not in sql:
            return httpx.Response(404, json={"error": "Not found: Table"})
        index = int(re.search(r"chrom_index = (\d+)", sql).group(1))
        return httpx.Response(200, json={"rows": TREX_ROWS.get(index, [])})
    if url == trexplorer.PORTAL_SOURCE:
        return httpx.Response(200, text=f"<script>const TABLE_ID = '{TREX_TABLE['id']}'</script>")
    if "gnomad.broadinstitute.org/api" in url:
        body = json.loads(request.content)
        if "short_tandem_repeats(" in body["query"]:
            return httpx.Response(200, json={"data": {"short_tandem_repeats": GNOMAD_STR_LIST}})
        if "short_tandem_repeat(" in body["query"]:
            found = GNOMAD_HTT if body["variables"]["id"] == "HTT" else None
            return httpx.Response(200, json={"data": {"short_tandem_repeat": found}})
    return fx.fake(request)


def classify(text):
    v = normalize_sv(text, allow_remote=False)[0]
    ctx = CaseContext(variant=v)
    real = httpx.AsyncClient

    async def emit(*_):
        pass

    with mock.patch.object(registry.httpx, "AsyncClient", lambda **kw: real(transport=httpx.MockTransport(fake))):
        result = run(run_chain(load_chain(structural_chain(v)), ctx, emit))
    return ctx, result["acmg"]


def htt(count):
    return f"4\t3074876\t.\tC\t<CNV:TR>\t.\tPASS\tEND=3074933;RN=1;RUS=CAG;RUC={count}"


class ParsingTests(unittest.TestCase):
    def test_vcf44_expansionhunter_and_trgt(self):
        v = normalize_sv(htt(45))[0]
        self.assertEqual((v.kind, v.variant_id, v.motif, v.repeat_count), ("tr", "4-3074877-3074933-TR-CAG-45", "CAG", 45))
        self.assertTrue(is_tr(v) and is_sv(v))
        self.assertEqual(structural_chain(v), "tr")
        two = normalize_sv("4\t3074876\t.\tC\t<CNV:TR>,<CNV:TR>\t.\tPASS\tEND=3074933;RN=1,1;RUS=CAG,CAG;RUC=19,45")
        self.assertEqual([x.repeat_count for x in two], [19, 45])
        by_bases = normalize_sv("4\t3074876\t.\tC\t<CNV:TR>\t.\tPASS\tEND=3074933;RUS=CAG;RB=120")[0]
        self.assertEqual(by_bases.repeat_count, 40)
        eh = normalize_sv("X\t147912048\t.\tG\t<STR230>\t.\tPASS\tEND=147912111;REF=20;RU=CGG;REPID=FMR1\tGT:REPCN\t1:230")[0]
        self.assertEqual((eh.motif, eh.repeat_count, eh.ref_count), ("CGG", 230, 20))
        trgt = normalize_sv("4\t3074876\t.\tCAGCAGCAG\tCAGCAGCAGCAGCAGCAG\t.\tPASS\tTRID=HTT;END=3074933;MOTIFS=CAG\tGT:MC\t0/1:3,6")[0]
        self.assertEqual((trgt.kind, trgt.repeat_count), ("tr", 6))

    def test_expansionhunter_fields_under_cnv_tr(self):
        # As the VIP pipeline writes ExpansionHunter calls: <CNV:TR>, RU and REF in INFO, REPCN per allele in GT order.
        line = ("chr20\t417395\t.\tT\t<CNV:TR>\t.\tPASS\tAC=1;AN=2;END=417423;REF=14;REPID=chr20_417395_417423;RL=28;RU=TG;"
                "SVTYPE=STR\tGT:ADSP:REPCI:REPCN:SO\t0/1:4/2:14-14/15-15:14/15:SPANNING/SPANNING")
        v = normalize_sv(line)[0]
        self.assertEqual((v.variant_id, v.motif, v.repeat_count, v.ref_count), ("20-417396-417423-TR-TG-15", "TG", 15, 14))
        het = normalize_sv(line.replace("0/1:", "1/2:").replace("<CNV:TR>", "<CNV:TR>,<CNV:TR>").replace("14/15:SP", "12/30:SP"))
        self.assertEqual([x.repeat_count for x in het], [12, 30])

    def test_missing_count_is_explained(self):
        with self.assertRaisesRegex(NormalizationError, "RUC, RB or FORMAT REPCN"):
            normalize_sv("4\t3074876\t.\tC\t<CNV:TR>\t.\tPASS\tEND=3074933;RUS=CAG")

    def test_motif_key_ignores_rotation_and_strand(self):
        self.assertEqual({motif_key(m) for m in ("CAG", "AGC", "GCA", "CTG", "TGC", "GCT")}, {"AGC"})


class ClassificationTests(unittest.TestCase):
    def setUp(self):
        gene_context._cache.clear()

    def test_htt_ranges_from_gnomad(self):
        ctx, a = classify(htt(42))
        self.assertEqual((a["framework"], a["classification"]), ("tr", "Pathogenic"))
        self.assertEqual(ctx.annotations["gene"], "HTT")
        self.assertEqual((a["repeat"]["range_source"], a["repeat"]["ranges"]["pathogenic"]), ("gnomAD STR", [40, None]))
        pop = next(c for c in a["criteria"] if c["code"] == "Population")
        self.assertIn("1 of 1,800 gnomAD alleles", pop["rationale"])
        self.assertEqual(classify(htt(38))[1]["classification"], "Uncertain significance")  # reduced penetrance
        self.assertEqual(classify(htt(30))[1]["classification"], "Uncertain significance")
        self.assertEqual(classify(htt(19))[1]["classification"], "Benign")

    def test_strchive_when_gnomad_is_down(self):
        def down(request):
            if "gnomad.broadinstitute.org" in str(request.url):
                return httpx.Response(503)
            return fake(request)
        v = normalize_sv(htt(45), allow_remote=False)[0]
        real = httpx.AsyncClient

        async def emit(*_):
            pass
        with mock.patch.object(registry.httpx, "AsyncClient", lambda **kw: real(transport=httpx.MockTransport(down))):
            a = run(run_chain(load_chain("tr"), CaseContext(variant=v), emit))["acmg"]
        self.assertEqual((a["classification"], a["repeat"]["range_source"]), ("Pathogenic", "STRchive"))
        self.assertTrue(any("gnomAD STR could not be reached" in n for n in a["notes"]))

    def test_written_on_the_other_strand_or_rotated(self):
        _, a = classify("4\t3074876\t.\tC\t<CNV:TR>\t.\tPASS\tEND=3074933;RUS=CTG;RUC=45")
        self.assertEqual(a["classification"], "Pathogenic")

    def test_recessive_locus_and_benign_motif(self):
        rfc1 = "4\t39348423\t.\tA\t<CNV:TR>\t.\tPASS\tEND=39348483;RUS={};RUC=800"
        _, a = classify(rfc1.format("AAGGG"))
        self.assertEqual(a["classification"], "Pathogenic")
        self.assertTrue(any("recessive" in n for n in a["notes"]))
        _, benign = classify(rfc1.format("AAAAG"))
        self.assertEqual(benign["classification"], "Benign")

    def test_common_length_elsewhere_is_likely_benign(self):
        line = ("chr20\t417395\t.\tT\t<CNV:TR>\t.\tPASS\tEND=417423;REF=14;RU=TG;SVTYPE=STR\tGT:REPCN\t0/1:14/15")
        ctx, a = classify(line)
        self.assertEqual(a["classification"], "Likely benign")
        self.assertEqual([c["code"] for c in a["criteria"]], ["Locus", "Population"])
        self.assertEqual(ctx.annotations["gene"], "RBCK1")
        self.assertEqual([p["cohort"] for p in a["repeat"]["population"]], ["TenK10K", "HPRC", "All of Us"])

    def test_rare_length_elsewhere_stays_uncertain(self):
        _, a = classify("1\t1000000\t.\tA\t<CNV:TR>\t.\tPASS\tEND=1000030;RUS=AC;RUC=40")
        self.assertEqual(a["classification"], "Uncertain significance")
        self.assertTrue(any("longer than any allele seen" in n for n in a["notes"]))

    def test_trexplorer_table_name_is_refreshed(self):
        old = trexplorer._table["id"]
        try:
            with mock.patch.dict(TREX_TABLE, {"id": "catalog_newer"}):
                _, a = classify("1\t1000000\t.\tA\t<CNV:TR>\t.\tPASS\tEND=1000030;RUS=AC;RUC=40")
                self.assertEqual(trexplorer._table["id"], "catalog_newer")
                self.assertIn("Population", [c["code"] for c in a["criteria"]])
        finally:
            trexplorer._table["id"] = old


class JobTests(unittest.TestCase):
    def setUp(self):
        gene_context._cache.clear()

    def test_repeat_in_a_mixed_vcf(self):
        from fastapi.testclient import TestClient

        import jobs
        import main

        def normalize(line, build=None, **kw):
            return normalize_sv(line, allow_remote=False) or [BRCA1.model_copy(update={"pos": int(line.split("\t")[1])})]

        rows = [
            "17\t43045712\t.\tG\tA",
            "4\t3074876\t.\tC\t<CNV:TR>\t.\tPASS\tEND=3074933;RN=1;RUS=CAG;RUC=45\tGT:CN\t0/1:1.5",
            "4\t3074876\t.\tCAGCAG\tCAGCAGCAGCAG\t.\tPASS\tTRID=HTT;END=3074933;MOTIFS=CAG\tGT:MC\t0/1:2,40",
        ]
        vcf = "##fileformat=VCFv4.4\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n" + "\n".join(rows) + "\n"
        real = httpx.AsyncClient
        with mock.patch.object(jobs, "normalize", normalize), \
                mock.patch.object(registry.httpx, "AsyncClient", lambda **kw: real(transport=httpx.MockTransport(fake))), \
                TestClient(main.app) as client:
            job_id = client.post("/jobs/vcf", files={"file": ("tr.vcf", vcf)}, data={"build": "GRCh38"}).json()["job_id"]
            for _ in range(200):
                job = client.get(f"/jobs/{job_id}").json()
                if job["status"] != "running":
                    break
                time.sleep(0.05)
        self.assertEqual(job["status"], "done")
        got = {r["variant"]["variant_id"]: (r["acmg"]["framework"], r["acmg"]["classification"]) for r in job["results"]}
        self.assertEqual(got["4-3074877-3074933-TR-CAG-45"], ("tr", "Pathogenic"))
        self.assertEqual(got["4-3074876-3074933-TR-CAG-40"], ("tr", "Pathogenic"))
        self.assertEqual(len(got), 3)


if __name__ == "__main__":
    unittest.main()
