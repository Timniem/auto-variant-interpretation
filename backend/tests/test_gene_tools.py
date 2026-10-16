"""Offline tests for gene context, MaveDB functional scores and the PVS1 helper.
Run from backend/: python -m unittest tests.test_gene_tools"""

import unittest
from unittest import mock

import httpx

import tests.test_agents_skills as fx
from tests.test_agents_skills import BRCA1, patched_http, run  # also sets VARIANT_INTERPRETER_SETTINGS_PATH

from normalization.models import NormalizedVariant  # noqa: E402
from skills import CaseContext, registry  # noqa: E402
from skills import gene_context  # noqa: E402
from skills.mavedb_functional import classify, genomic_hgvs, primary_calibration  # noqa: E402
from skills.pvs1_helper import Transcript, nmd_predicted  # noqa: E402


async def direct(ctx, handler):
    """Run gene_context without the registry (which would re-annotate the gene from VEP)."""
    async with httpx.AsyncClient(transport=httpx.MockTransport(handler)) as http:
        return await gene_context.GeneContext().run(ctx, http)


class GeneContextTests(unittest.TestCase):
    def setUp(self):
        gene_context._cache.clear()

    def test_constraint_clingen_and_monarch(self):
        ctx = CaseContext(variant=BRCA1)
        with patched_http():
            result = run(registry.run("gene_context", ctx))
        self.assertTrue(result.ok, result.error)
        ev = result.evidence[0]
        diseases = ev.data["diseases"]
        self.assertEqual(diseases[0]["disease"], "hereditary breast ovarian cancer syndrome")  # Definitive before Limited
        self.assertEqual([d["source"] for d in diseases], ["ClinGen", "ClinGen", "OMIM"])  # Monarch adds what ClinGen lacks
        self.assertEqual(ev.data["haploinsufficiency"], "3")
        self.assertTrue(ev.data["lof_mechanism"])
        self.assertEqual(ctx.annotations["gene_context"]["moi"], ["AD", "AR"])
        scores = {s.name: s for s in ev.scores}
        self.assertEqual(scores["LOEUF"].display, "0.84")
        self.assertEqual(scores["LOEUF"].direction, "neutral")  # BRCA1 is not LoF-constrained in gnomAD
        self.assertEqual(scores["haploinsufficiency"].direction, "pathogenic")
        self.assertIn("Definitive (AD", scores["gene-disease validity"].display)
        self.assertIn("loss of function as mechanism: yes (ClinGen: sufficient evidence", ev.summary)
        self.assertEqual([v.kind for v in ev.views], ["table", "table"])

    def test_parsers(self):
        rows = gene_context.parse_validity_csv(fx.CLINGEN_VALIDITY_CSV)
        self.assertEqual(len(rows), 3)
        self.assertEqual(gene_context.pick(rows[0], "CLASSIFICATION"), "Limited")  # not CLASSIFICATION DATE
        dosage = gene_context.parse_dosage_tsv(fx.CLINGEN_DOSAGE_TSV)
        self.assertEqual(gene_context.pick(dosage[0], "Haploinsufficiency Score"), "3")
        self.assertEqual(gene_context.parse_validity_csv("not a csv"), [])

    def test_mechanism_rules(self):
        self.assertEqual(gene_context.lof_mechanism("40", None, [])[0], False)
        self.assertEqual(gene_context.lof_mechanism(None, {"oe_lof_upper": 0.3, "pli": 1.0}, [])[0], True)
        self.assertIsNone(gene_context.lof_mechanism(None, {"oe_lof_upper": 1.1, "pli": 0.0}, [])[0])
        recessive = [{"moi": "Autosomal recessive", "classification": "Definitive"}]
        self.assertTrue(gene_context.lof_mechanism(None, None, recessive)[0])

    def test_mechanism_cascade(self):
        constrained = {"oe_lof_upper": 0.3, "pli": 1.0}
        self.assertEqual(gene_context.lof_mechanism("3", constrained, [])[2], "ClinGen dosage")
        g2p = gene_context.g2p_lof([{"gene symbol": "X", "molecular mechanism": "loss of function", "confidence": "strong",
                                      "disease name": "X disorder"}])
        self.assertEqual(gene_context.lof_mechanism(None, constrained, [], g2p)[2], "Gene2Phenotype")
        self.assertIsNone(gene_context.g2p_lof([{"molecular mechanism": "loss of function", "confidence": "limited"}]))
        self.assertIsNone(gene_context.g2p_lof([{"molecular mechanism": "dominant negative", "confidence": "definitive"}]))
        self.assertEqual(gene_context.lof_mechanism(None, constrained, [], None, 5)[2], "ClinVar")
        self.assertEqual(gene_context.lof_mechanism(None, constrained, [], None, 2)[2], "gnomAD constraint")  # too few
        self.assertEqual(gene_context.lof_mechanism(None, None, [], None, 1)[:1], (None,))
        self.assertTrue(gene_context.lof_title("NM_1.1(G):c.10C>T (p.Arg4Ter)"))
        self.assertTrue(gene_context.lof_title("NM_1.1(G):c.10del (p.Glu4fs)"))
        self.assertFalse(gene_context.lof_title("NM_1.1(G):c.10C>T (p.Arg4Trp)"))

    def test_g2p_and_clinvar_decide_before_constraint(self):
        # No ClinGen dosage for TESTG: Gene2Phenotype establishes LoF; ClinVar is not queried.
        g = BRCA1.model_copy()
        ctx = CaseContext(variant=g, annotations={"gene": "TESTG", "gene_id": "ENSG00000012048"})
        calls = []
        real = fx.fake_http

        def spy(request):
            calls.append(str(request.url))
            return real(request)

        result = run(direct(ctx, spy))
        self.assertTrue(result.ok, result.error)
        self.assertEqual(ctx.annotations["gene_context"]["lof_source"], "Gene2Phenotype")
        self.assertFalse(any("db=clinvar" in u for u in calls))

        # FBN1 in G2P is dominant negative: fall through to ClinVar, which has 3 P/LP LoF records (1+ star).
        gene_context._cache.clear()
        summary = {"result": {"uids": ["1", "2", "3", "4"], **{
            str(i): {"title": f"NM_1.1(FBN1):c.{i}C>T (p.Arg{i}{'Ter' if i < 4 else 'Trp'})",
                     "germline_classification": {"description": "Pathogenic", "review_status": "criteria provided, single submitter"}}
            for i in range(1, 5)}}}

        def clinvar(request):
            url = str(request.url)
            if "esearch" in url and "db=clinvar" in url:
                return httpx.Response(200, json={"esearchresult": {"idlist": ["1", "2", "3", "4"]}})
            if "esummary" in url and "db=clinvar" in url:
                return httpx.Response(200, json=summary)
            return real(request)

        ctx = CaseContext(variant=g, annotations={"gene": "FBN1", "gene_id": "ENSG00000012048"})
        result = run(direct(ctx, clinvar))
        gc = ctx.annotations["gene_context"]
        self.assertEqual((gc["lof_mechanism"], gc["lof_source"]), (True, "ClinVar"))
        self.assertEqual(result.evidence[0].data["clinvar_lof"], 3)

    def test_one_source_down_still_answers(self):
        real = fx.fake_http

        def no_clingen(request):
            if "clinicalgenome.org" in str(request.url):
                return httpx.Response(503)
            return real(request)

        with mock.patch.object(fx, "fake_http", no_clingen), patched_http():
            result = run(registry.run("gene_context", CaseContext(variant=BRCA1)))
        self.assertTrue(result.ok, result.error)
        self.assertIn("ClinGen validity unavailable", result.evidence[0].summary)
        self.assertEqual({d["source"] for d in result.evidence[0].data["diseases"]}, {"OMIM"})


class MavedbTests(unittest.TestCase):
    def test_calibrated_score_and_same_amino_acid_change(self):
        ctx = CaseContext(variant=BRCA1)
        with patched_http():
            result = run(registry.run("mavedb_functional", ctx))
        self.assertTrue(result.ok, result.error)
        ev = result.evidence[0]
        self.assertEqual(ctx.annotations["clingen_allele_id"], "CA000213")
        sge, dms = ev.scores
        self.assertEqual(sge.acmg, "PS3 (strong)")
        self.assertEqual(sge.direction, "pathogenic")
        self.assertIn("Functionally abnormal", sge.display)
        self.assertIn("OddsPath 24.9", sge.threshold)
        self.assertEqual(dms.direction, "neutral")  # same amino-acid change, other nucleotide: context only
        self.assertIsNone(dms.acmg)
        self.assertEqual([v.kind for v in ev.views], ["table", "chart"])
        chart = ev.views[1].data
        self.assertEqual(sum(chart["series"][0]["y"]), 400)  # the NA row is skipped
        self.assertEqual(chart["mark_x"], -2.1)
        self.assertIn("BRCA1 saturation genome editing: -2.1 (Functionally abnormal, PS3 strong)", ev.summary)

    def test_one_mavedb_request_without_a_measurement_and_two_with(self):
        real, seen = fx.fake_http, []

        def counting(request):
            if "mavedb.org" in str(request.url):
                seen.append((request.method, request.url.path))
            return real(request)

        with mock.patch.object(fx, "fake_http", counting), patched_http():
            run(registry.run("mavedb_functional", CaseContext(variant=BRCA1)))
        self.assertEqual(seen, [("GET", "/api/v1/clingen-alleles/CA000213/measurements"),
                                ("GET", f"/api/v1/score-sets/{fx.SGE_URN}/scores")])

    def test_helpers(self):
        self.assertEqual(genomic_hgvs("17", 43045712, "G", "A"), "NC_000017.11:g.43045712G>A")
        self.assertEqual(genomic_hgvs("17", 100, "GA", "GT"), "NC_000017.11:g.101A>T")  # trimmed to the SNV
        self.assertIsNone(genomic_hgvs("17", 100, "GA", "G"))
        cal = primary_calibration(fx.MAVEDB_SGE["scoreCalibrations"])
        self.assertEqual(cal["title"], "Findlay 2018 thresholds")
        self.assertEqual(classify(-1.328, cal)["class"], "abnormal")  # inclusive upper bound
        self.assertEqual(classify(-0.748, cal)["class"], "normal")
        self.assertEqual(classify(-1.0, cal)["class"], "indeterminate")

    def test_not_measured(self):
        real = fx.fake_http

        def nothing(request):
            if "/measurements" in str(request.url):
                return httpx.Response(200, json=[])
            return real(request)

        with mock.patch.object(fx, "fake_http", nothing), patched_http():
            result = run(registry.run("mavedb_functional", CaseContext(variant=BRCA1)))
        self.assertTrue(result.ok, result.error)
        self.assertTrue(result.evidence[0].summary.startswith("No MaveDB assay has measured this variant (CA000213)"))
        self.assertEqual(result.evidence[0].scores, [])

    def test_indels_are_explained(self):
        indel = BRCA1.model_copy(update={"ref": "GA", "alt": "G"})
        result = run(registry.run("mavedb_functional", CaseContext(variant=indel)))
        self.assertFalse(result.ok)
        self.assertIn("single-nucleotide", result.error)


# A made-up plus-strand transcript: exon 1 = 1000-1099, exon 2 = 2000-2149, exon 3 = 3000-3299.
# The CDS starts at 1050 (cDNA 51) and is 150 codons (450 nt incl. stop), ending at 3249.
# "GCTAAG" repeats: no stop in frame 0 or +1, a stop in frame +2 (TAA).
TEST_CDS = "ATG" + ("GCTAAG" * 74) + "TAA"
TEST_LOOKUP = {"id": "ENSTTEST", "strand": 1, "start": 1000, "end": 3299,
               "Exon": [{"start": 3000, "end": 3299}, {"start": 1000, "end": 1099}, {"start": 2000, "end": 2149}],
               "Translation": {"start": 1050, "end": 3249, "length": 149}}


def tx_http(request: httpx.Request) -> httpx.Response:
    url = str(request.url)
    if "lookup/id/ENSTTEST" in url:
        return httpx.Response(200, json=TEST_LOOKUP)
    if "sequence/id/ENSTTEST" in url:
        return httpx.Response(200, json={"id": "ENSTTEST", "seq": TEST_CDS})
    return fx.fake_http(request)


def pvs1(consequence, mechanism=True, variant=None, **ann):
    ctx = CaseContext(variant=variant or BRCA1, ran=["ensembl_vep", "gene_context"],
                      annotations={"transcript": "ENSTTEST.1", "consequence": [consequence],
                                   "gene_context": {"lof_mechanism": mechanism, "lof_why": "test"}, **ann})
    with mock.patch.object(fx, "fake_http", tx_http), patched_http():
        return run(registry.run("pvs1_helper", ctx))


class RetryTests(unittest.TestCase):
    def test_brief_outage_is_retried(self):
        from skills import _retry

        calls = []

        def flaky(request):
            calls.append(1)
            return httpx.Response(503 if len(calls) < 3 else 200, json={"ok": True})

        async def go():
            transport = _retry.RetryTransport(httpx.MockTransport(flaky))
            async with httpx.AsyncClient(transport=transport) as http:
                return await http.get("https://rest.ensembl.org/sequence/id/X")

        with mock.patch.object(_retry, "DELAYS", (0, 0)):
            self.assertEqual(run(go()).status_code, 200)
            self.assertEqual(len(calls), 3)
            calls.clear()
            down = lambda request: calls.append(1) or httpx.Response(503)  # noqa: E731
            with mock.patch.object(_retry.RetryTransport, "__init__", lambda self, inner=None: setattr(self, "inner", httpx.MockTransport(down))):
                self.assertEqual(run(go()).status_code, 503)  # still down after two retries: the error is reported
            self.assertEqual(len(calls), 3)


class Pvs1Tests(unittest.TestCase):
    def test_transcript_coordinates(self):
        tx = Transcript(TEST_LOOKUP, TEST_CDS)
        self.assertEqual(tx.lengths, [100, 150, 300])
        self.assertEqual((tx.cds_c, tx.cds_end_c), (51, 500))
        self.assertEqual(tx.junctions(), [100, 250])
        self.assertEqual(tx.protein_length, 149)
        self.assertEqual(tx.coding_part(2), (51, 200))
        self.assertIsNone(tx.g2c(1500))  # intronic
        minus = Transcript({**TEST_LOOKUP, "strand": -1, "Translation": {"start": 1050, "end": 3249}}, TEST_CDS)
        self.assertEqual(minus.g2c(3299), 1)  # transcript starts at the highest coordinate
        self.assertEqual(minus.cds_c, 51)  # ATG at 3249 on the minus strand
        self.assertTrue(nmd_predicted(100, [100, 250]))
        self.assertFalse(nmd_predicted(201, [100, 250]))  # within 50 nt of the last junction

    def test_early_nonsense_triggers_nmd(self):
        result = pvs1("stop_gained", protein_start=20)
        self.assertTrue(result.ok, result.error)
        ev = result.evidence[0]
        self.assertTrue(ev.data["nmd"])
        self.assertEqual(ev.data["suggested"], "very_strong")
        self.assertEqual(ev.scores[0].acmg, "PVS1")
        self.assertEqual(ev.scores[0].display, "Very strong")
        self.assertEqual(ev.views[0].data["rows"][2][:2], ["Predicted to undergo NMD?", "yes"])

    def test_cds_from_the_genome_when_ensembl_sequence_is_down(self):
        # The CDS pieces at their genomic positions (exon parts within the translation 1050..3249).
        pieces = {1050: TEST_CDS[:50], 2000: TEST_CDS[50:200], 3000: TEST_CDS[200:]}
        lookup = {**TEST_LOOKUP, "seq_region_name": "1"}

        def handler(request):
            url = str(request.url)
            if "lookup/id/ENSTTEST" in url:
                return httpx.Response(200, json=lookup)
            if "sequence/id/ENSTTEST" in url:
                return httpx.Response(503)
            if "api.genome.ucsc.edu/getData/sequence" in url:
                start = int(request.url.params["start"]) + 1
                self.assertEqual(request.url.params["chrom"], "chr1")
                return httpx.Response(200, json={"dna": pieces[start].lower()})
            return fx.fake_http(request)

        ctx = CaseContext(variant=BRCA1, ran=["ensembl_vep", "gene_context"],
                          annotations={"transcript": "ENSTTEST.1", "consequence": ["stop_gained"], "protein_start": 20,
                                       "gene_context": {"lof_mechanism": True, "lof_why": "test"}})
        with mock.patch.object(fx, "fake_http", handler), patched_http():
            result = run(registry.run("pvs1_helper", ctx))
        self.assertTrue(result.ok, result.error)
        ev = result.evidence[0]
        self.assertEqual(ev.data["suggested"], "very_strong")
        self.assertEqual(ev.views[0].data["rows"][0][:2], ["Coding sequence", "from the genome (UCSC)"])

    def test_last_exon_nonsense_escapes_nmd(self):
        ev = pvs1("stop_gained", protein_start=140).evidence[0]
        self.assertFalse(ev.data["nmd"])
        self.assertAlmostEqual(ev.data["lost_fraction"], 10 / 149, places=3)
        self.assertEqual(ev.scores[0].acmg, "PVS1 (moderate)")

    def test_frameshift_reads_to_the_new_stop(self):
        ins = NormalizedVariant(chrom="1", pos=1060, ref="C", alt="CA", build="GRCh38", input="x", input_format="vcf")
        ev = pvs1("frameshift_variant", variant=ins).evidence[0]
        self.assertEqual(ev.views[0].data["rows"][1][1], "+1 nt at CDS position 12")
        self.assertIsNotNone(ev.data["ptc_codon"])
        self.assertLess(ev.data["ptc_codon"], 10)
        self.assertEqual(ev.data["suggested"], "very_strong")
        dele = NormalizedVariant(chrom="1", pos=1059, ref="GCT", alt="G", build="GRCh38", input="x", input_format="vcf")
        ev = pvs1("frameshift_variant", variant=dele).evidence[0]
        self.assertEqual(ev.views[0].data["rows"][1][1], "-2 nt at CDS position 11")
        self.assertTrue(ev.data["nmd"])

    def test_in_frame_exon_skipping(self):
        ev = pvs1("splice_donor_variant", intron="2/2").evidence[0]
        self.assertEqual(ev.data["skipped_exon"], 2)
        self.assertAlmostEqual(ev.data["lost_fraction"], 50 / 149, places=3)
        self.assertEqual(ev.data["suggested"], "strong")

    def test_start_loss(self):
        ev = pvs1("start_lost").evidence[0]
        self.assertEqual(ev.data["suggested"], "moderate")

    def test_mechanism_gates_the_suggestion(self):
        ev = pvs1("stop_gained", mechanism=False, protein_start=20).evidence[0]
        self.assertIsNone(ev.scores[0].acmg)
        self.assertIn("Not applicable", ev.scores[0].display)
        ev = pvs1("stop_gained", mechanism=None, protein_start=20).evidence[0]
        self.assertEqual(ev.scores[0].display, "Very strong, if loss of function is the disease mechanism")

    def test_missense_does_not_apply_and_gene_context_runs_first(self):
        ctx = CaseContext(variant=BRCA1)
        gene_context._cache.clear()
        with patched_http():
            result = run(registry.run("pvs1_helper", ctx))
        self.assertTrue(result.ok, result.error)
        self.assertFalse(result.evidence[0].data["applies"])
        self.assertEqual(result.evidence[0].scores, [])
        self.assertIn("gene_context", ctx.ran)  # `wants` ran it


if __name__ == "__main__":
    unittest.main()
