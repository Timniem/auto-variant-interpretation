"""LOVD submissions (skills/lovd.py), against mocked LOVD2-style API responses."""

import asyncio
import unittest
from unittest import mock
from urllib.parse import parse_qs, urlparse

import httpx

from tests.test_agents_skills import BRCA1  # also sets VARIANT_INTERPRETER_SETTINGS_PATH

from normalization import NormalizedVariant
from services import report
from services.acmg_rules import apply_rules
from skills import CaseContext, lovd, registry

SHARED = "https://databases.lovd.nl/shared"
ANN = {"gene": "BRCA1", "hgvsc": "ENST00000357654.9:c.5000C>T", "mane_select": "NM_007294.4",
       "consequence": ["missense_variant"], "gene_context": {"moi": ["AD"]}}


def entry(id_, dna, hg19, hg38, reported, concluded, times="1", tx="NM_007294.3"):
    return {"symbol": "BRCA1", "id": id_, "position_mRNA": [f"{tx}:c.5000"],
            "position_genomic": {"hg19": "chr17:" + hg19[2:].rstrip("ACGT>"), "hg38": "chr17:" + hg38[2:].rstrip("ACGT>")},
            "variant_genomic": {"hg19": f"chr17:{hg19}", "hg38": f"chr17:{hg38}"},
            "variants_on_transcripts": {tx: {"DNA": dna, "RNA": "r.(?)", "protein": "p.(Thr1667Ile)"}},
            "Variant/DNA": [dna], "Variant/DBID": "BRCA1_001234", "Times_reported": times,
            "owned_by": ["J. Submitter"], "created_by": ["J. Submitter"], "created_date": "2015-03-01T10:00:00+01:00",
            "edited_date": None, "effect_reported": [reported], "effect_concluded": [concluded]}


SAME = [entry("0000100001", "c.5000C>T", "g.41197694C>T", "g.43045712G>A", "functionAffected", "functionAffected", "2"),
        entry("0000100002", "c.5000C>T", "g.41197694C>T", "g.43045712G>A", "unknown", "functionProbablyAffected")]
OTHER = [entry("0000100003", "c.5000C>G", "g.41197694C>G", "g.43045712G>C", "functionNotAffected", "functionNotAffected")]


CLASSES = {"0000100001": ("pathogenic (dominant)", "ACMG"), "0000100002": ("likely pathogenic", "curator"),
           "0000100003": ("benign", "ACMG")}


class FakeLovd:
    def __init__(self, gene_known=True, down=False):
        self.gene_known, self.down, self.calls = gene_known, down, []

    def __call__(self, request: httpx.Request) -> httpx.Response:
        if self.down:
            raise httpx.ConnectError("unreachable")
        url = urlparse(str(request.url))
        query = {k: v[0] for k, v in parse_qs(url.query).items()}
        self.calls.append((url.path, query))
        if not url.path.startswith("/shared/api/rest.php/"):
            raise AssertionError(f"only LOVD's API may be called, not {url.path}")
        if not self.gene_known or not url.path.endswith("/variants/BRCA1"):
            return httpx.Response(404, text="This gene does not exist.")
        if query.get("search_Variant/DNA") == "c.5000C>T":
            return httpx.Response(200, json=SAME)
        if query.get("search_position") == "g.41197694":
            return httpx.Response(200, json=SAME + OTHER)
        return httpx.Response(404, json=[])


def run_lovd(ctx, fake):
    real = httpx.AsyncClient
    with mock.patch.object(registry.httpx, "AsyncClient", lambda **kw: real(transport=httpx.MockTransport(fake))):
        return asyncio.run(registry.run("lovd", ctx))


class LovdTests(unittest.TestCase):
    def test_exact_entries_with_reported_and_concluded_effects(self):
        fake = FakeLovd()
        result = run_lovd(CaseContext(variant=BRCA1, annotations=dict(ANN)), fake)
        self.assertTrue(result.ok, result.error)
        exact = next(e for e in result.evidence if e.data.get("match") == "exact")
        self.assertEqual((exact.data["entries"], exact.data["times_reported"]), (2, 3))
        self.assertEqual([(e["short"], e["count"]) for e in exact.data["concluded"]], [("+", 1), ("+?", 1)])
        self.assertEqual(exact.data["consensus"], "pathogenic")
        self.assertEqual((exact.data["classifications"], exact.data["classifications_read"]), ([], False))
        self.assertNotIn("Clinical classification", exact.summary)  # not in LOVD's API
        self.assertEqual(exact.scores[0].name, "concluded effect")
        self.assertEqual(exact.scores[0].direction, "pathogenic")
        self.assertEqual(exact.links[0], f"{SHARED}/variants/0000100001")
        self.assertIn("Global Variome shared LOVD: 2 entries, reported 3 time(s)", exact.summary)
        # One request: the c. on the MANE transcript (no GRCh37 position for this GRCh38 input), effects asked for.
        self.assertEqual(len(fake.calls), 1)
        path, query = fake.calls[0]
        self.assertEqual(path, "/shared/api/rest.php/variants/BRCA1")
        self.assertEqual(query, {"search_Variant/DNA": "c.5000C>T", "show_variant_effect": "1", "format": "application/json"})

    def test_classification_values(self):
        self.assertEqual(lovd.classification("VUS")["label"], "Uncertain significance")
        self.assertEqual(lovd.classification("pathogenic (!)")["note"], "exception, see the entry")
        self.assertEqual(lovd.classification("association")["label"], "Association")
        self.assertIsNone(lovd.classification("NA"))
        self.assertIsNone(lovd.classification("-"))

    def test_grch37_input_matches_on_hg19(self):
        v37 = NormalizedVariant(chrom="17", pos=41197694, ref="C", alt="T", build="GRCh37",
                                input="17-41197694-C-T", input_format="vcf", left_aligned=True)
        fake = FakeLovd()
        result = run_lovd(CaseContext(variant=v37, annotations={"gene": "BRCA1"}), fake)  # no c. to search on
        exact = next(e for e in result.evidence if e.data.get("match") == "exact")
        self.assertEqual(exact.data["entries"], 2)
        nearby = next(e for e in result.evidence if e.data.get("match") == "position")  # same request, other entries there
        self.assertEqual([r["id"] for r in nearby.data["records"]], ["0000100003"])
        self.assertIn("c.5000C>G: -", nearby.summary)
        self.assertEqual([q.get("search_position") for _, q in fake.calls], ["g.41197694"])

    def test_nothing_to_search_on(self):
        fake = FakeLovd()
        result = run_lovd(CaseContext(variant=BRCA1, annotations={"gene": "BRCA1"}), fake)
        self.assertEqual(result.evidence[0].data, {"found": False, "searched": False})
        self.assertEqual(fake.calls, [])

    def test_conflicting_conclusions(self):
        records = [lovd._record(SHARED, r) for r in SAME + OTHER]
        self.assertEqual(lovd._consensus([e for r in records for e in r["concluded"]]), "conflicting")
        for r in records:
            r["classification"] = lovd.classification(*CLASSES[r["id"]])
        self.assertEqual(lovd._consensus(lovd.tally_classes(records)), "conflicting")

    def test_gene_not_in_lovd_and_no_entries(self):
        result = run_lovd(CaseContext(variant=BRCA1, annotations=dict(ANN)), FakeLovd(gene_known=False))
        self.assertTrue(result.ok)
        self.assertEqual([e.data.get("match") for e in result.evidence], [None, "no_gene"])
        self.assertIn("BRCA1 is not in Global Variome shared LOVD", result.evidence[1].summary)
        other = dict(ANN, hgvsc="ENST00000357654.9:c.1A>G")
        v = BRCA1.model_copy(update={"pos": 43000000})
        result = run_lovd(CaseContext(variant=v, annotations=other), FakeLovd())
        self.assertEqual(result.evidence[0].data, {"found": False, "instances": [SHARED]})

    def test_unreachable_is_a_failed_tool(self):
        result = run_lovd(CaseContext(variant=BRCA1, annotations=dict(ANN)), FakeLovd(down=True))
        self.assertFalse(result.ok)
        self.assertIn("LOVD unreachable", result.error)

    def test_no_gene(self):
        result = run_lovd(CaseContext(variant=BRCA1, annotations={}), FakeLovd())
        self.assertEqual(result.evidence[0].data, {"found": False})

    def test_shown_next_to_the_classification_and_in_the_report(self):
        ctx = CaseContext(variant=BRCA1, annotations=dict(ANN))
        lovd_result = run_lovd(ctx, FakeLovd())
        acmg = apply_rules(ctx, [lovd_result], [])
        call = acmg["lovd"][0]
        self.assertEqual((call["instance"], call["entries"]), ("Global Variome shared LOVD", 2))
        self.assertEqual(call["source"]["url"], f"{SHARED}/genes/BRCA1")
        self.assertTrue(call["source"]["accessed"])
        self.assertNotIn("LOVD", " ".join(c["code"] for c in acmg["criteria"]))  # shown, not counted
        result = {"variant": BRCA1.model_dump(), "annotations": ctx.annotations, "acmg": acmg,
                  "acmg_by_framework": {"clingen": acmg}, "evidence": [e.model_dump() for e in lovd_result.evidence]}
        html = report.render(result, None, "clingen")
        self.assertIn("2 entries, reported 3 time(s)", html)
        self.assertIn("Affects function (+) ×1", html)
        self.assertIn(f'href="{SHARED}/variants/0000100002"', html)
        used = {s["name"]: s["used_for"] for s in report.all_sources(result)}
        self.assertEqual(used["Global Variome shared LOVD"], ["LOVD classification"])


class LovdInstanceTests(unittest.TestCase):
    def test_only_the_shared_lovd(self):
        self.assertEqual(lovd.instances(), [SHARED])
        self.assertEqual(lovd.instance_name(SHARED), "Global Variome shared LOVD")


if __name__ == "__main__":
    unittest.main()
