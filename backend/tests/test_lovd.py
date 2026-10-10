"""LOVD submissions (skills/lovd.py), against mocked LOVD2-style API responses."""

import asyncio
import unittest
from unittest import mock
from urllib.parse import parse_qs, urlparse

import httpx

from tests.test_agents_skills import BRCA1  # also sets AVI_SETTINGS_PATH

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


# The public variant listing (/variants/in_gene) as LOVD3 prints it: header cells carry the column id, each data
# row's id is "vog id:transcript id"; cells hold HTML.
CLASSES = {"0000100001": ("pathogenic (dominant)", "ACMG"), "0000100002": ("likely pathogenic", "curator"),
           "0000100003": ("benign", "ACMG")}
FIELDS = ["geneid", "id_ncbi", "VariantOnTranscript/DNA", "VariantOnTranscript/Protein", "VariantOnGenome/DNA",
          "VariantOnGenome/ClinicalClassification", "VariantOnGenome/ClinicalClassification/Method", "owned_by_"]


def view_list(rows, with_class=True):
    fields = [f for f in FIELDS if with_class or "Classification" not in f]
    head = "".join(f'<TH valign="top" data-allow_find_replace="0" data-fieldname="{f}"><IMG src="gfx/trans.png"><BR>'
                   f'<DIV>{f.split("/")[-1]}</DIV><INPUT type="text" name="search_{f}"></TH>' for f in fields)
    body = ""
    for r in rows:
        cls, method = CLASSES[r["id"]]
        cells = {"geneid": "BRCA1", "id_ncbi": "NM_007294.3", "VariantOnTranscript/DNA": r["Variant/DNA"][0].replace(">", "&gt;"),
                 "VariantOnTranscript/Protein": "p.(Thr1667Ile)", "VariantOnGenome/DNA": r["variant_genomic"]["hg19"].split(":")[1].replace(">", "&gt;"),
                 "VariantOnGenome/ClinicalClassification": cls, "VariantOnGenome/ClinicalClassification/Method": method,
                 "owned_by_": '<SPAN class="custom_link" onmouseover="x">J. Submitter</SPAN>'}
        body += (f'<TR class="data" id="{int(r["id"])}:00012" valign="top" data-href="{SHARED}/variants/{r["id"]}#00012">'
                 + "".join(f"\n          <TD>{cells[f]}</TD>" for f in fields) + "</TR>")
    return (f'<HTML><BODY><TABLE border="0"><TR><TD>menu</TD></TR></TABLE><FORM><DIV id="viewlistDiv_CustomVL_IN_GENE">'
            f'<TABLE border="0" class="data" id="viewlistTable_CustomVL_IN_GENE"><THEAD><TR>{head}</TR></THEAD>{body}</TABLE>'
            f'</DIV></FORM></BODY></HTML>')


class FakeLovd:
    def __init__(self, gene_known=True, down=False, with_class=True, list_down=False):
        self.gene_known, self.down, self.calls = gene_known, down, []
        self.with_class, self.list_down = with_class, list_down

    def __call__(self, request: httpx.Request) -> httpx.Response:
        if self.down:
            raise httpx.ConnectError("unreachable")
        url = urlparse(str(request.url))
        query = {k: v[0] for k, v in parse_qs(url.query).items()}
        self.calls.append((url.path, query))
        if url.path.endswith("/variants/in_gene"):
            if self.list_down:
                return httpx.Response(503, text="busy")
            dna = query.get("search_VariantOnTranscript/DNA", "").strip('="')
            rows = [r for r in SAME + OTHER if r["Variant/DNA"][0] == dna and query.get("search_geneid") == '="BRCA1"']
            return httpx.Response(200, text=view_list(rows, self.with_class))
        if not self.gene_known or not url.path.endswith("/variants/BRCA1"):
            return httpx.Response(404, text="This gene does not exist.")
        if query.get("search_Variant/DNA") == "c.5000C>T":
            return httpx.Response(200, json=SAME)
        if query.get("search_position") in ("g.43045712", "g.41197694"):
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
        self.assertEqual([(x["label"], x["methods"], x["count"]) for x in exact.data["classifications"]],
                         [("Pathogenic", ["ACMG"], 1), ("Likely pathogenic", ["curator"], 1)])
        first = exact.data["records"][0]["classification"]
        self.assertEqual((first["raw"], first["note"], first["method"]), ("pathogenic (dominant)", "dominant", "ACMG"))
        self.assertIn("Clinical classification: Pathogenic ×1 (ACMG), Likely pathogenic ×1 (curator).", exact.summary)
        self.assertEqual(exact.scores[0].name, "clinical classification")
        self.assertEqual(exact.links[0], f"{SHARED}/variants/0000100001")
        self.assertIn("Global Variome shared LOVD: 2 entries, reported 3 time(s)", exact.summary)
        self.assertEqual(exact.scores[0].direction, "pathogenic")
        nearby_cls = next(e for e in result.evidence if e.data.get("match") == "position")
        self.assertIn("c.5000C>G: Benign", nearby_cls.summary)
        nearby = next(e for e in result.evidence if e.data.get("match") == "position")
        self.assertEqual([r["id"] for r in nearby.data["records"]], ["0000100003"])
        # Searched by its own (GRCh38) position and by c. on the MANE transcript, with the effects asked for.
        queries = [q for _, q in fake.calls]
        self.assertIn("g.43045712", [q.get("search_position") for q in queries])
        self.assertIn("c.5000C>T", [q.get("search_Variant/DNA") for q in queries])
        api = [q for path, q in fake.calls if "/api/rest.php/" in path]
        self.assertTrue(all(q["show_variant_effect"] == "1" and q["format"] == "application/json" for q in api))
        listing = [q for path, q in fake.calls if path.endswith("/variants/in_gene")]
        self.assertEqual(listing[0], {"search_geneid": '="BRCA1"', "search_VariantOnTranscript/DNA": '="c.5000C>T"', "page_size": "1000"})

    def test_view_list_parsing(self):
        fields, rows = lovd.parse_view_list(view_list(SAME))
        self.assertEqual(fields, FIELDS)
        self.assertEqual(rows[0]["_row_id"], "100001:00012")
        self.assertEqual(rows[0]["VariantOnTranscript/DNA"], "c.5000C>T")
        self.assertEqual(rows[0]["owned_by_"], "J. Submitter")
        self.assertEqual(lovd.classification("VUS")["label"], "Uncertain significance")
        self.assertEqual(lovd.classification("pathogenic (!)")["note"], "exception, see the entry")
        self.assertEqual(lovd.classification("association")["label"], "Association")
        self.assertIsNone(lovd.classification("NA"))
        self.assertIsNone(lovd.classification("-"))

    def test_classification_missing_or_unreadable_keeps_the_effects(self):
        for fake in (FakeLovd(with_class=False), FakeLovd(list_down=True)):
            result = run_lovd(CaseContext(variant=BRCA1, annotations=dict(ANN)), fake)
            exact = next(e for e in result.evidence if e.data.get("match") == "exact")
            self.assertEqual((exact.data["classifications"], exact.data["classifications_read"]), ([], False))
            self.assertIn("Clinical classification: not available.", exact.summary)
            self.assertEqual(exact.data["consensus"], "pathogenic")  # from the concluded effects
            self.assertEqual(exact.scores[0].name, "concluded effect")

    def test_grch37_input_matches_on_hg19(self):
        v37 = NormalizedVariant(chrom="17", pos=41197694, ref="C", alt="T", build="GRCh37",
                                input="17-41197694-C-T", input_format="vcf", left_aligned=True)
        result = run_lovd(CaseContext(variant=v37, annotations={"gene": "BRCA1"}), FakeLovd())  # no c. to search on
        exact = next(e for e in result.evidence if e.data.get("match") == "exact")
        self.assertEqual(exact.data["entries"], 2)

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
        self.assertIn("Global Variome shared LOVD</a>:</b> Pathogenic ×1 (ACMG)", html)
        self.assertIn("2 entries, reported 3 time(s)", html)
        self.assertIn("Pathogenic ×1 (ACMG), Likely pathogenic ×1 (curator)", html)
        self.assertIn("<td>Pathogenic (dominant)</td><td>ACMG</td>", html)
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
