"""Mitochondrial DNA variants: gnomAD v3.1 mtDNA, MITOMAP, MitoTIP and the ClinGen mtDNA rules."""

import asyncio
import json
import os
import tempfile
import unittest
from pathlib import Path
from unittest import mock

import httpx

from tests.test_agents_skills import BRCA1  # also sets VARIANT_INTERPRETER_SETTINGS_PATH

from agents import chain as chain_mod
from normalization import NormalizedVariant
from normalization.sv import structural_chain
from services.acmg_rules import FRAMEWORKS
from services.mito_rules import apply_mito_rules
from skills import CaseContext, SkillResult, registry
from skills.base import Evidence, Score
from skills.mito_predictors import mitotip_class
from skills._mito_files import _cache

MELAS = NormalizedVariant(chrom="MT", pos=3243, ref="A", alt="G", build="GRCh38", input="chrM:3243A>G",
                          input_format="vcf", left_aligned=True)


def run(coro):
    return asyncio.run(coro)


def with_gnomad(answer):
    """A client whose gnomAD API gives `answer` (a JSON body), recording the requests."""
    seen = []

    def handler(request: httpx.Request) -> httpx.Response:
        seen.append(json.loads(request.content))
        return httpx.Response(200, json=answer)
    return httpx.AsyncClient(transport=httpx.MockTransport(handler)), seen


def result(skill, data=None, scores=()):
    return SkillResult(skill=skill, ok=True, evidence=[Evidence(source=skill, summary="", data=data or {}, scores=list(scores))])


def ctx(gene, consequence, variant=MELAS, **ann):
    return CaseContext(variant=variant, annotations={"gene": gene, "consequence": consequence, **ann})


def codes(out):
    return {c["code"]: c["strength"] for c in out["criteria"]}


class RoutingTests(unittest.TestCase):
    def test_chrM_small_variants_get_the_mito_chain(self):
        self.assertEqual(structural_chain(MELAS), "mito")
        self.assertIsNone(structural_chain(BRCA1))
        self.assertEqual(chain_mod.load_chain("mito").name, "mito")
        self.assertNotIn("mito", [c["name"] for c in chain_mod.list_chains()])

    def test_mito_skills_only_for_chrM(self):
        for name in ("mitomap", "mito_predictors"):
            self.assertIsNone(registry.not_applicable(registry.get(name), CaseContext(variant=MELAS)))
            self.assertIn("mitochondrial", registry.not_applicable(registry.get(name), CaseContext(variant=BRCA1)))

    def test_ucsc_fallback_uses_rcrs_for_grch37(self):
        from skills._ucsc import ucsc_params
        self.assertEqual(ucsc_params("MT", 3243, 3243, "GRCh37")["genome"], "hg38")
        self.assertEqual(ucsc_params("17", 1, 2, "GRCh37")["genome"], "hg19")


class GnomadMitoTests(unittest.TestCase):
    def test_found_uses_v3_mtdna_with_hom_and_het_counts(self):
        record = {"variant_id": "M-3243-A-G", "an": 56434, "ac_hom": 0, "ac_het": 2, "max_heteroplasmy": 0.42,
                  "haplogroup_defining": False, "mitotip_score": 17.5, "mitotip_trna_prediction": "likely pathogenic"}
        http, seen = with_gnomad({"data": {"mitochondrial_variant": record}})
        r = run(registry.run("gnomad", CaseContext(variant=MELAS), http=http))
        self.assertTrue(r.ok, r.error)
        self.assertEqual(seen[0]["variables"], {"variantId": "M-3243-A-G", "dataset": "gnomad_r3"})
        self.assertIn("mitochondrial_variant", seen[0]["query"])
        d = r.evidence[0].data
        self.assertTrue(d["mito"])
        self.assertEqual((d["ac_hom"], d["ac_het"]), (0, 2))
        self.assertAlmostEqual(d["af"], 2 / 56434)
        self.assertEqual(d["mitotip_score"], 17.5)
        self.assertIsNone(r.evidence[0].scores[0].acmg)  # 2 of 56,434 (3.5e-5) is above PM2's 1 in 50,000
        self.assertIn("v3.1", r.evidence[0].version)

    def test_absent_and_api_errors(self):
        http, _ = with_gnomad({"data": {"mitochondrial_variant": None}, "errors": [{"message": "Variant not found"}]})
        absent = run(registry.run("gnomad", CaseContext(variant=MELAS), http=http))
        self.assertTrue(absent.ok)
        self.assertFalse(absent.evidence[0].data["found"])
        self.assertEqual(absent.evidence[0].scores[0].display, "absent")
        http, _ = with_gnomad({"data": None, "errors": [{"message": 'Cannot query field "x"'}]})
        broken = run(registry.run("gnomad", CaseContext(variant=MELAS), http=http))
        self.assertFalse(broken.ok)  # a schema error is a failure, never "absent"
        self.assertIn("Cannot query", broken.error)

    def test_grch37_chrM_is_looked_up_too(self):
        http, seen = with_gnomad({"data": {"mitochondrial_variant": None}, "errors": [{"message": "Variant not found"}]})
        r = run(registry.run("gnomad", CaseContext(variant=MELAS.model_copy(update={"build": "GRCh37"})), http=http))
        self.assertTrue(r.ok, r.error)
        self.assertEqual(seen[0]["variables"]["variantId"], "M-3243-A-G")


DISEASE_VCF = """##fileformat=VCFv4.0
##INFO=<ID=Disease,Number=.,Type=String,Description="Putative Disease Association">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO
chrM\t3243\t.\tA\tG\t.\t.\tAC=12;AF=0.000196;aachange=noncoding;homoplasmy=+;heteroplasmy=+;PubmedIDs=2102678,1709956;Disease=MELAS%20/%20LS%20/%20DMDF;DiseaseStatus=Cfrm;HGFL=
chrM\t3243\t.\tA\tT\t.\t.\tAC=0;AF=0;homoplasmy=-;heteroplasmy=+;Disease=MM;DiseaseStatus=Reported;HGFL=
chrM\t3244\t.\tG\tA\t.\t.\tAC=0;AF=0;homoplasmy=-;heteroplasmy=+;Disease=MELAS;DiseaseStatus=Cfrm;HGFL=
"""
POLY_VCF = """##fileformat=VCFv4.0
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO
chrM\t73\t.\tA\tG\t.\t.\tAC=47000;AF=0.78
chrM\t3243\t.\tA\tG\t.\t.\tAC=12;AF=0.000196
"""
MITOTIP = "Position\trCRS\tAlt\tMitoTIP_Score\tQuartile\tCount\tPercentage\tMitomap_Status\n" \
          "3243\tA\tG\t17.8\tQ1\t12\t0.02%\tCfrm\n3244\tG\tC\t7.1\tQ4\t0\t0%\t\n"


class LocalFileTests(unittest.TestCase):
    def setUp(self):
        self.dir = tempfile.TemporaryDirectory()
        d = Path(self.dir.name)
        files = {"MITOMAP_DISEASE_PATH": ("d.vcf", DISEASE_VCF), "MITOMAP_POLYMORPHISMS_PATH": ("p.vcf", POLY_VCF),
                 "MITOTIP_PATH": ("t.txt", MITOTIP)}
        env = {}
        for key, (name, text) in files.items():
            (d / name).write_text(text)
            env["VARIANT_INTERPRETER_" + key] = str(d / name)
        self.env = mock.patch.dict(os.environ, env)
        self.env.start()
        _cache.clear()

    def tearDown(self):
        self.env.stop()
        self.dir.cleanup()

    def test_mitomap_disease_status_genbank_and_same_position(self):
        r = run(registry.run("mitomap", CaseContext(variant=MELAS)))
        self.assertTrue(r.ok, r.error)
        d = r.evidence[0].data
        self.assertEqual(d["disease_record"]["disease"], "MELAS / LS / DMDF")
        self.assertTrue(d["disease_record"]["confirmed"])
        self.assertEqual(d["disease_record"]["pubmed"], ["2102678", "1709956"])
        self.assertAlmostEqual(d["genbank_af"], 0.000196)
        self.assertEqual(d["same_position_confirmed"], [])  # 3243A>T is only "Reported"
        other = run(registry.run("mitomap", CaseContext(variant=MELAS.model_copy(update={"pos": 3244, "ref": "G", "alt": "C"}))))
        self.assertFalse(other.evidence[0].data["listed"])
        self.assertEqual([s["allele"] for s in other.evidence[0].data["same_position_confirmed"]], ["m.3244G>A"])

    def test_mitotip(self):
        tip = run(registry.run("mito_predictors", CaseContext(variant=MELAS)))
        self.assertTrue(tip.ok, tip.error)
        self.assertEqual(tip.evidence[0].data["mitotip"]["class"], "likely pathogenic")
        self.assertEqual(tip.evidence[0].scores[0].acmg, "PP3")
        nd5 = MELAS.model_copy(update={"pos": 13513, "ref": "G", "alt": "A"})
        missense = run(registry.run("mito_predictors", CaseContext(variant=nd5)))
        self.assertTrue(missense.ok, missense.error)
        self.assertIsNone(missense.evidence[0].data["mitotip"])
        self.assertEqual(missense.evidence[0].scores, [])

    def test_missing_files_say_how_to_get_them(self):
        with mock.patch.dict(os.environ, {"VARIANT_INTERPRETER_MITOTIP_PATH": ""}), \
                mock.patch("skills._sv_files.DATA_DIRS", []):
            r = run(registry.run("mito_predictors", CaseContext(variant=MELAS)))
        self.assertFalse(r.ok)
        self.assertIn("download_data.py mitotip", r.error)


class ClassCutoffTests(unittest.TestCase):
    def test_bands(self):
        self.assertEqual(mitotip_class(16.3), "likely pathogenic")
        self.assertEqual(mitotip_class(16.25), "possibly pathogenic")
        self.assertEqual(mitotip_class(8.0), "likely benign")


def gnomad(found=True, ac_hom=0, ac_het=0, an=56434, **extra):
    return result("gnomad", {"found": found, "mito": True, "an": an, "ac": ac_hom + ac_het, "ac_hom": ac_hom, "ac_het": ac_het,
                             "af": (ac_hom + ac_het) / an, "af_hom": ac_hom / an, "af_het": ac_het / an, **extra})


class MitoRulesTests(unittest.TestCase):
    def test_trna_variant_absent_with_high_mitotip_and_confirmed_neighbour(self):
        results = [gnomad(found=False), result("mito_predictors", {"mitotip": {"score": 17.8}}),
                   result("mitomap", {"same_position_confirmed": [{"allele": "m.3243A>T", "disease": "MM", "status": "Cfrm"}],
                                      "disease_record": {"disease": "MELAS", "status": "Cfrm"}})]
        out = apply_mito_rules(ctx("MT-TL1", ["non_coding_transcript_exon_variant"]), results, "clingen")
        self.assertEqual(codes(out), {"PM2": "supporting", "PP3": "supporting", "PM5": "supporting"})
        self.assertEqual(out["specification"], "ClinGen mtDNA v1.0.0")
        self.assertTrue(any("not counted" in n for n in out["notes"]))  # MITOMAP's call is shown, not counted
        self.assertTrue(all(c["ref"].startswith("ClinGen mtDNA") for c in out["criteria"]))

    def test_population_cutoffs_use_homoplasmic_frequency(self):
        common = apply_mito_rules(ctx("MT-CYB", ["missense_variant"]), [gnomad(ac_hom=1000)], "clingen")
        self.assertEqual(codes(common), {"BA1": "stand_alone"})
        self.assertEqual(common["classification"], "Benign")
        bs1 = apply_mito_rules(ctx("MT-CYB", ["missense_variant"]), [gnomad(ac_hom=400)], "clingen")
        self.assertEqual(codes(bs1), {"BS1": "strong"})
        # 1,000 heteroplasmic carriers are not BA1, and too many for PM2
        het = apply_mito_rules(ctx("MT-CYB", ["missense_variant"]), [gnomad(ac_het=1000)], "clingen")
        self.assertEqual(codes(het), {})
        one = apply_mito_rules(ctx("MT-CYB", ["missense_variant"]), [gnomad(ac_het=1)], "clingen")
        self.assertEqual(codes(one), {"PM2": "supporting"})

    def test_haplogroup_marker_is_noted(self):
        out = apply_mito_rules(ctx("MT-CYB", ["missense_variant"]), [gnomad(ac_hom=100, haplogroup_defining=True)], "clingen")
        self.assertTrue(any("haplogroup" in n for n in out["notes"]))

    def test_truncating_missense_synonymous_and_inframe(self):
        early = apply_mito_rules(ctx("MT-ND5", ["frameshift_variant"], protein_start=100), [gnomad(found=False)], "clingen")
        self.assertEqual(codes(early)["PVS1"], "strong")
        late = apply_mito_rules(ctx("MT-ND5", ["stop_gained"], protein_start=590), [], "clingen")
        self.assertEqual(codes(late)["PVS1"], "moderate")
        missense = apply_mito_rules(ctx("MT-ND5", ["missense_variant"]), [result("mito_predictors", {"mitotip": None})], "clingen")
        self.assertEqual(codes(missense), {})  # no calibrated missense predictor: PP3/BP4 unset
        self.assertTrue(any("missense" in n for n in missense["notes"]))
        syn = apply_mito_rules(ctx("MT-CO1", ["synonymous_variant"]), [], "clingen")
        self.assertEqual(codes(syn), {"BP7": "supporting"})
        inframe = apply_mito_rules(ctx("MT-CO1", ["inframe_deletion"]), [], "clingen")
        self.assertEqual(codes(inframe), {"PM4": "moderate"})

    def test_mitotip_from_gnomad_when_the_table_is_missing(self):
        out = apply_mito_rules(ctx("MT-TL1", ["non_coding_transcript_exon_variant"]),
                               [gnomad(found=True, ac_het=1, mitotip_score=7.0)], "clingen")
        self.assertEqual(codes(out), {"PM2": "supporting", "BP4": "supporting"})

    def test_nuclear_predictors_and_pvs1_helper_are_not_used(self):
        results = [result("ensembl_vep", {}, [Score(tool="REVEL", name="x", value=0.99, display="0.99")]),
                   result("pvs1_helper", {"applies": True, "strength": "very_strong", "lof_mechanism": True})]
        out = apply_mito_rules(ctx("MT-CYB", ["missense_variant"]), results, "clingen")
        self.assertEqual(codes(out), {})

    def test_chain_scores_chrM_with_the_mito_rules_under_every_rule_set(self):
        acmg, by_framework = chain_mod.score(ctx("MT-TL1", ["non_coding_transcript_exon_variant"]), [gnomad(found=False)])
        self.assertEqual(set(by_framework), set(FRAMEWORKS))
        self.assertTrue(all(a.get("specification") == "ClinGen mtDNA v1.0.0" for a in by_framework.values()))
        nuclear, _ = chain_mod.score(CaseContext(variant=BRCA1), [])
        self.assertNotIn("specification", nuclear)


if __name__ == "__main__":
    unittest.main()
