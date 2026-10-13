"""ACMG criteria from fixed rules over tool results (services/acmg_rules.py)."""

import unittest

from tests.test_agents_skills import BRCA1  # also sets VARIANT_INTERPRETER_SETTINGS_PATH

from unittest import mock

from services.acmg_rules import RULES, apply_rules
from skills import CaseContext, SkillResult
from skills.base import Evidence, Score

SPLICE = BRCA1.model_copy(update={"chrom": "X", "pos": 154560560, "ref": "G", "alt": "C"})


def result(skill, data=None, scores=()):
    return SkillResult(skill=skill, ok=True, evidence=[Evidence(source=skill, summary="", data=data or {}, scores=list(scores))])


def score(tool, value):
    return Score(tool=tool, name="x", value=value, display=str(value))


def ctx(consequence, moi=("XL",), mis_z=None, mechanism=True):
    return CaseContext(variant=SPLICE, annotations={"consequence": consequence, "gene_context": {
        "moi": list(moi), "lof_mechanism": mechanism, "constraint": {"mis_z": mis_z}}})


def codes(out):
    return {c["code"]: c["strength"] for c in out["criteria"]}


class AcmgRulesTests(unittest.TestCase):
    def test_canonical_splice_with_lowered_pvs1(self):
        # IKBKG c.671+1G>C-like: absent from gnomAD, SpliceAI high, PVS1 tree gives strong (in-frame skip).
        # Walker 2023: no PP3 on top of PVS1 for the same splice effect.
        results = [
            result("gnomad", {"found": False, "af": 0.0}),
            result("ensembl_vep", {}, [score("CADD", 33.0), score("SpliceAI", 0.95)]),
            result("pvs1_helper", {"applies": True, "strength": "strong", "lof_mechanism": True, "consequence": "splice_donor_variant"}),
        ]
        out = apply_rules(ctx(["splice_donor_variant"]), results)
        self.assertEqual(codes(out), {"PM2": "supporting", "PVS1": "strong"})
        self.assertTrue(any("Walker 2023" in n for n in out["notes"]))
        self.assertEqual((out["points"], out["classification"]), (5, "Uncertain significance"))  # ClinGen points
        with mock.patch.dict(RULES, {"framework": "acmg2015"}):
            out = apply_rules(ctx(["splice_donor_variant"]), results)
        self.assertEqual(codes(out), {"PM2": "moderate", "PVS1": "strong"})
        self.assertEqual(out["classification"], "Likely pathogenic")  # Table 5: 1 strong + 1 moderate
        self.assertNotIn("BS1", codes(out))

    def test_full_pvs1_does_not_also_take_pp3(self):
        out = apply_rules(ctx(["stop_gained"]), [
            result("gnomad", {"found": False}), result("ensembl_vep", {}, [score("SpliceAI", 0.5)]),
            result("pvs1_helper", {"applies": True, "strength": "very_strong", "lof_mechanism": True, "consequence": "stop_gained"}),
        ])
        self.assertEqual(codes(out), {"PM2": "supporting", "PVS1": "very_strong"})
        self.assertEqual(out["classification"], "Likely pathogenic")  # 9 points

    def test_unclear_mechanism_lowers_pvs1_and_no_mechanism_drops_it(self):
        pvs1 = {"applies": True, "strength": "very_strong", "consequence": "frameshift_variant"}
        out = apply_rules(ctx(["frameshift_variant"], mechanism=None), [result("pvs1_helper", {**pvs1, "lof_mechanism": None})])
        self.assertEqual(codes(out)["PVS1"], "strong")
        out = apply_rules(ctx(["frameshift_variant"], mechanism=False), [result("pvs1_helper", {**pvs1, "lof_mechanism": False})])
        self.assertNotIn("PVS1", codes(out))

    def test_pvs1_names_the_mechanism_source_and_flags_constraint_only(self):
        pvs1 = result("pvs1_helper", {"applies": True, "strength": "very_strong", "lof_mechanism": True, "consequence": "stop_gained"})
        for source, flagged in (("Gene2Phenotype", False), ("ClinVar", False), ("gnomAD constraint", True)):
            c = ctx(["stop_gained"])
            c.annotations["gene_context"]["lof_source"] = source
            crit = next(x for x in apply_rules(c, [pvs1])["criteria"] if x["code"] == "PVS1")
            self.assertIn(f"per {source}", crit["rationale"])
            self.assertEqual(bool(crit["departure"]), flagged, source)

    def test_population_thresholds(self):
        common = apply_rules(ctx(["missense_variant"]), [result("gnomad", {"found": True, "ac": 9000, "af": 0.08, "faf95": 0.07})])
        self.assertEqual(codes(common), {"BA1": "stand_alone"})
        self.assertEqual(common["classification"], "Benign")
        dominant = apply_rules(ctx(["missense_variant"], moi=("AD",)), [result("gnomad", {"found": True, "ac": 40, "af": 0.002, "faf95": 0.0015})])
        self.assertEqual(codes(dominant), {"BS1": "strong"})
        recessive = apply_rules(ctx(["missense_variant"], moi=("AR",)), [result("gnomad", {"found": True, "ac": 40, "af": 0.002, "faf95": 0.0015})])
        self.assertEqual(codes(recessive), {})  # below the recessive cut-off, above PM2
        rare = apply_rules(ctx(["missense_variant"], moi=("AR",)), [result("gnomad", {"found": True, "ac": 3, "af": 0.00005})])
        self.assertEqual(codes(rare), {"PM2": "supporting"})
        hemi = apply_rules(ctx(["missense_variant"]), [result("gnomad", {"found": True, "ac": 1, "af": 0.000001, "hemizygotes": 1})])
        self.assertNotIn("PM2", codes(hemi))  # X-linked gene with a hemizygous carrier

    def test_missense_predictors_and_constraint(self):
        out = apply_rules(ctx(["missense_variant"], moi=("AD",), mis_z=3.5),
                          [result("ensembl_vep", {}, [score("REVEL", 0.95), score("CADD", 20.0), score("SpliceAI", 0.0)])])
        self.assertEqual(codes(out), {"PP3": "strong", "PP2": "supporting"})
        benign = apply_rules(ctx(["missense_variant"]), [result("ensembl_vep", {}, [score("REVEL", 0.1), score("SpliceAI", 0.02)])])
        self.assertEqual(codes(benign), {"BP4": "moderate"})
        spliced = apply_rules(ctx(["missense_variant"]), [result("ensembl_vep", {}, [score("REVEL", 0.1), score("SpliceAI", 0.6)])])
        self.assertEqual(codes(spliced), {"PP3": "supporting"})  # a benign missense score does not outweigh a splice effect

    def test_synonymous_inframe_and_functional(self):
        syn = apply_rules(ctx(["synonymous_variant"]), [result("ensembl_vep", {}, [score("SpliceAI", 0.01)])])
        self.assertEqual(codes(syn), {"BP4": "supporting"})
        inframe = apply_rules(ctx(["inframe_deletion"]), [])
        self.assertEqual(codes(inframe), {"PM4": "moderate"})
        fn = apply_rules(ctx(["missense_variant"]), [result("mavedb_functional", {"score_sets": [
            {"match": "same amino-acid change", "title": "DMS", "score": 0.1, "classification": {"criterion": "BS3", "strength": "strong"}},
            {"match": "this variant", "title": "SGE", "score": -2.1, "classification": {"criterion": "PS3", "strength": "strong", "label": "abnormal"}},
        ]})])
        self.assertEqual(codes(fn), {"PS3": "strong"})


class LiteratureRulesTests(unittest.TestCase):
    def paper(self, pmid, **facts):
        return {"pmid": pmid, "stance": "pathogenic", "retrieved": True, **facts}

    def test_papers_add_functional_patient_and_family_evidence(self):
        out = apply_rules(ctx(["missense_variant"]), [result("gnomad", {"found": False})], [
            self.paper("1", functional="damaging", probands=2),
            self.paper("2", functional="damaging", probands=1, de_novo="confirmed", meioses=5),
            {"pmid": "3", "stance": "not_about_variant", "functional": "damaging", "probands": 9, "retrieved": True},
        ])
        # PS3 from papers stays supporting (Brnich); the de novo proband is not counted again for PS4;
        # one confirmed de novo is PS2_Moderate (SVI de novo).
        self.assertEqual(codes(out), {"PM2": "supporting", "PS3": "supporting", "PS4": "moderate", "PS2": "moderate", "PP1": "moderate"})
        self.assertEqual((out["points"], out["classification"]), (8, "Likely pathogenic"))
        ps3 = next(c for c in out["criteria"] if c["code"] == "PS3")
        self.assertIn("PMID 1, PMID 2", ps3["rationale"])
        self.assertIn("Brnich", ps3["ref"])
        self.assertIsNone(next(c for c in out["criteria"] if c["code"] == "PS4")["departure"])

    def test_functional_counts_once_and_ps4_needs_rarity(self):
        maved = result("mavedb_functional", {"score_sets": [{"match": "this variant", "title": "SGE", "score": -2.0,
                                                               "classification": {"criterion": "PS3", "strength": "strong", "label": "abnormal"}}]})
        out = apply_rules(ctx(["missense_variant"]), [maved, result("gnomad", {"found": True, "ac": 300, "af": 0.0003})],
                          [self.paper("1", functional="damaging", probands=3)])
        self.assertEqual([c["code"] for c in out["criteria"]].count("PS3"), 1)
        self.assertEqual(next(c for c in out["criteria"] if c["code"] == "PS3")["source"], "MaveDB")
        self.assertNotIn("PS4", codes(out))
        self.assertTrue(any("PS4 needs" in n for n in out["notes"]))

    def test_every_criterion_names_its_source_and_reference(self):
        out = apply_rules(ctx(["splice_donor_variant"]), [
            result("gnomad", {"found": False}), result("ensembl_vep", {}, [score("SpliceAI", 0.9)]),
            result("pvs1_helper", {"applies": True, "strength": "strong", "lof_mechanism": True, "consequence": "splice_donor_variant"}),
        ])
        for c in out["criteria"]:
            self.assertTrue(c["source"] and c["ref"], c)
        departures = {c["code"]: c["departure"] for c in out["criteria"]}
        self.assertEqual(departures, {"PM2": None, "PVS1": None})  # follows ACMG 2015 and ClinGen SVI
        self.assertIn("SVI PM2", next(c for c in out["criteria"] if c["code"] == "PM2")["ref"])

    def test_one_patient_is_not_ps4(self):
        out = apply_rules(ctx(["missense_variant"]), [result("gnomad", {"found": False})],
                          [{"pmid": "1", "stance": "pathogenic", "probands": 1, "retrieved": True}])
        self.assertNotIn("PS4", codes(out))
        self.assertTrue(any("multiple unrelated patients" in n for n in out["notes"]))


if __name__ == "__main__":
    unittest.main()


class ClinVarRulesTests(unittest.TestCase):
    def clinvar(self, exact=None, same=(), other=()):
        evidence = [{"match": "exact", **exact} if exact else {"found": False}]
        if same or other:
            evidence.append({"match": "residue", "same_change_plp": list(same), "other_change_plp": list(other)})
        return SkillResult(skill="clinvar", ok=True, evidence=[Evidence(source="clinvar", summary="", data=d) for d in evidence])

    def test_ps1_and_pm5_from_the_same_residue(self):
        p2 = {"title": "c.4999A>T (p.Thr1667Ile)", "classification": "Pathogenic", "review_status": "criteria provided, multiple submitters"}
        lp1 = {"title": "c.5000C>G (p.Thr1667Ser)", "classification": "Likely pathogenic", "review_status": "criteria provided, single submitter"}
        out = apply_rules(ctx(["missense_variant"]), [self.clinvar(same=[p2], other=[lp1])])
        self.assertEqual(codes(out), {"PS1": "strong"})  # PS1 wins; PM5 not added on top
        out = apply_rules(ctx(["missense_variant"]), [self.clinvar(other=[lp1])])
        self.assertEqual(codes(out), {"PM5": "supporting"})  # likely pathogenic, one submitter: one step lower
        out = apply_rules(ctx(["missense_variant"]), [self.clinvar(same=[p2]), result("ensembl_vep", {}, [score("SpliceAI", 0.5)])])
        self.assertNotIn("PS1", codes(out))  # predicted splice effect (Walker 2023)
        no_stars = {**p2, "review_status": "no assertion criteria provided"}
        self.assertEqual(codes(apply_rules(ctx(["missense_variant"]), [self.clinvar(same=[no_stars])])), {})

    def test_reviewed_clinvar_call_is_shown_not_counted(self):
        call = {"classification": "Pathogenic", "review_status": "criteria provided, multiple submitters", "accession": "VCV1", "id": "1"}
        out = apply_rules(ctx(["frameshift_variant"]), [self.clinvar(exact=call), result("gnomad", {"found": False})])
        self.assertEqual(codes(out), {"PM2": "supporting"})  # no PP5
        self.assertEqual((out["clinvar"]["stars"], out["clinvar"]["agreement"], out["classified_by"]), (2, "differs", "rules"))
        self.assertIn("ClinVar (2 stars)", out["notes"][0])
        single = {**call, "review_status": "criteria provided, single submitter"}
        out = apply_rules(ctx(["frameshift_variant"]), [self.clinvar(exact=single)])
        self.assertIsNone(out["clinvar"]["agreement"])  # one submitter: shown, not judged

    def test_expert_panel_call_is_the_class(self):
        call = {"classification": "Pathogenic", "review_status": "reviewed by expert panel", "accession": "VCV1", "id": "1"}
        for fw in ("clingen", "clingen_table5", "acmg2015"):
            out = apply_rules(ctx(["missense_variant"]), [self.clinvar(exact=call), result("gnomad", {"found": False})], framework=fw)
            self.assertEqual((out["classification"], out["classified_by"]), ("Pathogenic", "clinvar_expert"))
            self.assertEqual(out["rules_classification"], "Uncertain significance")
            self.assertEqual(set(codes(out)), {"PM2"})  # the criteria are still only the rules' own
            self.assertIn("by a ClinGen expert panel in ClinVar (3 stars)", out["notes"][0])
            self.assertEqual(out["clinvar"]["agreement"], "same")
        guideline = {**call, "classification": "Pathogenic/Likely pathogenic", "review_status": "practice guideline"}
        out = apply_rules(ctx(["missense_variant"]), [self.clinvar(exact=guideline)])
        self.assertEqual(out["classification"], "Likely pathogenic")
        self.assertIn("by a practice guideline", out["notes"][0])


class FrameworkTests(unittest.TestCase):
    def test_three_rule_sets(self):
        results = [result("gnomad", {"found": False}),
                   result("pvs1_helper", {"applies": True, "strength": "strong", "lof_mechanism": True, "consequence": "splice_donor_variant"})]
        got = {fw: apply_rules(ctx(["splice_donor_variant"]), results, framework=fw) for fw in ("clingen", "clingen_table5", "acmg2015")}
        self.assertEqual({fw: (codes(o)["PM2"], o["classification"]) for fw, o in got.items()}, {
            "clingen": ("supporting", "Uncertain significance"),  # 4 + 1 = 5 points
            "clingen_table5": ("supporting", "Uncertain significance"),  # 1 strong + 1 supporting is not a Table 5 class
            "acmg2015": ("moderate", "Likely pathogenic"),
        })
        self.assertEqual(got["acmg2015"]["framework"], "acmg2015")


class PointsTotalTests(unittest.TestCase):
    def test_ba1_counts_as_minus_eight_so_the_total_matches_benign(self):
        from services.acmg_scorer import classify_points, points
        self.assertEqual(points([("BA1", "stand_alone")]), -8)
        self.assertEqual(points([("BA1", "stand_alone"), ("PM2", "supporting")]), -7)
        self.assertEqual(classify_points([("BA1", "stand_alone"), ("PS3", None), ("PM2", "supporting")]), "Benign")
