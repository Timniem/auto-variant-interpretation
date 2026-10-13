"""Offline tests for the Toolbox skills and the endpoint that runs them.
Run from backend/: python -m unittest tests.test_toolbox"""

import os
import time
import unittest

import httpx
from types import SimpleNamespace
from unittest import mock

from tests.test_agents_skills import BRCA1, PROTEIN_SEQ, fake_pdb, patched_http, run  # also sets VARIANT_INTERPRETER_SETTINGS_PATH

from skills import CaseContext, registry  # noqa: E402
from skills.protein_change import grantham  # noqa: E402
from skills.protein_structure import local_rmsd, renumber, superpose  # noqa: E402


class ProteinChangeTests(unittest.TestCase):
    def test_grantham_matches_published_matrix(self):
        for a, b, published in [("L", "I", 5), ("S", "F", 155), ("R", "C", 180), ("T", "I", 89), ("D", "E", 45)]:
            self.assertEqual(round(grantham(a, b)), published)

    def test_runs_vep_first_then_compares_residues(self):
        ctx = CaseContext(variant=BRCA1)
        with patched_http():
            result = run(registry.run("protein_change", ctx))
        self.assertTrue(result.ok, result.error)
        self.assertIn("ensembl_vep", ctx.ran)  # pulled in through `needs`
        ev = result.evidence[0]
        self.assertTrue(ev.summary.startswith("p.Thr1667Ile: polar to hydrophobic, Grantham 89"))
        self.assertEqual(ev.data["blosum62"], -1)
        self.assertEqual(ev.data["volume_change"], 50)
        self.assertEqual([v.kind for v in ev.views], ["table", "table", "chart"])
        chart = ev.views[2].data
        self.assertEqual(chart["mark_x"], 1667)
        self.assertEqual(len(chart["series"][0]["x"]), len(chart["series"][1]["y"]))
        self.assertEqual(ctx.annotations["protein_sequence"], PROTEIN_SEQ)

    def test_non_missense_is_explained(self):
        ctx = CaseContext(variant=BRCA1, annotations={"hgvsp": "ENSP1:p.Gln1756ProfsTer74"}, ran=["ensembl_vep"])
        result = run(registry.run("protein_change", ctx))
        self.assertFalse(result.ok)
        self.assertIn("missense", result.error)


class ProteinStructureTests(unittest.TestCase):
    def test_superpose_recovers_a_rigid_move(self):
        a, b = fake_pdb("ACDEFGHIKL" * 3), fake_pdb("ACDEFGHIKL" * 3, rotate=True)
        moved, rmsd = superpose(a, b)
        self.assertLess(rmsd, 0.01)
        self.assertLess(local_rmsd(a, moved, 10), 0.01)
        self.assertEqual(renumber(a, 10).splitlines()[4][22:26], "  12")  # residue 2 becomes 12

    def test_alphafold_and_esmfold_views(self):
        with patched_http():
            result = run(registry.run("protein_structure", CaseContext(variant=BRCA1)))
        self.assertTrue(result.ok, result.error)
        ev = result.evidence[0]
        self.assertEqual([v.kind for v in ev.views], ["html", "html", "chart"])
        self.assertIn("3Dmol", ev.views[0].data["html"])  # py3Dmol page
        self.assertIn('"resi": 1667', ev.views[0].data["html"])
        self.assertAlmostEqual(ev.data["alphafold"]["plddt"], 85.0)
        esm = ev.data["esmfold"]
        self.assertEqual(esm["window"], [1617, 1717])
        self.assertLess(esm["rmsd"], 0.5)  # one residue moved 2 Å, the rest only rotated
        self.assertGreater(esm["local_rmsd"], esm["rmsd"])
        self.assertAlmostEqual(esm["plddt_wildtype"], 82.0)  # 0-1 B-factors scaled to 0-100
        self.assertIn("ILE A1667", ev.views[1].data["html"])  # mutant renumbered to protein positions

    def test_esmfold_down_still_shows_alphafold(self):
        from tests import test_agents_skills as fx

        real = fx.fake_http

        def no_esm(request):
            if "esmatlas" in str(request.url):
                return fx.httpx.Response(503)
            return real(request)

        with mock.patch.object(fx, "fake_http", no_esm), patched_http():
            result = run(registry.run("protein_structure", CaseContext(variant=BRCA1)))
        self.assertTrue(result.ok, result.error)
        self.assertEqual(len(result.evidence[0].views), 1)
        self.assertIn("ESMFold unavailable", result.evidence[0].summary)


class UniprotTests(unittest.TestCase):
    def test_features_at_and_near_the_residue(self):
        with patched_http():
            result = run(registry.run("uniprot_features", CaseContext(variant=BRCA1)))
        self.assertTrue(result.ok, result.error)
        ev = result.evidence[0]
        self.assertIn("lies in BRCT 1", ev.summary)
        self.assertIn("natural variant T>I", ev.summary)
        self.assertEqual([v.kind for v in ev.views], ["table", "track", "html"])
        rows = ev.views[0].data["rows"]
        self.assertEqual([r[0] for r in rows], ["Domain", "Natural variant", "Modified residue", "Site", "Disulfide bond"])  # mutagenesis at 1700 is too far
        self.assertEqual(rows[4][1], "1660 and 1700")  # disulfide counted at its cysteines only
        tracks = {t["label"]: t for t in ev.views[1].data["tracks"]}
        self.assertEqual([f["name"] for f in tracks["Domains"]["features"]], ["RING-type", "BRCT 1", "BRCT 2"])
        self.assertIn("Disordered", [f["name"] for f in tracks["Regions"]["features"]])
        html = ev.views[2].data["html"]
        self.assertIn('"resi": [1662]', html)  # site drawn as sticks
        self.assertEqual(ev.scores[0].display, "BRCT 1")

    def test_needs_an_accession(self):
        ctx = CaseContext(variant=BRCA1, annotations={"amino_acids": "T/I", "protein_start": 1667}, ran=["ensembl_vep"])
        result = run(registry.run("uniprot_features", ctx))
        self.assertFalse(result.ok)
        self.assertIn("UniProt", result.error)


class FakeBiohub:
    """Stands in for biohub.ai behind the real `esm` SDK clients: patches their network methods only, so the
    skills' use of the SDK types (ESMProtein, LogitsConfig, SAEConfig, LogitsOutput, ProteinChain) is real."""

    def __init__(self):
        self.calls = []

    def __enter__(self):
        from esm.sdk import forge

        def method(fn):  # a plain function, so the client is passed as the first argument
            return lambda client, *a, **kw: fn(client, *a, **kw)

        self.patches = [
            mock.patch.object(forge.ESMCForgeInferenceClient, "encode", method(self.encode)),
            mock.patch.object(forge.ESMCForgeInferenceClient, "logits", method(self.esmc_logits)),
            mock.patch.object(forge.ESM3ForgeInferenceClient, "encode", method(self.encode)),
            mock.patch.object(forge.ESM3ForgeInferenceClient, "logits", method(self.esm3_logits)),
            mock.patch.object(forge.SequenceStructureForgeInferenceClient, "inverse_fold", method(self.inverse_fold)),
            mock.patch.object(forge.SequenceStructureForgeInferenceClient, "fold", method(self.fold)),
            mock.patch.dict(os.environ, {"BIOHUB_API_KEY": "test-key"}),
        ]
        for p in self.patches:
            p.start()
        return self

    def __exit__(self, *exc):
        for p in reversed(self.patches):
            p.stop()

    @staticmethod
    def _vocab():
        from esm.tokenization import get_esmc_model_tokenizers

        return get_esmc_model_tokenizers().get_vocab()

    def encode(self, client, protein):
        import torch
        from esm.sdk.api import ESMProteinTensor

        self.calls.append(("encode", client.model, protein.sequence, protein.coordinates is not None))
        v = self._vocab()
        ids = [v["<cls>"]] + [v["<mask>"] if c == "_" else v[c] for c in protein.sequence] + [v["<eos>"]]
        tensor = ESMProteinTensor(sequence=torch.tensor(ids))
        tensor.structure = torch.zeros(len(ids), dtype=torch.long) if protein.coordinates is not None else None
        return tensor

    def _logits(self, tensor, bonus):
        import torch
        from esm.sdk.api import ForwardTrackData, LogitsOutput

        v = self._vocab()
        logits = torch.zeros(len(tensor.sequence), 64)
        for i, aa in enumerate("ACDEFGHIKLMNPQRSTVWY"):
            logits[:, v[aa]] = 0.1 * i
        logits[:, v["T"]] += bonus  # the BRCA1 wildtype at 1667; more so with structure
        return LogitsOutput(logits=ForwardTrackData(sequence=logits))

    def esmc_logits(self, client, tensor, config, return_bytes=True):
        import torch
        from esm.sdk.api import LogitsOutput

        if config.sae_config is None:
            self.calls.append(("logits", client.model))
            return self._logits(tensor, 4.0)
        self.calls.append(("sae", client.model, tuple(config.sae_config.models)))
        inv = {i: t for t, i in self._vocab().items()}
        feats = torch.zeros(len(tensor.sequence), 16384)
        for i, tok in enumerate(tensor.sequence.tolist()[1:-1], start=1):
            feats[i, ord(inv[tok]) * 7] = 1.0  # one feature per amino acid
            feats[i, 1000 + i % 5] = 0.5
        return LogitsOutput(sae_outputs={config.sae_config.models[0]: feats.to_sparse()})

    def esm3_logits(self, client, tensor, config, return_bytes=True):
        with_structure = tensor.structure is not None
        self.calls.append(("esm3", client.model, with_structure))
        return self._logits(tensor, 7.0 if with_structure else 3.0)

    def inverse_fold(self, client, coordinates, config, **kw):
        from esm.sdk.api import ESMProtein

        self.calls.append(("inverse_fold", client.model, tuple(coordinates.shape)))
        n = len([c for c in self.calls if c[0] == "inverse_fold"])
        lo = 1667 - 150
        seq = list(PROTEIN_SEQ[lo - 1:lo - 1 + coordinates.shape[0]])
        seq[150] = "T" if n % 4 else "S"  # residue 1667: three designs keep T, one picks S
        seq[0] = "A"
        return ESMProtein(sequence="".join(seq))

    def fold(self, client, sequence, **kw):
        import io
        from esm.sdk.api import ESMProtein

        from tests.test_agents_skills import fake_esmfold

        self.calls.append(("fold", client.model, len(sequence)))
        protein = ESMProtein.from_pdb(io.StringIO(fake_esmfold(sequence)), chain_id="A", is_predicted=True)
        return protein


has_esm = registry._importable("esm.sdk")


@unittest.skipUnless(has_esm, "needs the esm package")
class EsmScoreTests(unittest.TestCase):
    def test_masked_marginal_llr_on_biohub(self):
        with patched_http(), FakeBiohub() as hub:
            result = run(registry.run("esm_variant_score", CaseContext(variant=BRCA1)))
        self.assertTrue(result.ok, result.error)
        ev = result.evidence[0]
        enc = [c for c in hub.calls if c[0] == "encode"][0]
        self.assertEqual(enc[1], "esmc-600m-2024-12")
        self.assertEqual(enc[2][1666], "_")  # residue 1667 masked; whole protein fits ESM C's context
        self.assertEqual(enc[2].replace("_", "T"), PROTEIN_SEQ)
        llr = ev.data["llr_all"]
        self.assertEqual(len(llr), 19)
        self.assertNotIn("T", llr)
        self.assertAlmostEqual(ev.data["llr"], llr["I"])
        self.assertAlmostEqual(llr["I"], 0.1 * 7 - (0.1 * 16 + 4.0), places=4)
        self.assertFalse(ev.data["window"])
        bars = ev.views[0].data["items"]
        self.assertEqual([b["label"] for b in bars if b["highlight"]], ["I"])
        self.assertEqual(len(bars), 20)  # every amino acid, the wildtype included
        self.assertEqual({b["label"]: b.get("role") for b in bars if b.get("role")}, {"I": "variant", "T": "wildtype"})
        self.assertEqual(next(b["value"] for b in bars if b["label"] == "T"), 0.0)
        self.assertEqual([b["value"] for b in bars], sorted(b["value"] for b in bars))
        self.assertTrue(ev.summary.startswith("ESM C 600M LLR for p.Thr1667Ile is"))

    def test_model_choice(self):
        with patched_http(), FakeBiohub() as hub:
            result = run(registry.run("esm_variant_score", CaseContext(variant=BRCA1), {"model": "esmc-6b-2024-12"}))
        self.assertTrue(result.ok, result.error)
        self.assertEqual(hub.calls[-1], ("logits", "esmc-6b-2024-12"))

    def test_window_keeps_the_residue(self):
        from skills.esm_variant_score import window

        seq = "".join("ACDEFGHIKLMNPQRSTVWY"[i % 20] for i in range(5000))
        for pos in (1, 500, 2500, 4999, 5000):
            sub, p = window(seq, pos)
            self.assertLessEqual(len(sub), 2046)
            self.assertEqual(sub[p - 1], seq[pos - 1])

    def test_needs_the_key(self):
        with mock.patch.dict(os.environ, {"BIOHUB_API_KEY": ""}):
            skill = [s for s in registry.describe() if s["name"] == "esm_variant_score"][0]
        self.assertIn("BIOHUB_API_KEY", skill["missing_secrets"])
        self.assertFalse(skill["available"])
        self.assertEqual(skill["parameters"]["properties"]["model"]["enum"][0], "esmc-600m-2024-12")


@unittest.skipUnless(has_esm, "needs the esm package")
class EsmSaeTests(unittest.TestCase):
    def test_features_lost_and_gained_at_the_residue(self):
        with patched_http(), FakeBiohub() as hub:
            result = run(registry.run("esm_sae_features", CaseContext(variant=BRCA1)))
        self.assertTrue(result.ok, result.error)
        ev = result.evidence[0]
        self.assertIn(("sae", "esmc-6b-2024-12", ("esmc-6b-2024-12-sae-layer60-k64-codebook16384",)), hub.calls)
        status = {f["feature"]: f["status"] for f in ev.data["features"]}
        self.assertEqual(status[ord("T") * 7], "lost")
        self.assertEqual(status[ord("I") * 7], "gained")
        self.assertEqual(status[1000 + 1667 % 5], "kept")
        self.assertEqual(ev.data["counts"], {"lost": 1, "gained": 1, "weaker": 0, "stronger": 0})
        self.assertEqual(ev.data["reach"], [1667, 1667])  # the fake changes only the residue itself
        self.assertEqual([v.kind for v in ev.views], ["table", "chart", "chart"])
        table = ev.views[0].data["rows"]
        self.assertIn("Feature 588: residue T in a helix", [r[1] for r in table])
        self.assertEqual(ev.views[1].data["mark_x"], 1667)
        self.assertIn("Lost or gained", ev.summary)


@unittest.skipUnless(has_esm, "needs the esm package")
class EsmInverseFoldingTests(unittest.TestCase):
    def test_structure_conditioned_score_and_designs(self):
        from skills import biohub
        with patched_http(), FakeBiohub() as hub, mock.patch.object(biohub, "_inverse_fold_model", None):
            result = run(registry.run("esm_inverse_folding", CaseContext(variant=BRCA1)))
        self.assertTrue(result.ok, result.error)
        ev = result.evidence[0]
        self.assertEqual(ev.data["window"], [1517, 1817])
        self.assertIn(("esm3", "esm3-open", True), hub.calls)
        self.assertIn(("esm3", "esm3-open", False), hub.calls)
        folds = [c for c in hub.calls if c[0] == "inverse_fold"]
        self.assertEqual([f[1] for f in folds], ["esm3-medium-2024-08"] * 4)  # esm3-open has no inverse folding
        self.assertEqual(ev.data["inverse_fold_model"], "esm3-medium-2024-08")
        self.assertEqual(folds[0][2], (301, 37, 3))  # atom37 backbone of the 301-residue window
        self.assertLess(ev.data["llr_structure"], ev.data["llr_sequence"])
        self.assertEqual(sorted(ev.data["designed_at_site"]), ["S", "T", "T", "T"])
        self.assertIn("the structure makes the mutant less likely", ev.summary)
        self.assertIn("wildtype T in 3 of 4", ev.summary)
        self.assertEqual([v.kind for v in ev.views], ["bars", "alignment"])
        rows = ev.views[1].data["rows"]
        self.assertEqual(rows[0]["seq"], PROTEIN_SEQ[1656:1677])
        self.assertEqual(len(rows), 5)
        self.assertLess(rows[1]["identity"], 100)
        self.assertEqual(ev.scores[1].display, "3 of 4")

    def test_inverse_folding_skips_models_without_it(self):
        from esm.sdk.api import ESMProteinError

        from skills import biohub
        hub = FakeBiohub()
        real = hub.inverse_fold

        def picky(client, coordinates, config, **kw):
            if client.model != "esm3-small-2024-08":
                hub.calls.append(("inverse_fold", client.model, None))
                return ESMProteinError(422, f"Model '{client.model}' does not support the 'inverse_fold' endpoint.")
            return real(client, coordinates, config, **kw)

        hub.inverse_fold = picky
        with patched_http(), hub, mock.patch.object(biohub, "_inverse_fold_model", None):
            result = run(registry.run("esm_inverse_folding", CaseContext(variant=BRCA1)))
            self.assertTrue(result.ok, result.error)
            self.assertEqual(result.evidence[0].data["inverse_fold_model"], "esm3-small-2024-08")
            self.assertEqual(biohub._inverse_fold_model, "esm3-small-2024-08")  # remembered for the next run

    def test_without_an_inverse_fold_model_designs_are_decoded_from_esm3_open(self):
        from esm.sdk.api import ESMProteinError

        from skills import biohub
        hub = FakeBiohub()

        def none_allowed(client, coordinates, config, **kw):
            hub.calls.append(("inverse_fold", client.model, None))
            return ESMProteinError(403, f"Model '{client.model}' is not available to your API key")

        hub.inverse_fold = none_allowed
        with patched_http(), hub, mock.patch.object(biohub, "_inverse_fold_model", None):
            result = run(registry.run("esm_inverse_folding", CaseContext(variant=BRCA1)))
            self.assertTrue(result.ok, result.error)
            ev = result.evidence[0]
            self.assertEqual(ev.data["inverse_fold_model"], biohub.DECODED)
            self.assertEqual(len(ev.data["designed_at_site"]), 4)
            self.assertEqual(ev.data["designed_at_site"], ["T"] * 4)  # the fake logits strongly favour T
            designs = [r["seq"] for r in ev.views[1].data["rows"][1:]]
            self.assertTrue(all("_" not in d and len(d) == 21 for d in designs))
            # 8 unmasking rounds per design, each an encode + logits on esm3-open with the backbone
            masked_runs = [c for c in hub.calls if c[0] == "encode" and c[1] == "esm3-open" and c[3] and c[2].count("_") > 1]
            self.assertEqual(len(masked_runs), 4 * biohub.DECODE_STEPS)
            self.assertEqual(biohub._inverse_fold_model, biohub.DECODED)  # next run goes straight to decoding
            hub.calls.clear()
            run(registry.run("esm_inverse_folding", CaseContext(variant=BRCA1)))
            self.assertFalse([c for c in hub.calls if c[0] == "inverse_fold"])

    def test_inverse_folding_failure_keeps_the_structure_score(self):
        from skills import biohub
        from skills.base import SkillError

        def broken(*a, **kw):
            raise SkillError("Biohub inverse folding failed (500): busy")

        with patched_http(), FakeBiohub(), mock.patch.object(biohub, "inverse_fold", broken):
            result = run(registry.run("esm_inverse_folding", CaseContext(variant=BRCA1)))
        self.assertTrue(result.ok, result.error)
        ev = result.evidence[0]
        self.assertIn("Inverse folding was not available: Biohub inverse folding failed (500): busy", ev.summary)
        self.assertEqual([v.kind for v in ev.views], ["bars"])
        self.assertEqual(len(ev.scores), 1)
        self.assertEqual(ev.data["designed_at_site"], [])

    def test_only_the_biohub_key_is_asked_for(self):
        with patched_http(), FakeBiohub() as hub:
            result = run(registry.run("esm_inverse_folding", CaseContext(variant=BRCA1)))
        self.assertTrue(result.ok, result.error)
        self.assertIn(("esm3", "esm3-open", True), hub.calls)  # the score uses the open model
        asked = {n for s in registry.describe() for n in s["required_secrets"] + s["optional_secrets"]}
        self.assertFalse(asked & {"ESM3_MODEL", "ESM3_INVERSE_FOLD_MODEL", "ESMFOLD_URL"})
        self.assertIn("BIOHUB_API_KEY", asked)


@unittest.skipUnless(has_esm, "needs the esm package")
class EsmFold2Tests(unittest.TestCase):
    def test_folded_protein_uses_esmfold2_with_a_key(self):
        with patched_http(), FakeBiohub() as hub:
            result = run(registry.run("protein_structure", CaseContext(variant=BRCA1)))
        self.assertTrue(result.ok, result.error)
        ev = result.evidence[0]
        self.assertEqual([c[:2] for c in hub.calls if c[0] == "fold"], [("fold", "esmfold2-fast-2026-05")] * 2)
        self.assertEqual(ev.views[1].title, "ESMFold2 (Biohub), residues 1617-1717: wildtype vs mutant")
        self.assertIn("ESMFold2 (Biohub) of residues 1617-1717", ev.summary)
        self.assertLess(ev.data["esmfold"]["rmsd"], 0.5)
        self.assertAlmostEqual(ev.data["esmfold"]["plddt_wildtype"], 82.0, places=1)


class MissenseLandscapeTests(unittest.TestCase):
    def test_clinvar_and_gnomad_around_the_residue(self):
        with patched_http():
            result = run(registry.run("missense_landscape", CaseContext(variant=BRCA1)))
        self.assertTrue(result.ok, result.error)
        ev = result.evidence[0]
        d = ev.data
        self.assertEqual(d["clinvar_counts"], {"plp": 3, "blb": 1, "other": 2})  # BRCA2 record dropped
        self.assertEqual(d["gnomad_missense"], 2)  # synonymous and AC 0 dropped
        self.assertEqual([v["alt"] for v in d["same_change"]], ["I"])
        self.assertEqual([v["alt"] for v in d["same_residue"]], ["P"])
        self.assertEqual([v["pos"] for v in d["plp_near"]], [1663])
        self.assertEqual([v["pos"] for v in d["common_gnomad_near"]], [1671])  # AF 2.6e-4
        scores = {s.acmg: s for s in ev.scores}
        self.assertEqual(scores["PS1"].value, 1)
        self.assertEqual(scores["PM5"].direction, "pathogenic")
        plot = ev.views[0]
        self.assertEqual(plot.kind, "lollipop")
        self.assertEqual(plot.data["length"], len(PROTEIN_SEQ))
        self.assertEqual([x["name"] for x in plot.data["domains"]], ["RING-type", "BRCT 1", "BRCT 2"])
        sides = {x["name"].split(" (")[0]: (x["side"], x["visible"]) for x in plot.data["series"]}
        self.assertEqual(sides["ClinVar uncertain / conflicting"], ("up", False))
        self.assertEqual(sides["gnomAD v4 missense"], ("down", True))
        self.assertIn("the same change p.Thr1667Ile is already P/LP", ev.summary)
        self.assertEqual(d["clinvar_records"]["read"], 7)
        self.assertNotIn("ClinVar incomplete", ev.summary)

    def test_clinvar_pages_that_fail_are_skipped_and_reported(self):
        from tests.test_agents_skills import CLINVAR_MISSENSE_SUMMARY
        from skills import missense_landscape as ml
        pages = []

        def handler(request):
            q = request.url.params
            if "esearch" in request.url.path:
                assert q["usehistory"] == "y" and "id" not in q
                return httpx.Response(200, json={"esearchresult": {"count": "1200", "webenv": "W", "querykey": "1"}})
            pages.append(int(q["retstart"]))
            if q["retstart"] == "500":
                return httpx.Response(429, json={"error": "API rate limit exceeded"})
            return httpx.Response(200, json=CLINVAR_MISSENSE_SUMMARY)

        async def go():
            async with httpx.AsyncClient(transport=httpx.MockTransport(handler)) as http:
                return await ml.clinvar_missense(http, "BRCA1")

        with mock.patch.object(ml, "PAGE_TRIES", 1), mock.patch.object(ml.settings, "get_secret", return_value="key"):
            variants, info = run(go())
        self.assertEqual(pages, [0, 500, 1000])
        self.assertEqual(len(variants), 12)  # two good pages of 6 BRCA1 missense each
        self.assertEqual(info["failed_pages"], 1)
        self.assertEqual(ml.clinvar_gap(info), "ClinVar incomplete: 14 of 1,200 missense records loaded (1 page(s) of 500 failed at NCBI)")


class ConservationTests(unittest.TestCase):
    def test_orthologues_and_phylop(self):
        with patched_http():
            result = run(registry.run("conservation", CaseContext(variant=BRCA1)))
        self.assertTrue(result.ok, result.error)
        ev = result.evidence[0]
        p = ev.data["protein"]
        self.assertEqual(p["orthologues"], 6)  # cat is outside the panel
        self.assertEqual(p["residue_by_species"], {"Chimpanzee": "T", "Mouse": "T", "Chicken": "S", "Zebrafish": "I",
                                                   "Fruit fly": "V", "Yeast": "-"})  # fly mapped across the gap
        self.assertEqual(p["mutant_in"], ["Zebrafish"])
        self.assertEqual(p["similar_in"], ["Chicken"])
        self.assertIn("Zebrafish naturally has Ile here", ev.summary)
        self.assertEqual(ev.scores[0].direction, "benign")
        aln = ev.views[0]
        self.assertEqual(aln.kind, "alignment")
        self.assertEqual(aln.data["start"], 1667 - 60)
        self.assertEqual([r["name"] for r in aln.data["rows"]][:3], ["Human", "Chimpanzee", "Mouse"])
        self.assertEqual(aln.data["rows"][4]["seq"][60], "I")  # zebrafish at the variant column
        self.assertEqual(len(ev.views[1].data["series"][0]["y"]), len(PROTEIN_SEQ))
        self.assertEqual(ev.data["dna"]["phylop"], 6.1)
        self.assertEqual(ev.data["dna"]["phastcons"], 0.98)
        self.assertIn("phyloP 6.10 (strongly conserved)", ev.summary)

    def test_non_coding_gets_phylop_only(self):
        ctx = CaseContext(variant=BRCA1, annotations={"gene": "BRCA1"}, ran=["ensembl_vep"])
        with patched_http():
            result = run(registry.run("conservation", ctx))
        self.assertTrue(result.ok, result.error)
        self.assertEqual([v.kind for v in result.evidence[0].views], ["chart"])
        self.assertIn("only DNA conservation", result.evidence[0].summary)


def fake_alphagenome_output(variant_pos: int):
    """REF/ALT TrackData over the 1 Mb interval, ALT losing coverage just after the variant."""
    import numpy as np
    import pandas as pd
    from alphagenome.data import genome, track_data

    interval = genome.Interval("chr17", variant_pos - 1, variant_pos).resize(2 ** 20)
    meta = pd.DataFrame({"name": ["UBERON:0013756 total RNA-seq", "UBERON:0013756 polyA RNA-seq"], "strand": ["-", "+"]})
    ref = np.ones((interval.width, 2), dtype=np.float32)
    alt = ref.copy()
    i = variant_pos - 1 - interval.start
    alt[i:i + 500, 0] = 0.2

    def td(values):
        return track_data.TrackData(values=values, metadata=meta, interval=interval)

    return SimpleNamespace(reference=SimpleNamespace(rna_seq=td(ref), splice_site_usage=td(ref.copy())),
                           alternate=SimpleNamespace(rna_seq=td(alt), splice_site_usage=td(ref.copy())))


class AlphaGenomePlotTests(unittest.TestCase):
    def test_plotly_payload_from_sdk_track_data(self):
        from skills import alphagenome_plots

        seen = {}

        class FakeModel:
            def predict_variant(self, interval, variant, ontology_terms, requested_outputs, **kw):
                seen.update(width=interval.width, terms=ontology_terms, outputs=[o.name for o in requested_outputs])
                return fake_alphagenome_output(variant.position)

        with mock.patch.dict(os.environ, {"ALPHAGENOME_API_KEY": "k"}), patched_http(), \
                mock.patch.object(alphagenome_plots, "_client", lambda key: FakeModel()):
            result = run(registry.run("alphagenome_plots", CaseContext(variant=BRCA1), {"ontology_term": "UBERON:0002107"}))
        self.assertTrue(result.ok, result.error)
        self.assertEqual(seen, {"width": 2 ** 20, "terms": ["UBERON:0002107"], "outputs": ["RNA_SEQ", "SPLICE_SITE_USAGE"]})
        ev = result.evidence[0]
        self.assertEqual([v.kind for v in ev.views], ["genome_tracks", "table", "table"])  # splice usage unchanged: table only
        panel = ev.views[0].data
        self.assertEqual(panel["variant"]["position"], 43045712)
        self.assertEqual(panel["interval"]["end"] - panel["interval"]["start"] + 1, 32_768)
        track = panel["tracks"][0]
        self.assertEqual(len(panel["tracks"]), 1)  # only the track that changes
        self.assertTrue(track["label"].startswith("RNA-seq coverage | UBERON:0013756 total RNA-seq"))
        self.assertEqual(len(track["ref"]), len(track["alt"]))
        self.assertLessEqual(len(track["ref"]), 4_000)  # binned
        self.assertEqual(track["x0"], panel["interval"]["start"])
        dip = (43045712 - track["x0"]) // track["step"] + 1  # a bin inside the 500 bp drop
        self.assertLess(track["alt"][dip], track["ref"][dip])
        self.assertEqual([t["name"] for t in panel["transcripts"]], ["BRCA1-203"])  # canonical only
        self.assertEqual(panel["transcripts"][0]["exons"][0]["start"], 43044295)  # sorted
        self.assertEqual(ev.data["RNA-seq coverage"][0]["track"], "UBERON:0013756 total RNA-seq")
        self.assertLess(ev.data["RNA-seq coverage"][0]["log2_fold_change"], 0)
        self.assertIn("Liver", ev.summary)

    def test_rejects_unknown_tissue(self):
        with mock.patch.dict(os.environ, {"ALPHAGENOME_API_KEY": "k"}):
            result = run(registry.run("alphagenome_plots", CaseContext(variant=BRCA1), {"ontology_term": "UBERON:9"}))
        self.assertFalse(result.ok)
        self.assertIn("unknown tissue", result.error)


class ToolboxApiTests(unittest.TestCase):
    def test_run_tool_on_a_job_and_cache_it(self):
        from fastapi.testclient import TestClient

        import jobs
        import main
        from tests import test_agents_skills as fx

        with patched_http(), mock.patch.object(jobs, "normalize", lambda text, build=None, **kw: [BRCA1]), \
                mock.patch.dict(os.environ, {"ANTHROPIC_API_KEY": ""}), TestClient(main.app) as client:
            job_id = client.post("/jobs", json={"variant": "17-43045712-G-A"}).json()["job_id"]
            for _ in range(100):
                if client.get(f"/jobs/{job_id}").json()["status"] != "running":
                    break
                time.sleep(0.05)
            calls = []
            real = fx.fake_http

            def counting(request):
                calls.append(str(request.url))
                return real(request)

            with mock.patch.object(fx, "fake_http", counting):  # the scoring run already called gene_context and mavedb
                reused = {name: client.post(f"/jobs/{job_id}/tools/{name}", json={}).json()
                          for name in ("gene_context", "mavedb_functional")}
            first = client.post(f"/jobs/{job_id}/tools/protein_change", json={}).json()
            again = client.post(f"/jobs/{job_id}/tools/protein_change", json={}).json()
            skills = {s["name"]: s for s in client.get("/skills").json()}
            missing = client.post("/jobs/nope/tools/protein_change", json={})
        self.assertTrue(first["ok"], first.get("error"))
        self.assertEqual(first, again)
        self.assertTrue(all(r["ok"] for r in reused.values()), reused)
        self.assertEqual(calls, [])  # shown from the scoring run, not called again
        self.assertEqual(first["evidence"][0]["views"][0]["kind"], "table")
        self.assertTrue(skills["protein_change"]["toolbox"])
        self.assertFalse(skills["gnomad"]["toolbox"])
        self.assertEqual(skills["alphagenome_plots"]["labels"]["UBERON:0002107"], "Liver")
        self.assertEqual(missing.status_code, 404)


if __name__ == "__main__":
    unittest.main()
