"""OMIM morbid status (skills/_omim.py, skills/omim.py) from a genemap2-style file, NCBI's gene_condition_source_id
(with OMIM's free mim2gene.txt) or, without a file, Monarch's OMIM links; and the OMIM column of the CNV gene list. The fixture lines follow the
published formats with a few real-looking rows. Run from backend/: python -m unittest tests.test_omim"""

import os
import tempfile
import unittest
from pathlib import Path
from unittest import mock

import httpx

from tests import test_agents_skills as ts
from tests import test_cnv as fx

from skills import CaseContext, _omim, gene_context  # noqa: E402
from skills.omim import Omim  # noqa: E402

GENEMAP = "\n".join([
    "# Copyright (c) 1966-2026 Johns Hopkins University. Use of this file adheres to the terms specified at https://omim.org/help/agreement.",
    "# Chromosome\tGenomic Position Start\tGenomic Position End\tCyto Location\tComputed Cyto Location\tMIM Number\t"
    "Gene/Locus And Other Related Symbols\tGene Name\tApproved Gene Symbol\tEntrez Gene ID\tEnsembl Gene ID\tComments\t"
    "Phenotypes\tMouse Gene Symbol/ID",
    "chr17\t43044294\t43170244\t17q21.31\t\t113705\tBRCA1, PSCP\tBRCA1 DNA repair associated\tBRCA1\t672\tENSG00000012048\t\t"
    "{Breast-ovarian cancer, familial, 1}, 604370 (3), Autosomal dominant; Fanconi anemia, complementation group S, "
    "617883 (3), Autosomal recessive; {Pancreatic cancer, susceptibility to, 4}, 614320 (3), Autosomal dominant\tBrca1 (MGI:104537)",
    "chr22\t19000000\t19010000\t22q11.21\t\t600001\tGENEA\tgene A\tGENEA\t1\tENSG1\t\t?Some syndrome, 600002 (1)\t",
    "chr3\t300000\t310000\t3p26\t\t600003\tOR3A\tolfactory receptor\tOR3A\t3\tENSG3A\t\t\t",
]) + "\n"
NCBI = "\n".join([
    "#GeneID\tAssociatedGenes\tRelatedGenes\tConceptID\tDiseaseName\tSourceName\tSourceID\tDiseaseMIM\tLastUpdated",
    "672\tBRCA1\t\tC2676676\tBreast-ovarian cancer, familial, susceptibility to, 1\tOMIM\t604370\t604370\t2024-01-01",
    "1\t\tGENEA\tC000001\tA region syndrome\tOMIM\t600009\t600009\t2024-01-01",
]) + "\n"
MIM2GENE = "\n".join([
    "# Copyright (c) 1966-2026 Johns Hopkins University.",
    "# MIM Number\tMIM Entry Type (see FAQ 1.3 at https://omim.org/help/faq)\tEntrez Gene ID (NCBI)\t"
    "Approved Gene Symbol (HGNC)\tEnsembl Gene ID (Ensembl)",
    "113705\tgene\t672\tBRCA1\tENSG00000012048",
    "600001\tgene\t1\tGENEA\tENSG1",
    "604370\tphenotype\t\t\t",
]) + "\n"


class OmimTests(unittest.TestCase):
    def setUp(self):
        gene_context._cache.clear()
        self.dir = tempfile.TemporaryDirectory()
        d = Path(self.dir.name)
        self.genemap, self.ncbi = d / "genemap2.txt", d / "gene_condition_source_id"
        self.mim2gene = d / "mim2gene.txt"
        self.genemap.write_text(GENEMAP)
        self.ncbi.write_text(NCBI)
        self.mim2gene.write_text(MIM2GENE)
        self.env = mock.patch.dict(os.environ, {"VARIANT_INTERPRETER_OMIM_GENEMAP_PATH": str(self.genemap),
                                                "VARIANT_INTERPRETER_NCBI_GENE_CONDITION_PATH": str(self.ncbi),
                                                "VARIANT_INTERPRETER_OMIM_MIM2GENE_PATH": str(self.mim2gene) + ".missing"})
        self.env.start()

    def tearDown(self):
        self.env.stop()
        self.dir.cleanup()

    def test_genemap_phenotypes(self):
        s = _omim.lookup("BRCA1")
        self.assertTrue(s["morbid"])
        self.assertEqual(s["count"], 3)
        first = s["phenotypes"][0]  # the disease (not susceptibility) phenotype first
        self.assertEqual((first["name"], first["mim"], first["key"], first["inheritance"]),
                         ("Fanconi anemia, complementation group S", "617883", 3, "AR"))
        self.assertEqual(s["phenotypes"][1]["kind"], "susceptibility")
        genea = _omim.lookup("GENEA")
        self.assertEqual((genea["phenotypes"][0]["kind"], genea["molecular_basis_known"]), ("provisional", False))
        or3a = _omim.lookup("OR3A")  # an OMIM gene entry without phenotypes
        self.assertEqual((or3a["morbid"], or3a["in_omim"], or3a["gene_mim"]), (False, True, "600003"))
        self.assertEqual((s["in_omim"], s["gene_mim"]), (True, "113705"))
        self.assertIs(_omim.lookup("NOTAGENE")["in_omim"], False)
        self.assertEqual(_omim.cell(_omim.gene_flag("BRCA1", _omim.load())), "morbid (AD, AR)")

    def test_ncbi_fallback_file(self):
        with mock.patch.dict(os.environ, {"VARIANT_INTERPRETER_OMIM_GENEMAP_PATH": str(self.genemap) + ".missing"}):
            s = _omim.lookup("BRCA1")
            self.assertEqual((s["morbid"], s["phenotypes"][0]["mim"]), (True, "604370"))
            self.assertIn("NCBI", s["source"])
            self.assertFalse(_omim.lookup("GENEA")["morbid"])  # only a related gene of a region, not associated
            self.assertIsNone(_omim.lookup("GENEA")["in_omim"])  # this file lists morbid genes only
            with mock.patch.dict(os.environ, {"VARIANT_INTERPRETER_OMIM_MIM2GENE_PATH": str(self.mim2gene)}):
                s = _omim.lookup("BRCA1")  # OMIM's free mim2gene adds the entries and gene MIM numbers
                self.assertEqual((s["morbid"], s["in_omim"], s["gene_mim"]), (True, True, "113705"))
                self.assertEqual((_omim.lookup("GENEA")["morbid"], _omim.lookup("GENEA")["in_omim"]), (False, True))
                self.assertIs(_omim.lookup("NOTAGENE")["in_omim"], False)
                self.assertIn("mim2gene", _omim.load()["source"])

    def test_skill_and_monarch_fallback(self):
        ctx = CaseContext(variant=ts.BRCA1, annotations={"gene": "BRCA1", "hgnc_id": "HGNC:1100"})
        real = httpx.AsyncClient

        async def go():
            async with real(transport=httpx.MockTransport(ts.fake_http)) as http:
                return await Omim().run(ctx, http)
        result = ts.run(go())
        self.assertTrue(ctx.annotations["omim"]["morbid"])
        self.assertIn("OMIM morbid", result.evidence[0].summary)
        with mock.patch.dict(os.environ, {"VARIANT_INTERPRETER_OMIM_GENEMAP_PATH": "/none", "VARIANT_INTERPRETER_NCBI_GENE_CONDITION_PATH": "/none"}):
            self.assertTrue(Omim().missing_files())
            ctx = CaseContext(variant=ts.BRCA1, annotations={"gene": "BRCA1", "hgnc_id": "HGNC:1100"})
            ts.run(go())
            self.assertEqual((ctx.annotations["omim"]["source"], ctx.annotations["omim"]["count"]), ("OMIM via Monarch", 2))

    def test_cnv_gene_list_gets_an_omim_column(self):
        _, result = fx.score("arr[GRCh38] 22q11.21(18912231_21465672)x1")
        genes = next(e for e in result["evidence"] if e["source"] == "cnv_genes")
        table = genes["views"][0]["data"]
        self.assertEqual(table["columns"][-1], "OMIM")
        self.assertIn("OMIM morbid", genes["summary"])
        self.assertIn("omim_morbid_genes", result["annotations"])


if __name__ == "__main__":
    unittest.main()
