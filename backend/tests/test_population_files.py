"""CoLoRSdb (skills/colorsdb.py) and the DGV Gold Standard (skills/dgv_gs.py), local population files read by
skills/_sv_files.py, as 4O sources beside gnomAD-SV (services/cnv_rules.py, services/sv_rules.py). The fixture lines
follow the published formats (a pbsv/jasmine-style SV VCF, the DGV GS GFF3) with made-up records.
Run from backend/: python -m unittest tests.test_population_files"""

import gzip
import os
import tempfile
import unittest
from pathlib import Path
from unittest import mock

from tests import test_cnv as fx
from tests import test_sv as sx

from skills import _sv_files, gene_context  # noqa: E402

VCF = "\n".join([
    "##fileformat=VCFv4.2",
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO",
    "chr3\t289999\tpbsv.DEL.1\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=610000;SVLEN=-320001;AC=100;AN=2000;AF=0.05",
    "chr5\t6010\tpbsv.INS.2\tA\t<INS>\t.\tPASS\tSVTYPE=INS;END=6010;SVLEN=310;AC=420;AN=2000;AF=0.21",
    "chr5\t6100\tpbsv.INS.3\tA\tA" + "GT" * 40 + "\t.\tPASS\tAC=1;AN=2000",
    "chr5\t7000\tpbsv.DEL.4\tA" + "C" * 79 + "\tA\t.\tPASS\tSVTYPE=DEL;AC=5;AN=2000",
    "chr5\t8000\tlow\tA\t<DEL>\t.\tLowQual\tSVTYPE=DEL;END=9000;AF=0.5",
    "chr7\t1000\tbnd.5\tN\tN]chr12:5000]\t.\tPASS\tSVTYPE=BND;AC=40;AN=2000;AF=0.02",
]) + "\n"


def gff(chrom, start, end, vid, sub, inner, samples, freq, tested):
    attrs = (f"ID={vid};Name={vid};variant_type=CNV;variant_sub_type={sub};inner_start={inner[0]};inner_end={inner[1]};"
             f"outer_start={start};outer_end={end};num_studies=3;num_samples={samples};Frequency={freq};"
             f"Number_of_unique_samples_tested={tested}")
    return [f"{chrom}\tCNV\tcopy_number_variation\t{s}\t{e}\t.\t.\t.\t{attrs}" for s, e in ((start, end), inner)]


GFF = "\n".join(["##gff-version 3"]
                + gff("chr3", 289000, 612000, "gssvL1", "Loss", (295000, 605000), 120, "4.8%", 2500)
                + gff("chr3", 289000, 612000, "gssvG2", "Gain", (295000, 605000), 300, "12%", 2500)
                + gff("chr22", 19000000, 19020000, "gssvL3", "Loss", (19001000, 19019000), 2, "5%", 40)) + "\n"


class PopulationFileTests(unittest.TestCase):
    def setUp(self):
        gene_context._cache.clear()
        self.dir = tempfile.TemporaryDirectory()
        d = Path(self.dir.name)
        self.vcf = d / "CoLoRSdb.GRCh38.v1.1.0.pbsv.jasmine.vcf.gz"
        with gzip.open(self.vcf, "wt") as fh:
            fh.write(VCF)
        self.gff = d / "DGV.GS.hg38.gff3"
        self.gff.write_text(GFF)
        self.env = mock.patch.dict(os.environ, {"VARIANT_INTERPRETER_COLORSDB_PATH": str(self.vcf), "VARIANT_INTERPRETER_DGV_GS_PATH": str(self.gff),
                                                "VARIANT_INTERPRETER_DECIPHER_CNV_PATH": str(d / "none.txt")})
        self.env.start()

    def tearDown(self):
        self.env.stop()
        self.dir.cleanup()

    def test_vcf_records(self):
        by = _sv_files.load_vcf(self.vcf)
        five = {r["variant_id"]: r for r in by["5"]}
        self.assertNotIn("low", five)  # not PASS
        self.assertEqual((five["pbsv.INS.3"]["type"], five["pbsv.INS.3"]["af"]), ("INS", 0.0005))  # sequence-resolved, AC/AN
        self.assertEqual((five["pbsv.DEL.4"]["pos"], five["pbsv.DEL.4"]["end"]), (7001, 7079))
        self.assertEqual((by["3"][0]["pos"], by["3"][0]["end"]), (290000, 610000))
        bnd = by["7"][0]
        self.assertEqual((bnd["type"], bnd["chrom2"], bnd["pos2"]), ("BND", "12", 5000))

    def test_frequency_from_genotypes_when_info_has_none(self):
        rec = _sv_files._vcf_record(["chr2", "500", "g1", "N", "<DEL>", ".", "PASS", "SVTYPE=DEL;END=900", "GT:DP",
                                     "0/1:10", "1|1:12", "./.:0", "0/0:9"])
        self.assertEqual((rec["ac"], rec["an"], rec["af"]), (3, 6, 0.5))

    def test_dgv_records(self):
        by = _sv_files.load_dgv_gs(self.gff)
        loss = next(r for r in by["3"] if r["variant_id"] == "gssvL1")
        self.assertEqual(len(by["3"]), 2)  # one record per ID
        self.assertEqual((loss["type"], loss["pos"], loss["end"], loss["af"], loss["an"]), ("DEL", 295000, 605000, 0.048, 2500))
        self.assertEqual(next(r for r in by["3"] if r["variant_id"] == "gssvG2")["type"], "DUP")

    def test_insertion_common_in_colorsdb_meets_4O(self):
        _, result = sx.score_sv("5 6000 . A <INS:ME:ALU> . PASS SVTYPE=INS;SVLEN=300")
        four_o = [c for c in result["acmg"]["criteria"] if c["code"] == "4O"]
        self.assertEqual(len(four_o), 1)
        self.assertIn("CoLoRSdb", four_o[0]["rationale"])
        self.assertIn("pbsv.INS.2", four_o[0]["rationale"])

    def test_cnv_4O_from_dgv_and_counted_once(self):
        with mock.patch.dict(fx.GNOMAD_SVS, {"3": []}), mock.patch.dict(os.environ, {"VARIANT_INTERPRETER_COLORSDB_PATH": "/nonexistent.vcf"}):
            _, result = fx.score("3:300000-600000 del")
        four_o = [c for c in result["acmg"]["criteria"] if c["code"] == "4O"]
        self.assertEqual(len(four_o), 1)
        self.assertIn("DGV Gold Standard", four_o[0]["rationale"])
        self.assertIn("4.80% of samples", four_o[0]["rationale"])
        _, result = fx.score("3:300000-600000 del")  # gnomAD-SV, CoLoRSdb and DGV all agree
        self.assertEqual([c["code"] for c in result["acmg"]["criteria"]].count("4O"), 1)

    def test_small_dgv_samples_are_not_common_and_missing_files_fail_softly(self):
        _, result = fx.score("arr[GRCh38] 22q11.21(18912231_21465672)x1")
        self.assertNotIn("4O", fx.codes(result))
        self.gff.unlink()
        self.vcf.unlink()
        _, result = fx.score("arr[GRCh38] 22q11.21(18912231_21465672)x1")
        self.assertEqual(result["acmg"]["classification"], "Pathogenic")
        failed = str(result["failed_tools"])
        self.assertIn("DGV.GS.hg38.gff3", failed)
        self.assertIn("CoLoRSdb", failed)


if __name__ == "__main__":
    unittest.main()
