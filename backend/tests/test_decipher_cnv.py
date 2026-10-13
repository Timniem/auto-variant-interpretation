"""DECIPHER population CNVs (skills/decipher_cnv.py) as a 4O source next to gnomAD-SV (services/cnv_rules.py),
from a temporary copy of the file with rows from the real download. Run from backend/: python -m unittest tests.test_decipher_cnv"""

import os
import tempfile
import unittest
from pathlib import Path
from unittest import mock

from tests import test_cnv as fx

from normalization.sv import normalize_sv  # noqa: E402
from skills import decipher_cnv, gene_context  # noqa: E402

HEADER = ("#population_cnv_id\tchr\tstart\tend\tdeletion_observations\tdeletion_frequency\tdeletion_standard_error\t"
          "duplication_observations\tduplication_frequency\tduplication_standard_error\tobservations\tfrequency\t"
          "standard_error\ttype\tsample_size\tstudy")
ROWS = [  # the first rows of population_cnv_grch38.txt, then made-up rows on chr3 and chr22 for the scoring tests
    "1\t1\t10529\t177368\t0\t0\t1\t3\t0.075\t0.555277708\t3\t0.075\t0.555277708\t1\t40\t42M calls",
    "4\t1\t23946\t88271\t27\t0.031952663\t0.189350482\t21\t0.024852071\t0.215489247\t48\t0.056804734\t0.140178106\t0\t845\tDDD",
    "10\t1\t69481\t89430\t0\t0\t1\t3\t0.003550296\t0.576324476\t3\t0.003550296\t0.576324476\t1\t845\tDDD",
    "12\t1\t83177\t92104\t0\t0\t1\t3\t0.075\t0.555277708\t3\t0.075\t0.555277708\t1\t40\t42M calls",
    "13\t1\t87433\t89163\t1\t0.025\t0.987420883\t0\t0\t1\t1\t0.025\t0.987420883\t-1\t40\t42M calls",
    "900\t3\t290000\t610000\t30\t0.035502959\t0.18\t0\t0\t1\t30\t0.035502959\t0.18\t-1\t845\tDDD",
    "901\t22\t19000000\t19020000\t1\t0.001183432\t0.999408109\t0\t0\t1\t1\t0.001183432\t0.999408109\t-1\t845\tDDD",
]


class DecipherTests(unittest.TestCase):
    def setUp(self):
        gene_context._cache.clear()
        self.dir = tempfile.TemporaryDirectory()
        self.path = Path(self.dir.name) / "population_cnv_grch38.txt"
        self.path.write_text(HEADER + "\n" + "\n".join(ROWS) + "\n")
        self.env = mock.patch.dict(os.environ, {"VARIANT_INTERPRETER_DECIPHER_CNV_PATH": str(self.path)})
        self.env.start()

    def tearDown(self):
        self.env.stop()
        self.dir.cleanup()

    def test_same_type_matches_and_small_studies_are_never_common(self):
        records = decipher_cnv.load(self.path)["1"]
        dup = decipher_cnv.summarize(70000, 90000, "DUP", records)
        self.assertEqual({m["variant_id"].split()[1] for m in dup["matches"]}, {"1", "4", "10", "12"})
        # 7.5% in records 1 and 12 but in 40 people each; 0.36% in DDD (10); 2.5% of 845 DDD parents (4) is common
        self.assertEqual([m["variant_id"].split()[1] for m in dup["common"]], ["4"])
        dele = decipher_cnv.summarize(70000, 90000, "DEL", records)
        self.assertEqual({m["variant_id"].split()[1] for m in dele["matches"]}, {"4", "13"})
        self.assertEqual([m["variant_id"].split()[1] for m in dele["common"]], ["4"])  # 3.2% of 845 DDD parents

    def test_common_deletion_in_decipher_meets_4O_without_gnomad(self):
        with mock.patch.dict(fx.GNOMAD_SVS, {"3": []}):
            _, result = fx.score("3:300000-600000 del")
        got = fx.codes(result)
        self.assertEqual(got["4O"], -1.0)
        four_o = next(c for c in result["acmg"]["criteria"] if c["code"] == "4O")
        self.assertIn("DECIPHER", four_o["rationale"])
        self.assertIn("3.55% of people", four_o["rationale"])

    def test_4O_counts_once_when_both_sources_agree(self):
        _, result = fx.score("3:300000-600000 del")
        self.assertEqual([c["code"] for c in result["acmg"]["criteria"]].count("4O"), 1)

    def test_rare_overlap_and_missing_file(self):
        _, result = fx.score("arr[GRCh38] 22q11.21(18912231_21465672)x1")
        self.assertNotIn("4O", fx.codes(result))
        self.path.unlink()
        _, result = fx.score("arr[GRCh38] 22q11.21(18912231_21465672)x1")
        self.assertEqual(result["acmg"]["classification"], "Pathogenic")
        self.assertIn("decipher_cnv", str(result["failed_tools"]))
        self.assertIn("population_cnv_grch38.txt", str(result["failed_tools"]))


if __name__ == "__main__":
    unittest.main()
