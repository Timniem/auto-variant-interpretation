"""Offline tests for core normalization. Run from backend/: python -m unittest -v"""

import os
import random
import unittest
from unittest import mock

from normalization import DictReference, FastaReference, NormalizationError, ReferenceUnavailable, normalize
from normalization import remote
from normalization.chromosomes import accession_for, chrom_from_accession
from normalization.parsing import VcfLike

HERE = os.path.dirname(__file__)
TOY_FASTA = os.path.join(HERE, "..", "examples", "toy_reference.fa")
TOY = FastaReference(TOY_FASTA, build="toy")


def one(text, **kw):
    kw.setdefault("reference", TOY)
    kw.setdefault("allow_remote", False)
    result = normalize(text, **kw)
    assert len(result) == 1, result
    return result[0]


class ToyReferenceTests(unittest.TestCase):
    def test_fasta_reader(self):
        self.assertEqual(TOY.fetch("toy", 1, 5), "GGATT")
        self.assertEqual(TOY.fetch("toy", 19, 22), "CAAA")  # crosses a line break
        with self.assertRaises(NormalizationError):
            TOY.fetch("toy", 70, 90)

    def test_snv_in_many_notations(self):
        for text in ["toy-3-A-G", "toy:3:A:G", "toy:3 A>G", "toy 3 A G", "toy\t3\t.\tA\tG", "toy:g.3A>G"]:
            v = one(text)
            self.assertEqual(v.variant_id, "toy-3-A-G", text)
            self.assertTrue(v.ref_matches_genome)

    def test_deletion_in_triplet_repeat_is_left_aligned(self):
        # Deleting the last CAG of CAGCAGCAG (6-14) moves to the first, anchored on pos 5.
        for text in ["toy-11-GCAG-G", "toy:g.12_14del", "toy:g.12_14delCAG", "toy-12-CAG--"]:
            self.assertEqual(one(text).variant_id, "toy-5-TCAG-T", text)

    def test_insertion_in_homopolymer(self):
        for text in ["toy-25-A-AA", "toy:g.25dup", "toy:g.25_26insA", "toy:g.20_21insA"]:
            self.assertEqual(one(text).variant_id, "toy-19-C-CA", text)

    def test_dinucleotide_deletion(self):
        self.assertEqual(one("toy-36-CAC-C").variant_id, "toy-30-TAC-T")
        self.assertEqual(one("toy:g.37_38del").variant_id, "toy-30-TAC-T")

    def test_mnv_and_padding_are_trimmed(self):
        self.assertEqual(one("toy-1-GGA-GCA").variant_id, "toy-2-G-C")
        self.assertEqual(one("toy-41-TTCC-TACC").variant_id, "toy-42-T-A")

    def test_delins_and_inv(self):
        self.assertEqual(one("toy:g.41_42delinsGG").variant_id, "toy-41-TT-GG")
        # TTCC reverse-complemented is GGAA; nothing to trim.
        self.assertEqual(one("toy:g.41_44inv").variant_id, "toy-41-TTCC-GGAA")

    def test_insertion_at_contig_start_anchors_right(self):
        self.assertEqual(one("toy:g.1_2insG").variant_id, "toy-1-G-GG")

    def test_ref_mismatch_is_flagged_not_dropped(self):
        v = one("toy-3-T-G")
        self.assertFalse(v.ref_matches_genome)
        self.assertTrue(any("does not match" in w for w in v.warnings))

    def test_multiallelic_record_splits(self):
        result = normalize("toy\t11\t.\tGCAG\tG,GCAGCAG,*", reference=TOY, allow_remote=False)
        self.assertEqual([v.variant_id for v in result], ["toy-5-TCAG-T", "toy-5-T-TCAG"])
        self.assertTrue(any("'*'" in w for w in result[0].warnings))

    def test_errors(self):
        for bad in ["toy-3-A-A", "toy-3-A-<DEL>", "hello world", "toy:g.12_14delAAA", "toy:g.3="]:
            with self.assertRaises(NormalizationError, msg=bad):
                normalize(bad, reference=TOY, allow_remote=False)
        with self.assertRaises(NormalizationError):
            normalize("rs123", reference=TOY, allow_remote=False)

    def test_without_reference_only_trims(self):
        v = normalize("17-100-AGG-ACG", build="GRCh38", allow_remote=False)[0]
        self.assertEqual(v.variant_id, "17-101-G-C")
        self.assertFalse(v.left_aligned)
        self.assertIsNone(v.ref_matches_genome)


class TrustedVcfTests(unittest.TestCase):
    def test_vcf_record_is_taken_as_written(self):
        # No reference lookup at all (allow_remote off would raise if one were needed for an anchored SNV).
        v = normalize("chr1\t1047775\t.\tG\tA", build="GRCh38", allow_remote=False, trust_vcf=True)[0]
        self.assertEqual(v.variant_id, "1-1047775-G-A")
        self.assertTrue(v.as_written)
        self.assertIsNone(v.ref_matches_genome)
        self.assertFalse(any("No reference" in w for w in v.warnings))

    def test_typed_variant_is_not_marked_as_written(self):
        v = normalize("17-100-AGG-ACG", build="GRCh38", allow_remote=False, trust_vcf=True)[0]
        self.assertFalse(v.as_written)


class OfflineFallbackTests(unittest.TestCase):
    """An unreachable reference service degrades to trim-only instead of failing."""

    class Down:
        build = "GRCh38"

        def fetch(self, chrom, start, end):
            raise ReferenceUnavailable("Ensembl sequence lookup failed: proxy refused")

    def test_anchored_variant_is_trimmed_and_flagged(self):
        v = normalize("chr17:43045712 G>A", reference=self.Down())[0]
        self.assertEqual(v.variant_id, "17-43045712-G-A")
        self.assertFalse(v.left_aligned)
        self.assertIsNone(v.ref_matches_genome)
        self.assertTrue(any("proxy refused" in w for w in v.warnings))

    def test_unanchored_indel_still_fails(self):
        with self.assertRaises(ReferenceUnavailable):
            normalize("17-100---TT", reference=self.Down())

    def test_ucsc_when_ensembl_sequence_is_down(self):
        import io
        import json as _json
        import urllib.error
        from normalization.reference import EnsemblReference
        urls = []

        def urlopen(req, timeout=None):
            url = req if isinstance(req, str) else req.full_url
            urls.append(url)
            if "ensembl" in url:
                raise urllib.error.HTTPError(url, 503, "Service Unavailable", {}, None)
            self.assertIn("genome=hg38", url)
            self.assertIn("chrom=chr17", url)
            return io.BytesIO(_json.dumps({"dna": "acgt" * 512}).encode())

        ens = EnsemblReference("GRCh38")
        with mock.patch("urllib.request.urlopen", side_effect=urlopen):
            self.assertEqual(ens.fetch("17", 1, 6), "ACGTAC")  # soft-masked lower case made upper
            self.assertEqual(ens.fetch("17", 3000, 3001), "TA")  # next block skips Ensembl
        self.assertEqual(["ensembl" in u for u in urls], [True, False, False])
        self.assertIn("start=0&end=2048", urls[1])  # UCSC is 0-based, end exclusive
        self.assertIn("start=2048&end=4096", urls[2])

    def test_real_ensembl_errors_are_classified(self):
        import urllib.error
        from normalization.reference import EnsemblReference
        ens = EnsemblReference("GRCh38")
        with mock.patch("urllib.request.urlopen", side_effect=OSError("no route")) as call:
            for _ in range(3):
                with self.assertRaises(ReferenceUnavailable):
                    ens.fetch("17", 1, 1)
        self.assertEqual(call.call_count, 2)  # Ensembl, then UCSC; later lookups fail fast
        ens = EnsemblReference("GRCh38")
        bad = urllib.error.HTTPError("u", 400, "bad region", {}, None)
        with mock.patch("urllib.request.urlopen", side_effect=bad):
            with self.assertRaises(NormalizationError) as ctx:
                ens.fetch("17", 999999999, 999999999)
            self.assertNotIsInstance(ctx.exception, ReferenceUnavailable)


class NamingAndBuildTests(unittest.TestCase):
    def test_chromosome_names(self):
        ref = DictReference({"chrX": "ACGT", "chrM": "ACGT", "chr1": "ACGT"}, "GRCh38")
        self.assertEqual(normalize("chrX:2:C:T", reference=ref)[0].chrom, "X")
        self.assertEqual(normalize("chrM-2-C-T", reference=ref)[0].chrom, "MT")
        self.assertEqual(normalize("23-2-C-T", reference=ref)[0].chrom, "X")
        self.assertEqual(normalize("NC_000001.11:g.2C>T", reference=ref)[0].variant_id, "1-2-C-T")

    def test_accessions(self):
        self.assertEqual(chrom_from_accession("NC_000017.11"), ("17", "GRCh38"))
        self.assertEqual(chrom_from_accession("NC_000017.10"), ("17", "GRCh37"))
        self.assertEqual(chrom_from_accession("NC_000023.11"), ("X", "GRCh38"))
        self.assertEqual(accession_for("7", "GRCh38"), "NC_000007.14")

    def test_other_build_without_remote_is_refused(self):
        ref = DictReference({"17": "ACGT"}, "GRCh38")
        with self.assertRaises(NormalizationError):
            normalize("NC_000017.10:g.2C>T", reference=ref, allow_remote=False)

    def test_build_aliases(self):
        ref = DictReference({"17": "ACGT"}, "hg19")
        self.assertEqual(normalize("17-2-C-T", reference=ref)[0].build, "GRCh37")


class RemoteResultsAreNormalizedLocally(unittest.TestCase):
    """Remote lookups are mocked; their output still goes through left-alignment."""

    REF = DictReference({"1": "GGATTCAGCAGCAGTTGGC"}, "GRCh38")

    def test_rsid_insertion_from_ensembl_style_coordinates(self):
        # Ensembl reports insertions as start=end+1 with '-' as REF; here it
        # describes a CAG insertion placed at the right end of the repeat.
        with mock.patch.object(remote, "resolve_rsid", return_value=[VcfLike("1", 15, "", "CAG")]):
            v = normalize("rs999", reference=self.REF)[0]
        self.assertEqual(v.variant_id, "1-5-T-TCAG")
        self.assertEqual(v.input_format, "rsid")

    def test_transcript_hgvs(self):
        with mock.patch.object(remote, "resolve_transcript_hgvs", return_value=[VcfLike("1", 11, "GCAG", "G")]):
            v = normalize("NM_000000.1:c.10_12del", reference=self.REF)[0]
        self.assertEqual(v.variant_id, "1-5-TCAG-T")

    def test_transcript_hgvs_with_protein_change(self):
        # ClinVar-style input: the gene in parentheses and the protein change after it; only the c. change is mapped.
        for text in ("NM_000000.1(GENE):c.10_12del (p.Gln4del)", "NM_000000.1:c.10_12del p.(Gln4del)",
                     "NM_000000.1:c.10_12del [p.Q4del]", "NM_000000.1:c.10_12del(p.?)"):
            with mock.patch.object(remote, "resolve_transcript_hgvs", return_value=[VcfLike("1", 11, "GCAG", "G")]) as m:
                v = normalize(text, reference=self.REF)[0]
            self.assertEqual(v.variant_id, "1-5-TCAG-T", text)
            self.assertNotIn("p.", m.call_args.args[0], text)

    def test_ensembl_mapping_parser(self):
        payload = {"mappings": [
            {"assembly_name": "GRCh38", "seq_region_name": "1", "start": 6, "end": 6, "strand": 1, "allele_string": "C/A/G"},
            {"assembly_name": "GRCh38", "seq_region_name": "CHR_HSCHR1_ALT", "start": 9, "end": 9, "strand": 1, "allele_string": "C/A"},
            {"assembly_name": "GRCh37", "seq_region_name": "1", "start": 3, "end": 3, "strand": 1, "allele_string": "C/A"},
        ]}
        with mock.patch.object(remote, "_get_json", return_value=payload):
            result = normalize("rs1", reference=self.REF)
        self.assertEqual([v.variant_id for v in result], ["1-6-C-A", "1-6-C-G"])


class TranscriptHgvsTests(unittest.TestCase):
    """RB1 c.2490-3C>G (intronic, gene in parentheses): the regression from 9 Oct."""

    # Made-up locus: only the mapping logic is tested, not the real RB1 coordinate.
    VV = {"NM_000321.3:c.2490-3C>G": {"validation_warnings": [], "primary_assembly_loci": {
        "grch38": {"vcf": {"chr": "chr13", "pos": "48477003", "ref": "C", "alt": "G"}}}}, "flag": "gene_variant"}

    def setUp(self):
        patcher = mock.patch.object(remote, "RETRY_DELAYS", (0, 0))
        patcher.start()
        self.addCleanup(patcher.stop)

    def test_gene_is_dropped_and_a_brief_outage_is_retried(self):
        import urllib.error
        calls = []

        def urlopen(req, timeout=None):
            calls.append(req.full_url)
            if len(calls) == 1:
                raise urllib.error.HTTPError(req.full_url, 503, "Service Unavailable", {}, None)
            import io
            import json as _json
            return io.BytesIO(_json.dumps(self.VV).encode())

        with mock.patch("urllib.request.urlopen", side_effect=urlopen):
            result = remote.resolve_transcript_hgvs("NM_000321.3(RB1):c.2490-3C>G", "GRCh38")
        self.assertEqual(result, [VcfLike("13", 48477003, "C", "G")])
        self.assertEqual(len(calls), 2)  # one retry, VariantValidator answered
        self.assertIn("NM_000321.3%3Ac.2490-3C%3EG", calls[1])  # no (RB1)
        self.assertNotIn("RB1", calls[1])

    def test_outage_message_says_the_mapper_was_down(self):
        import urllib.error

        def get_json(url, timeout):
            if "variantvalidator" in url:
                raise urllib.error.URLError("timed out")
            return [{"NM_000321.3:c.2490-3C>G": {"warnings": ["Transcript NM_000321.3 not found"]}}]

        with mock.patch.object(remote, "_get_json", side_effect=get_json):
            with self.assertRaises(NormalizationError) as ctx:
                remote.resolve_transcript_hgvs("NM_000321.3(RB1):c.2490-3C>G", "GRCh38")
        message = str(ctx.exception)
        self.assertIn("VariantValidator was unreachable", message)
        self.assertIn("Transcript NM_000321.3 not found", message)
        self.assertIn("Try again later", message)


class LiftoverTests(unittest.TestCase):
    """Non-GRCh38 input is normalized on its own build, then lifted to GRCh38."""

    GRCH37 = DictReference({"1": "GGATTCAGCAGCAGTTGGC"}, "GRCh37")
    GRCH38 = DictReference({"1": "AAAAGGATTCAGCAGCAGTTGGC"}, "GRCh38")  # same sequence, shifted by 4

    def test_grch37_input_is_lifted(self):
        lifted = [VcfLike("1", 9, "TCAG", "T")]
        with mock.patch.object(remote, "liftover", return_value=lifted) as lift:
            v = normalize("1-11-GCAG-G", build="GRCh37", reference=self.GRCH38, source_reference=self.GRCH37)[0]
        # Left-aligned on GRCh37 before lifting, and again on GRCh38 after.
        lift.assert_called_once_with("1", 5, "TCAG", "T", "GRCh37", "GRCh38")
        self.assertEqual(v.build_variant_id, "GRCh38-1-9-TCAG-T")
        self.assertEqual(v.lifted_from, "GRCh37:1-5-TCAG-T")

    def test_accession_version_selects_source_build(self):
        with mock.patch.object(remote, "liftover", return_value=[VcfLike("1", 10, "C", "T")]) as lift:
            v = normalize("NC_000001.10:g.6C>T", reference=self.GRCH38, source_reference=self.GRCH37)[0]
        lift.assert_called_once_with("1", 6, "C", "T", "GRCh37", "GRCh38")
        self.assertEqual(v.variant_id, "1-10-C-T")

    def test_source_ref_mismatch_is_not_lifted(self):
        with mock.patch.object(remote, "liftover") as lift:
            with self.assertRaises(NormalizationError):
                normalize("1-6-G-T", build="GRCh37", reference=self.GRCH38, source_reference=self.GRCH37)
        lift.assert_not_called()

    def test_variant_validator_liftover_parser(self):
        payload = {"flag": "gene_variant", "NM_1:c.1C>T": {"primary_assembly_loci": {
            "grch37": {"vcf": {"chr": "1", "pos": "6", "ref": "C", "alt": "T"}},
            "grch38": {"vcf": {"chr": "chr1", "pos": "10", "ref": "C", "alt": "T"}},
        }}}
        with mock.patch.object(remote, "_get_json", return_value=payload) as get:
            result = remote.liftover("1", 6, "C", "T", "GRCh37", "GRCh38")
        self.assertIn("/GRCh37/1-6-C-T/", get.call_args[0][0])
        self.assertEqual(result, [VcfLike("1", 10, "C", "T")])

    def test_ensembl_map_fallback(self):
        mapped = {"mappings": [{"mapped": {"seq_region_name": "1", "start": 10, "end": 11, "strand": 1}}]}
        with mock.patch.object(remote, "_get_json", side_effect=[OSError("down"), mapped]):
            self.assertEqual(remote.liftover("1", 6, "CA", "TG", "GRCh37", "GRCh38"), [VcfLike("1", 10, "CA", "TG")])

    def test_snv_lifted_by_ensembl_map_first(self):
        mapped = {"mappings": [{"mapped": {"seq_region_name": "1", "start": 10, "end": 10, "strand": 1}}]}
        with mock.patch.object(remote, "_get_json", return_value=mapped) as get:
            self.assertEqual(remote.liftover("1", 6, "C", "T", "GRCh37", "GRCh38"), [VcfLike("1", 10, "C", "T")])
        get.assert_called_once()
        self.assertIn("/map/human/GRCh37/", get.call_args[0][0])


class TrustedVcfTests(unittest.TestCase):
    """GRCh38 VCF records are split and trimmed only, with no reference lookups."""

    class NoReference:
        build = "GRCh38"

        def fetch(self, *args):
            raise AssertionError("the reference should not be read")

    def test_grch38_record_needs_no_reference(self):
        vs = normalize("chr17\t43045712\t.\tGA\tAA,G", build="GRCh38", reference=self.NoReference(), trust_vcf=True)
        self.assertEqual([v.variant_id for v in vs], ["17-43045712-G-A", "17-43045712-GA-G"])
        self.assertTrue(all(v.warnings == [] and v.ref_matches_genome is None for v in vs))

    def test_other_inputs_still_use_the_reference(self):
        v = one("toy-3-A-G", trust_vcf=True)
        self.assertTrue(v.ref_matches_genome)

    def test_grch37_record_is_still_checked_and_lifted(self):
        lift = LiftoverTests
        with mock.patch.object(remote, "liftover", return_value=[VcfLike("1", 10, "C", "T")]):
            v = normalize("1\t6\t.\tC\tT", build="GRCh37", reference=self.NoReference(), source_reference=lift.GRCH37,
                          trust_vcf=True)[0]
        self.assertEqual((v.variant_id, v.lifted_from), ("1-10-C-T", "GRCh37:1-6-C-T"))
        with self.assertRaises(NormalizationError):  # REF G is wrong on GRCh37
            normalize("1\t6\t.\tG\tT", build="GRCh37", reference=self.NoReference(), source_reference=lift.GRCH37, trust_vcf=True)


class LeftAlignmentProperty(unittest.TestCase):
    """Random indels on repetitive sequence, checked against brute force."""

    def test_random_variants(self):
        rng = random.Random(7)
        for _ in range(3000):
            seq = "".join(rng.choice("AC") if rng.random() < 0.7 else rng.choice("GT") for _ in range(40))
            ref_obj = DictReference({"1": seq}, "GRCh38")
            start = rng.randint(1, 38)
            ref = seq[start - 1:start - 1 + rng.randint(0, 3)]
            alt = "".join(rng.choice("ACGT") for _ in range(rng.randint(0, 3)))
            if ref == alt:
                continue
            hap = seq[:start - 1] + alt + seq[start - 1 + len(ref):]
            if hap == seq:
                with self.assertRaises(NormalizationError):
                    normalize(f"1-{start}-{ref or '-'}-{alt or '-'}", reference=ref_obj)
                continue
            v = normalize(f"1-{start}-{ref or '-'}-{alt or '-'}", reference=ref_obj)[0]

            # Same haplotype.
            self.assertEqual(seq[:v.pos - 1] + v.alt + seq[v.pos - 1 + len(v.ref):], hap)
            self.assertEqual(seq[v.pos - 1:v.pos - 1 + len(v.ref)], v.ref)
            # Parsimonious.
            self.assertTrue(v.ref and v.alt)
            self.assertFalse(len(v.ref) > 1 and len(v.alt) > 1 and v.ref[0] == v.alt[0])
            self.assertFalse(v.ref[-1] == v.alt[-1] and v.pos > 1, (seq, v))
            # Leftmost: no representation of the same haplotype starts further left.
            self.assertEqual(v.pos, _leftmost_change(seq, hap), (seq, ref, alt, v))


def _leftmost_change(seq, hap):
    """Brute force: VCF position of the leftmost smallest edit turning seq into hap."""
    edits = []
    for p in range(len(seq) + 1):  # 0-based start of the changed block
        if hap[:p] != seq[:p]:
            break
        for r in range(len(seq) - p + 1):  # number of reference bases replaced
            tail = seq[p + r:]
            if len(hap) - len(tail) >= p and hap.endswith(tail):
                alt = hap[p:len(hap) - len(tail)]
                edits.append((r + len(alt), p, r, alt))
    size = min(e[0] for e in edits)
    _, p, r, alt = min(e for e in edits if e[0] == size)
    if r == 0 or not alt:  # pure indel: anchored on the base before
        return max(p, 1)
    return p + 1


if __name__ == "__main__":
    unittest.main()
