"""Offline tests for skills, the chain and the jobs API.
HTTP is faked. Run from backend/: python -m unittest -v"""

import asyncio
import sys
import json
import os
import tempfile
import time
import unittest
from unittest import mock

import httpx
from typing import Any

os.environ["VARIANT_INTERPRETER_SETTINGS_PATH"] = os.path.join(tempfile.mkdtemp(), "settings.json")

from agents import chain as chain_mod  # noqa: E402
from normalization import NormalizedVariant  # noqa: E402
from services.acmg_scorer import classify, classify_points  # noqa: E402
from skills import CaseContext, registry  # noqa: E402
import variant_db  # noqa: E402

BRCA1 = NormalizedVariant(chrom="17", pos=43045712, ref="G", alt="A", build="GRCh38",
                          input="17-43045712-G-A", input_format="vcf", left_aligned=True)

VEP_JSON = [{
    "most_severe_consequence": "missense_variant",
    "colocated_variants": [{"id": "rs80357000"}, {"id": "COSV1"}],
    "transcript_consequences": [
        {"gene_symbol": "NBR2", "transcript_id": "ENST1", "consequence_terms": ["intron_variant"], "biotype": "lncRNA"},
        {"gene_symbol": "BRCA1", "transcript_id": "ENST00000357654", "mane_select": "NM_007294.4", "impact": "MODERATE",
         "gene_id": "ENSG00000012048", "hgvsc": "ENST00000357654.9:c.5000C>T", "hgvsp": "ENSP00000350283.3:p.Thr1667Ile",
         "consequence_terms": ["missense_variant"], "sift_prediction": "deleterious", "polyphen_prediction": "probably_damaging",
         "sift_score": 0.01, "polyphen_score": 0.99, "revel": 0.81, "cadd_phred": 28.4,
         "alphamissense": {"am_pathogenicity": 0.95, "am_class": "likely_pathogenic"},
         "spliceai": {"DS_AG": 0.0, "DS_AL": 0.01, "DS_DG": 0.03, "DS_DL": 0.0},
         "protein_id": "ENSP00000350283", "protein_start": 1667, "amino_acids": "T/I", "swissprot": ["P38398.264"],
         "hgnc_id": "HGNC:1100", "strand": -1, "exon": "16/23", "cds_start": 5000, "cds_end": 5000, "protein_end": 1667},
    ],
}]

GNOMAD_FOUND = {"data": {"variant": {"variant_id": "17-43045712-G-A",
                                     "exome": {"ac": 2, "an": 1_000_000, "homozygote_count": 0},
                                     "genome": {"ac": 0, "an": 150_000, "homozygote_count": 0}}}}
GNOMAD_MISSING = {"data": {"variant": None}, "errors": [{"message": "Variant not found"}]}

CLINVAR_SEARCH = {"esearchresult": {"idlist": ["55555", "66666"]}}
CLINVAR_SUMMARY = {"result": {
    "uids": ["55555", "66666"],
    "55555": {"accession": "VCV000055555", "title": "NM_007294.4(BRCA1):c.5000C>T (p.Thr1667Ile)",
              "germline_classification": {"description": "Pathogenic", "review_status": "criteria provided, multiple submitters",
                                          "trait_set": [{"trait_name": "Hereditary breast ovarian cancer syndrome"}]},
              "variation_set": [{"canonical_spdi": "NC_000017.11:43045711:G:A"}]},
    "66666": {"accession": "VCV000066666", "title": "NM_007294.4(BRCA1):c.5000C>G",
              "germline_classification": {"description": "Uncertain significance"},
              "variation_set": [{"canonical_spdi": "NC_000017.11:43045711:G:C"}]},
}}

G2P_CSV = """g2p id,gene symbol,disease name,allelic requirement,confidence,molecular mechanism,panel
G2P00001,BRCA1,BRCA1-related cancer predisposition,monoallelic_autosomal,definitive,loss of function,Cancer
G2P00002,FBN1,FBN1-related Marfan syndrome,monoallelic_autosomal,definitive,dominant negative,Skeletal
G2P00003,TESTG,TESTG-related disorder,monoallelic_autosomal,strong,loss of function,DD
"""

LITVAR_HITS = [{"_id": "litvar@rs80357000##", "rsid": "rs80357000", "gene": ["BRCA1"], "pmids_count": 3}]
PUBMED_SEARCH = {"esearchresult": {"idlist": ["111"], "count": "1", "querytranslation": "BRCA1[tiab] AND \"c.5000C>T\"[All Fields]"}}
PUBMED_XML = """<PubmedArticleSet><PubmedArticle><MedlineCitation><PMID>111</PMID><Article>
<Journal><ISOAbbreviation>Hum Mutat</ISOAbbreviation><JournalIssue><PubDate><Year>2020</Year></PubDate></JournalIssue></Journal>
<ArticleTitle>Functional analysis of BRCA1 p.Thr1667Ile</ArticleTitle>
<Abstract><AbstractText>The variant abolished <i>homologous</i> recombination.</AbstractText></Abstract>
</Article></MedlineCitation></PubmedArticle></PubmedArticleSet>"""

# A made-up BRCA1-length protein with Thr at 1667, and CA-only PDBs of it.
PROTEIN_SEQ = ("MAEKLSTRDGVPIFQNHYWC" * 94)[:1666] + "T" + ("MAEKLSTRDGVPIFQNHYWC" * 10)[:196]
THREE_LETTER = dict(zip("ACDEFGHIKLMNPQRSTVWY", "ALA CYS ASP GLU PHE GLY HIS ILE LYS LEU MET ASN PRO GLN ARG SER THR VAL TRP TYR".split()))


def fake_pdb(seq: str, plddt: Any = 85.0, rotate: bool = False, bump_at: int = 0) -> str:
    """Backbone (N, CA, C, O) of helix rods folded back and forth; optionally rotated and shifted, with one residue moved."""
    import math as m

    lines, serial = [], 0
    for i, aa in enumerate(seq):
        s, j = divmod(i, 40)
        x, y = 10 * (s % 7) + 2.3 * m.cos(i * 1.745), 10 * (s // 7) + 2.3 * m.sin(i * 1.745)
        z = 1.5 * (j if s % 2 == 0 else 39 - j)
        if i + 1 == bump_at:
            x += 2.0
        b = plddt(i) if callable(plddt) else plddt
        for name, (dx, dy, dz) in (("N", (-0.8, 0.6, -0.9)), ("CA", (0, 0, 0)), ("C", (0.9, 0.5, 0.8)), ("O", (1.0, 1.7, 1.0))):
            ax, ay, az = x + dx, y + dy, z + dz
            if rotate:
                ax, ay, az = ax * m.cos(0.5) - ay * m.sin(0.5) + 7, ax * m.sin(0.5) + ay * m.cos(0.5) - 3, az + 5
            serial += 1
            lines.append(f"ATOM  {serial:5d}  {name:<3} {THREE_LETTER[aa]} A{i + 1:4d}    {ax:8.3f}{ay:8.3f}{az:8.3f}"
                         f"  1.00{b:6.2f}           {name[0]}")
    return "\n".join(lines + ["END"])


def _feature(kind, start, end, description="", **extra):
    return {"type": kind, "location": {"start": {"value": start}, "end": {"value": end}}, "description": description, **extra}


UNIPROT_ENTRY = {
    "primaryAccession": "P38398",
    "proteinDescription": {"recommendedName": {"fullName": {"value": "Breast cancer type 1 susceptibility protein"}}},
    "sequence": {"value": PROTEIN_SEQ, "length": len(PROTEIN_SEQ)},
    "features": [
        _feature("Chain", 1, 1863, "Breast cancer type 1 susceptibility protein"),
        _feature("Zinc finger", 24, 65, "RING-type"),
        _feature("Region", 1300, 1400, "Disordered"),
        _feature("Domain", 1642, 1736, "BRCT 1"),
        _feature("Domain", 1756, 1855, "BRCT 2"),
        _feature("Site", 1662, 1662, "Interaction with phosphopeptides"),
        _feature("Modified residue", 1671, 1671, "Phosphoserine"),
        _feature("Disulfide bond", 1660, 1700),
        _feature("Natural variant", 1667, 1667, "in BROVCA1; uncertain significance",
                 alternativeSequence={"originalSequence": "T", "alternativeSequences": ["I"]},
                 featureCrossReferences=[{"database": "dbSNP", "id": "rs80357000"}]),
        _feature("Mutagenesis", 1700, 1700, "Loss of phosphopeptide binding.",
                 alternativeSequence={"originalSequence": "K", "alternativeSequences": ["M"]}),
        _feature("Helix", 1650, 1660),
    ],
}


ENSEMBL_OVERLAP = [
    {"feature_type": "transcript", "id": "ENST00000357654", "external_name": "BRCA1-203", "strand": -1, "is_canonical": 1,
     "biotype": "protein_coding", "start": 43044295, "end": 43125364},
    {"feature_type": "transcript", "id": "ENST00000999999", "external_name": "BRCA1-299", "strand": -1, "biotype": "retained_intron",
     "start": 43040000, "end": 43050000},
    {"feature_type": "exon", "Parent": "ENST00000357654", "start": 43045678, "end": 43045802},
    {"feature_type": "exon", "Parent": "ENST00000357654", "start": 43044295, "end": 43045089},
    {"feature_type": "cds", "Parent": "ENST00000357654", "start": 43045678, "end": 43045802},
    {"feature_type": "exon", "Parent": "ENST00000999999", "start": 43040000, "end": 43050000},
]


def _cv(uid, title, classification, status="criteria provided, multiple submitters, no conflicts"):
    return {"accession": f"VCV{uid}", "title": title, "genes": [{"symbol": "BRCA1"}],
            "germline_classification": {"description": classification, "review_status": status}}


CLINVAR_MISSENSE_SEARCH = {"esearchresult": {"count": "7", "retmax": "0", "webenv": "MCID_missense", "querykey": "1"}}
CLINVAR_MISSENSE_SUMMARY = {"result": {"uids": ["1", "2", "3", "4", "5", "6", "7"],
    "1": _cv(1, "NM_007294.4(BRCA1):c.5000C>T (p.Thr1667Ile)", "Pathogenic"),
    "2": _cv(2, "NM_007294.4(BRCA1):c.4999A>C (p.Thr1667Pro)", "Likely pathogenic", "criteria provided, single submitter"),
    "3": _cv(3, "NM_007294.4(BRCA1):c.4987A>G (p.Met1663Val)", "Pathogenic"),
    "4": _cv(4, "NM_007294.4(BRCA1):c.5011G>A (p.Ala1671Thr)", "Benign"),
    "5": _cv(5, "NM_007294.4(BRCA1):c.100A>G (p.Thr34Ala)", "Uncertain significance"),
    "6": _cv(6, "NM_007294.4(BRCA1):c.5003A>G (p.Lys1668Arg)", "Conflicting classifications of pathogenicity"),
    "7": {**_cv(7, "NM_000059.4(BRCA2):c.1A>G (p.Met1Val)", "Pathogenic"), "genes": [{"symbol": "BRCA2"}]},
}}
GNOMAD_GENE = {"data": {"gene": {"canonical_transcript_id": "ENST00000357654", "variants": [
    {"variant_id": "17-43045700-C-T", "consequence": "missense_variant", "hgvsp": "p.Ala1671Val", "transcript_id": "ENST00000357654",
     "exome": {"ac": 300, "an": 1_000_000}, "genome": {"ac": 0, "an": 150_000}},
    {"variant_id": "17-43045712-G-A", "consequence": "missense_variant", "hgvsp": "p.Thr1667Ile", "transcript_id": "ENST00000357654",
     "exome": {"ac": 2, "an": 1_000_000}, "genome": None},
    {"variant_id": "17-43100000-A-G", "consequence": "missense_variant", "hgvsp": "p.Ser500Gly", "transcript_id": "ENST00000357654",
     "exome": {"ac": 0, "an": 1_000_000}, "genome": {"ac": 0, "an": 150_000}},
    {"variant_id": "17-43045701-C-T", "consequence": "synonymous_variant", "hgvsp": "p.Ala1671=", "transcript_id": "ENST00000357654",
     "exome": {"ac": 5, "an": 1_000_000}, "genome": None},
]}}}


def _homolog(species, target_seq, perc_id, source_seq=None):
    return {"type": "ortholog_one2one",
            "source": {"species": "homo_sapiens", "protein_id": "ENSP00000350283", "align_seq": source_seq or PROTEIN_SEQ},
            "target": {"species": species, "protein_id": f"ENSP_{species}", "align_seq": target_seq, "perc_id": perc_id}}


def _mutate(seq, pos, aa):
    return seq[:pos - 1] + aa + seq[pos:]


# Human gets a gap column before residue 1660 in the fly alignment, to check the column mapping.
_FLY_HUMAN = PROTEIN_SEQ[:1659] + "-" + PROTEIN_SEQ[1659:]
_FLY = _mutate(PROTEIN_SEQ, 1667, "V")[:1659] + "K" + _mutate(PROTEIN_SEQ, 1667, "V")[1659:]
COMPARA = {"data": [{"id": "ENSG00000012048", "homologies": [
    _homolog("pan_troglodytes", PROTEIN_SEQ, 99.0),
    _homolog("mus_musculus", PROTEIN_SEQ, 72.0),
    _homolog("mus_musculus", _mutate(PROTEIN_SEQ, 1667, "A"), 40.0),  # weaker paralogue-like hit, ignored
    _homolog("gallus_gallus", _mutate(PROTEIN_SEQ, 1667, "S"), 55.0),
    _homolog("danio_rerio", _mutate(PROTEIN_SEQ, 1667, "I"), 41.0),
    _homolog("drosophila_melanogaster", _FLY, 20.0, source_seq=_FLY_HUMAN),
    _homolog("saccharomyces_cerevisiae", _mutate(PROTEIN_SEQ, 1667, "-"), 12.0),
    _homolog("felis_catus", PROTEIN_SEQ, 80.0),  # not in the panel
]}]}
PHYLOP = {"phyloP100way": [{"start": p - 1, "end": p, "value": 6.1 if p == 43045712 else 0.5} for p in range(43045687, 43045738)]}
PHASTCONS = {"phastCons100way": {"chr17": [{"start": 43045700, "end": 43045720, "value": 0.98}]}}


def fake_esmfold(sequence: str) -> str:
    wildtype_window = PROTEIN_SEQ[1616:1717]
    if sequence == wildtype_window:
        return fake_pdb(sequence, plddt=0.82)
    return fake_pdb(sequence, plddt=0.74, rotate=True, bump_at=51)  # the mutant: moved, residue 51 = p.1667


# Gene context: gnomAD constraint, ClinGen downloads (validity CSV, dosage TSV), Monarch causal links.
GNOMAD_CONSTRAINT = {"data": {"gene": {"symbol": "BRCA1", "gnomad_constraint": {
    "pli": 0.0, "oe_lof": 0.66, "oe_lof_lower": 0.52, "oe_lof_upper": 0.84, "oe_mis": 0.88, "oe_mis_upper": 0.93,
    "mis_z": 1.52, "lof_z": 2.9, "obs_lof": 48, "exp_lof": 72.6, "obs_mis": 1110, "exp_mis": 1262.4, "flags": []}}}}
CLINGEN_VALIDITY_CSV = """"CLINGEN GENE DISEASE VALIDITY CURATIONS"
"FILE CREATED: 2026-10-01"
"WEBPAGE: https://search.clinicalgenome.org/kb/gene-validity"
"++++++++++","++++++++++","++++++++++","++++++++++","++++++++++","++++++++++","++++++++++","++++++++++","++++++++++","++++++++++"
"GENE SYMBOL","GENE ID (HGNC)","DISEASE LABEL","DISEASE ID (MONDO)","MOI","SOP","CLASSIFICATION","ONLINE REPORT","CLASSIFICATION DATE","GCEP"
"++++++++++","++++++++++","++++++++++","++++++++++","++++++++++","++++++++++","++++++++++","++++++++++","++++++++++","++++++++++"
"BRCA1","HGNC:1100","Fanconi anemia, complementation group S","MONDO:0054748","AR","SOP7","Limited","https://search.clinicalgenome.org/kb/gene-validity/CGGV:1","2020-01-01T00:00:00.000Z","Fanconi Anemia GCEP"
"BRCA1","HGNC:1100","hereditary breast ovarian cancer syndrome","MONDO:0003582","AD","SOP7","Definitive","https://search.clinicalgenome.org/kb/gene-validity/CGGV:2","2021-01-01T00:00:00.000Z","Hereditary Breast GCEP"
"TP53","HGNC:11998","Li-Fraumeni syndrome","MONDO:0018875","AD","SOP7","Definitive","https://search.clinicalgenome.org/kb/gene-validity/CGGV:3","2021-01-01T00:00:00.000Z","Hereditary Cancer GCEP"
"""
CLINGEN_DOSAGE_TSV = """#ClinGen Gene Curation Results
#03 Oct,2026
#Genomic Locations are reported on GRCh38 (hg38): GCF_000001405.36
#https://www.ncbi.nlm.nih.gov/projects/genome/assembly/grc/human/
#Gene Symbol	Gene ID	cytoBand	Genomic Location	Haploinsufficiency Score	Haploinsufficiency Description	Triplosensitivity Score	Triplosensitivity Description	Date Last Evaluated
BRCA1	672	17q21.31	chr17:43044295-43125483	3	Sufficient Evidence for Haploinsufficiency	1	Little Evidence for Triplosensitivity	2023-02-01
TP53	7157	17p13.1	chr17:7661779-7687538	3	Sufficient Evidence for Haploinsufficiency	0	No Evidence	2023-02-01
"""
MONARCH_BRCA1 = {"limit": 50, "offset": 0, "total": 2, "items": [
    {"subject": "HGNC:1100", "object": "MONDO:0054748", "object_label": "Fanconi anemia, complementation group S",
     "primary_knowledge_source": "infores:omim", "category": "biolink:CausalGeneToDiseaseAssociation"},
    {"subject": "HGNC:1100", "object": "MONDO:0011450", "object_label": "breast-ovarian cancer, familial, susceptibility to, 1",
     "primary_knowledge_source": "infores:omim", "category": "biolink:CausalGeneToDiseaseAssociation"}]}

# MaveDB: the ClinGen Allele Registry gives the CAid, MaveDB the measurements and calibrations.
ALLELE_REGISTRY = {"@id": "http://reg.genome.network/allele/CA000213", "type": "nucleotide"}
SGE_URN = "urn:mavedb:00000097-0-1"
DMS_URN = "urn:mavedb:00000003-a-1"
SGE_ABNORMAL = {"id": 1, "label": "Functionally abnormal", "functionalClassification": "abnormal", "range": [None, -1.328],
                "inclusiveLowerBound": False, "inclusiveUpperBound": True,
                "acmgClassification": {"criterion": "PS3", "evidenceStrength": "STRONG"}, "oddspathsRatio": 24.9}
# GET /clingen-alleles/CA000213/measurements (MaveDB 2026.3.0): the direct measurement, then a protein-level one.
MAVEDB_MEASUREMENTS = [
    {"variantUrn": f"{SGE_URN}#2001", "score": -2.1, "assayLevel": "genomic", "relationship": "direct",
     "assayLevelHgvs": "NM_007294.3:c.5000C>T", "scoreSetUrn": SGE_URN, "scoreSetTitle": "BRCA1 saturation genome editing",
     "classification": SGE_ABNORMAL, "classificationIsResearchUseOnly": False, "isCurrent": True},
    {"variantUrn": f"{DMS_URN}#55", "score": 0.4, "assayLevel": "protein", "relationship": "protein_consequence",
     "assayLevelHgvs": "p.Thr1667Ile", "scoreSetUrn": DMS_URN, "scoreSetTitle": "BRCA1 BRCT homology-directed repair",
     "classificationIsResearchUseOnly": False, "isCurrent": True}]
MAVEDB_SGE = {"urn": SGE_URN, "title": "BRCA1 saturation genome editing", "scoreCalibrations": [
    {"title": "Research calibration", "researchUseOnly": True, "primary": False, "functionalClassifications": []},
    {"title": "Findlay 2018 thresholds", "researchUseOnly": False, "primary": True, "functionalClassifications": [
        {"label": "Functionally abnormal", "functionalClassification": "abnormal", "range": [None, -1.328],
         "inclusiveLowerBound": False, "inclusiveUpperBound": True,
         "acmgClassification": {"criterion": "PS3", "evidenceStrength": "STRONG"}, "oddspathsRatio": 24.9},
        {"label": "Functionally normal", "functionalClassification": "normal", "range": [-0.748, None],
         "inclusiveLowerBound": True, "inclusiveUpperBound": False,
         "acmgClassification": {"criterion": "BS3", "evidenceStrength": "STRONG"}, "oddspathsRatio": 0.03}]}]}
MAVEDB_DMS = {"urn": DMS_URN, "title": "BRCA1 BRCT homology-directed repair", "scoreCalibrations": []}
MAVEDB_SGE_SCORES = "accession,hgvs_nt,hgvs_splice,hgvs_pro,score\n" + "".join(
    f"{SGE_URN}#{i},c.{i}A>G,NA,NA,{(-3 + 4 * (i % 50) / 50):.3f}\n" for i in range(400)) + f"{SGE_URN}#999,c.1A>T,NA,NA,NA\n"


def fake_http(request: httpx.Request) -> httpx.Response:
    url = str(request.url)
    if "rest.ensembl.org/sequence/id/ENSP00000350283" in url:
        return httpx.Response(200, json={"id": "ENSP00000350283", "seq": PROTEIN_SEQ})
    if "rest.ensembl.org/overlap/region/human/17:" in url:
        return httpx.Response(200, json=ENSEMBL_OVERLAP)
    if "rest.ensembl.org/homology/id/human/ENSG00000012048" in url:
        return httpx.Response(200, json=COMPARA)
    if "api.genome.ucsc.edu/getData/track" in url:
        return httpx.Response(200, json=PHYLOP if "phyloP100way" in url else PHASTCONS)
    if "rest.uniprot.org/uniprotkb/P38398.json" in url:
        return httpx.Response(200, json=UNIPROT_ENTRY)
    if "alphafold.ebi.ac.uk/api/prediction/P38398" in url:
        return httpx.Response(200, json=[{"entryId": "AF-P38398-F1", "uniprotAccession": "P38398", "uniprotSequence": PROTEIN_SEQ,
                                          "pdbUrl": "https://alphafold.ebi.ac.uk/files/AF-P38398-F1-model_v4.pdb"}])
    if url.endswith("AF-P38398-F1-model_v4.pdb"):
        return httpx.Response(200, text=fake_pdb(PROTEIN_SEQ, plddt=lambda i: [95, 85, 60, 40][i // 40 % 4]))
    if "gnomad" in url and b"Constraint" in request.content:
        return httpx.Response(200, json=GNOMAD_CONSTRAINT)
    if "gene-validity/download" in url:
        return httpx.Response(200, text=CLINGEN_VALIDITY_CSV)
    if "ClinGen_gene_curation_list_GRCh38.tsv" in url:
        return httpx.Response(200, text=CLINGEN_DOSAGE_TSV)
    if "gene2phenotype/api/panel/all/download" in url:
        return httpx.Response(200, text=G2P_CSV)
    if "api-v3.monarchinitiative.org/v3/api/association" in url:
        return httpx.Response(200, json=MONARCH_BRCA1 if "HGNC%3A1100" in url or "HGNC:1100" in url else {"items": []})
    if "reg.genome.network/allele" in url:
        return httpx.Response(200, json=ALLELE_REGISTRY)
    if "api.mavedb.org/api/v1/clingen-alleles/CA000213/measurements" in url:
        return httpx.Response(200, json=MAVEDB_MEASUREMENTS)
    if f"api.mavedb.org/api/v1/score-sets/{SGE_URN}/scores" in url:
        return httpx.Response(200, text=MAVEDB_SGE_SCORES)
    if f"api.mavedb.org/api/v1/score-sets/{DMS_URN}/scores" in url:
        return httpx.Response(200, text="accession,score\n")
    if f"api.mavedb.org/api/v1/score-sets/{SGE_URN}" in url:
        return httpx.Response(200, json=MAVEDB_SGE)
    if f"api.mavedb.org/api/v1/score-sets/{DMS_URN}" in url:
        return httpx.Response(200, json=MAVEDB_DMS)
    if "biohub.ai/esm/protein/api/v1alpha1/features/" in url:
        idx = int(url.rstrip("/").rsplit("/", 1)[1])
        return httpx.Response(200, json={"description": f"Feature {idx}: residue {chr(idx // 7)} in a helix", "top_100_uniref_ids": ["UniRef50_X"]})
    if "esmatlas.com/foldSequence" in url:
        return httpx.Response(200, text=fake_esmfold(request.content.decode()))
    if "rest.ensembl.org/vep" in url:
        if REJECT_PLUGINS and b'"REVEL"' in request.content:
            return httpx.Response(400, json={"error": "unknown plugin"})
        return httpx.Response(200, json=VEP_JSON)
    if "gnomad" in url and b"GeneVariants" in request.content:
        return httpx.Response(200, json=GNOMAD_GENE)
    if "gnomad" in url:
        body = json.loads(request.content)
        found = body["variables"]["variantId"] == "17-43045712-G-A"
        return httpx.Response(200, json=GNOMAD_FOUND if found else GNOMAD_MISSING)
    if "esearch" in url and "db=clinvar" in url and "missense" in url:
        return httpx.Response(200, json=CLINVAR_MISSENSE_SEARCH)
    if "esummary" in url and "db=clinvar" in url and "WebEnv=MCID_missense" in url:
        return httpx.Response(200, json=CLINVAR_MISSENSE_SUMMARY)
    if "esearch" in url and "db=clinvar" in url:
        return httpx.Response(200, json=CLINVAR_SEARCH)
    if "esummary" in url and "db=clinvar" in url:
        return httpx.Response(200, json=CLINVAR_SUMMARY)
    if "esearch" in url and "db=pubmed" in url:
        return httpx.Response(200, json=PUBMED_SEARCH)
    if "litvar2-api/variant/autocomplete" in url:
        return httpx.Response(200, json=LITVAR_HITS)
    if "litvar2-api/variant/get/litvar%40rs80357000%23%23/publications" in url:
        return httpx.Response(200, json={"pmids": [222, 111, 333]})
    if "efetch" in url:
        return httpx.Response(200, text=PUBMED_XML)
    return httpx.Response(404)


_RealAsyncClient = httpx.AsyncClient
REJECT_PLUGINS = False


def patched_http():
    return mock.patch.object(registry.httpx, "AsyncClient",
                             lambda **kw: _RealAsyncClient(transport=httpx.MockTransport(fake_http)))


def run(coro):
    return asyncio.run(coro)


class AcmgTests(unittest.TestCase):
    def test_combining_rules(self):
        self.assertEqual(classify([("PVS1", None), ("PM2", None)]), "Likely pathogenic")
        self.assertEqual(classify([("PVS1", None), ("PS3", None)]), "Pathogenic")
        self.assertEqual(classify([("PVS1", None), ("PM2", "supporting")]), "Likely pathogenic")  # ClinGen SVI
        self.assertEqual(classify([("PM2", "supporting"), ("PP3", None)]), "Uncertain significance")
        self.assertEqual(classify([("PM1", None), ("PM2", None), ("PM5", None)]), "Likely pathogenic")
        self.assertEqual(classify([("BP4", "very_strong")]), "Benign")  # counts as two strong
        self.assertEqual(classify([("PVS1", None), ("PS3", "very_strong")]), "Pathogenic")
        self.assertEqual(classify_points([("PVS1", None), ("PM2", None)]), "Pathogenic")  # 10 points
        self.assertEqual(classify_points([("PVS1", "strong"), ("PM2", "supporting")]), "Uncertain significance")
        self.assertEqual(classify_points([("PP3", None), ("BA1", None)]), "Benign")
        self.assertEqual(classify([("BA1", None)]), "Benign")
        self.assertEqual(classify([("BS1", None), ("BP4", None)]), "Likely benign")
        self.assertEqual(classify([("PS3", None), ("PS4", None), ("BS1", None), ("BS2", None)]), "Uncertain significance")
        self.assertEqual(classify([]), "Uncertain significance")


class SkillTests(unittest.TestCase):
    def setUp(self):
        self.ctx = CaseContext(variant=BRCA1)

    def test_registry_finds_skills(self):
        self.assertTrue({"ensembl_vep", "gnomad", "clinvar", "pubmed_literature"} <= set(registry.all_skills()))

    def test_vep_annotates_and_shares_gene(self):
        with patched_http():
            result = run(registry.run("ensembl_vep", self.ctx))
        self.assertTrue(result.ok, result.error)
        self.assertEqual(result.evidence[0].data["gene"], "BRCA1")  # MANE transcript wins
        self.assertEqual(self.ctx.annotations["rsids"], ["rs80357000"])
        self.assertIn("p.Thr1667Ile", result.evidence[0].summary)
        scores = {sc.tool: sc for sc in result.evidence[0].scores}
        self.assertEqual(scores["REVEL"].direction, "pathogenic")
        self.assertEqual(scores["CADD"].direction, "pathogenic")
        self.assertEqual(scores["AlphaMissense"].direction, "pathogenic")
        self.assertEqual(scores["SpliceAI"].direction, "benign")
        self.assertEqual(scores["SIFT"].display, "deleterious (0.01)")

    def test_vep_retries_without_plugins_when_rejected(self):
        global REJECT_PLUGINS
        REJECT_PLUGINS = True
        try:
            with patched_http():
                result = run(registry.run("ensembl_vep", CaseContext(variant=BRCA1)))
        finally:
            REJECT_PLUGINS = False
        self.assertTrue(result.ok, result.error)

    def test_vep_server_error_tries_again_then_without_plugins(self):
        from skills import _retry
        calls, real = [], fake_http

        def busy(request):
            if "rest.ensembl.org/vep" in str(request.url):
                with_plugins = b"CADD" in request.content
                calls.append(with_plugins)
                if with_plugins:
                    return httpx.Response(500, json={"error": "plugin timeout"})
            return real(request)

        with patched_http(), mock.patch.object(sys.modules[__name__], "fake_http", busy), mock.patch.object(_retry, "DELAYS", (0, 0)):
            result = run(registry.run("ensembl_vep", CaseContext(variant=BRCA1)))
        self.assertTrue(result.ok, result.error)
        self.assertEqual(calls, [True, True, False])  # twice with the plugins, then without
        self.assertIn("HTTP 500", result.evidence[0].summary)
        self.assertTrue(result.evidence[0].data["plugins_missing"])

    def test_gnomad_found_and_absent(self):
        with patched_http():
            found = run(registry.run("gnomad", self.ctx))
            other = CaseContext(variant=BRCA1.model_copy(update={"alt": "T"}))
            absent = run(registry.run("gnomad", other))
        self.assertAlmostEqual(found.evidence[0].data["af"], 2 / 1_150_000)
        self.assertEqual(found.evidence[0].scores[0].acmg, "PM2")
        self.assertEqual(absent.evidence[0].scores[0].display, "absent")
        self.assertFalse(absent.evidence[0].data["found"])
        self.assertIn("Absent", absent.evidence[0].summary)

    def test_clinvar_separates_exact_from_same_position(self):
        with patched_http():
            result = run(registry.run("clinvar", self.ctx))
        self.assertEqual(result.evidence[0].data["match"], "exact")
        self.assertIn("Pathogenic", result.evidence[0].summary)
        self.assertEqual(result.evidence[0].scores[0].display, "Pathogenic (★★)")
        self.assertEqual(result.evidence[1].data["match"], "position")

    def test_clinvar_same_protein_change_at_the_same_position_is_ps1_material(self):
        # Another base at this very position with the same protein change (the usual PS1 case, e.g. GAT>GAA and
        # GAT>GAG) used to land only in "same position" and never reached PS1.
        same_aa = {"accession": "VCV000066666", "title": "NM_007294.4(BRCA1):c.5000C>G (p.Thr1667Ile)",
                   "germline_classification": {"description": "Pathogenic", "review_status": "reviewed by expert panel"},
                   "variation_set": [{"canonical_spdi": "NC_000017.11:43045711:G:C"}]}
        ctx = CaseContext(variant=BRCA1, annotations={"consequence": ["missense_variant"], "amino_acids": "T/I", "protein_start": 1667})
        with patched_http(), mock.patch.dict(CLINVAR_SUMMARY["result"], {"66666": same_aa}):
            result = run(registry.run("clinvar", ctx))
        residue = next(e for e in result.evidence if e.data.get("match") == "residue")
        self.assertEqual([r["accession"] for r in residue.data["same_change_plp"]], ["VCV000066666"])

    def test_literature_from_litvar(self):
        self.ctx.annotations.update({"gene": "BRCA1", "hgvsp": "ENSP1:p.Thr1667Ile", "rsids": ["rs80357000"]})
        with patched_http():
            result = run(registry.run("pubmed_literature", self.ctx, {"max_results": 3}))
        self.assertTrue(result.ok, result.error)
        self.assertEqual(result.evidence[1].data["pmid"], "111")
        self.assertIn("homologous recombination", result.evidence[1].summary)
        search = result.evidence[0].data["searches"][0]
        self.assertEqual((search["source"], search["query"], search["count"]), ("LitVar2", "litvar@rs80357000##", 3))
        self.assertIn("333%5Bpmid%5D+OR+222%5Bpmid%5D", search["link"])  # newest first

    def test_variant_unknown_to_litvar(self):
        from skills import pubmed_literature as pl
        self.ctx.annotations.update({"gene": "BRCA1", "hgvsc": "ENST1:c.1495+506T>C", "rsids": []})
        self.ctx.annotations.pop("hgvsp", None)
        asked = []

        def handler(request):
            asked.append(request.url.params.get("query"))
            return httpx.Response(200, json=[])

        async def go():
            async with httpx.AsyncClient(transport=httpx.MockTransport(handler)) as http:
                return await pl.PubmedLiterature().run(self.ctx, http)

        result = run(go())
        self.assertEqual(asked, ["BRCA1 c.1495+506T>C"])
        self.assertEqual(len(result.evidence), 1)  # no PubMed fallback with gene-only hits
        self.assertIn("LitVar2 does not know this variant", result.evidence[0].summary)
        self.assertIsNone(result.evidence[0].data["searches"][0]["link"])

    def test_bad_arguments_and_network_errors_do_not_raise(self):
        result = run(registry.run("gnomad", self.ctx, {"bogus": 1}))
        self.assertFalse(result.ok)
        failing = lambda **kw: _RealAsyncClient(transport=httpx.MockTransport(lambda r: (_ for _ in ()).throw(httpx.ConnectError("blocked"))))
        with mock.patch.object(registry.httpx, "AsyncClient", failing):
            result = run(registry.run("gnomad", self.ctx))
        self.assertFalse(result.ok)
        self.assertIn("unreachable", result.error)


class ChainTests(unittest.TestCase):
    def test_rules_classify_without_any_model(self):
        events = []

        async def emit(type_, data):
            events.append((type_, data))

        with patched_http():
            result = run(chain_mod.run_chain(chain_mod.load_chain("default"), CaseContext(variant=BRCA1), emit))

        # BRCA1 c.5000C>T fixture: REVEL 0.810 (PP3 moderate), SGE abnormal in MaveDB (PS3 strong),
        # AF 1.7e-6 (PM2 supporting under ClinGen SVI)
        codes = {c["code"]: c["strength"] for c in result["acmg"]["criteria"]}
        self.assertEqual(codes, {"PM2": "supporting", "PP3": "moderate", "PS3": "strong"})
        self.assertEqual(result["acmg"]["classification"], "Likely pathogenic")  # 7 ClinGen points
        self.assertEqual(result["acmg"]["source"], "rules")
        types = [t for t, _ in events]
        self.assertEqual(types[-1], "acmg_rules")
        self.assertFalse([t for t in types if t.startswith(("agent_", "llm_"))])
        for gone in ("literature_summary", "evidence_summary", "report", "outputs", "errors", "usage"):
            self.assertNotIn(gone, result)
        # Missense: the PVS1 helper does not fit, so it is not run.
        self.assertEqual([d["skill"] for t, d in events if t == "tool_call"],
                         ["ensembl_vep", "gnomad", "clinvar", "lovd", "gene_context", "omim", "mavedb_functional", "pubmed_literature"])
        q = result["literature_queries"][0]  # the LitVar2 lookup is shown, with a link to its papers on PubMed
        self.assertEqual((q["source"], q["count"]), ("LitVar2", 3))
        self.assertTrue(q["link"].startswith("https://pubmed.ncbi.nlm.nih.gov/?term=333%5Bpmid%5D"))
        paper = result["literature"][0]  # papers are listed as found, with no reading of them
        self.assertEqual(set(paper), {"pmid", "title", "year", "journal", "link", "accessed"})

    def test_old_chain_files_with_agents_still_load(self):
        spec = chain_mod.ChainSpec.model_validate({"name": "old", "prefetch": ["gnomad"],
                                                    "agents": [{"name": "literature", "system": "x"}]})
        self.assertEqual(spec.prefetch, ["gnomad"])


class SettingsTests(unittest.TestCase):
    def setUp(self):
        import settings

        self.settings = settings
        d = tempfile.mkdtemp()
        self.patches = [mock.patch.object(settings, "SETTINGS_PATH", __import__("pathlib").Path(d) / "settings.json"),
                        mock.patch.object(settings, "KEY_PATH", __import__("pathlib").Path(d) / "secret.key")]
        for p in self.patches:
            p.start()
        settings._fernet_cache.clear()

    def tearDown(self):
        for p in self.patches:
            p.stop()
        self.settings._fernet_cache.clear()

    def test_old_model_settings_are_dropped(self):
        s = self.settings
        s.SETTINGS_PATH.write_text(json.dumps({"llm_provider": "local", "llm_profiles": {"local": {"model": "m"}},
                                               "max_vcf_variants_for_agents": 5, "secrets": {"OPENAI_API_KEY": "sk-old"}}))
        self.assertFalse([k for k in s.public_view() if "llm" in k or "agents" in k])
        s.save({"contact_email": "lab@example.org"})
        stored = json.loads(s.SETTINGS_PATH.read_text())
        self.assertEqual(stored["contact_email"], "lab@example.org")
        self.assertFalse({"llm_provider", "llm_profiles", "max_vcf_variants_for_agents"} & set(stored))
        self.assertNotIn("OPENAI_API_KEY", stored["secrets"])


class JobsApiTests(unittest.TestCase):
    def test_variant_job_runs_and_streams(self):
        from fastapi.testclient import TestClient

        import jobs
        import main

        with patched_http(), mock.patch.object(jobs, "normalize", lambda text, build=None, **kw: [BRCA1]), \
                TestClient(main.app) as client:
            job_id = client.post("/jobs", json={"variant": "NM_007294.4:c.5000C>T", "hpo_terms": ["HP:0003002"]}).json()["job_id"]
            for _ in range(100):
                job = client.get(f"/jobs/{job_id}").json()
                if job["status"] != "running":
                    break
                time.sleep(0.05)
            self.assertEqual(job["status"], "done")
            self.assertEqual(job["results"][0]["variant"]["build_variant_id"], "GRCh38-17-43045712-G-A")
            stream = client.get(f"/jobs/{job_id}/events").text
            self.assertIn('"type": "job_finished"', stream)
            self.assertEqual({s["name"] for s in client.get("/skills").json()} >= {"gnomad", "clinvar"}, True)
            self.assertEqual(client.get("/chains").json()[0]["name"], "default")

            # The finished job is in the history and reopens after a restart, toolbox included.
            saved = next(e for e in client.get("/history").json() if e["id"] == job_id)
            self.assertEqual(saved["input"], "NM_007294.4:c.5000C>T")
            self.assertEqual(saved["variants"][0]["gene"], "BRCA1")
            jobs._jobs.clear()
            reopened = client.get(f"/jobs/{job_id}").json()
            self.assertEqual(reopened["results"], job["results"])
            self.assertEqual(len(reopened["events"]), len(job["events"]))
            tool = client.post(f"/jobs/{job_id}/tools/gnomad", json={}).json()
            self.assertTrue(tool["ok"], tool.get("error"))
            self.assertEqual(client.delete(f"/history/{job_id}").json(), {"deleted": True})
            self.assertEqual(client.get(f"/jobs/{job_id}").status_code, 404)

    def test_running_job_is_listed_and_can_be_cancelled(self):
        from fastapi.testclient import TestClient

        import jobs
        import main

        async def slow(chain, ctx, emit, keep=None):
            await asyncio.sleep(30)

        with mock.patch.object(jobs, "normalize", lambda text, build=None, **kw: [BRCA1]), \
                mock.patch.object(jobs, "run_chain", slow), TestClient(main.app) as client:
            job_id = client.post("/jobs", json={"variant": "NM_007294.4:c.5000C>T"}).json()["job_id"]
            listed = next(e for e in client.get("/history").json() if e["id"] == job_id)
            self.assertEqual((listed["status"], listed["input"]), ("running", "NM_007294.4:c.5000C>T"))
            other = client.post("/jobs", json={"variant": "17-43045712-G-A"}).json()["job_id"]  # a second job runs alongside
            self.assertEqual(client.post(f"/jobs/{job_id}/cancel").json(), {"status": "cancelled"})
            self.assertEqual(client.get(f"/jobs/{job_id}").status_code, 404)  # cancelled before any result: not kept
            ids = [e["id"] for e in client.get("/history").json()]
            self.assertNotIn(job_id, ids)
            self.assertIn(other, ids)
            self.assertEqual(client.delete(f"/history/{other}").json(), {"deleted": True})  # removing a running job cancels it
            self.assertNotIn(other, [e["id"] for e in client.get("/history").json()])

    def test_vcf_is_capped_at_100_and_one_failure_does_not_stop_the_rest(self):
        from fastapi.testclient import TestClient

        import jobs
        import main

        def normalize(line, build=None, **kw):
            assert kw.get("trust_vcf") is True
            pos = int(line.split("\t")[1])
            return [BRCA1.model_copy(update={"pos": pos})]

        async def fake_chain(chain, ctx, emit, keep=None):
            if ctx.variant.pos == 1003:
                raise RuntimeError("boom")
            return {"variant": {"variant_id": ctx.variant.variant_id}}

        rows = [f"17\t{1000 + i}\t.\tG\tA\n" for i in range(105)]
        rows[5] = rows[4]  # a repeated variant
        rows[10] = "17\t1010\n"  # an unreadable record
        vcf = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\n" + "".join(rows)
        for build in ("GRCh38", "GRCh37"):  # GRCh37 records are normalized several at a time; the bookkeeping is the same
            with self.subTest(build=build):
                variant_db.db_path().unlink(missing_ok=True)  # not answered from the first build's run
                async def no_batch(cases):
                    return None

                with mock.patch.object(jobs, "normalize", normalize), mock.patch.object(jobs, "run_chain", fake_chain), \
                        mock.patch.object(jobs._batch, "preload", no_batch), TestClient(main.app) as client:
                    job_id = client.post("/jobs/vcf", files={"file": ("cohort.vcf", vcf)}, data={"build": build}).json()["job_id"]
                    for _ in range(200):
                        job = client.get(f"/jobs/{job_id}").json()
                        if job["status"] != "running":
                            break
                        time.sleep(0.05)
                self.assertEqual(job["status"], "done")
                notices = [e["message"] for e in job["events"] if e["type"] == "notice"]
                self.assertIn("The VCF has 105 records; the first 102 are read", notices[0])
                self.assertIn("1 record could not be read", notices[1])
                self.assertIn("1 repeated variant interpreted once", notices[2])
                started = [e for e in job["events"] if e["type"] == "variant_started"]
                self.assertEqual(len(started), 100)  # skipped records do not count towards the 100
                self.assertEqual(len(job["results"]), 99)  # the 100th failed and is reported
                self.assertEqual([e["error"] for e in job["events"] if e["type"] == "variant_error"], ["RuntimeError: boom"])
                self.assertEqual((job["remaining_records"], job["chunk"]), (3, 100))
                self.assertEqual(job["events"][-1]["remaining_records"], 3)

    def test_vcf_is_read_in_rounds_with_classify_next(self):
        from fastapi.testclient import TestClient

        import jobs
        import main

        def normalize(line, build=None, **kw):
            pos = int(line.split("\t")[1])
            return [BRCA1.model_copy(update={"pos": pos})]

        async def fake_chain(chain, ctx, emit, keep=None):
            return {"variant": {"variant_id": ctx.variant.variant_id}}

        async def no_batch(cases):
            return None

        def wait(client, job_id):
            for _ in range(200):
                job = client.get(f"/jobs/{job_id}").json()
                if job["status"] != "running":
                    return job
                time.sleep(0.05)

        variant_db.db_path().unlink(missing_ok=True)
        rows = [f"17\t{2000 + i}\t.\tG\tA\n" for i in range(10)]
        rows[5] = rows[1]  # a repeat of a variant from the first round
        vcf = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\n" + "".join(rows)
        with mock.patch.object(jobs, "normalize", normalize), mock.patch.object(jobs, "run_chain", fake_chain), \
                mock.patch.object(jobs._batch, "preload", no_batch), TestClient(main.app) as client:
            job_id = client.post("/jobs/vcf", files={"file": ("cohort.vcf", vcf)}, data={"build": "GRCh38", "max_variants": "4"}).json()["job_id"]
            job = wait(client, job_id)
            self.assertEqual((len(job["results"]), job["remaining_records"], job["chunk"]), (4, 6, 4))
            self.assertEqual(client.post(f"/jobs/{job_id}/vcf/next").status_code, 200)
            job = wait(client, job_id)
            self.assertEqual((len(job["results"]), job["remaining_records"]), (8, 1))  # the repeat did not count
            self.assertEqual(sum(e["type"] == "job_finished" for e in job["events"]), 1)
            self.assertEqual([e["seq"] for e in job["events"]], list(range(len(job["events"]))))
            lines = [e["line"] for e in job["events"] if e["type"] == "normalized"]
            self.assertEqual(lines, [1, 2, 3, 4, 5, 7, 8, 9])  # record numbers in the whole VCF

            # After a restart the rest comes back from the history.
            jobs._jobs.clear()
            after = client.post(f"/jobs/{job_id}/vcf/next").json()["after"]
            job = wait(client, job_id)
            self.assertEqual((len(job["results"]), job["remaining_records"]), (9, 0))
            self.assertIn("the last ones in the VCF", [e["message"] for e in job["events"] if e["type"] == "notice"][-1])
            stream = client.get(f"/jobs/{job_id}/events?after={after}").text
            self.assertNotIn('"type": "vcf_parsed"', stream)
            self.assertIn('"type": "job_finished"', stream)
            annotated = client.get(f"/jobs/{job_id}/annotated.vcf").text
            self.assertEqual(len([l for l in annotated.splitlines() if not l.startswith("#")]), 10)
            self.assertEqual(client.post(f"/jobs/{job_id}/vcf/next").status_code, 409)  # nothing left
            self.assertEqual(client.delete(f"/history/{job_id}").json(), {"deleted": True})

    def test_failed_tools_can_be_rerun(self):
        from fastapi.testclient import TestClient

        import jobs
        import main

        real = fake_http
        state = {"down": True}

        def flaky(request):
            if state["down"] and "rest.ensembl.org/vep" in str(request.url):
                return httpx.Response(503)
            return real(request)

        with patched_http(), mock.patch.object(sys.modules[__name__], "fake_http", flaky), \
                mock.patch.object(jobs, "normalize", lambda text, build=None, **kw: [BRCA1]), \
                TestClient(main.app) as client:
            job_id = client.post("/jobs", json={"variant": "17-43045712-G-A"}).json()["job_id"]
            for _ in range(100):
                job = client.get(f"/jobs/{job_id}").json()
                if job["status"] != "running":
                    break
                time.sleep(0.05)
            before = job["results"][0]
            self.assertIn("ensembl_vep", [f["skill"] for f in before["failed_tools"]])
            self.assertNotIn("gene", before["annotations"])
            state["down"] = False
            out = client.post(f"/jobs/{job_id}/variants/{BRCA1.variant_id}/rerun", json={"skills": ["ensembl_vep"]}).json()
            reopened = client.get(f"/jobs/{job_id}").json()
            nothing = client.post(f"/jobs/{job_id}/variants/{BRCA1.variant_id}/rerun", json={})
        self.assertTrue(all(r["ok"] for r in out["rerun"]), out["rerun"])
        self.assertIn("ensembl_vep", [r["skill"] for r in out["rerun"]])
        self.assertEqual(out["result"]["failed_tools"], [])
        self.assertEqual(out["result"]["annotations"]["gene"], "BRCA1")
        self.assertIn("MANE Select", out["result"]["annotations"]["transcript_basis"])
        self.assertEqual(reopened["results"][0]["failed_tools"], [])
        types = [e["type"] for e in reopened["events"]]
        self.assertLess(types.index("variant_rescored"), types.index("job_finished"))  # replays before the end
        self.assertEqual(nothing.status_code, 409)

    def test_settings_hide_secrets(self):
        from fastapi.testclient import TestClient

        import main

        with TestClient(main.app) as client:
            view = client.put("/settings", json={"secrets": {"NCBI_API_KEY": "abc123"}}).json()
        self.assertIs(view["secrets"]["NCBI_API_KEY"], True)
        self.assertNotIn("abc123", json.dumps(view))


if __name__ == "__main__":
    unittest.main()


class AlphaGenomeAviTests(unittest.TestCase):
    """The Atlas is faked: query_variant returns AnnData shaped like the SDK's."""

    def fake_results(self):
        import anndata
        import numpy as np
        import pandas as pd

        avi = anndata.AnnData(X=np.array([[0.73]], dtype=np.float32), obs=pd.DataFrame(index=["0"]),
                              var=pd.DataFrame(index=["0"]), layers={"quantiles": np.array([[0.995]], dtype=np.float32)})
        fi = anndata.AnnData(X=np.array([[0.02, -0.41, 0.15]], dtype=np.float32), obs=pd.DataFrame(index=["0"]),
                             var=pd.DataFrame({"name": ["fi_ALPHAMISSENSE", "fi_MERGED_SPLICING", "fi_CACTUS_241_WAY"]},
                                              index=["0", "1", "2"]))
        return {"AVI_SCORE": avi, "AVI_SCORE_FEATURE_IMPORTANCE": fi}

    def test_avi_scores_and_key_from_settings(self):
        from skills import alphagenome_avi

        seen = {}

        class FakeAtlas:
            def query_variant(inner, variant, requested_scorers):
                seen["variant"], seen["scorers"] = str(variant), requested_scorers
                return self.fake_results()

        def fake_client(api_key):
            seen["key"] = api_key
            return FakeAtlas()

        with mock.patch.dict(os.environ, {"ALPHAGENOME_API_KEY": "test-key"}), \
                mock.patch.object(alphagenome_avi, "_atlas_client", fake_client):
            self.assertTrue(registry.is_available("alphagenome_avi"))
            result = run(registry.run("alphagenome_avi", CaseContext(variant=BRCA1)))

        self.assertTrue(result.ok, result.error)
        self.assertEqual(seen, {"key": "test-key", "variant": "chr17:43045712:G>A",
                                "scorers": ["AVI_SCORE", "AVI_SCORE_FEATURE_IMPORTANCE"]})
        scores = {s.name: s for s in result.evidence[0].scores}
        self.assertAlmostEqual(scores["Phred"].value, 23.01, places=1)  # quantile 0.995 = top 0.5%
        self.assertEqual(scores["Phred"].direction, "pathogenic")
        self.assertEqual(scores["top modality"].display, "Merged Splicing (-0.41)")
        self.assertIn("top 0.5% of SNVs", result.evidence[0].summary)

    def test_old_alphagenome_without_atlas_is_reported_not_crashed(self):
        skill = registry.get("alphagenome_avi")
        with mock.patch.dict(os.environ, {"ALPHAGENOME_API_KEY": "k"}), \
                mock.patch.object(skill, "required_packages", {"alphagenome.no_such_module": "alphagenome>=0.9.0"}):
            self.assertFalse(registry.is_available("alphagenome_avi"))
            info = next(s for s in registry.describe() if s["name"] == "alphagenome_avi")
            result = run(registry.run("alphagenome_avi", CaseContext(variant=BRCA1)))
        self.assertEqual(info["missing_packages"], ["alphagenome>=0.9.0"])
        self.assertFalse(result.ok)
        self.assertIn("pip install -U 'alphagenome>=0.9.0'", result.error)

    def test_avi_needs_key_and_snv(self):
        with mock.patch.dict(os.environ, {"ALPHAGENOME_API_KEY": ""}):
            self.assertFalse(registry.is_available("alphagenome_avi"))
        indel = BRCA1.model_copy(update={"ref": "GA", "alt": "G"})
        avi = registry.get("alphagenome_avi")
        self.assertEqual(registry.not_applicable(avi, CaseContext(variant=indel)), "Only for single-nucleotide variants")
        self.assertIsNone(registry.not_applicable(avi, CaseContext(variant=BRCA1)))
        with mock.patch.dict(os.environ, {"ALPHAGENOME_API_KEY": "k"}):
            result = run(registry.run("alphagenome_avi", CaseContext(variant=indel)))
        self.assertFalse(result.ok)
        self.assertIn("single-nucleotide", result.error)


class ClinVarMatchingTests(unittest.TestCase):
    def test_indel_in_a_repeat_matches_clinvar_canonical_spdi(self):
        from skills.clinvar import _minimal, _to_spdi
        # Left-aligned VCF deletion of one C from CC, and ClinVar's SPDI spelling out the whole repeat.
        self.assertEqual(_to_spdi(43045705, "TC", "T"), _minimal(43045705, "CC", "C"))
        self.assertEqual(_to_spdi(100, "A", "AT"), _minimal(100, "TT", "TTT"))  # duplication in a TT repeat
        self.assertEqual(_to_spdi(43045712, "G", "A"), (43045711, "G", "A"))

    def test_names_and_protein_changes_from_titles(self):
        from skills.clinvar import _hgvs_c, _protein
        self.assertEqual(_hgvs_c("NM_007294.4(BRCA1):c.5560del (p.Glu1854fs)"), ("NM_007294", "c.5560del"))
        self.assertEqual(_hgvs_c("NM_007294.3:c.5560del"), ("NM_007294", "c.5560del"))
        self.assertEqual(_protein("NM_007294.4(BRCA1):c.5000C>T (p.Thr1667Ile)"), ("T", 1667, "I"))
        self.assertIsNone(_protein("NM_007294.4(BRCA1):c.5560del (p.Glu1854fs)"))


# The variant hits a minor isoform harder (stop gained) than the MANE Select transcript (missense).
VEP_TWO_TRANSCRIPTS = [{
    "most_severe_consequence": "stop_gained",
    "transcript_consequences": [
        {**VEP_JSON[0]["transcript_consequences"][1], "biotype": "protein_coding", "canonical": 1},
        {"gene_symbol": "BRCA1", "transcript_id": "ENST00000471181", "biotype": "protein_coding", "impact": "HIGH",
         "consequence_terms": ["stop_gained"], "hgvsc": "ENST00000471181.7:c.5063C>A", "hgvsp": "ENSP00000418960.2:p.Ser1688Ter",
         "protein_id": "ENSP00000418960", "protein_start": 1688, "amino_acids": "S/*"},
        {"gene_symbol": "NBR2", "transcript_id": "ENST1", "consequence_terms": ["splice_donor_variant"], "biotype": "lncRNA"},
    ],
}]


class TranscriptChoiceTests(unittest.TestCase):
    def test_highest_impact_wins_and_ties_go_to_mane(self):
        from skills.ensembl_vep import _pick_transcript

        tcs = VEP_TWO_TRANSCRIPTS[0]["transcript_consequences"]
        picked = _pick_transcript(tcs)
        self.assertEqual(picked["transcript_id"], "ENST00000471181")  # not the lncRNA, though splice donor ranks higher
        self.assertTrue(picked["_basis"].startswith("highest impact (stop gained)"))
        tie = [{**tcs[1], "consequence_terms": ["missense_variant"]}, tcs[0]]
        self.assertEqual(_pick_transcript(tie)["transcript_id"], "ENST00000357654")
        self.assertIn("MANE Select among 2", _pick_transcript(tie)["_basis"])
        chosen = _pick_transcript(tcs, "ENST00000357654.9")
        self.assertEqual((chosen["transcript_id"], chosen["_basis"]), ("ENST00000357654", "chosen for this run"))

    def _vep(self, ctx):
        def two(request):
            if "rest.ensembl.org/vep" in str(request.url):
                return httpx.Response(200, json=VEP_TWO_TRANSCRIPTS)
            return fake_http(request)

        with mock.patch.object(registry.httpx, "AsyncClient",
                               lambda **kw: _RealAsyncClient(transport=httpx.MockTransport(two))):
            return run(registry.run("ensembl_vep", ctx))

    def test_vep_keeps_mane_in_view_and_lists_transcripts(self):
        ctx = CaseContext(variant=BRCA1)
        result = self._vep(ctx)
        self.assertTrue(result.ok, result.error)
        ann = ctx.annotations
        self.assertEqual((ann["transcript"], ann["hgvsp"]), ("ENST00000471181", "ENSP00000418960.2:p.Ser1688Ter"))
        self.assertNotIn("mane_select", ann)
        self.assertEqual(ann["mane"]["transcript"], "ENST00000357654")
        self.assertEqual(ann["mane"]["hgvsc"], "ENST00000357654.9:c.5000C>T")
        self.assertEqual([t["transcript"] for t in ann["transcripts"]], ["ENST00000471181", "ENST00000357654", "ENST1"])
        self.assertIn("MANE Select ENST00000357654 has missense_variant", result.evidence[0].summary)

        # Rerun on the MANE transcript: the protein fields follow it, and nothing of the isoform is left.
        ctx = CaseContext(variant=BRCA1, transcript="ENST00000357654", annotations={"protein_sequence": "MSTOP"})
        self._vep(ctx)
        self.assertEqual((ctx.annotations["transcript"], ctx.annotations["protein_start"]), ("ENST00000357654", 1667))
        self.assertEqual(ctx.annotations["mane_select"], "NM_007294.4")
        self.assertNotIn("mane", ctx.annotations)
        self.assertNotIn("protein_sequence", ctx.annotations)
        self.assertEqual(ctx.annotations["transcript_basis"], "chosen for this run")

    def test_rerun_on_another_transcript(self):
        from fastapi.testclient import TestClient

        import jobs
        import main

        def wait(client, job_id):
            for _ in range(100):
                job = client.get(f"/jobs/{job_id}").json()
                if job["status"] != "running":
                    return job
                time.sleep(0.05)
            return job

        with patched_http(), mock.patch.object(jobs, "normalize", lambda text, build=None, **kw: [BRCA1]), \
                TestClient(main.app) as client:
            first = client.post("/jobs", json={"variant": "17-43045712-G-A", "force": True}).json()["job_id"]
            wait(client, first)
            bad = client.post(f"/jobs/{first}/variants/{BRCA1.variant_id}/transcript", json={"transcript": "ENST999"})
            self.assertEqual(bad.status_code, 422)
            out = client.post(f"/jobs/{first}/variants/{BRCA1.variant_id}/transcript", json={"transcript": "ENST1"}).json()
            job = wait(client, out["job_id"])
            self.assertEqual(job["status"], "done")
            self.assertEqual(job["input"], "GRCh38-17-43045712-G-A on ENST1")
            ann = job["results"][0]["annotations"]
            self.assertEqual((ann["transcript"], ann["gene"], ann["transcript_basis"]), ("ENST1", "NBR2", "chosen for this run"))
            self.assertEqual(ann["mane"]["transcript"], "ENST00000357654")
            # A rerun from the variant database keeps the transcript chosen.
            again = client.post("/variants/rerun", json={"variant_ids": [BRCA1.variant_id]}).json()["job_id"]
            self.assertEqual(wait(client, again)["results"][0]["annotations"]["transcript"], "ENST1")
            back = client.post(f"/jobs/{again}/variants/{BRCA1.variant_id}/transcript", json={"transcript": None}).json()
            self.assertEqual(wait(client, back["job_id"])["results"][0]["annotations"]["transcript"], "ENST00000357654")
