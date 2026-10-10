"""What is known about the gene: is it a disease gene, how, and how intolerant is it to damage.

- gnomAD v4 constraint (GraphQL): pLI, LOEUF (upper bound of the observed /
  expected loss-of-function ratio), missense Z and missense o/e. Low LOEUF means
  the population lacks loss-of-function variants in the gene, so losing one copy
  is probably harmful.
- ClinGen gene-disease validity (Definitive ... Refuted, with mode of
  inheritance) and dosage sensitivity (haploinsufficiency and triplosensitivity
  scores 0-3, 30 = autosomal recessive, 40 = unlikely), from ClinGen's public
  downloads, cached for a day.
- Monarch Initiative causal gene-disease links (OMIM, Orphanet, ClinGen), so
  genes without a ClinGen curation still show their diseases.
- Gene2Phenotype (EMBL-EBI) curated disease mechanism ("loss of function",
  "dominant negative", ...), from its all-panels download, cached for a day.
- ClinVar: pathogenic or likely pathogenic nonsense and frameshift variants in
  the gene, counted only when the curated sources above do not settle the
  mechanism.

Whether loss of function is the disease mechanism comes from the first source
that establishes it: ClinGen dosage, an established recessive disease,
Gene2Phenotype, ClinVar; gnomAD constraint only as a last resort (flagged).

These decide whether loss of function is a disease mechanism (PVS1), whether
missense is a common mechanism with little benign missense variation (PP2/BP1),
and which inheritance the frequency thresholds (BA1/BS1/BS2) should assume.
The skill also stores its conclusion in the case annotations for pvs1_helper.
"""

import asyncio
import csv
import io
import re
import time
from typing import Any, Dict, List, Optional, Tuple

import httpx

from ._ncbi import eutil
from .base import CaseContext, Score, Skill, SkillError, SkillResult, View

GNOMAD_API = "https://gnomad.broadinstitute.org/api"
CLINGEN_VALIDITY = "https://search.clinicalgenome.org/kb/gene-validity/download"
CLINGEN_DOSAGE = "https://ftp.clinicalgenome.org/ClinGen_gene_curation_list_GRCh38.tsv"
MONARCH_ASSOCIATIONS = "https://api-v3.monarchinitiative.org/v3/api/association"
G2P_DOWNLOAD = "https://www.ebi.ac.uk/gene2phenotype/api/panel/all/download/"

CONSTRAINT_QUERY = """
query Constraint($geneId: String!) {
  gene(gene_id: $geneId, reference_genome: GRCh38) {
    symbol
    gnomad_constraint { pli oe_lof oe_lof_lower oe_lof_upper oe_mis oe_mis_upper mis_z lof_z obs_lof exp_lof obs_mis exp_mis flags }
  }
}
"""

LOEUF_CONSTRAINED = 0.6  # gnomAD v4 guidance for LoF-intolerant genes
PLI_INTOLERANT = 0.9
MIS_Z_CONSTRAINED = 3.09  # Samocha et al. 2014
VALIDITY_ORDER = ["Definitive", "Strong", "Moderate", "Limited", "Disputed", "Refuted", "No Known Disease Relationship"]
HI_LABELS = {"0": "no evidence", "1": "little evidence", "2": "emerging evidence", "3": "sufficient evidence",
             "30": "autosomal recessive gene", "40": "dosage sensitivity unlikely"}
G2P_CONFIDENT = ("definitive", "strong", "moderate", "confirmed", "probable")  # current and older G2P confidence labels
CLINVAR_LOF_MIN = 3  # distinct P/LP nonsense or frameshift variants (1+ star) that establish LoF as a mechanism
CACHE_SECONDS = 24 * 3600
SOURCE_TIMEOUT = 25.0  # the mechanism sources are optional: a slow one is skipped, not allowed to time out the skill
_cache: Dict[str, Tuple[float, Any]] = {}
_locks: Dict[str, asyncio.Lock] = {}


async def _cached(key: str, fetch) -> Any:
    lock = _locks.setdefault(key, asyncio.Lock())
    async with lock:
        hit = _cache.get(key)
        if hit and time.time() - hit[0] < CACHE_SECONDS:
            return hit[1]
        value = await fetch()
        _cache[key] = (time.time(), value)
        return value


def parse_validity_csv(text: str) -> List[Dict[str, str]]:
    """ClinGen's validity download: a few title lines, the header row (with GENE SYMBOL) and +++++ separator rows."""
    lines = text.splitlines()
    start = next((i for i, line in enumerate(lines) if "GENE SYMBOL" in line.upper()), None)
    if start is None:
        return []
    body = [line for line in lines[start:] if "+++++" not in line]
    rows = list(csv.DictReader(io.StringIO("\n".join(body))))
    return [{(k or "").strip().upper(): (v or "").strip() for k, v in row.items()} for row in rows]


def parse_dosage_tsv(text: str) -> List[Dict[str, str]]:
    """ClinGen's dosage curation list: '#' comment lines, then a header that also starts with '#'."""
    lines = text.splitlines()
    header_i = next((i for i, line in enumerate(lines) if line.lstrip("#").strip().lower().startswith("gene symbol")), None)
    if header_i is None:
        return []
    header = [h.strip().lstrip("#").strip() for h in lines[header_i].split("\t")]
    rows = []
    for line in lines[header_i + 1:]:
        if line.startswith("#") or not line.strip():
            continue
        rows.append(dict(zip(header, (c.strip() for c in line.split("\t")))))
    return rows


def pick(row: Dict[str, str], *names: str) -> str:
    """The column named `names` (case-insensitive), else the first non-empty one whose name contains it."""
    for name in names:
        for key, value in row.items():
            if key.strip().lower() == name.lower() and value:
                return value
    for name in names:
        for key, value in row.items():
            if name.lower() in key.lower() and value:
                return value
    return ""


def validity_rank(classification: str) -> int:
    for i, label in enumerate(VALIDITY_ORDER):
        if classification.lower().startswith(label.lower()):
            return i
    return len(VALIDITY_ORDER)


def moi_short(moi: str) -> str:
    m = moi.upper()
    for key, short in (("RECESSIVE", "AR"), ("DOMINANT", "AD"), ("X-LINKED", "XL"), ("XL", "XL"), ("MITOCHONDRIAL", "MT"),
                       ("SEMIDOMINANT", "SD")):
        if key in m:
            return short
    return moi.strip() or "?"


def g2p_lof(rows: List[Dict[str, str]]) -> Optional[Dict[str, str]]:
    """The first confident Gene2Phenotype record whose molecular mechanism is loss of function."""
    for row in rows:
        mechanism = pick(row, "molecular mechanism", "mutation consequence").lower()
        confidence = pick(row, "confidence", "confidence category").lower()
        if ("loss of function" in mechanism or "absent gene product" in mechanism) and confidence.startswith(G2P_CONFIDENT):
            return {"disease": pick(row, "disease name"), "confidence": confidence, "mechanism": mechanism,
                    "allelic": pick(row, "allelic requirement")}
    return None


def curated_mechanism(hi_score: Optional[str], diseases: List[Dict[str, Any]],
                      g2p: Optional[Dict[str, str]] = None) -> Optional[Tuple[bool, str, str]]:
    """(mechanism, why, source) from curated sources, or None when none of them settles it."""
    if hi_score == "3":
        return True, "ClinGen: sufficient evidence for haploinsufficiency", "ClinGen dosage"
    if hi_score == "30":
        return True, "ClinGen: autosomal recessive gene (loss of function of both copies)", "ClinGen dosage"
    if hi_score == "40":
        return False, "ClinGen: dosage sensitivity unlikely", "ClinGen dosage"
    recessive = [d for d in diseases if moi_short(d.get("moi", "")) == "AR" and validity_rank(d.get("classification", "Definitive")) <= 2]
    if recessive:
        return True, "established autosomal recessive disease gene: biallelic loss of function is the usual mechanism", "ClinGen validity"
    if g2p:
        return True, (f"Gene2Phenotype: {g2p['mechanism']} ({g2p['confidence']}) for {g2p['disease'] or 'a curated disease'}"
                      + (f", {g2p['allelic']}" if g2p.get("allelic") else "")), "Gene2Phenotype"
    return None


def lof_mechanism(hi_score: Optional[str], constraint: Optional[Dict[str, Any]], diseases: List[Dict[str, Any]],
                  g2p: Optional[Dict[str, str]] = None, clinvar_lof: Optional[int] = None) -> Tuple[Optional[bool], str, Optional[str]]:
    """(is loss of function a disease mechanism, why, which source decided). None when the evidence does not say.
    Curated sources first, then ClinVar's pathogenic LoF variants, and gnomAD constraint only as a last resort."""
    curated = curated_mechanism(hi_score, diseases, g2p)
    if curated:
        return curated
    if clinvar_lof is not None and clinvar_lof >= CLINVAR_LOF_MIN:
        return True, (f"ClinVar: {clinvar_lof} pathogenic or likely pathogenic nonsense/frameshift variants in the gene "
                      "(at least 1 star)"), "ClinVar"
    loeuf = (constraint or {}).get("oe_lof_upper")
    pli = (constraint or {}).get("pli")
    if loeuf is not None and loeuf < LOEUF_CONSTRAINED or pli is not None and pli >= PLI_INTOLERANT:
        return True, (f"gnomAD constraint (LOEUF {loeuf if loeuf is None else round(loeuf, 2)}, pLI {pli if pli is None else round(pli, 2)}) "
                      "suggests loss-of-function intolerance; no curated source or ClinVar LoF variants confirm it"), "gnomAD constraint"
    if hi_score in ("1", "2"):
        return None, f"ClinGen: {HI_LABELS[hi_score]} for haploinsufficiency", None
    return None, "no curated mechanism, few ClinVar LoF variants and no strong gnomAD constraint; establish the disease mechanism first", None


def lof_title(title: str) -> bool:
    """A ClinVar title with a stop or frameshift protein change, e.g. (p.Arg1443Ter) or (p.Glu23fs)."""
    return bool(re.search(r"\(p\.[A-Z][a-z]{2}\d+(Ter|\*|[A-Z][a-z]{2}fs|fs)", title or ""))


class GeneContext(Skill):
    name = "gene_context"
    source_name = "Gene context"
    source_version = "ClinGen and Gene2Phenotype downloads, gnomAD v4.1 constraint"
    description = (
        "Gene-level context: gnomAD constraint (pLI, LOEUF, missense Z), ClinGen gene-disease validity with mode of "
        "inheritance, ClinGen dosage sensitivity (haploinsufficiency), and Monarch causal disease links. Use it to "
        "decide whether loss of function is a disease mechanism (PVS1), whether missense is a common mechanism "
        "(PP2/BP1), and which inheritance the frequency criteria should assume."
    )
    prefetchable = True
    toolbox = True
    applies_to = ["gene"]
    needs = ["ensembl_vep"]
    timeout = 90.0

    async def run(self, ctx: CaseContext, http: httpx.AsyncClient, **args: Any) -> SkillResult:
        gene, gene_id = ctx.annotations.get("gene"), ctx.annotations.get("gene_id")
        if not gene:
            raise SkillError("no gene at this position (intergenic), so no gene context")
        hgnc = ctx.annotations.get("hgnc_id")
        if hgnc is not None and not str(hgnc).startswith("HGNC:"):
            hgnc = f"HGNC:{hgnc}"

        constraint, validity, dosage, monarch, g2p_rows = await asyncio.gather(
            self._constraint(http, gene_id), self._validity(http, gene), self._dosage(http, gene), self._monarch(http, hgnc),
            asyncio.wait_for(self._g2p(http, gene), SOURCE_TIMEOUT), return_exceptions=True)
        notes: List[str] = []
        for label, value in (("gnomAD constraint", constraint), ("ClinGen validity", validity), ("ClinGen dosage", dosage),
                             ("Monarch", monarch), ("Gene2Phenotype", g2p_rows)):
            if isinstance(value, BaseException):
                notes.append(f"{label} unavailable ({value.__class__.__name__})")
        constraint = None if isinstance(constraint, BaseException) else constraint
        validity = [] if isinstance(validity, BaseException) else validity
        dosage = None if isinstance(dosage, BaseException) else dosage
        monarch = [] if isinstance(monarch, BaseException) else monarch
        g2p_rows = [] if isinstance(g2p_rows, BaseException) else g2p_rows
        if constraint is None and not validity and dosage is None and not monarch and notes:
            raise SkillError("; ".join(notes))

        # Diseases: ClinGen curations first, then Monarch links ClinGen has not curated.
        diseases = [{"disease": pick(r, "DISEASE LABEL"), "id": pick(r, "DISEASE ID"), "moi": pick(r, "MOI"),
                     "classification": pick(r, "CLASSIFICATION"), "source": "ClinGen",
                     "link": pick(r, "ONLINE REPORT")} for r in validity]
        diseases.sort(key=lambda d: validity_rank(d["classification"]))
        curated = {d["id"] for d in diseases}
        for m in monarch:
            if m["id"] not in curated:
                diseases.append({**m, "classification": "", "moi": m.get("moi", "")})
                curated.add(m["id"])

        hi = pick(dosage, "Haploinsufficiency Score") if dosage else ""
        ts = pick(dosage, "Triplosensitivity Score", "Triplosensitive Score") if dosage else ""
        g2p = g2p_lof(g2p_rows)
        clinvar_lof = None
        if curated_mechanism(hi or None, diseases, g2p) is None:  # only needed when curation does not settle it
            try:
                clinvar_lof = await asyncio.wait_for(self._clinvar_lof(http, gene), SOURCE_TIMEOUT)
            except Exception as exc:
                notes.append(f"ClinVar LoF count unavailable ({exc.__class__.__name__})")
        mechanism, why, source = lof_mechanism(hi or None, constraint, diseases, g2p, clinvar_lof)
        mois = sorted({moi_short(d["moi"]) for d in diseases if d.get("moi")})
        ctx.annotations["gene_context"] = {"lof_mechanism": mechanism, "lof_why": why, "lof_source": source, "hi_score": hi or None,
                                           "constraint": constraint, "moi": mois}

        scores: List[Score] = []
        rows: List[List[Any]] = []
        if constraint:
            pli, loeuf, misz, oe_mis = (constraint.get(k) for k in ("pli", "oe_lof_upper", "mis_z", "oe_mis"))
            if loeuf is not None:
                scores.append(Score(tool="gnomAD constraint", name="LOEUF", value=round(loeuf, 3), display=f"{loeuf:.2f}",
                                    direction="pathogenic" if loeuf < LOEUF_CONSTRAINED else "neutral", acmg="PVS1 context",
                                    threshold=f"< {LOEUF_CONSTRAINED} loss-of-function intolerant (gnomAD v4)"))
                rows.append(["LOEUF (LoF o/e upper bound)", f"{loeuf:.2f}", "LoF intolerant" if loeuf < LOEUF_CONSTRAINED else "tolerant or unclear"])
            if pli is not None:
                scores.append(Score(tool="gnomAD constraint", name="pLI", value=round(pli, 3), display=f"{pli:.2f}",
                                    direction="pathogenic" if pli >= PLI_INTOLERANT else "neutral", acmg="PVS1 context",
                                    threshold=f">= {PLI_INTOLERANT} loss-of-function intolerant"))
                rows.append(["pLI", f"{pli:.2f}", "LoF intolerant" if pli >= PLI_INTOLERANT else "not intolerant"])
            if misz is not None:
                scores.append(Score(tool="gnomAD constraint", name="missense Z", value=round(misz, 2), display=f"{misz:.2f}",
                                    direction="pathogenic" if misz >= MIS_Z_CONSTRAINED else "neutral", acmg="PP2/BP1 context",
                                    threshold=f">= {MIS_Z_CONSTRAINED} missense-constrained (fewer missense than expected)"))
                rows.append(["missense Z", f"{misz:.2f}", "missense constrained" if misz >= MIS_Z_CONSTRAINED else "not constrained"])
            if oe_mis is not None:
                rows.append(["missense o/e", f"{oe_mis:.2f}", "below 1 = fewer missense than expected"])
            if constraint.get("obs_lof") is not None and constraint.get("exp_lof"):
                rows.append(["LoF observed / expected", f"{constraint['obs_lof']} / {constraint['exp_lof']:.1f}", ""])
        if hi:
            scores.append(Score(tool="ClinGen dosage", name="haploinsufficiency", value=hi,
                                display=f"{hi} ({HI_LABELS.get(hi, '')})",
                                direction="pathogenic" if hi in ("3", "30") else ("benign" if hi == "40" else "neutral"),
                                acmg="PVS1 context", threshold="3 sufficient evidence (LoF is a mechanism), 30 recessive, 40 unlikely"))
            rows.append(["ClinGen haploinsufficiency", hi, HI_LABELS.get(hi, "")])
        if ts:
            rows.append(["ClinGen triplosensitivity", ts, HI_LABELS.get(ts, "")])
        if g2p:
            rows.append(["Gene2Phenotype mechanism", g2p["mechanism"], f"{g2p['confidence']}, {g2p['disease']}"])
        if clinvar_lof is not None:
            rows.append(["ClinVar P/LP nonsense or frameshift", str(clinvar_lof),
                         f"{CLINVAR_LOF_MIN}+ establish loss of function as a mechanism"])
        best = next((d for d in diseases if d["source"] == "ClinGen"), None)
        if best:
            scores.append(Score(tool="ClinGen validity", name="gene-disease validity", value=best["classification"],
                                display=f"{best['classification']} ({moi_short(best['moi'])}, {best['disease']})",
                                direction="pathogenic" if validity_rank(best["classification"]) <= 1 else
                                ("benign" if validity_rank(best["classification"]) >= 4 else "neutral"),
                                threshold="Definitive or Strong: variants can be classified with confidence; Limited or below: be cautious"))

        views = [View(kind="table", title=f"{gene}: diseases",
                      caption="ClinGen gene-disease validity curations, then other causal links in Monarch (OMIM, Orphanet). "
                              "AD/AR/XL = autosomal dominant / recessive / X-linked.",
                      data={"columns": ["Disease", "Inheritance", "ClinGen validity", "Source"],
                            "rows": [[d["disease"], moi_short(d["moi"]) if d.get("moi") else "–", d["classification"] or "–",
                                      d["source"]] for d in diseases[:15]]})]
        if rows:
            views.append(View(kind="table", title=f"{gene}: constraint and dosage",
                              caption="gnomAD v4 constraint, ClinGen dosage sensitivity and the loss-of-function evidence "
                                      f"(decided by: {source or 'nothing conclusive'}).",
                              data={"columns": ["Measure", "Value", "Reading"], "rows": rows}))

        parts = []
        if best:
            parts.append(f"ClinGen: {best['classification']} for {best['disease']} ({moi_short(best['moi'])})")
        elif diseases:
            parts.append("Linked diseases: " + "; ".join(d["disease"] for d in diseases[:3]))
        else:
            parts.append("no established gene-disease relationship found")
        if constraint:
            parts.append("gnomAD " + ", ".join(f"{k} {v:.2f}" for k, v in (("pLI", constraint.get("pli")),
                                                                            ("LOEUF", constraint.get("oe_lof_upper")),
                                                                            ("missense Z", constraint.get("mis_z"))) if v is not None))
        if hi:
            parts.append(f"ClinGen haploinsufficiency {hi} ({HI_LABELS.get(hi, '')})")
        parts.append("loss of function as mechanism: " + {True: "yes", False: "no", None: "unclear"}[mechanism] + f" ({why})")
        parts += notes
        links = [f"https://gnomad.broadinstitute.org/gene/{gene_id}?dataset=gnomad_r4"] if gene_id else []
        links.append(f"https://search.clinicalgenome.org/kb/genes/{hgnc}" if hgnc else "https://search.clinicalgenome.org")
        if g2p:
            links.append(f"https://www.ebi.ac.uk/gene2phenotype/search?query={gene}")
        data = {"gene": gene, "diseases": diseases[:15], "constraint": constraint, "haploinsufficiency": hi or None,
                "triplosensitivity": ts or None, "lof_mechanism": mechanism, "lof_why": why, "lof_source": source,
                "g2p": g2p, "clinvar_lof": clinvar_lof, "moi": mois}
        return self.ok(self.evidence(f"{gene}: " + "; ".join(parts) + ".", data, links, scores, views))

    @staticmethod
    async def _constraint(http: httpx.AsyncClient, gene_id: Optional[str]) -> Optional[Dict[str, Any]]:
        if not gene_id:
            return None
        r = await http.post(GNOMAD_API, json={"query": CONSTRAINT_QUERY, "variables": {"geneId": gene_id.split(".")[0]}})
        r.raise_for_status()
        return (((r.json().get("data") or {}).get("gene") or {}).get("gnomad_constraint")) or None

    @staticmethod
    async def _validity(http: httpx.AsyncClient, gene: str) -> List[Dict[str, str]]:
        async def fetch():
            r = await http.get(CLINGEN_VALIDITY, timeout=60)
            r.raise_for_status()
            return parse_validity_csv(r.text)

        rows = await _cached("validity", fetch)
        return [r for r in rows if pick(r, "GENE SYMBOL").upper() == gene.upper()]

    @staticmethod
    async def _dosage(http: httpx.AsyncClient, gene: str) -> Optional[Dict[str, str]]:
        async def fetch():
            r = await http.get(CLINGEN_DOSAGE, timeout=60)
            r.raise_for_status()
            return parse_dosage_tsv(r.text)

        rows = await _cached("dosage", fetch)
        return next((r for r in rows if pick(r, "Gene Symbol").upper() == gene.upper()), None)

    @staticmethod
    async def _g2p(http: httpx.AsyncClient, gene: str) -> List[Dict[str, str]]:
        async def fetch():
            r = await http.get(G2P_DOWNLOAD, timeout=SOURCE_TIMEOUT, follow_redirects=True)
            r.raise_for_status()
            content = r.content
            if content[:2] == b"\x1f\x8b":
                import gzip
                content = gzip.decompress(content)
            text = content.decode("utf-8", "replace")
            return [{(k or "").strip().lower(): (v or "").strip() for k, v in row.items()}
                    for row in csv.DictReader(io.StringIO(text))]

        rows = await _cached("g2p", fetch)
        return [r for r in rows if pick(r, "gene symbol").upper() == gene.upper()]

    @staticmethod
    async def _clinvar_lof(http: httpx.AsyncClient, gene: str) -> int:
        """Distinct ClinVar P/LP nonsense or frameshift variants in the gene with at least 1 star (first 200 hits)."""
        from .clinvar import review_stars

        term = f'{gene}[gene] AND ("clinsig pathogenic"[Properties] OR "clinsig likely pathogenic"[Properties])'
        found = (await eutil(http, "esearch", db="clinvar", term=term, retmax=200, retmode="json")).json()
        ids = found.get("esearchresult", {}).get("idlist", [])
        if not ids:
            return 0
        docs = (await eutil(http, "esummary", db="clinvar", id=",".join(ids), retmode="json")).json().get("result", {})
        count = 0
        for uid in docs.get("uids", []):
            doc = docs.get(uid) or {}
            germline = doc.get("germline_classification") or doc.get("clinical_significance") or {}
            cls = (germline.get("description") or "").lower()
            if "pathogenic" not in cls or "conflicting" in cls or "benign" in cls or review_stars(germline.get("review_status")) < 1:
                continue
            consequences = " ".join(doc.get("molecular_consequence_list") or []).lower()
            if lof_title(doc.get("title", "")) or "nonsense" in consequences or "frameshift" in consequences:
                count += 1
        return count

    @staticmethod
    async def _monarch(http: httpx.AsyncClient, hgnc: Optional[str]) -> List[Dict[str, Any]]:
        if not hgnc:
            return []
        r = await http.get(MONARCH_ASSOCIATIONS, params={"subject": hgnc, "category": "biolink:CausalGeneToDiseaseAssociation",
                                                          "limit": 50})
        r.raise_for_status()
        out = []
        for item in r.json().get("items") or []:
            source = (item.get("primary_knowledge_source") or "").replace("infores:", "")
            out.append({"disease": item.get("object_label") or item.get("object"), "id": item.get("object"),
                        "source": {"omim": "OMIM", "orphanet": "Orphanet", "clingen": "ClinGen (Monarch)"}.get(source, source or "Monarch")})
        return out
