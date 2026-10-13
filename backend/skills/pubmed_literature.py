"""Literature search in PubMed via NCBI Entrez E-utilities."""

import re
import urllib.parse
import xml.etree.ElementTree as ET
from typing import Any, Dict, List, Optional, Tuple

import httpx

from ._ncbi import eutil
from .base import CaseContext, Score, Skill, SkillResult

ABSTRACT_CHARS = 700


LITVAR = "https://www.ncbi.nlm.nih.gov/research/litvar2-api"
_MISSENSE = re.compile(r"^p\.\(?([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2})\)?$")
MAX_PAPERS = 20


def _variant_terms(ctx: CaseContext) -> List[str]:
    """The variant's notations for the LitVar2 lookup: rsIDs first, then c. HGVS and the protein change."""
    a = ctx.annotations
    terms: List[str] = list(a.get("rsids", [])[:3])
    if a.get("hgvsc"):
        terms.append(a["hgvsc"].split(":", 1)[-1])
    if a.get("hgvsp"):
        terms.append(a["hgvsp"].split(":", 1)[-1])
    return list(dict.fromkeys(t for t in terms if t))


def pubmed_link(term: str) -> str:
    return "https://pubmed.ncbi.nlm.nih.gov/?" + urllib.parse.urlencode({"term": term})


def pmid_link(pmids: List[str]) -> str:
    return pubmed_link(" OR ".join(f"{p}[pmid]" for p in pmids[:200]))


async def litvar_pmids(http: httpx.AsyncClient, gene: Optional[str], terms: List[str]) -> Tuple[Optional[str], List[str], List[str]]:
    """PMIDs that LitVar2 (NCBI's text-mined variant index, which reads every notation and full texts) links to
    this variant: (LitVar2 variant id, PMIDs newest first, lookups tried). By rsID, else by gene plus HGVS."""
    rsids = [t for t in terms if t.startswith("rs")]
    lookups = rsids[:1] + ([f"{gene} {t}" for t in terms if not t.startswith("rs")][:2] if gene else [])
    for text in lookups:
        r = await http.get(f"{LITVAR}/variant/autocomplete/", params={"query": text})
        if r.status_code != 200:
            continue
        hits = r.json() or []
        for hit in hits if isinstance(hits, list) else []:
            if rsids and hit.get("rsid") and hit["rsid"] != rsids[0]:
                continue
            if gene and hit.get("gene") and gene not in (hit["gene"] if isinstance(hit["gene"], list) else [hit["gene"]]):
                continue
            vid = hit.get("_id")
            if not vid:
                continue
            pubs = await http.get(f"{LITVAR}/variant/get/{urllib.parse.quote(vid, safe='')}/publications")
            if pubs.status_code != 200:
                return vid, [], lookups
            pmids = [str(p) for p in (pubs.json() or {}).get("pmids") or []]
            return vid, sorted(set(pmids), key=int, reverse=True), lookups
    return None, [], lookups


def _parse_articles(xml_text: str) -> List[Dict[str, Any]]:
    articles = []
    for node in ET.fromstring(xml_text).findall(".//PubmedArticle"):
        pmid = node.findtext(".//PMID") or ""
        title = "".join(node.find(".//ArticleTitle").itertext()) if node.find(".//ArticleTitle") is not None else ""
        abstract = " ".join("".join(a.itertext()) for a in node.findall(".//Abstract/AbstractText"))
        year = node.findtext(".//PubDate/Year") or (node.findtext(".//PubDate/MedlineDate") or "")[:4]
        journal = node.findtext(".//Journal/ISOAbbreviation") or node.findtext(".//Journal/Title") or ""
        articles.append({
            "pmid": pmid, "title": re.sub(r"\s+", " ", title).strip(), "year": year, "journal": journal,
            "abstract": re.sub(r"\s+", " ", abstract).strip()[:ABSTRACT_CHARS],
        })
    return articles


class PubmedLiterature(Skill):
    name = "pubmed_literature"
    source_name = "LitVar2"
    source_version = "LitVar2 (NCBI, live) with PubMed abstracts"
    description = (
        "Find the papers that mention this variant with NCBI's LitVar2 (text-mined from PubMed abstracts and PMC full "
        "texts, every notation of the variant) and return titles, years and the start of each abstract from PubMed."
    )
    parameters = {
        "type": "object",
        "properties": {"max_results": {"type": "integer", "description": f"1-{MAX_PAPERS}, default 10 (newest first)."}},
        "additionalProperties": False,
    }

    async def run(self, ctx: CaseContext, http: httpx.AsyncClient, max_results: int = 10, **_: Any) -> SkillResult:
        gene = ctx.annotations.get("gene")
        terms = _variant_terms(ctx)
        if not terms:
            return self.ok(self.evidence("No rsID or HGVS known yet to look the variant up with; run ensembl_vep first."))
        max_results = max(1, min(int(max_results or 10), MAX_PAPERS))
        litvar_id, litvar, lookups = await litvar_pmids(http, gene, terms)
        search = {"source": "LitVar2", "query": litvar_id or " / ".join(lookups), "count": len(litvar),
                  "link": pmid_link(litvar) if litvar else None,
                  "note": None if litvar_id else "LitVar2 does not know this variant"}
        meta = {**search, "searches": [search]}
        if not litvar:
            what = f"LitVar2 links no papers to {litvar_id}" if litvar_id else f"LitVar2 does not know this variant (looked up {', '.join(lookups)})"
            return self.ok(self.evidence(f"{what}.", meta, scores=[Score(tool="LitVar2", name="papers", value=0, display="0")]))
        pmids = litvar[:max_results]
        fetched = await eutil(http, "efetch", db="pubmed", id=",".join(pmids), retmode="xml", rettype="abstract")
        evidence = [self.evidence(f"LitVar2: {len(litvar)} paper(s) mention {litvar_id}; the newest {len(pmids)} below.", meta,
                                  [f"https://www.ncbi.nlm.nih.gov/research/litvar2/"],
                                  scores=[Score(tool="LitVar2", name="papers", value=len(litvar), display=str(len(litvar)))])]
        for art in _parse_articles(fetched.text):
            evidence.append(self.evidence(
                f"PMID {art['pmid']} ({art['year']}, {art['journal']}): {art['title']} {art['abstract']}",
                art, [f"https://pubmed.ncbi.nlm.nih.gov/{art['pmid']}/"]))
        return self.ok(*evidence)
