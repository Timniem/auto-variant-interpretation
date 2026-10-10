"""Literature search in PubMed via NCBI Entrez E-utilities."""

import re
import xml.etree.ElementTree as ET
from typing import Any, Dict, List

import httpx

from ._ncbi import eutil
from .base import CaseContext, Score, Skill, SkillResult

ABSTRACT_CHARS = 700


def _variant_terms(ctx: CaseContext) -> List[str]:
    a = ctx.annotations
    terms = []
    for key in ("hgvsc", "hgvsp"):
        if a.get(key):
            notation = a[key].split(":", 1)[-1]
            terms.append(f'"{notation}"')
            if key == "hgvsp":  # papers often use the bare protein change, e.g. Glu23ValfsTer17
                terms.append(f'"{notation.removeprefix("p.")}"')
    terms += a.get("rsids", [])[:3]
    return terms


def default_query(ctx: CaseContext) -> str:
    gene = ctx.annotations.get("gene")
    variant_terms = _variant_terms(ctx)
    if gene and variant_terms:
        return f'{gene}[tiab] AND ({" OR ".join(variant_terms)})'
    if variant_terms:
        return " OR ".join(variant_terms)
    return f"{gene}[tiab] AND variant[tiab]" if gene else ""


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
    source_name = "PubMed"
    source_version = "PubMed (live E-utilities search)"
    description = (
        "Search PubMed (NCBI Entrez) for papers about this variant and return titles, years and the "
        "start of each abstract. Without a query it searches the gene plus the variant's HGVS and rsIDs. "
        "Pass `query` (PubMed syntax) to search something else, e.g. the gene and a phenotype."
    )
    parameters = {
        "type": "object",
        "properties": {
            "query": {"type": "string", "description": "Optional PubMed query. Leave empty to search for this variant."},
            "max_results": {"type": "integer", "description": "1-10, default 5."},
        },
        "additionalProperties": False,
    }
    optional_secrets = ["NCBI_API_KEY", "NCBI_EMAIL"]

    async def run(self, ctx: CaseContext, http: httpx.AsyncClient, query: str = "", max_results: int = 5, **_: Any) -> SkillResult:
        query = (query or "").strip() or default_query(ctx)
        if not query:
            return self.ok(self.evidence("No gene or HGVS known yet to search with; run ensembl_vep first or pass a query."))
        max_results = max(1, min(int(max_results or 5), 10))
        search = (await eutil(http, "esearch", db="pubmed", term=query, retmax=max_results, sort="relevance", retmode="json")).json()
        result = search.get("esearchresult", {})
        pmids = result.get("idlist", [])
        count = result.get("count", "0")
        if not pmids:
            return self.ok(self.evidence(f"PubMed: no papers for {query}", {"query": query, "count": 0}))
        fetched = await eutil(http, "efetch", db="pubmed", id=",".join(pmids), retmode="xml", rettype="abstract")
        evidence = [self.evidence(f"PubMed: {count} paper(s) for {query}; top {len(pmids)} below.", {"query": query, "count": int(count)},
                                  scores=[Score(tool="PubMed", name="papers found", value=int(count), display=str(count))])]
        for art in _parse_articles(fetched.text):
            evidence.append(self.evidence(
                f"PMID {art['pmid']} ({art['year']}, {art['journal']}): {art['title']} {art['abstract']}",
                art, [f"https://pubmed.ncbi.nlm.nih.gov/{art['pmid']}/"]))
        return self.ok(*evidence)
