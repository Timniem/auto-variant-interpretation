"""Genes with known pseudogenes or near-identical paralogs, where short-read NGS is unreliable.

Reads from the gene and its copy look alike, so they can map to the wrong one: variants can be called that are
really in the pseudogene (or converted from it), and real ones can be missed; copy numbers are mixed up too.
The variant card warns about such genes, names the copies and asks for orthogonal confirmation.

Two sources:
- CURATED: genes known to cause trouble in diagnostics (e.g. PMS2/PMS2CL, CYP21A2/CYP21A1P, SMN1/SMN2,
  GBA1/GBAP1), with the region the copies share where it is well known. Works offline and for stored results.
- HGNC: other genes, looked up when a variant is annotated. HGNC names an unprocessed or processed pseudogene of a
  gene after it with P and a number (GBAP1, SDHAP1), so a search for approved pseudogenes named GENE + P + digits
  finds them. Requests go through the polite transport (User-Agent, HGNC's 10 per second, on-disk cache), and
  answers are kept in memory for the process as well. A failed lookup only means the curated list is used.

CNVs and SVs are checked against every gene they overlap (and against the pseudogenes themselves, so a deletion of
PMS2CL warns about PMS2).
"""

import asyncio
import logging
import re
from typing import Any, Dict, Iterable, List, Optional

import httpx

log = logging.getLogger(__name__)

HGNC_SEARCH = "https://rest.genenames.org/search/symbol:{gene}P*+AND+locus_group:pseudogene"
MAX_LOOKUPS = 30  # genes asked of HGNC per variant (a large CNV can overlap hundreds; the curated list covers all)
WHY = ("Reads from the gene and its pseudogene or paralog can map to the wrong copy, so short-read NGS can call "
       "false variants (or gene conversions) and miss real ones, and copy-number calls are unreliable in the shared "
       "region. Confirm with an orthogonal, copy-specific method, such as long-range PCR with Sanger sequencing, "
       "MLPA or long-read sequencing.")

# gene: (copies, what they share). Copies are pseudogenes unless marked as a paralog.
CURATED: Dict[str, tuple] = {
    "PMS2": (["PMS2CL", "PMS2P1-P7"], "PMS2CL is near-identical to exons 9 and 11 to 15"),
    "CYP21A2": (["CYP21A1P"], "about 98% identical; gene conversion from CYP21A1P causes most pathogenic alleles"),
    "SMN1": (["SMN2 (paralog)"], "nearly identical; exons 7 and 8 differ by a few bases (c.840C>T)"),
    "SMN2": (["SMN1 (paralog)"], "nearly identical; exons 7 and 8 differ by a few bases (c.840C>T)"),
    "GBA1": (["GBAP1"], "about 96% exonic identity; recombinant alleles (e.g. RecNciI) come from GBAP1"),
    "NCF1": (["NCF1B", "NCF1C"], "near-identical; the GT deletion in exon 2 is shared with the pseudogenes"),
    "HBA1": (["HBA2 (paralog)"], "HBA1 and HBA2 are near-identical duplicated genes"),
    "HBA2": (["HBA1 (paralog)"], "HBA1 and HBA2 are near-identical duplicated genes"),
    "STRC": (["STRCP1"], "near-identical over most of the gene, including the coding exons"),
    "CHEK2": (["CHEK2P2 and other partial copies"], "exons 10 to 14 are duplicated elsewhere in the genome"),
    "PKD1": (["PKD1P1-P6"], "exons 1 to 33 are duplicated on chromosome 16 (about 98% identical)"),
    "IKBKG": (["IKBKGP1"], "exons 3 to 10 are duplicated in an inverted copy"),
    "SBDS": (["SBDSP1"], "most pathogenic alleles arise by gene conversion from SBDSP1"),
    "CFC1": (["CFC1B (paralog)"], "near-identical duplicated gene"),
    "PTEN": (["PTENP1"], "processed pseudogene of the coding sequence"),
    "SDHA": (["SDHAP1", "SDHAP2", "SDHAP3"], "partial copies of the gene"),
    "VWF": (["VWFP1"], "exons 23 to 34 are duplicated on chromosome 22"),
    "CYP2D6": (["CYP2D7", "CYP2D8P"], "hybrid CYP2D6/CYP2D7 alleles are common"),
    "OTOA": (["OTOAP1"], "exons 20 to 28 are duplicated"),
    "HYDIN": (["HYDIN2 (paralog)"], "a large duplicated copy on chromosome 1"),
    "RHD": (["RHCE (paralog)"], "about 94% identical; hybrid RHD-CE-D alleles are common"),
    "CYP11B1": (["CYP11B2 (paralog)"], "about 95% identical; chimeric genes cause glucocorticoid-remediable aldosteronism"),
}
ALIASES = {"GBA": "GBA1"}  # older symbols that annotations may still use
# A pseudogene's own symbol, to its gene (a CNV deleting PMS2CL is a PMS2 problem too).
PSEUDO_OF = {"PMS2CL": "PMS2", "CYP21A1P": "CYP21A2", "GBAP1": "GBA1", "NCF1B": "NCF1", "NCF1C": "NCF1",
             "STRCP1": "STRC", "PKD1P1": "PKD1", "PKD1P2": "PKD1", "PKD1P3": "PKD1", "PKD1P4": "PKD1",
             "PKD1P5": "PKD1", "PKD1P6": "PKD1", "IKBKGP1": "IKBKG", "SBDSP1": "SBDS", "PTENP1": "PTEN",
             "VWFP1": "VWF", "OTOAP1": "OTOA"}

_hgnc: Dict[str, List[str]] = {}  # gene: HGNC pseudogene symbols, for this process
_locks: Dict[str, asyncio.Lock] = {}


def genes_of(result: Dict[str, Any]) -> List[str]:
    """Every gene the variant touches: a CNV's overlapped genes (any biotype), an SV's cut genes, else its gene."""
    ann = result.get("annotations") or {}
    if ann.get("cnv_genes"):
        genes = [g.get("symbol") for g in ann["cnv_genes"]]
    elif ann.get("sv_breakpoints"):
        genes = [g.get("symbol") for p in ann["sv_breakpoints"] for g in p.get("genes") or []]
    else:
        genes = [ann.get("gene")]
    return list(dict.fromkeys(g for g in genes if g))


def _structural(result: Dict[str, Any]) -> bool:
    ann = result.get("annotations") or {}
    return bool(ann.get("cnv_genes") or ann.get("sv_breakpoints"))


def known(genes: Iterable[str], hgnc: Optional[Dict[str, List[str]]] = None) -> List[Dict[str, Any]]:
    """The warnings for these genes: curated ones first, then HGNC's (when looked up)."""
    out: Dict[str, Dict[str, Any]] = {}
    for g in genes:
        gene = PSEUDO_OF.get(g) or ALIASES.get(g, g)
        if gene in CURATED and gene not in out:
            copies, region = CURATED[gene]
            out[gene] = {"gene": gene, "pseudogenes": copies, "region": region, "source": "curated"}
        elif hgnc and hgnc.get(gene) and gene not in out:
            out[gene] = {"gene": gene, "pseudogenes": hgnc[gene], "region": "", "source": "HGNC"}
    return list(out.values())


def warning(result: Dict[str, Any], hgnc: Optional[Dict[str, List[str]]] = None) -> Optional[Dict[str, Any]]:
    hits = known(genes_of(result), hgnc)
    if not hits:
        return None
    return {"genes": hits, "why": WHY, "structural": _structural(result)}


async def _hgnc_lookup(gene: str, http: httpx.AsyncClient) -> List[str]:
    if gene in _hgnc:
        return _hgnc[gene]
    async with _locks.setdefault(gene, asyncio.Lock()):
        if gene in _hgnc:
            return _hgnc[gene]
        r = await http.get(HGNC_SEARCH.format(gene=gene), headers={"Accept": "application/json"})
        r.raise_for_status()
        pattern = re.compile(rf"^{re.escape(gene)}P\d+$")
        found = sorted((d["symbol"] for d in r.json().get("response", {}).get("docs", []) if pattern.match(d.get("symbol", ""))),
                       key=lambda s: int(s[len(gene) + 1:]))
        _hgnc[gene] = found
        return found


async def lookup(result: Dict[str, Any], http: Optional[httpx.AsyncClient] = None) -> Optional[Dict[str, Any]]:
    """The warning for a freshly annotated result, with HGNC asked about genes the curated list lacks."""
    genes = [g for g in genes_of(result) if (PSEUDO_OF.get(g) or ALIASES.get(g, g)) not in CURATED]
    # Pseudogenes and other non-coding loci a CNV overlaps have no pseudogenes of their own worth asking about.
    coding = {g.get("symbol") for g in (result.get("annotations") or {}).get("cnv_genes") or [] if g.get("biotype") == "protein_coding"}
    if coding:
        genes = [g for g in genes if g in coding]
    hgnc: Dict[str, List[str]] = {}
    if genes:
        owns = http is None
        if owns:
            from skills._retry import RetryTransport
            http = httpx.AsyncClient(timeout=15.0, transport=RetryTransport())
        try:
            found = await asyncio.gather(*(_hgnc_lookup(g, http) for g in genes[:MAX_LOOKUPS]), return_exceptions=True)
            for g, f in zip(genes, found):
                if isinstance(f, Exception):
                    log.info("HGNC pseudogene lookup for %s failed: %s", g, f)
                elif f:
                    hgnc[g] = f
        finally:
            if owns:
                await http.aclose()
    return warning(result, hgnc)


def ensure(result: Dict[str, Any]) -> Dict[str, Any]:
    """A result with its pseudogene warning: results annotated before the check get the curated list's."""
    if not result or "pseudogenes" in result or not result.get("variant"):
        return result
    return {**result, "pseudogenes": warning(result)}
