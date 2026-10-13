"""ClinVar copy-number records that overlap a CNV, via NCBI E-utilities.

ClinVar CNVs rarely share breakpoints with the query, so records are ranked by
reciprocal overlap and grouped by how they sit against it (inside it, containing
it, partly overlapping). The best same-type match is shown next to the rules'
class, like the exact-match call for small variants; it is not counted as
evidence (ClinGen retired PP5/BP6-style reliance on submitters' verdicts).
"""

from typing import Any, Dict, List, Optional

import httpx

from normalization.sv import is_cnv

from ._cnv import bp, reciprocal, relation
from ._ncbi import eutil
from ._versions import clinvar_release
from .base import CaseContext, Score, Skill, SkillError, SkillResult, View
from .clinvar import clinvar_score, review_stars

TYPES = {"DEL": ["copy number loss", "Deletion"], "DUP": ["copy number gain", "Duplication"]}
MIN_LENGTH = 1000  # ClinVar "Deletion"/"Duplication" records shorter than this are sequence variants
LOOKBACK = 5_000_000  # records may start this far before the CNV and still contain it
SIMILAR = 0.5  # reciprocal overlap for a "similar" record
CALL = 0.8  # reciprocal overlap for the record shown next to the class


def parse_records(result: Dict[str, Any], build: str) -> List[Dict[str, Any]]:
    """esummary records -> {id, accession, title, type, chrom, start, end, classification, review_status}."""
    out = []
    assembly = "GRCh38" if build == "GRCh38" else "GRCh37"
    for uid in result.get("uids", []):
        doc = result.get(uid, {})
        germline = doc.get("germline_classification") or doc.get("clinical_significance") or {}
        for vs in doc.get("variation_set") or []:
            vtype = (vs.get("variant_type") or doc.get("obj_type") or "").lower()
            loc = next((l for l in vs.get("variation_loc") or []
                        if l.get("assembly_name", "").startswith(assembly) and (l.get("status") or "current") == "current"), None)
            if not loc or not str(loc.get("start", "")).isdigit() or not str(loc.get("stop", "")).isdigit():
                continue
            if "loss" in vtype or vtype == "deletion":
                kind = "DEL"
            elif "gain" in vtype or vtype in ("duplication", "tandem duplication"):
                kind = "DUP"
            else:
                continue
            out.append({
                "id": uid, "accession": doc.get("accession"), "title": doc.get("title"), "type": kind,
                "variant_type": vs.get("variant_type"), "chrom": str(loc.get("chr")),
                "start": int(loc["start"]), "end": int(loc["stop"]),
                "classification": germline.get("description"), "review_status": germline.get("review_status"),
                "conditions": [t.get("trait_name") for t in germline.get("trait_set", [])][:3],
            })
            break
    return out


def _bucket(cls: Optional[str]) -> str:
    c = (cls or "").lower()
    if "conflicting" in c:
        return "conflicting"
    if "pathogenic" in c:
        return "pathogenic"
    if "benign" in c:
        return "benign"
    return "uncertain"


def summarize(start: int, end: int, sv_type: str, records: List[Dict[str, Any]]) -> Dict[str, Any]:
    same = []
    for r in records:
        if r["type"] != sv_type or r["end"] - r["start"] + 1 < MIN_LENGTH:
            continue
        rel = relation(start, end, r["start"], r["end"])
        if rel is None:
            continue
        same.append({**r, "relation": rel, "reciprocal_overlap": round(reciprocal(start, end, r["start"], r["end"]), 3),
                     "stars": review_stars(r.get("review_status")), "call": _bucket(r.get("classification"))})
    same.sort(key=lambda r: (r["reciprocal_overlap"], r["stars"]), reverse=True)
    similar = [r for r in same if r["reciprocal_overlap"] >= SIMILAR]
    counts: Dict[str, int] = {}
    for r in similar:
        counts[r["call"]] = counts.get(r["call"], 0) + 1
    close = [r for r in same if r["reciprocal_overlap"] >= CALL]
    best = max(close, key=lambda r: (r["stars"], r["reciprocal_overlap"]), default=None)
    return {
        "records": same[:60],
        "similar_counts": counts,
        "benign_containing": [r for r in same if r["relation"] == "contains" and r["call"] == "benign"][:10],
        "pathogenic_contained": [r for r in same if r["relation"] == "contained" and r["call"] == "pathogenic"][:10],
        "best": best,
    }


class ClinVarCnv(Skill):
    name = "clinvar_cnv"
    source_name = "ClinVar"
    description = (
        "ClinVar copy-number losses or gains that overlap a CNV, ranked by reciprocal overlap, with their "
        "classifications: similar submitted CNVs, benign CNVs that contain it, pathogenic CNVs inside it."
    )
    applies_to = ["cnv"]
    prefetchable = True
    timeout = 60.0

    async def data_version(self, ctx: CaseContext, http: httpx.AsyncClient) -> Optional[str]:
        return await clinvar_release(http)

    async def run(self, ctx: CaseContext, http: httpx.AsyncClient, **args: Any) -> SkillResult:
        v = ctx.variant
        if not is_cnv(v):
            raise SkillError("only for CNVs")
        field = "chrpos38" if v.build == "GRCh38" else "chrpos37"
        lo = max(1, v.pos - min(LOOKBACK, max(v.length, 1_000_000)))
        types = " OR ".join(f'"{t}"[Type of variation]' for t in TYPES[v.sv_type])
        term = f"{v.chrom}[chr] AND {lo}:{v.end}[{field}] AND ({types})"
        found = (await eutil(http, "esearch", db="clinvar", term=term, retmax=400, retmode="json")).json()
        ids = found.get("esearchresult", {}).get("idlist", [])
        records: List[Dict[str, Any]] = []
        for i in range(0, len(ids), 200):
            summary = (await eutil(http, "esummary", db="clinvar", id=",".join(ids[i:i + 200]), retmode="json")).json()
            records += parse_records(summary.get("result", {}), v.build)
        s = summarize(v.pos, v.end, v.sv_type, records)

        kind = "losses" if v.sv_type == "DEL" else "gains"
        if not s["records"]:
            text = f"No ClinVar copy-number {kind} overlap this {bp(v.length)} {v.cnv}."
        else:
            counts = ", ".join(f"{n} {c}" for c, n in sorted(s["similar_counts"].items())) or "none"
            text = (f"{len(s['records'])} ClinVar copy-number {kind} overlap the CNV; with at least {SIMILAR:.0%} reciprocal "
                    f"overlap: {counts}.")
            if s["best"]:
                b = s["best"]
                text += (f" Closest well-matched record {b['accession']} ({b['reciprocal_overlap']:.0%} overlap): "
                         f"{b['classification']} ({b['review_status']}).")
            if s["benign_containing"]:
                text += f" {len(s['benign_containing'])} benign record(s) contain the whole CNV."
            if s["pathogenic_contained"]:
                text += f" {len(s['pathogenic_contained'])} pathogenic record(s) lie inside it."
        scores = [clinvar_score(s["best"])] if s["best"] else []
        rows = [[r["accession"], r.get("variant_type"), f"{r['start']:,}-{r['end']:,}", r["classification"],
                 "★" * r["stars"] or "–", f"{r['reciprocal_overlap']:.0%}",
                 {"contained": "inside CNV", "contains": "contains CNV", "partial": "partial"}[r["relation"]]]
                for r in s["records"][:40]]
        view = View(kind="table", title=f"ClinVar copy-number {kind} overlapping the CNV",
                    data={"columns": ["Accession", "Type", "Position", "Classification", "Review", "Reciprocal overlap", "Overlap"],
                          "rows": rows})
        links = ([f"https://www.ncbi.nlm.nih.gov/clinvar/variation/{s['best']['id']}/"] if s["best"] else []) + \
            [f"https://www.ncbi.nlm.nih.gov/clinvar/?term={v.chrom}%5Bchr%5D+AND+{v.pos}%3A{v.end}%5B{field}%5D"]
        return self.ok(self.evidence(text, s, links, scores, [view]))
