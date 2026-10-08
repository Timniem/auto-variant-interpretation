"""Existing classifications from ClinVar, via NCBI E-utilities."""

from typing import Any, Dict, List, Optional

import httpx

from ._ncbi import eutil
from .base import CaseContext, Score, Skill, SkillResult


def _to_spdi(pos: int, ref: str, alt: str) -> tuple:
    """VCF-style allele to (0-based position, deleted, inserted), trimmed."""
    i = 0
    while i < min(len(ref), len(alt)) and ref[i] == alt[i]:
        i += 1
    return pos - 1 + i, ref[i:], alt[i:]


def _classification(doc: Dict[str, Any]) -> Dict[str, Optional[str]]:
    germline = doc.get("germline_classification") or doc.get("clinical_significance") or {}
    return {
        "classification": germline.get("description"),
        "review_status": germline.get("review_status"),
        "last_evaluated": germline.get("last_evaluated"),
    }


def review_stars(status: str) -> int:
    """ClinVar review status as gold stars (0-4)."""
    status = (status or "").lower()
    if "practice guideline" in status:
        return 4
    if "expert panel" in status:
        return 3
    if "multiple submitters" in status and "conflicting" not in status:
        return 2
    if "criteria provided" in status:
        return 1
    return 0


def clinvar_score(record: Dict[str, Any]) -> Score:
    cls = (record.get("classification") or "").lower()
    stars = review_stars(record.get("review_status"))
    if "conflicting" in cls:
        direction = "neutral"
    elif "pathogenic" in cls:
        direction = "pathogenic"
    elif "benign" in cls:
        direction = "benign"
    else:
        direction = "neutral"
    return Score(tool="ClinVar", name="classification", value=record.get("classification"),
                 display=f"{record.get('classification')} ({'★' * stars or 'no stars'})",
                 direction=direction, threshold="review status stars: 0 none … 4 practice guideline")


class ClinVar(Skill):
    name = "clinvar"
    description = (
        "Look up ClinVar for submitted classifications of this exact variant (pathogenic, benign, "
        "uncertain), the review status and the conditions. Also lists other ClinVar variants at the "
        "same position, which can support ACMG PS1/PM5 for missense changes."
    )
    optional_secrets = ["NCBI_API_KEY", "NCBI_EMAIL"]
    prefetchable = True

    async def run(self, ctx: CaseContext, http: httpx.AsyncClient, **args: Any) -> SkillResult:
        v = ctx.variant
        term = f"{v.chrom}[chr] AND {v.pos}[chrpos38]" if v.build == "GRCh38" else f"{v.chrom}[chr] AND {v.pos}[chrpos37]"
        ids = await self._search(http, term)
        if not ids and ctx.annotations.get("rsids"):
            ids = await self._search(http, " OR ".join(ctx.annotations["rsids"][:3]))
        if not ids:
            return self.ok(self.evidence("Not in ClinVar.", {"found": False}))

        summary = (await eutil(http, "esummary", db="clinvar", id=",".join(ids[:20]), retmode="json")).json()
        result = summary.get("result", {})
        target = _to_spdi(v.pos, v.ref, v.alt)
        exact: List[Dict[str, Any]] = []
        nearby: List[Dict[str, Any]] = []
        for uid in result.get("uids", []):
            doc = result.get(uid, {})
            record = {
                "id": uid,
                "accession": doc.get("accession"),
                "title": doc.get("title"),
                "conditions": [t.get("trait_name") for t in (doc.get("germline_classification") or {}).get("trait_set", [])][:5],
                **_classification(doc),
            }
            spdis = [vs.get("canonical_spdi") for vs in doc.get("variation_set", []) if vs.get("canonical_spdi")]
            parsed = []
            for spdi in spdis:
                parts = spdi.split(":")
                if len(parts) == 4 and parts[1].isdigit():
                    parsed.append((int(parts[1]), parts[2], parts[3]))
            (exact if target in parsed else nearby).append(record)

        evidence = []
        for r in exact:
            evidence.append(self.evidence(
                f"ClinVar {r['accession']}: {r['classification']} ({r['review_status']})"
                + (f" for {', '.join(c for c in r['conditions'] if c)}" if r["conditions"] else ""),
                {**r, "match": "exact"},
                [f"https://www.ncbi.nlm.nih.gov/clinvar/variation/{r['id']}/"],
                [clinvar_score(r)]))
        if nearby:
            listed = "; ".join(f"{r['title']}: {r['classification']}" for r in nearby[:5])
            evidence.append(self.evidence(
                f"Other ClinVar variants at this position: {listed}",
                {"match": "position", "records": nearby[:10]}))
        if not exact:
            evidence.insert(0, self.evidence("This exact variant is not in ClinVar.", {"found": False}))
        return self.ok(*evidence)

    async def _search(self, http: httpx.AsyncClient, term: str) -> List[str]:
        data = (await eutil(http, "esearch", db="clinvar", term=term, retmax=20, retmode="json")).json()
        return data.get("esearchresult", {}).get("idlist", [])
