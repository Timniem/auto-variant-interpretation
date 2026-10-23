"""Existing classifications from ClinVar, via NCBI E-utilities."""

import re
from typing import Any, Dict, List, Optional, Set, Tuple

import httpx

from ._ncbi import eutil
from .base import CaseContext, Score, Skill, SkillResult
from ._versions import clinvar_release
from .protein_change import THREE, parse_change


FLANK_SNV = 3  # bp searched either side of a substitution: the whole codon, for PS1/PM5
FLANK_INDEL = 25  # ClinVar may place an indel in a repeat anywhere along the repeat
_HGVS_C = re.compile(r"(N[MR]_\d+)(?:\.\d+)?(?:\([^)]*\))?:(c\.[^\s(]+)")


def _minimal(pos0: int, deleted: str, inserted: str) -> Tuple[int, str, str]:
    """(0-based position, deleted, inserted) with the shared suffix, then prefix, removed.

    Suffix first, so an indel in a repeat ends up at its leftmost position. ClinVar's
    canonical SPDI spells such an indel out over the whole repeat (e.g. CC>C); the
    normalised input is left-aligned, so both meet in the same minimal form.
    """
    while deleted and inserted and deleted[-1] == inserted[-1]:
        deleted, inserted = deleted[:-1], inserted[:-1]
    i = 0
    while i < min(len(deleted), len(inserted)) and deleted[i] == inserted[i]:
        i += 1
    return pos0 + i, deleted[i:], inserted[i:]


def _to_spdi(pos: int, ref: str, alt: str) -> tuple:
    """VCF-style allele to minimal (0-based position, deleted, inserted)."""
    return _minimal(pos - 1, ref, alt)


def _protein(title: str) -> Optional[Tuple[str, int, str]]:
    """("T", 1667, "I") from a ClinVar title ending in "(p.Thr1667Ile)"; None if not a missense."""
    m = re.search(r"\(p\.([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2})\)", title or "")
    if not m or m.group(1) not in THREE or m.group(3) not in THREE or m.group(1) == m.group(3):
        return None
    return THREE[m.group(1)], int(m.group(2)), THREE[m.group(3)]


def _missense(annotations: Dict[str, Any]) -> Optional[Tuple[str, int, str]]:
    if "missense_variant" not in (annotations.get("consequence") or []):
        return None
    try:
        return parse_change(annotations)
    except Exception:
        return None


def _mane_missense(annotations: Dict[str, Any], missense: Optional[Tuple[str, int, str]]) -> Optional[Tuple[str, int, str]]:
    """The same change numbered along the MANE Select protein, when the interpretation is on another transcript
    whose numbering differs. ClinVar titles name the residue along ClinVar's own (usually MANE Select) transcript."""
    hgvsp = ((annotations.get("mane") or {}).get("hgvsp") or "").split(":")[-1]
    mane = _protein(f"({hgvsp.strip('()')})") if missense and hgvsp else None
    return mane if mane and mane != missense and (mane[0], mane[2]) == (missense[0], missense[2]) else None


def _hgvs_c(text: str) -> Optional[Tuple[str, str]]:
    """("NM_007294", "c.5560del") from "NM_007294.4(BRCA1):c.5560del (p.Glu1854fs)"; version ignored."""
    m = _HGVS_C.search(text or "")
    return (m.group(1), m.group(2)) if m else None


def _classification(doc: Dict[str, Any]) -> Dict[str, Optional[str]]:
    germline = doc.get("germline_classification") or doc.get("clinical_significance") or {}
    return {
        "classification": germline.get("description"),
        "review_status": germline.get("review_status"),
        "last_evaluated": germline.get("last_evaluated"),
    }


def _plp(record: Dict[str, Any]) -> bool:
    cls = (record.get("classification") or "").lower()
    return "pathogenic" in cls and "conflicting" not in cls and "benign" not in cls


def review_stars(status: str) -> int:
    """ClinVar review status as gold stars (0-4)."""
    status = (status or "").lower()
    if "no assertion" in status or "no classification" in status:
        return 0  # "no assertion criteria provided" also contains "criteria provided"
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
    source_name = "ClinVar"
    source_version = None
    description = (
        "Look up ClinVar for submitted classifications of this exact variant (pathogenic, benign, "
        "uncertain), the review status and the conditions. Also lists other ClinVar variants at the "
        "same position, which can support ACMG PS1/PM5 for missense changes."
    )
    prefetchable = True

    async def data_version(self, ctx: CaseContext, http: httpx.AsyncClient) -> Optional[str]:
        return await clinvar_release(http)

    async def run(self, ctx: CaseContext, http: httpx.AsyncClient, **args: Any) -> SkillResult:
        v = ctx.variant
        snv = len(v.ref) == len(v.alt) == 1
        flank = FLANK_SNV if snv else FLANK_INDEL
        field = "chrpos38" if v.build == "GRCh38" else "chrpos37"
        start, end = max(1, v.pos - flank), v.pos + len(v.ref) + flank
        ids = await self._search(http, f"{v.chrom}[chr] AND {start}:{end}[{field}]", 100)
        # The variant's own names: HGVS as typed or from VEP (RefSeq), and dbSNP ids.
        names = {n for n in (_hgvs_c(v.input), _hgvs_c(ctx.annotations.get("hgvsc") or "")) if n}
        for acc, c in names:
            ids += await self._search(http, f'"{acc}"[All Fields] AND "{c}"[All Fields]', 20)
        if ctx.annotations.get("rsids"):
            ids += await self._search(http, " OR ".join(ctx.annotations["rsids"][:3]), 20)
        ids = list(dict.fromkeys(ids))
        if not ids:
            return self.ok(self.evidence("Not in ClinVar.", {"found": False}))

        summary = (await eutil(http, "esummary", db="clinvar", id=",".join(ids[:150]), retmode="json")).json()
        result = summary.get("result", {})
        target = _to_spdi(v.pos, v.ref, v.alt)
        span: Set[int] = set(range(target[0], target[0] + max(1, len(target[1]))))
        exact: List[Dict[str, Any]] = []
        nearby: List[Dict[str, Any]] = []
        codon: List[Dict[str, Any]] = []  # other variants changing the same residue (PS1/PM5)
        missense = _missense(ctx.annotations) if snv else None
        mane_missense = _mane_missense(ctx.annotations, missense)
        changes = [c for c in (missense, mane_missense) if c]  # either numbering matches a ClinVar title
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
                    parsed.append(_minimal(int(parts[1]), parts[2], parts[3]))
            if target in parsed or (names and _hgvs_c(doc.get("title") or "") in names):
                exact.append(record)
                continue
            # Same residue (PS1/PM5) is judged on the protein change, also for another base at this very position:
            # e.g. GAT>GAA and GAT>GAG are both p.Asp>Glu, the typical PS1 case.
            protein = _protein(record["title"]) if missense else None
            if protein and any(protein[:2] == c[:2] for c in changes):
                codon.append(record)
            if any(p[0] in span for p in parsed):
                nearby.append(record)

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
        if codon:
            plp = [r for r in codon if _plp(r)]
            same = [r for r in plp if _protein(r["title"]) in changes]
            other = [r for r in plp if _protein(r["title"]) not in changes]
            listed = "; ".join(f"{r['title']}: {r['classification']}" for r in codon[:5])
            residue = f"residue {missense[1]}" + (f" (residue {mane_missense[1]} of the MANE Select protein, the numbering "
                                                  "ClinVar uses)" if mane_missense else "")
            evidence.append(self.evidence(
                f"Other ClinVar variants changing {residue}: {listed}",
                {"match": "residue", "records": codon[:10], "same_change_plp": same, "other_change_plp": other}))
        if not exact:
            evidence.insert(0, self.evidence("This exact variant is not in ClinVar.", {"found": False}))
        return self.ok(*evidence)

    async def _search(self, http: httpx.AsyncClient, term: str, retmax: int = 20) -> List[str]:
        data = (await eutil(http, "esearch", db="clinvar", term=term, retmax=retmax, retmode="json")).json()
        return data.get("esearchresult", {}).get("idlist", [])
