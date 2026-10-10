"""Lab-measured effect of the variant from multiplexed assays (MaveDB).

Multiplexed assays of variant effect (MAVEs: deep mutational scans, saturation
genome editing) measure thousands of variants of a gene in one experiment.
MaveDB maps them to the genome and registers them with the ClinGen Allele
Registry, so a variant is found by its ClinGen allele ID (CAid):

1. ClinGen Allele Registry: GRCh38 HGVS -> CAid.
2. MaveDB POST /variants/clingen-allele-id-lookups: every measurement of that
   allele (exact match), plus measurements of the same amino-acid change made
   by a different nucleotide change.
3. For each score set, its calibrations (score ranges labelled functionally
   normal / abnormal, many with an ACMG PS3/BS3 strength from OddsPath).

Calibrated classes can support PS3 (abnormal) or BS3 (normal) at the stated
strength; uncalibrated scores are shown for context only.
"""

import asyncio
import csv
import io
import math
from typing import Any, Dict, List, Optional, Tuple

import httpx

from normalization.chromosomes import accession_for

from .base import CaseContext, Score, Skill, SkillError, SkillResult, View

ALLELE_REGISTRY = "https://reg.genome.network/allele"
MAVEDB_API = "https://api.mavedb.org/api/v1"
MAX_SETS = 6  # score sets fetched in detail
HIST_SETS = 3  # score sets with a distribution chart
BINS = 40


def minimal(pos: int, ref: str, alt: str) -> Tuple[int, str, str]:
    """Trim the shared prefix and suffix of a VCF-style allele."""
    while ref and alt and ref[-1] == alt[-1]:
        ref, alt = ref[:-1], alt[:-1]
    while ref and alt and ref[0] == alt[0]:
        ref, alt, pos = ref[1:], alt[1:], pos + 1
    return pos, ref, alt


def genomic_hgvs(chrom: str, pos: int, ref: str, alt: str, build: str = "GRCh38") -> Optional[str]:
    """HGVS g. for an SNV (MaveDB is almost all SNVs and single codon changes)."""
    acc = accession_for(chrom, build)
    pos, ref, alt = minimal(pos, ref, alt)
    if not acc or len(ref) != 1 or len(alt) != 1:
        return None
    return f"{acc}:g.{pos}{ref}>{alt}"


def score_of(measurement: Dict[str, Any]) -> Optional[float]:
    data = measurement.get("data") or {}
    value = (data.get("score_data") or data.get("scoreData") or {}).get("score")
    try:
        return float(value)
    except (TypeError, ValueError):
        return None


def _in_range(score: float, fc: Dict[str, Any]) -> bool:
    lower, upper = (list(fc.get("range") or []) + [None, None])[:2]
    if lower is not None and (score < lower if fc.get("inclusiveLowerBound") else score <= lower):
        return False
    if upper is not None and (score > upper if fc.get("inclusiveUpperBound") else score >= upper):
        return False
    return True


def primary_calibration(calibrations: List[Dict[str, Any]]) -> Optional[Dict[str, Any]]:
    """The calibration marked primary, else the first not marked research-use-only, else the first."""
    if not calibrations:
        return None
    return (next((c for c in calibrations if c.get("primary")), None)
            or next((c for c in calibrations if not c.get("researchUseOnly")), None) or calibrations[0])


def classify(score: Optional[float], calibration: Optional[Dict[str, Any]]) -> Optional[Dict[str, Any]]:
    """The functional class `score` falls in, with its ACMG criterion and strength when the calibration gives one."""
    if score is None or not calibration:
        return None
    for fc in calibration.get("functionalClassifications") or []:
        if _in_range(score, fc):
            acmg = fc.get("acmgClassification") or {}
            return {"label": fc.get("label"), "class": fc.get("functionalClassification"),
                    "criterion": acmg.get("criterion"), "strength": (acmg.get("evidenceStrength") or "").lower() or None,
                    "oddspath": fc.get("oddspathsRatio"), "calibration": calibration.get("title")}
    return {"label": "between calibrated ranges (indeterminate)", "class": "indeterminate", "criterion": None,
            "strength": None, "oddspath": None, "calibration": calibration.get("title")}


def histogram(scores: List[float], bins: int = BINS) -> Tuple[List[float], List[int]]:
    lo, hi = min(scores), max(scores)
    width = (hi - lo) / bins or 1.0
    counts = [0] * bins
    for s in scores:
        counts[min(bins - 1, int((s - lo) / width))] += 1
    return [round(lo + (i + 0.5) * width, 4) for i in range(bins)], counts


class MavedbFunctional(Skill):
    name = "mavedb_functional"
    source_name = "MaveDB"
    source_version = "MaveDB API v1 (score sets are versioned by URN)"
    description = (
        "Find lab-measured functional scores for this exact variant (and the same amino-acid change) in MaveDB "
        "multiplexed assays (deep mutational scans, saturation genome editing), with each assay's calibrated "
        "functional class (normal / abnormal) and the ACMG PS3/BS3 strength the calibration supports."
    )
    prefetchable = True
    toolbox = True
    applies_to = ["snv"]
    timeout = 120.0

    async def run(self, ctx: CaseContext, http: httpx.AsyncClient, **args: Any) -> SkillResult:
        v = ctx.variant
        if v.build != "GRCh38":
            raise SkillError("MaveDB lookups here use GRCh38 coordinates")
        hgvs = genomic_hgvs(v.chrom, v.pos, v.ref, v.alt)
        if not hgvs:
            raise SkillError("MaveDB lookup is for single-nucleotide variants; this is an indel")
        r = await http.get(ALLELE_REGISTRY, params={"hgvs": hgvs}, headers={"Accept": "application/json"})
        if r.status_code in (400, 404):
            raise SkillError(f"the ClinGen Allele Registry does not know {hgvs}")
        r.raise_for_status()
        caid = str(r.json().get("@id", "")).rstrip("/").rsplit("/", 1)[-1]
        if not caid.startswith("CA"):
            raise SkillError(f"no ClinGen allele ID for {hgvs}")
        ctx.annotations["clingen_allele_id"] = caid

        r = await http.post(f"{MAVEDB_API}/variants/clingen-allele-id-lookups", json={"clingenAlleleIds": [caid]})
        r.raise_for_status()
        lookup = next((x for x in r.json() if x.get("clingenAlleleId") == caid), None) or {}
        found: List[Tuple[str, Dict[str, Any]]] = []
        for m in ((lookup.get("exactMatch") or {}).get("variantEffectMeasurements") or []):
            found.append(("this variant", m))
        for group in lookup.get("equivalentAa") or []:
            for m in group.get("variantEffectMeasurements") or []:
                found.append(("same amino-acid change", m))
        link = f"https://mavedb.org/search?search={caid}"
        if not found:
            return self.ok(self.evidence(
                f"No MaveDB assay has measured this variant ({caid}) or the same amino-acid change.",
                {"clingen_allele_id": caid, "found": 0}, [link]))

        # Exact matches first; one row per score set.
        seen, rows = set(), []
        for kind, m in found:
            urn = (m.get("scoreSet") or {}).get("urn")
            if urn and urn not in seen:
                seen.add(urn)
                rows.append((kind, m))
        rows = rows[:MAX_SETS]
        details = await asyncio.gather(*(self._score_set(http, (m.get("scoreSet") or {})["urn"]) for _, m in rows),
                                       return_exceptions=True)

        table, scores, views, parts, data_sets = [], [], [], [], []
        for (kind, m), detail in zip(rows, details):
            ss = m.get("scoreSet") or {}
            urn, title = ss.get("urn"), ss.get("title") or ss.get("urn")
            detail = None if isinstance(detail, BaseException) else detail
            calibration = primary_calibration((detail or {}).get("scoreCalibrations") or [])
            score = score_of(m)
            fc = classify(score, calibration)
            label = (fc or {}).get("label") or ("not calibrated" if score is not None else "no score")
            evidence = ""
            if fc and fc.get("criterion"):
                evidence = f"{fc['criterion']} {fc['strength'] or ''}".strip()
            table.append([title, kind, m.get("hgvsNt") or "–", m.get("hgvsPro") or "–",
                          "–" if score is None else round(score, 3), label, evidence or "–"])
            direction = {"abnormal": "pathogenic", "normal": "benign"}.get((fc or {}).get("class"), "neutral")
            if score is not None:
                criterion = (fc or {}).get("criterion")
                scores.append(Score(
                    tool="MaveDB", name=f"{title} ({kind})", value=round(score, 3),
                    display=f"{score:.3g}: {label}", direction=direction if kind == "this variant" else "neutral",
                    acmg=(f"{criterion} ({fc['strength']})" if criterion and fc.get("strength") else criterion) if kind == "this variant" else None,
                    threshold=(f"{fc['calibration']} calibration" + (f", OddsPath {fc['oddspath']:.3g}" if fc.get("oddspath") else "")
                               if fc else "no calibration; context only")))
                parts.append(f"{title}: {score:.3g} ({label}{', ' + evidence if evidence else ''}){'' if kind == 'this variant' else ' for the same amino-acid change'}")
            data_sets.append({"urn": urn, "title": title, "match": kind, "score": score, "classification": fc,
                              "hgvs_nt": m.get("hgvsNt"), "hgvs_pro": m.get("hgvsPro")})

        views.append(View(kind="table", title="MaveDB measurements",
                          caption="Each row is one assay (score set). The class comes from the assay's calibration; "
                                  "PS3/BS3 with a strength is the evidence that calibration supports.",
                          data={"columns": ["Assay", "Match", "Nucleotide", "Protein", "Score", "Class", "Evidence"], "rows": table}))
        for (kind, m), detail in list(zip(rows, details))[:HIST_SETS]:
            if isinstance(detail, BaseException) or score_of(m) is None:
                continue
            dist = await self._scores(http, (m.get("scoreSet") or {})["urn"])
            if len(dist) < 10:
                continue
            x, counts = histogram(dist)
            calibration = primary_calibration(detail.get("scoreCalibrations") or [])
            ranges = "; ".join(f"{fc.get('label')}: {fc.get('range')}" for fc in (calibration or {}).get("functionalClassifications") or [])
            views.append(View(kind="chart", title=f"Where it falls: {(m.get('scoreSet') or {}).get('title')}",
                              caption=f"Distribution of all {len(dist)} scores in this assay; the variant's score marked."
                                      + (f" Calibrated ranges: {ranges}." if ranges else ""),
                              data={"x_label": "functional score", "y_label": "variants",
                                    "series": [{"name": "variants", "x": x, "y": counts}], "mark_x": score_of(m)}))

        summary = f"MaveDB ({caid}): " + "; ".join(parts) + "." if parts else f"MaveDB ({caid}): measured but no scores returned."
        links = [link] + [f"https://mavedb.org/score-sets/{s['urn']}" for s in data_sets[:3]]
        return self.ok(self.evidence(summary, {"clingen_allele_id": caid, "score_sets": data_sets}, links, scores, views))

    @staticmethod
    async def _score_set(http: httpx.AsyncClient, urn: str) -> Dict[str, Any]:
        r = await http.get(f"{MAVEDB_API}/score-sets/{urn}")
        r.raise_for_status()
        return r.json()

    @staticmethod
    async def _scores(http: httpx.AsyncClient, urn: str) -> List[float]:
        try:
            r = await http.get(f"{MAVEDB_API}/score-sets/{urn}/scores", timeout=60)
            r.raise_for_status()
        except httpx.HTTPError:
            return []
        out = []
        for row in csv.DictReader(io.StringIO(r.text)):
            try:
                value = float(row.get("score", ""))
            except ValueError:
                continue
            if not math.isnan(value):
                out.append(value)
        return out
