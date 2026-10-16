"""Lab-measured effect of the variant from multiplexed assays (MaveDB).

Multiplexed assays of variant effect (MAVEs: deep mutational scans, saturation
genome editing) measure thousands of variants of a gene in one experiment.
MaveDB maps them to the genome and registers them with the ClinGen Allele
Registry, so a variant is found by its ClinGen allele ID (CAid):

1. ClinGen Allele Registry: GRCh38 HGVS -> CAid.
2. MaveDB GET /clingen-alleles/{CAid}/measurements (MaveDB 2026.3.0, which
   removed POST /variants/clingen-allele-id-lookups on 15 Oct 2026): every
   measurement of that allele ("direct"), plus protein-level measurements of
   its amino-acid change ("protein_consequence"), each with the calibrated
   functional class inline (score range labelled functionally normal /
   abnormal, many with an ACMG PS3/BS3 strength from OddsPath).
3. The score distribution of the first directly measured assay, for the chart
   (one CSV download; MaveDB sheds load on large CSV builds).

One MaveDB request per variant, two when it was measured; answers are cached
(skills/_polite.py).

Calibrated classes can support PS3 (abnormal) or BS3 (normal) at the stated
strength; uncalibrated scores are shown for context only.
"""

import csv
import io
import math
from typing import Any, Dict, List, Optional, Tuple

import httpx

from normalization.chromosomes import accession_for

from .base import CaseContext, Score, Skill, SkillError, SkillResult, View

ALLELE_REGISTRY = "https://reg.genome.network/allele"
MAVEDB_API = "https://api.mavedb.org/api/v1"
MAX_SETS = 6  # score sets shown
BINS = 40
# How a measurement relates to the queried allele (MaveDB MeasurementRelationship).
RELATIONSHIP = {"direct": "this variant", "protein_consequence": "same amino-acid change",
                "nucleotide_encoding": "same amino-acid change"}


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
    value = measurement.get("score")
    if value is None:  # the old lookup's shape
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


def inline_class(fc: Optional[Dict[str, Any]], title: Optional[str]) -> Optional[Dict[str, Any]]:
    """A measurement's inline classification (the calibration's call for this variant) as classify() returns it."""
    if not fc:
        return None
    acmg = fc.get("acmgClassification") or {}
    return {"label": fc.get("label"), "class": fc.get("functionalClassification"), "criterion": acmg.get("criterion"),
            "strength": (acmg.get("evidenceStrength") or "").lower() or None, "oddspath": fc.get("oddspathsRatio"),
            "calibration": title, "range": fc.get("range")}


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

        r = await http.get(f"{MAVEDB_API}/clingen-alleles/{caid}/measurements")
        if r.status_code == 404:
            measurements: List[Dict[str, Any]] = []
        else:
            r.raise_for_status()
            measurements = [m for m in r.json() if isinstance(m, dict)]
        found = [(RELATIONSHIP.get(m.get("relationship"), "related change"), m) for m in measurements]
        found.sort(key=lambda km: km[0] != "this variant")  # direct measurements first, MaveDB's order within
        link = f"https://mavedb.org/search?search={caid}"
        if not found:
            return self.ok(self.evidence(
                f"No MaveDB assay has measured this variant ({caid}) or the same amino-acid change.",
                {"clingen_allele_id": caid, "found": 0}, [link]))

        # One row per score set.
        seen, rows = set(), []
        for kind, m in found:
            urn = m.get("scoreSetUrn")
            if urn and urn not in seen:
                seen.add(urn)
                rows.append((kind, m))
        rows = rows[:MAX_SETS]

        table, scores, views, parts, data_sets = [], [], [], [], []
        for kind, m in rows:
            urn, title = m.get("scoreSetUrn"), m.get("scoreSetTitle") or m.get("scoreSetUrn")
            score = score_of(m)
            fc = inline_class(m.get("classification"), title)
            label = (fc or {}).get("label") or ("not calibrated" if score is not None else "no score")
            evidence = ""
            if fc and fc.get("criterion"):
                evidence = f"{fc['criterion']} {fc['strength'] or ''}".strip()
            hgvs = m.get("assayLevelHgvs") or m.get("submittedHgvs")
            protein = m.get("assayLevel") == "protein"
            table.append([title, kind, "–" if protein or not hgvs else hgvs, hgvs if protein and hgvs else "–",
                          "–" if score is None else round(score, 3), label, evidence or "–"])
            direction = {"abnormal": "pathogenic", "normal": "benign"}.get((fc or {}).get("class"), "neutral")
            if score is not None:
                criterion = (fc or {}).get("criterion")
                ruo = m.get("classificationIsResearchUseOnly")
                scores.append(Score(
                    tool="MaveDB", name=f"{title} ({kind})", value=round(score, 3),
                    display=f"{score:.3g}: {label}", direction=direction if kind == "this variant" and not ruo else "neutral",
                    acmg=(f"{criterion} ({fc['strength']})" if criterion and fc.get("strength") else criterion)
                    if kind == "this variant" and not ruo else None,
                    threshold=("MaveDB calibration" + (f", OddsPath {fc['oddspath']:.3g}" if fc.get("oddspath") else "")
                               if fc else "no calibration; context only")))
                parts.append(f"{title}: {score:.3g} ({label}{', ' + evidence if evidence else ''}){'' if kind == 'this variant' else ' for the same amino-acid change'}")
            data_sets.append({"urn": urn, "title": title, "match": kind, "score": score, "classification": fc,
                              "hgvs_nt": None if protein else hgvs, "hgvs_pro": hgvs if protein else None,
                              "variant_urn": m.get("variantUrn")})

        views.append(View(kind="table", title="MaveDB measurements",
                          caption="Each row is one assay (score set). The class comes from the assay's calibration; "
                                  "PS3/BS3 with a strength is the evidence that calibration supports.",
                          data={"columns": ["Assay", "Match", "Nucleotide", "Protein", "Score", "Class", "Evidence"], "rows": table}))
        # One distribution chart, for the first assay that measured this variant itself.
        first = next(((k, m) for k, m in rows if k == "this variant" and score_of(m) is not None), None)
        dist = await self._scores(http, first[1]["scoreSetUrn"]) if first else []
        if first and len(dist) >= 10:
            kind, m = first
            x, counts = histogram(dist)
            fc = inline_class(m.get("classification"), None)
            views.append(View(kind="chart", title=f"Where it falls: {m.get('scoreSetTitle') or m.get('scoreSetUrn')}",
                              caption=f"Distribution of all {len(dist)} scores in this assay; the variant's score marked."
                                      + (f" Its class, {fc['label']}, covers scores {fc['range']}." if fc and fc.get("range") else ""),
                              data={"x_label": "functional score", "y_label": "variants",
                                    "series": [{"name": "variants", "x": x, "y": counts}], "mark_x": score_of(m)}))

        summary = f"MaveDB ({caid}): " + "; ".join(parts) + "." if parts else f"MaveDB ({caid}): measured but no scores returned."
        links = [link] + [f"https://mavedb.org/score-sets/{s['urn']}" for s in data_sets[:3]]
        return self.ok(self.evidence(summary, {"clingen_allele_id": caid, "score_sets": data_sets}, links, scores, views))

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
