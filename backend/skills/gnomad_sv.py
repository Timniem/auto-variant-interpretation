"""Population structural variants from gnomAD that overlap a CNV.

gnomAD-SV (v4 on GRCh38, v2.1 on GRCh37) reports deletions and duplications found
in the general population. A CNV largely covered by common ones of the same type
(allele frequency 1% or more) meets criterion 4O, overlap with common population
variation (Riggs et al. 2020). Matching is by reciprocal overlap and by how much of
the CNV common events cover, since breakpoints rarely agree exactly.
"""

from typing import Any, Dict, List

import httpx

from normalization.sv import is_sv

from ._cnv import bp, coverage, reciprocal, relation
from .base import CaseContext, Score, Skill, SkillError, SkillResult, View

GNOMAD_API = "https://gnomad.broadinstitute.org/api"
DATASETS = {"GRCh38": ("gnomad_sv_r4", "gnomAD-SV v4"), "GRCh37": ("gnomad_sv_r2_1", "gnomAD-SV v2.1")}
COMMON_AF = 0.01
SAME_TYPE = {"DEL": {"DEL"}, "DUP": {"DUP"}, "INV": {"INV"}, "CPX": {"CPX"}, "INS": {"INS"}, "BND": {"BND", "CTX"}}
# gnomAD's multi-allelic "CNV" sites are left out: no direction
POINT_TOLERANCE = 500  # bases between breakpoints for an insertion or breakend to count as the same event

QUERY = """
query StructuralVariantsInRegion($datasetId: StructuralVariantDatasetId!, $chrom: String!, $start: Int!, $stop: Int!,
                                 $referenceGenome: ReferenceGenomeId!) {
  region(chrom: $chrom, start: $start, stop: $stop, reference_genome: $referenceGenome) {
    structural_variants(dataset: $datasetId) { ac an af chrom chrom2 pos end end2 pos2 filters length type variant_id }
  }
}
"""


def summarize_points(v: Any, svs: List[Dict[str, Any]]) -> Dict[str, Any]:
    """Insertions and breakends match by breakpoint distance (both sides for a breakend), not overlap."""
    matches = []
    for sv in svs:
        if sv.get("type") not in SAME_TYPE[v.sv_type]:
            continue
        if sv.get("filters") and sv["filters"] not in (["PASS"], []):
            continue
        d1 = abs(int(sv["pos"]) - v.pos)
        if v.sv_type == "BND":
            if not v.mate_chrom:
                continue
            mate_pos = sv.get("pos2") or sv.get("end2") or sv.get("end")
            if str(sv.get("chrom2") or "") != v.mate_chrom or mate_pos is None:
                continue
            d2 = abs(int(mate_pos) - v.mate_pos)
        else:
            d2 = 0
        if d1 > POINT_TOLERANCE or d2 > POINT_TOLERANCE:
            continue
        af = sv.get("af")
        if af is None and sv.get("an"):
            af = (sv.get("ac") or 0) / sv["an"]
        matches.append({"variant_id": sv.get("variant_id"), "type": sv["type"], "start": int(sv["pos"]),
                        "end": int(sv.get("end") or sv["pos"]), "af": af or 0.0, "ac": sv.get("ac"), "an": sv.get("an"),
                        "relation": "partial", "distance": max(d1, d2), "reciprocal_overlap": 1.0})
    matches.sort(key=lambda m: (m["distance"], -m["af"]))
    common = [m for m in matches if m["af"] >= COMMON_AF]
    return {"matches": matches[:50], "best": matches[0] if matches else None, "common": common[:20],
            "common_coverage": 1.0 if common else 0.0,
            "max_af_similar": max((m["af"] for m in matches), default=0.0)}


def summarize(cnv_start: int, cnv_end: int, sv_type: str, svs: List[Dict[str, Any]]) -> Dict[str, Any]:
    """Same-type population SVs overlapping the CNV, the best match, and how much of it common ones cover."""
    matches = []
    for sv in svs:
        if sv.get("type") not in SAME_TYPE[sv_type] or (sv.get("chrom2") and sv.get("chrom2") != sv.get("chrom")):
            continue
        if sv.get("filters") and sv["filters"] not in (["PASS"], []):
            continue
        s, e = int(sv["pos"]), int(sv.get("end") or sv["pos"])
        rel = relation(cnv_start, cnv_end, s, e)
        if rel is None:
            continue
        af = sv.get("af")
        if af is None and sv.get("an"):
            af = (sv.get("ac") or 0) / sv["an"]
        matches.append({"variant_id": sv.get("variant_id"), "type": sv["type"], "start": s, "end": e, "af": af or 0.0,
                        "ac": sv.get("ac"), "an": sv.get("an"), "relation": rel,
                        "reciprocal_overlap": round(reciprocal(cnv_start, cnv_end, s, e), 3)})
    matches.sort(key=lambda m: (m["reciprocal_overlap"], m["af"]), reverse=True)
    common = [m for m in matches if m["af"] >= COMMON_AF]
    return {
        "matches": matches[:50],
        "best": matches[0] if matches else None,
        "common": common[:20],
        "common_coverage": round(coverage(cnv_start, cnv_end, [(m["start"], m["end"]) for m in common]), 3),
        "max_af_similar": max((m["af"] for m in matches if m["reciprocal_overlap"] >= 0.5), default=0.0),
    }


class GnomadSv(Skill):
    name = "gnomad_sv"
    source_name = "gnomAD-SV"
    description = (
        "Population frequency of a structural variant: gnomAD SVs of the same type. Deletions, duplications, "
        "inversions and complex SVs match by reciprocal overlap (and how much of the event common ones cover); "
        "insertions and breakends by breakpoint distance."
    )
    applies_to = ["cnv", "sv"]
    prefetchable = True
    timeout = 60.0

    async def run(self, ctx: CaseContext, http: httpx.AsyncClient, **args: Any) -> SkillResult:
        v = ctx.variant
        if not is_sv(v):
            raise SkillError("only for structural variants")
        if v.build not in DATASETS:
            raise SkillError(f"gnomAD-SV has no {v.build} data.")
        dataset, label = DATASETS[v.build]
        point = v.sv_type in ("INS", "BND")
        start, stop = (max(1, v.pos - POINT_TOLERANCE), v.pos + POINT_TOLERANCE) if point else (v.pos, v.end)
        r = await http.post(GNOMAD_API, json={"query": QUERY, "variables": {
            "datasetId": dataset, "chrom": v.chrom, "start": start, "stop": stop, "referenceGenome": v.build}})
        r.raise_for_status()
        body = r.json()
        if body.get("errors"):
            raise SkillError("gnomAD: " + "; ".join(e.get("message", "") for e in body["errors"])[:300])
        svs = ((body.get("data") or {}).get("region") or {}).get("structural_variants") or []
        s = summarize_points(v, svs) if point else summarize(v.pos, v.end, v.sv_type, svs)

        kind = {"DEL": "deletions", "DUP": "duplications", "INV": "inversions", "CPX": "complex SVs",
                "INS": "insertions", "BND": "translocations and breakends"}[v.sv_type]
        what = f"this {bp(v.length)} {v.cnv}" if v.sv_type in ("DEL", "DUP") else "this event"
        if not s["matches"]:
            text = f"No {label} {kind} {'within ' + str(POINT_TOLERANCE) + ' bp of' if point else 'overlap'} {what}."
        else:
            best = s["best"]
            how = f"{best['distance']} bp away" if point else f"shares {best['reciprocal_overlap']:.0%} reciprocal overlap"
            text = (f"{len(s['matches'])} {label} {kind} {'match' if point else 'overlap'} {what}; the closest "
                    f"({best['variant_id']}) {how} at allele frequency {best['af']:.2g}.")
            if s["common"] and not point:
                text += f" Common {kind} (AF ≥ {COMMON_AF:.0%}) cover {s['common_coverage']:.0%} of it."
            elif s["common"]:
                text += f" {len(s['common'])} of them are common (AF ≥ {COMMON_AF:.0%})."
            else:
                text += f" None is common (AF ≥ {COMMON_AF:.0%})."
        score = Score(tool=label, name="common same-type match" if point else "common same-type coverage",
                      value=s["common_coverage"],
                      display=("a common match" if s["common"] else "no common match") if point
                      else f"{s['common_coverage']:.0%} covered by common {kind}",
                      direction="benign" if s["common_coverage"] >= 0.5 else "neutral",
                      threshold=(f"a common same-type event within {POINT_TOLERANCE} bp supports 4O" if point else
                                 "≥ 50% reciprocal overlap with, or ≥ 90% covered by, common events supports 4O"), acmg="4O")
        rows = [[m["variant_id"], m["type"], f"{m['start']:,}-{m['end']:,}", f"{m['af']:.2g}",
                 f"{m['distance']} bp" if point else f"{m['reciprocal_overlap']:.0%}",
                 "breakpoint match" if point else {"contained": "inside it", "contains": "contains it", "partial": "partial"}[m["relation"]]]
                for m in s["matches"][:30]]
        view = View(kind="table", title=f"{label} {kind} matching this event",
                    data={"columns": ["Variant", "Type", "Position", "AF", "Distance" if point else "Reciprocal overlap", "Match"],
                          "rows": rows})
        ds = "gnomad_sv_r4" if v.build == "GRCh38" else "gnomad_sv_r2_1"
        links = [f"https://gnomad.broadinstitute.org/region/{v.chrom}-{start}-{stop}?dataset={ds}"]
        return self.ok(self.evidence(text, {**s, "dataset": label}, links, [score], [view]))
