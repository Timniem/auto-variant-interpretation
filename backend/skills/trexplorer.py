"""TRExplorer: population repeat lengths for (nearly) every tandem repeat in the genome.

The Broad's TRExplorer catalog (Weisburd et al., trexplorer.broadinstitute.org) lists
about 4.9 million repeat loci with, per locus, allele-size histograms from TenK10K
(ExpansionHunter in 1,925 short-read genomes) and HPRC (TRGT in 256 PacBio HiFi
genomes, longest pure segment), and size summaries from All of Us (1,027 genomes). This
skill finds the locus the allele lies in and reports how common an allele this long
is: the evidence for repeats outside the known disease loci, where most length
variation is harmless.

There is no documented API: the portal sends SQL to a Broad Cloud Function over its
BigQuery tables, and so does this skill. The table name changes with each catalog
release; it is read from the portal's source on GitHub when the stored one fails.
"""

import re
from typing import Any, Dict, List, Optional

import httpx

from normalization.sv import is_tr

from ._repeats import best_match, in_units, motif_key, parse_histogram, population
from .base import CaseContext, Skill, SkillError, SkillResult, View
from .gene_context import _cached

QUERY_URL = "https://us-central1-cmg-analysis.cloudfunctions.net/query_db"
PORTAL_SOURCE = "https://raw.githubusercontent.com/broadinstitute/trexplorer/main/index.html"
PROJECT, DATASET = "cmg-analysis", "tandem_repeat_explorer"
TABLE = "catalog_20261005_174918"  # as of the 2026-10-05 release; refreshed from PORTAL_SOURCE when it stops working
PAD = 50
COLUMNS = ["LocusId", "ReferenceRegion", "start_0based", "end_1based", "ReferenceMotif", "CanonicalMotif",
           "NumRepeatsInReference", "KnownDiseaseAssociatedLocus", "ManeGeneName", "ManeGeneRegion",
           "TenK10K_AlleleHistogram", "HPRC256_AlleleHistogram", "AoU1027_Median", "AoU1027_99thPercentile",
           "AoU1027_MaxAllele", "AoU1027_NumCalledAlleles"]
COHORTS = [("TenK10K", "TenK10K_AlleleHistogram", "ExpansionHunter calls in 1,925 short-read genomes (TenK10K)"),
           ("HPRC", "HPRC256_AlleleHistogram", "TRGT calls in 256 PacBio HiFi genomes (HPRC; longest pure segment)")]
_TABLE_RE = re.compile(r"const TABLE_ID = '([^']+)'")
_table: Dict[str, str] = {"id": TABLE}


def chrom_index(chrom: str) -> Optional[int]:
    return int(chrom) if chrom.isdigit() else {"X": 23, "Y": 24, "MT": 25}.get(chrom)


async def _query(http: httpx.AsyncClient, sql: str) -> List[Dict[str, Any]]:
    r = await http.post(QUERY_URL, json={"sql": sql, "start_index": 0, "page_size": 50}, timeout=60)
    if r.status_code >= 400:
        try:
            detail = r.json().get("error") or r.text
        except ValueError:
            detail = r.text
        raise SkillError(f"TRExplorer query failed (HTTP {r.status_code}): {str(detail)[:200]}")
    return (r.json() or {}).get("rows") or []


async def _current_table(http: httpx.AsyncClient) -> Optional[str]:
    async def fetch():
        r = await http.get(PORTAL_SOURCE, timeout=60)
        r.raise_for_status()
        m = _TABLE_RE.search(r.text)
        return m.group(1) if m else None
    return await _cached("trexplorer_table", fetch)


class TrExplorer(Skill):
    name = "trexplorer"
    source_name = "TRExplorer"
    description = (
        "For a tandem repeat allele anywhere in the genome: the TRExplorer catalog locus, and how common an allele this "
        "long is in TenK10K (short reads), HPRC (long reads) and All of Us. Evidence that a length is ordinary variation."
    )
    applies_to = ["tr"]
    prefetchable = True
    timeout = 90.0

    async def run(self, ctx: CaseContext, http: httpx.AsyncClient, **args: Any) -> SkillResult:
        v = ctx.variant
        if not is_tr(v):
            raise SkillError("only for tandem repeats")
        if v.build != "GRCh38":
            raise SkillError(f"TRExplorer is on GRCh38; this repeat is on {v.build}.")
        index = chrom_index(v.chrom)
        if index is None:
            raise SkillError(f"TRExplorer has no chromosome {v.chrom}.")

        def sql(table: str) -> str:
            return (f"SELECT {', '.join(COLUMNS)} FROM `{PROJECT}.{DATASET}.{table}` WHERE chrom_index = {index} "
                    f"AND start_0based < {v.end + PAD} AND end_1based > {max(0, v.pos - 1 - PAD)} LIMIT 50")

        try:
            rows = await _query(http, sql(_table["id"]))
        except SkillError:
            newer = await _current_table(http)
            if not newer or newer == _table["id"]:
                raise
            _table["id"] = newer
            rows = await _query(http, sql(newer))

        candidates = [((int(r["start_0based"]) + 1, int(r["end_1based"])), r.get("ReferenceMotif") or "", r) for r in rows]
        row = best_match(candidates, (v.pos, v.end), v.motif or "", tolerance=0)
        keys = {motif_key(m) for m in (v.motif or "").split("+") if m}
        if row and keys and motif_key(row.get("CanonicalMotif") or row.get("ReferenceMotif") or "") not in keys:
            row = None  # an overlapping repeat of another motif is a different locus
        if not row:
            return self.ok(self.evidence(f"No TRExplorer catalog locus at {v.chrom}:{v.pos:,}-{v.end:,} with motif {v.motif}.",
                                         {"locus": None}, [f"https://trexplorer.broadinstitute.org/#q={v.chrom}:{v.pos}-{v.end}"]))

        unit = row.get("ReferenceMotif") or v.motif or ""
        count = in_units(v.repeat_count, v.motif or "", len(unit))
        pops = [p for name, column, desc in COHORTS
                if (p := population(name, parse_histogram(row.get(column)), count, desc)) is not None] if count is not None else []
        aou = None
        if row.get("AoU1027_NumCalledAlleles"):
            aou = {"cohort": "All of Us", "description": "1,027 genomes (summary only)", "alleles": int(row["AoU1027_NumCalledAlleles"]),
                   "median": row.get("AoU1027_Median"), "p99": row.get("AoU1027_99thPercentile"), "max": row.get("AoU1027_MaxAllele")}
        locus = {k: row.get(k) for k in ("LocusId", "ReferenceRegion", "ReferenceMotif", "CanonicalMotif", "NumRepeatsInReference",
                                         "KnownDiseaseAssociatedLocus", "ManeGeneName", "ManeGeneRegion")}
        if locus["ManeGeneName"] and not ctx.annotations.get("gene"):
            ctx.annotations["gene"] = locus["ManeGeneName"]

        parts = [f"TRExplorer locus {locus['LocusId']} ({locus['ReferenceMotif']}, {locus['NumRepeatsInReference']} repeats in "
                 f"hg38{', ' + locus['ManeGeneName'] + ' ' + (locus['ManeGeneRegion'] or '') if locus['ManeGeneName'] else ''})."]
        for p in pops:
            parts.append(f"{p['cohort']}: {p['at_least']:,} of {p['alleles']:,} alleles ({p['fraction']:.1%}) are {count:g} repeats or "
                         f"longer; most common {p['mode']}, 99th percentile {p['p99']}, longest {p['max']}.")
        if aou:
            parts.append(f"All of Us: 99th percentile {aou['p99']}, longest {aou['max']} ({aou['alleles']:,} alleles).")
        view = View(kind="table", title="Repeat lengths in the population (TRExplorer)", data={
            "columns": ["Cohort", "Alleles", f"≥ {count:g} repeats", "Most common", "99th percentile", "Longest"],
            "rows": [[p["cohort"], p["alleles"], f"{p['at_least']} ({p['fraction']:.1%})", p["mode"], p["p99"], p["max"]] for p in pops]
                    + ([["All of Us", aou["alleles"], "–", aou["median"], aou["p99"], aou["max"]]] if aou else [])})
        links = [f"https://trexplorer.broadinstitute.org/#q={locus['LocusId']}"]
        return self.ok(self.evidence(" ".join(parts), {"locus": locus, "count": count, "population": pops, "aou": aou,
                                                      "table": _table["id"]}, links, views=[view]))
