"""gnomAD STR: disease repeat loci with their repeat-size ranges and population allele sizes.

gnomAD genotyped the known disease-associated repeat loci (about 60) in its v3 genomes
with ExpansionHunter. For each locus the browser's API gives the associated diseases
with their repeat-size classifications (e.g. Normal, Intermediate, Pathogenic), the
repeat units seen there classified as pathogenic, benign or unknown, and the allele
size distribution per population, sex and repeat unit. This skill finds the locus
the allele lies in, sums the size distribution over all cohorts, and reports how many
gnomAD alleles are at least as long. services/tr_rules.py turns it into a class.
"""

from typing import Any, Dict, Optional

import httpx

from normalization.sv import is_tr

from ._repeats import best_match, in_units, motif_key, population
from .base import CaseContext, Skill, SkillError, SkillResult, View
from .gene_context import _cached

GNOMAD_API = "https://gnomad.broadinstitute.org/api"
DATASET = "gnomad_r4"  # gnomAD serves the v3 STR genotypes under r3 and r4
LIST_QUERY = """
query ($dataset: DatasetId!) {
  short_tandem_repeats(dataset: $dataset) {
    id
    gene { symbol }
    main_reference_region { reference_genome chrom start stop }
    reference_repeat_unit
  }
}"""
LOCUS_QUERY = """
query ($id: String!, $dataset: DatasetId!) {
  short_tandem_repeat(id: $id, dataset: $dataset) {
    id
    gene { symbol ensembl_id }
    associated_diseases { name symbol omim_id inheritance_mode notes repeat_size_classifications { classification min max } }
    stripy_id
    strchive_id
    main_reference_region { reference_genome chrom start stop }
    reference_repeat_unit
    repeat_units { repeat_unit classification }
    allele_size_distribution { ancestry_group sex repunit distribution { repunit_count frequency } }
  }
}"""


def bucket(label: str) -> str:
    """gnomAD's classification label as one of benign / intermediate / pathogenic."""
    low = label.lower()
    if "pathogenic" in low or "full" in low or "affected" in low:
        return "pathogenic"
    if "normal" in low or "benign" in low:
        return "benign"
    return "intermediate"  # intermediate, premutation, reduced penetrance, uncertain...


def size_class(count: float, classifications) -> Optional[Dict[str, Any]]:
    """The classification whose range holds `count` (min and max inclusive, None open)."""
    for c in classifications:
        if (c.get("min") is None or count >= c["min"]) and (c.get("max") is None or count <= c["max"]):
            return c
    return None


async def _post(http: httpx.AsyncClient, query: str, variables: Dict[str, Any]) -> Dict[str, Any]:
    r = await http.post(GNOMAD_API, json={"query": query, "variables": variables}, timeout=60)
    r.raise_for_status()
    body = r.json()
    if body.get("errors"):
        raise SkillError("gnomAD: " + "; ".join(e.get("message", "") for e in body["errors"])[:300])
    return body.get("data") or {}


class GnomadStr(Skill):
    name = "gnomad_str"
    source_name = "gnomAD STR"
    description = (
        "For a tandem repeat allele at a known disease repeat locus: gnomAD STR's diseases with their normal, intermediate "
        "and pathogenic repeat-size ranges, the locus' pathogenic and benign repeat units, and how many gnomAD alleles are "
        "at least as long."
    )
    applies_to = ["tr"]
    prefetchable = True
    timeout = 60.0

    async def run(self, ctx: CaseContext, http: httpx.AsyncClient, **args: Any) -> SkillResult:
        v = ctx.variant
        if not is_tr(v):
            raise SkillError("only for tandem repeats")
        if v.build != "GRCh38":
            raise SkillError(f"gnomAD STR coordinates are GRCh38; this repeat is on {v.build}.")

        async def fetch_list():
            return (await _post(http, LIST_QUERY, {"dataset": DATASET})).get("short_tandem_repeats") or []

        loci = await _cached("gnomad_str_loci", fetch_list)
        candidates = []
        for locus in loci:
            region = locus.get("main_reference_region") or {}
            if (region.get("chrom") or "").removeprefix("chr") == v.chrom:
                candidates.append(((region["start"], region["stop"]), locus.get("reference_repeat_unit") or "", locus))
        match = best_match(candidates, (v.pos, v.end), v.motif or "")
        if not match:
            return self.ok(self.evidence(
                f"{v.chrom}:{v.pos:,}-{v.end:,} is not one of the {len(loci)} disease-associated repeat loci in gnomAD STR.",
                {"locus": None, "catalog_size": len(loci)}, ["https://gnomad.broadinstitute.org/short-tandem-repeats?dataset=gnomad_r4"]))

        locus = (await _post(http, LOCUS_QUERY, {"id": match["id"], "dataset": DATASET})).get("short_tandem_repeat") or match
        unit = locus.get("reference_repeat_unit") or ""
        count = in_units(v.repeat_count, v.motif or "", len(unit))
        keys = {motif_key(m) for m in (v.motif or "").split("+") if m}
        kinds = {u["classification"] for u in locus.get("repeat_units") or [] if motif_key(u["repeat_unit"]) in keys}
        motif_class = next((k for k in ("pathogenic", "benign", "unknown") if k in kinds), None)
        if motif_class is None:
            motif_class = "reference" if motif_key(unit) in keys else "other"

        histogram: Dict[int, int] = {}
        for cohort in locus.get("allele_size_distribution") or []:
            for item in cohort.get("distribution") or []:
                histogram[item["repunit_count"]] = histogram.get(item["repunit_count"], 0) + item["frequency"]
        pop = population("gnomAD", histogram, count, "ExpansionHunter calls in gnomAD v3 short-read genomes") if count is not None else None

        diseases = []
        for d in locus.get("associated_diseases") or []:
            ranges = [{"label": c["classification"], "bucket": bucket(c["classification"]), "min": c.get("min"), "max": c.get("max")}
                      for c in d.get("repeat_size_classifications") or []]
            hit = size_class(count, d.get("repeat_size_classifications") or []) if count is not None else None
            diseases.append({"name": d["name"], "symbol": d.get("symbol"), "omim_id": d.get("omim_id"),
                             "inheritance": d.get("inheritance_mode"), "notes": d.get("notes"), "ranges": ranges,
                             "this_allele": ({"label": hit["classification"], "bucket": bucket(hit["classification"])} if hit else None)})

        gene = (locus.get("gene") or {}).get("symbol") or locus["id"]
        ctx.annotations["gene"] = gene
        ctx.annotations["repeat_locus"] = locus["id"]
        fmt = lambda r: f"{r['label']} {r['min'] if r['min'] is not None else ''}{'–' if r['max'] is not None else '+'}{r['max'] if r['max'] is not None else ''}"  # noqa: E731
        parts = [f"{gene} repeat ({locus['id']}). This allele: {count:g} copies of {v.motif} (repeat unit {motif_class})."]
        for d in diseases:
            where = f": {d['this_allele']['label'].lower()} range" if d["this_allele"] else ": outside the listed ranges"
            parts.append(f"{d['name']} ({d['inheritance']}){where} ({'; '.join(fmt(r) for r in d['ranges'])}).")
        if pop:
            parts.append(f"{pop['at_least']:,} of {pop['alleles']:,} gnomAD alleles ({pop['fraction']:.2%}) are {count:g} "
                         f"repeats or longer; the longest is {pop['max']}.")
        rows = [[d["name"], r["label"], f"{r['min'] if r['min'] is not None else '–'} to {r['max'] if r['max'] is not None else '–'}"]
                for d in diseases for r in d["ranges"]]
        view = View(kind="table", title="Repeat-size ranges (gnomAD STR)",
                    data={"columns": ["Disease", "Classification", "Repeat units"], "rows": rows})
        data = {"locus": {"id": locus["id"], "gene": gene, "reference_repeat_unit": unit, "stripy_id": locus.get("stripy_id"),
                          "strchive_id": locus.get("strchive_id"), "repeat_units": locus.get("repeat_units") or []},
                "diseases": diseases, "count": count, "motif_class": motif_class, "population": pop,
                "catalog_size": len(loci)}
        links = [f"https://gnomad.broadinstitute.org/short-tandem-repeat/{locus['id']}?dataset={DATASET}"]
        return self.ok(self.evidence(" ".join(parts), data, links, views=[view]))
