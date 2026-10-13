"""Known disease-associated tandem repeat loci for a tandem repeat allele (STRchive).

The fallback source of disease repeat ranges: services/tr_rules.py uses gnomAD STR
(skills/gnomad_str.py) first, and STRchive for loci gnomAD does not cover or when
gnomAD cannot be reached.

STRchive (Dashnow lab, strchive.org) curates the repeat loci that cause Mendelian
disease, with coordinates on GRCh38 and GRCh37, the repeat unit(s), and the
normal (benign), intermediate and pathogenic repeat-count ranges. This skill finds
the locus the allele lies in and compares its motif with the locus' pathogenic and
benign motifs (any rotation, either strand: callers write motifs differently).
services/tr_rules.py turns it into a class.
"""

from typing import Any, Dict, List, Optional

import httpx

from normalization.sv import is_tr

from ._repeats import motif_key
from .base import CaseContext, Skill, SkillError, SkillResult, View
from .gene_context import _cached

CATALOG = "https://raw.githubusercontent.com/dashnowlab/STRchive/main/data/STRchive-loci.json"
TOLERANCE = 50  # bases: callers' repeat catalogs draw the locus boundaries slightly differently


def motif_class(motifs: List[str], locus: Dict[str, Any]) -> str:
    """'pathogenic', 'benign', 'unknown' (seen in people, significance unclear), 'reference' or 'other'."""
    keys = {motif_key(m) for m in motifs if m}
    for kind, field in (("pathogenic", "pathogenic_motif_reference_orientation"), ("benign", "benign_motif_reference_orientation"),
                        ("unknown", "unknown_motif_reference_orientation"), ("reference", "reference_motif_reference_orientation")):
        if keys & {motif_key(m) for m in locus.get(field) or []}:
            return kind
    return "other"


def find_locus(catalog: List[Dict[str, Any]], chrom: str, start: int, end: int, build: str) -> Optional[Dict[str, Any]]:
    """The catalog locus overlapping start..end (within TOLERANCE) the most, or None."""
    suffix = "hg19" if build == "GRCh37" else "hg38"
    best, best_overlap = None, -1
    for locus in catalog:
        if (locus.get("chrom") or "").removeprefix("chr") != chrom:
            continue
        s, e = locus.get(f"start_{suffix}"), locus.get(f"stop_{suffix}")
        if s is None or e is None or s > end + TOLERANCE or e < start - TOLERANCE:
            continue
        overlap = min(e, end) - max(s, start)
        if overlap > best_overlap:
            best, best_overlap = locus, overlap
    return best


def ranges(locus: Dict[str, Any]) -> Dict[str, Optional[List[float]]]:
    def pair(name: str) -> Optional[List[float]]:
        lo, hi = locus.get(f"{name}_min"), locus.get(f"{name}_max")
        return None if lo is None and hi is None else [lo, hi]
    return {"benign": pair("benign"), "intermediate": pair("intermediate"), "pathogenic": pair("pathogenic")}


class RepeatLoci(Skill):
    name = "repeat_loci"
    source_name = "STRchive"
    description = (
        "For a tandem repeat allele: the known disease-associated repeat locus it lies in (STRchive), with the disease, "
        "inheritance, pathogenic and benign motifs, and the normal, intermediate and pathogenic repeat-count ranges."
    )
    applies_to = ["tr"]
    prefetchable = True
    timeout = 60.0

    async def run(self, ctx: CaseContext, http: httpx.AsyncClient, **args: Any) -> SkillResult:
        v = ctx.variant
        if not is_tr(v):
            raise SkillError("only for tandem repeats")

        async def fetch():
            r = await http.get(CATALOG, timeout=60)
            r.raise_for_status()
            return r.json()

        catalog = await _cached("strchive", fetch)
        locus = find_locus(catalog, v.chrom, v.pos, v.end, v.build)
        motifs = (v.motif or "").split("+")
        if not locus:
            return self.ok(self.evidence(
                f"{v.chrom}:{v.pos:,}-{v.end:,} is not one of the {len(catalog)} disease-associated repeat loci in STRchive.",
                {"locus": None, "catalog_size": len(catalog)}, ["https://strchive.org/loci/"]))

        unit = locus.get("motif_len") or len(motifs[0])
        # Ranges count units of the locus motif; a caller may write a longer unit (CAGCAG) or a shorter one.
        count = round(v.repeat_count * len(motifs[0]) / unit, 2) if v.repeat_count is not None and len(motifs) == 1 else v.repeat_count
        kind = motif_class(motifs, locus)
        r = ranges(locus)
        fmt = lambda p: "–".join(f"{x:g}" for x in p if x is not None) if p else "not defined"  # noqa: E731
        ctx.annotations["gene"] = locus["gene"]
        ctx.annotations["repeat_locus"] = locus["id"]
        summary = (f"{locus['gene']} repeat ({locus['id']}, {locus['disease']}; {', '.join(locus.get('inheritance') or [])}). "
                   f"This allele: {count:g} copies of {v.motif} (motif {kind}). Normal {fmt(r['benign'])}, intermediate "
                   f"{fmt(r['intermediate'])}, pathogenic {fmt(r['pathogenic'])}.")
        keep = ("id", "gene", "disease", "disease_id", "inheritance", "evidence", "mechanism", "location_in_gene", "motif_len",
                "ref_copies", "pathogenic_motif_reference_orientation", "benign_motif_reference_orientation", "locus_tags",
                "genereviews", "omim", "stripy")
        data = {"locus": {k: locus.get(k) for k in keep}, "ranges": r, "count": count, "motif_class": kind,
                "catalog_size": len(catalog)}
        view = View(kind="table", title="Repeat-count ranges (STRchive)", data={
            "columns": ["Range", "Repeat units"],
            "rows": [["Normal", fmt(r["benign"])], ["Intermediate", fmt(r["intermediate"])], ["Pathogenic", fmt(r["pathogenic"])],
                     ["This allele", f"{count:g}"]]})
        links = [f"https://strchive.org/loci/{locus['id']}/"] + [f"https://www.ncbi.nlm.nih.gov/books/{g}/" for g in locus.get("genereviews") or []]
        return self.ok(self.evidence(summary, data, links, views=[view]))
