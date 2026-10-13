"""ClinGen dosage sensitivity for a CNV: curated genes and regions it overlaps.

ClinGen scores each gene and recurrent region for haploinsufficiency (HI, for
losses) and triplosensitivity (TS, for gains): 3 sufficient evidence, 2 emerging,
1 little, 0 none, 30 autosomal recessive (HI only), 40 dosage sensitivity unlikely
(the benign regions). These drive CNV criteria 2A-2H (Riggs et al. 2020).
Data: the public ClinGen gene and region curation lists (downloaded once a day).
"""

from typing import Any, Dict, List, Optional

import httpx

from normalization.sv import is_cnv

from ._cnv import bp, parse_location, relation
from .base import CaseContext, Skill, SkillError, SkillResult, View
from .gene_context import _cached, parse_dosage_tsv, pick

GENE_LIST = "https://ftp.clinicalgenome.org/ClinGen_gene_curation_list_{build}.tsv"
REGION_LIST = "https://ftp.clinicalgenome.org/ClinGen_region_curation_list_{build}.tsv"
SCORE_LABELS = {"0": "no evidence", "1": "little evidence", "2": "emerging evidence", "3": "sufficient evidence",
                "30": "autosomal recessive", "40": "dosage sensitivity unlikely"}


def parse_curation_tsv(text: str) -> List[Dict[str, str]]:
    """A ClinGen curation list: '#' comment lines, the last of which (with tabs) is the header."""
    lines = text.splitlines()
    header: Optional[List[str]] = None
    rows = []
    for line in lines:
        if line.startswith("#"):
            if "\t" in line:
                header = [h.strip().lstrip("#").strip() for h in line.split("\t")]
            continue
        if header and line.strip():
            rows.append(dict(zip(header, (c.strip() for c in line.split("\t")))))
    return rows


def _score(row: Dict[str, str], kind: str) -> str:
    value = pick(row, f"{kind} Score")
    return value if value in SCORE_LABELS else ""


def match_rows(rows: List[Dict[str, str]], chrom: str, start: int, end: int, label_cols: List[str]) -> List[Dict[str, Any]]:
    """Rows with a location that overlaps the CNV, with how they overlap it."""
    out = []
    for row in rows:
        loc = parse_location(pick(row, "Genomic Location"))
        if not loc or loc[0] != chrom:
            continue
        rel = relation(start, end, loc[1], loc[2])
        if rel is None:
            continue
        out.append({
            "id": pick(row, "ISCA ID") or pick(row, "Gene ID"),
            "name": next((pick(row, c) for c in label_cols if pick(row, c)), ""),
            "start": loc[1], "end": loc[2], "relation": rel,
            "hi": _score(row, "Haploinsufficiency"), "ts": _score(row, "Triplosensitivity"),
            "cytoband": pick(row, "cytoBand"),
        })
    return out


class ClinGenCnv(Skill):
    name = "clingen_cnv"
    source_name = "ClinGen Dosage Sensitivity"
    description = (
        "ClinGen dosage sensitivity curations overlapping a CNV: haploinsufficient and triplosensitive genes and "
        "regions (established, emerging, autosomal recessive) and regions where dosage changes are benign."
    )
    applies_to = ["cnv"]
    prefetchable = True
    timeout = 90.0

    async def run(self, ctx: CaseContext, http: httpx.AsyncClient, **args: Any) -> SkillResult:
        v = ctx.variant
        if not is_cnv(v):
            raise SkillError("only for CNVs")
        if v.build not in ("GRCh38", "GRCh37"):
            raise SkillError(f"ClinGen lists are for GRCh38 and GRCh37, not {v.build}.")

        async def download(url: str, parser):
            async def fetch():
                r = await http.get(url, timeout=60)
                r.raise_for_status()
                return parser(r.text)
            return fetch

        gene_url, region_url = GENE_LIST.format(build=v.build), REGION_LIST.format(build=v.build)
        # GRCh38 genes share gene_context's cache key, so the list is downloaded once for both skills.
        gene_rows = await _cached("dosage" if v.build == "GRCh38" else f"dosage_{v.build}",
                                  await download(gene_url, parse_dosage_tsv))
        region_rows = await _cached(f"dosage_regions_{v.build}", await download(region_url, parse_curation_tsv))

        genes = match_rows(gene_rows, v.chrom, v.pos, v.end, ["Gene Symbol"])
        regions = match_rows(region_rows, v.chrom, v.pos, v.end, ["ISCA Region Name"])
        key = "hi" if v.sv_type == "DEL" else "ts"
        word = "haploinsufficient" if key == "hi" else "triplosensitive"
        established_genes = [g for g in genes if g[key] == "3"]
        established_regions = [r for r in regions if r[key] == "3"]
        benign_regions = [r for r in regions if r[key] == "40"]

        def names(items: List[Dict[str, Any]]) -> str:
            return ", ".join(f"{i['name']} ({'whole' if i['relation'] == 'contained' else 'partly'})" for i in items[:12])

        parts = []
        if established_genes:
            parts.append(f"Established {word} genes: {names(established_genes)}.")
        if established_regions:
            parts.append(f"Established {word} regions: {names(established_regions)}.")
        emerging = [g for g in genes + regions if g[key] in ("1", "2")]
        if emerging:
            parts.append(f"Little or emerging {key.upper()} evidence: {', '.join(e['name'] for e in emerging[:10])}.")
        if key == "hi":
            ar = [g for g in genes if g["hi"] == "30"]
            if ar:
                parts.append(f"Autosomal recessive genes (one copy lost is carrier status): {', '.join(g['name'] for g in ar[:10])}.")
        if benign_regions:
            parts.append(f"Regions where a {v.cnv} is unlikely to matter: "
                         + ", ".join(f"{r['name']} ({'CNV inside it' if r['relation'] == 'contains' else r['relation']})"
                                     for r in benign_regions[:5]) + ".")
        if not parts:
            parts.append(f"No ClinGen dosage curation of genes or regions overlaps this {bp(v.length)} {v.cnv}.")

        rows = [[i["name"], "region" if i in regions else "gene", SCORE_LABELS.get(i["hi"], "–"), SCORE_LABELS.get(i["ts"], "–"),
                 {"contained": "whole", "contains": "CNV inside it", "partial": "partly"}[i["relation"]]]
                for i in established_regions + established_genes + benign_regions + emerging]
        view = View(kind="table", title="ClinGen dosage curations in the CNV",
                    data={"columns": ["Name", "Kind", "HI", "TS", "Overlap"], "rows": rows})
        links = [f"https://search.clinicalgenome.org/kb/regions?type={v.build}&region=chr{v.chrom}%3A{v.pos}-{v.end}"]
        return self.ok(self.evidence(" ".join(parts), {"genes": genes, "regions": regions, "dosage": key}, links, views=[view]))
