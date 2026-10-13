"""Genes a CNV removes or duplicates, from Ensembl.

For every gene in the region: whether the CNV contains it whole, cuts its 5' or
3' end, or lies inside it (both breakpoints in the gene). For protein-coding genes
that are cut, the canonical transcript's exons tell which exons and how much of
the coding sequence are affected, whether the change keeps the reading frame, and
whether nonsense-mediated decay is expected: what ACMG/ClinGen CNV criteria
2C, 2D, 2E and 2I (Riggs et al. 2020) need.
"""

from typing import Any, Dict, List, Optional

import httpx

from normalization.sv import is_cnv

from . import _omim
from ._versions import ensembl_release
from ._cnv import ENSEMBL, MAX_CNV_LENGTH, bp, chunks, relation
from .base import CaseContext, Skill, SkillError, SkillResult, View

HEADERS = {"Content-Type": "application/json", "Accept": "application/json"}
MAX_DETAILED = 12  # cut genes whose exons are looked up (there are at most a few per CNV)


def exon_effect(gene: Dict[str, Any], transcript: Dict[str, Any], start: int, end: int) -> Dict[str, Any]:
    """Which exons of the transcript the interval start..end hits, and what that does to the coding sequence."""
    strand = gene.get("strand", 1)
    exons = sorted(transcript.get("Exon") or [], key=lambda x: x["start"], reverse=strand == -1)  # 5' to 3'
    tl = transcript.get("Translation") or {}
    cds_s, cds_e = tl.get("start"), tl.get("end")
    coding_total = coding_hit = 0
    hit: List[int] = []
    for n, ex in enumerate(exons, 1):
        if cds_s is not None:
            c_s, c_e = max(ex["start"], cds_s), min(ex["end"], cds_e)
            if c_s <= c_e:
                coding_total += c_e - c_s + 1
                coding_hit += max(0, min(c_e, end) - max(c_s, start) + 1)
        if ex["start"] <= end and start <= ex["end"]:
            hit.append(n)
    last = len(exons)
    in_frame = coding_hit % 3 == 0
    # NMD is expected when the reading frame shifts upstream of the last exon junction (the 50-nt rule,
    # approximated at exon level: the change must not reach into the last or the second-to-last exon).
    nmd = bool(coding_hit) and not in_frame and bool(hit) and max(hit) < last - 1
    return {
        "transcript": transcript.get("id"),
        "exon_count": last,
        "exons_hit": hit,
        "coding_bases_hit": coding_hit,
        "coding_length": coding_total,
        "coding_fraction": round(coding_hit / coding_total, 3) if coding_total else 0.0,
        "in_frame": in_frame,
        "nmd_expected": nmd,
        "last_exon_hit": last in hit,
        "only_last_exon": hit == [last],
        "utr_only": bool(hit) and coding_hit == 0,
    }


class CnvGenes(Skill):
    name = "cnv_genes"
    source_name = "Ensembl"
    description = (
        "List the genes a CNV (large deletion or duplication) overlaps: contained whole, 5' or 3' end cut, or "
        "both breakpoints inside the gene, with the exons and coding sequence affected in each cut gene."
    )
    applies_to = ["cnv"]
    prefetchable = True
    timeout = 90.0

    async def data_version(self, ctx: CaseContext, http: httpx.AsyncClient) -> Optional[str]:
        return await ensembl_release(http, ctx.variant.build)

    async def run(self, ctx: CaseContext, http: httpx.AsyncClient, **args: Any) -> SkillResult:
        v = ctx.variant
        if not is_cnv(v):
            raise SkillError("only for CNVs")
        if v.length > MAX_CNV_LENGTH:
            raise SkillError(f"The CNV is {bp(v.length)}; gene-by-gene lookups stop at {bp(MAX_CNV_LENGTH)}.")
        server = ENSEMBL.get(v.build)
        if not server:
            raise SkillError(f"Ensembl has no {v.build} server.")

        raw: Dict[str, Dict[str, Any]] = {}
        for s, e in chunks(v.pos, v.end):
            r = await http.get(f"{server}/overlap/region/human/{v.chrom}:{s}-{e}", params={"feature": "gene"}, headers=HEADERS)
            r.raise_for_status()
            for g in r.json():
                raw[g.get("gene_id") or g["id"]] = g

        genes = []
        for gid, g in raw.items():
            rel = relation(v.pos, v.end, g["start"], g["end"])
            if rel == "contains":
                rel = "intragenic"
            elif rel == "partial":
                covers_left = v.pos <= g["start"]  # the CNV covers the gene's left (lower) end
                rel = "5prime" if covers_left == (g.get("strand", 1) == 1) else "3prime"
            genes.append({
                "gene_id": gid, "symbol": g.get("external_name") or gid, "biotype": g.get("biotype"),
                "start": g["start"], "end": g["end"], "strand": g.get("strand", 1), "overlap": rel,
                "canonical_transcript": (g.get("canonical_transcript") or "").split(".")[0] or None,
            })
        genes.sort(key=lambda g: g["start"])

        cut = [g for g in genes if g["biotype"] == "protein_coding" and g["overlap"] != "contained"][:MAX_DETAILED]
        if cut:
            r = await http.post(f"{server}/lookup/id", json={"ids": [g["gene_id"] for g in cut], "expand": 1}, headers=HEADERS)
            r.raise_for_status()
            looked = r.json() or {}
            for g in cut:
                info = looked.get(g["gene_id"]) or {}
                transcripts = info.get("Transcript") or []
                tx = next((t for t in transcripts if t.get("is_canonical")), None) or \
                    next((t for t in transcripts if (t.get("id") or "") == g["canonical_transcript"]), None)
                if tx:
                    g["effect"] = exon_effect(g, tx, v.pos, v.end)

        coding = [g for g in genes if g["biotype"] == "protein_coding"]
        omim = _omim.load()  # None without a local OMIM file: no OMIM column then
        if omim is not None:
            for g in genes:
                g["omim"] = _omim.gene_flag(g["symbol"], omim)
            ctx.annotations["omim_morbid_genes"] = [g["symbol"] for g in coding if g["omim"]["morbid"]]
        ctx.annotations["cnv_genes"] = genes
        ctx.annotations["protein_coding_genes"] = len(coding)
        if len(coding) == 1:
            ctx.annotations["gene"] = coding[0]["symbol"]
            ctx.annotations["gene_id"] = coding[0]["gene_id"]

        whole = [g["symbol"] for g in coding if g["overlap"] == "contained"]
        partial = [g for g in coding if g["overlap"] != "contained"]
        verb = "deletes" if v.sv_type == "DEL" else "duplicates"
        parts = [f"The {bp(v.length)} {v.cnv} overlaps {len(coding)} protein-coding gene{'s' if len(coding) != 1 else ''}"
                 + (f" and {len(genes) - len(coding)} other gene{'s' if len(genes) - len(coding) != 1 else ''}" if len(genes) > len(coding) else "")
                 + "."]
        if whole:
            parts.append(f"It {verb} {', '.join(whole[:25])}{' …' if len(whole) > 25 else ''} entirely.")
        for g in partial:
            where = {"intragenic": "lies inside", "5prime": "cuts the 5' end of", "3prime": "cuts the 3' end of"}[g["overlap"]]
            eff = g.get("effect")
            detail = ""
            if eff and eff["exons_hit"]:
                ex = eff["exons_hit"]
                detail = (f" (exon{'s' if len(ex) > 1 else ''} {ex[0]}{'-' + str(ex[-1]) if len(ex) > 1 else ''} of {eff['exon_count']}, "
                          + ("UTR only" if eff["utr_only"] else f"{eff['coding_fraction']:.0%} of the coding sequence, "
                             + ("in frame" if eff["in_frame"] else "frameshift") + (", NMD expected" if eff["nmd_expected"] else ""))
                          + ")")
            elif eff:
                detail = " (no exon affected)"
            parts.append(f"It {where} {g['symbol']}{detail}.")
        if omim is not None:
            morbid = ctx.annotations["omim_morbid_genes"]
            parts.append(f"{len(morbid)} of the protein-coding genes {'is' if len(morbid) == 1 else 'are'} OMIM morbid"
                         + (f": {', '.join(morbid[:25])}{' …' if len(morbid) > 25 else ''}." if morbid else "."))

        rows = [[g["symbol"], g["biotype"], {"contained": "whole gene", "intragenic": "inside gene", "5prime": "5' end",
                                            "3prime": "3' end"}[g["overlap"]],
                 ", ".join(str(n) for n in (g.get("effect") or {}).get("exons_hit", [])) or "–",
                 f"{v.chrom}:{g['start']:,}-{g['end']:,}"] + ([_omim.cell(g.get("omim"))] if omim is not None else [])
                for g in genes]
        view = View(kind="table", title="Genes in the CNV",
                    caption=f"OMIM: {omim['source']}." if omim is not None else None,
                    data={"columns": ["Gene", "Type", "Overlap", "Exons hit", "Location"] + (["OMIM"] if omim is not None else []),
                          "rows": rows})
        links = [f"https://www.ensembl.org/Homo_sapiens/Location/View?r={v.chrom}:{v.pos}-{v.end}"]
        return self.ok(self.evidence(" ".join(parts), {"genes": genes, "protein_coding": len(coding),
                                                       "contained": len(whole), "cut": [g["symbol"] for g in partial]},
                                     links, views=[view]))
