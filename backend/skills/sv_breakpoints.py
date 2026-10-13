"""Genes at the breakpoints of an inversion, insertion, translocation or complex SV (Ensembl, ClinGen).

A balanced rearrangement changes no copy number; it matters when a breakpoint
cuts a gene, or moves a dosage-sensitive gene away from its regulatory elements
(a position effect). For every breakpoint this lists:

- the genes it lies in, and for protein-coding ones where in the canonical
  transcript (exon or intron number, inside the coding sequence or in a UTR);
- ClinGen dosage scores of those genes (haploinsufficiency, triplosensitivity);
- dosage-sensitive genes (ClinGen HI or TS 3) within NEARBY bases that are not
  cut: candidates for a position effect.

services/sv_rules.py turns this into criteria.
"""

from typing import Any, Dict, List, Optional, Tuple

import httpx

from normalization.sv import is_sv

from ._cnv import ENSEMBL
from . import _omim
from ._versions import ensembl_release
from .base import CaseContext, Skill, SkillError, SkillResult, View
from .clingen_cnv import GENE_LIST, SCORE_LABELS
from .gene_context import _cached, parse_dosage_tsv, pick

HEADERS = {"Content-Type": "application/json", "Accept": "application/json"}
NEARBY = 1_000_000  # bases either side searched for position-effect candidates (about a TAD or two)


def breakpoint_effect(gene: Dict[str, Any], transcript: Dict[str, Any], pos: int) -> Dict[str, Any]:
    """Where `pos` falls in the transcript: exon or intron (numbered 5' to 3'), and relative to the coding sequence."""
    strand = gene.get("strand", 1)
    exons = sorted(transcript.get("Exon") or [], key=lambda x: x["start"], reverse=strand == -1)
    tl = transcript.get("Translation") or {}
    cds_s, cds_e = tl.get("start"), tl.get("end")
    where, number = "outside the transcript", None
    for n, ex in enumerate(exons, 1):
        if ex["start"] <= pos <= ex["end"]:
            where, number = "exon", n
            break
    else:
        for n in range(1, len(exons)):
            a, b = exons[n - 1], exons[n]
            lo, hi = sorted((a["end"], b["start"])) if strand == 1 else sorted((b["end"], a["start"]))
            if lo < pos < hi:
                where, number = "intron", n
                break
    in_cds_span = cds_s is not None and cds_s <= pos <= cds_e
    if cds_s is None:
        part = "non-coding transcript"
    elif in_cds_span:
        part = "coding exon" if where == "exon" else "between coding exons"
    else:
        upstream = pos < cds_s if strand == 1 else pos > cds_e
        part = "5' of the coding sequence" if upstream else "3' of the coding sequence"
    return {"transcript": transcript.get("id"), "where": where, "number": number, "exon_count": len(exons),
            "in_cds_span": in_cds_span, "part": part}


class SvBreakpoints(Skill):
    name = "sv_breakpoints"
    source_name = "Ensembl"
    description = (
        "For an inversion, insertion, translocation or complex SV: the genes each breakpoint cuts (exon or intron, "
        "coding or not), their ClinGen dosage scores, and dosage-sensitive genes nearby (position-effect candidates)."
    )
    applies_to = ["sv"]
    prefetchable = True
    timeout = 90.0

    async def data_version(self, ctx: CaseContext, http: httpx.AsyncClient) -> Optional[str]:
        return await ensembl_release(http, ctx.variant.build)

    async def run(self, ctx: CaseContext, http: httpx.AsyncClient, **args: Any) -> SkillResult:
        v = ctx.variant
        if not is_sv(v):
            raise SkillError("only for structural variants")
        server = ENSEMBL.get(v.build)
        if not server:
            raise SkillError(f"Ensembl has no {v.build} server.")

        async def fetch_dosage():
            r = await http.get(GENE_LIST.format(build=v.build), timeout=60)
            r.raise_for_status()
            return parse_dosage_tsv(r.text)

        try:
            dosage_rows = await _cached("dosage" if v.build == "GRCh38" else f"dosage_{v.build}", fetch_dosage)
        except Exception:
            dosage_rows = None
        dosage = {pick(r, "Gene Symbol").upper(): (pick(r, "Haploinsufficiency Score"), pick(r, "Triplosensitivity Score"))
                  for r in dosage_rows or []}

        points: List[Dict[str, Any]] = []
        lookups: List[Tuple[Dict[str, Any], int]] = []
        for chrom, pos in v.breakpoints():
            lo, hi = max(1, pos - NEARBY), pos + NEARBY
            r = await http.get(f"{server}/overlap/region/human/{chrom}:{lo}-{hi}", params={"feature": "gene"}, headers=HEADERS)
            r.raise_for_status()
            cut, near = [], []
            for g in r.json():
                sym = g.get("external_name") or g.get("gene_id") or g["id"]
                hi_s, ts_s = dosage.get(sym.upper(), ("", ""))
                entry = {"symbol": sym, "gene_id": g.get("gene_id") or g["id"], "biotype": g.get("biotype"),
                         "start": g["start"], "end": g["end"], "strand": g.get("strand", 1), "hi": hi_s, "ts": ts_s}
                if g["start"] <= pos <= g["end"]:
                    cut.append(entry)
                    if entry["biotype"] == "protein_coding":
                        lookups.append((entry, pos))
                elif "3" in (hi_s, ts_s):
                    entry["distance"] = min(abs(pos - g["start"]), abs(pos - g["end"]))
                    near.append(entry)
            near.sort(key=lambda e: e["distance"])
            points.append({"chrom": chrom, "pos": pos, "genes": cut, "nearby_dosage": near[:10]})

        if lookups:
            ids = list(dict.fromkeys(e["gene_id"] for e, _ in lookups))
            r = await http.post(f"{server}/lookup/id", json={"ids": ids, "expand": 1}, headers=HEADERS)
            r.raise_for_status()
            looked = r.json() or {}
            for entry, pos in lookups:
                transcripts = (looked.get(entry["gene_id"]) or {}).get("Transcript") or []
                tx = next((t for t in transcripts if t.get("is_canonical")), None)
                if tx:
                    entry["effect"] = breakpoint_effect(entry, tx, pos)

        # An inversion with both breakpoints in the same intron of one gene inverts no exon.
        if v.sv_type == "INV" and len(points) == 2:
            for g in points[0]["genes"]:
                other = next((h for h in points[1]["genes"] if h["gene_id"] == g["gene_id"]), None)
                e1, e2 = g.get("effect"), (other or {}).get("effect")
                if e1 and e2 and e1["where"] == e2["where"] == "intron" and e1["number"] == e2["number"]:
                    g["same_intron"] = other["same_intron"] = True

        coding_cut = list(dict.fromkeys(g["symbol"] for p in points for g in p["genes"] if g["biotype"] == "protein_coding"))
        ctx.annotations["sv_breakpoints"] = points
        if len(coding_cut) == 1:
            ctx.annotations["gene"] = coding_cut[0]

        parts = []
        for p in points:
            genes = [g for g in p["genes"] if g["biotype"] == "protein_coding"] or p["genes"]
            if genes:
                desc = []
                for g in genes[:4]:
                    e = g.get("effect")
                    loc = f" ({e['where']} {e['number']} of {e['exon_count'] if e['where'] == 'exon' else e['exon_count'] - 1}, {e['part']})" \
                        if e and e["number"] else (f" ({e['part']})" if e else "")
                    score = f", ClinGen HI {SCORE_LABELS.get(g['hi'], g['hi'])}" if g["hi"] else ""
                    desc.append(f"{g['symbol']}{loc}{score}")
                parts.append(f"Breakpoint {p['chrom']}:{p['pos']:,} lies in {'; '.join(desc)}.")
            else:
                parts.append(f"Breakpoint {p['chrom']}:{p['pos']:,} lies outside genes.")
            if p["nearby_dosage"]:
                parts.append("Dosage-sensitive genes within 1 Mb: " + ", ".join(
                    f"{n['symbol']} ({n['distance'] / 1000:.0f} kb)" for n in p["nearby_dosage"][:5]) + ".")
        if dosage_rows is None:
            parts.append("ClinGen dosage scores could not be fetched.")

        omim = _omim.load()  # None without a local OMIM file: no OMIM column then
        if omim is not None:
            for g in [g for p in points for g in p["genes"]] + [n for p in points for n in p["nearby_dosage"]]:
                g["omim"] = _omim.gene_flag(g["symbol"], omim)
            morbid = list(dict.fromkeys(g["symbol"] for p in points for g in p["genes"]
                                        if g["biotype"] == "protein_coding" and g["omim"]["morbid"]))
            ctx.annotations["omim_morbid_genes"] = morbid
            if morbid:
                parts.append(f"OMIM morbid gene{'s' if len(morbid) > 1 else ''} at a breakpoint: {', '.join(morbid)}.")
        extra = (lambda g: [_omim.cell(g.get("omim"))]) if omim is not None else (lambda g: [])
        rows = [[f"{p['chrom']}:{p['pos']:,}", g["symbol"], g["biotype"],
                 (f"{g['effect']['where']} {g['effect']['number'] or ''}, {g['effect']['part']}" if g.get("effect") else "–"),
                 SCORE_LABELS.get(g["hi"], "–"), SCORE_LABELS.get(g["ts"], "–")] + extra(g) for p in points for g in p["genes"]]
        rows += [[f"{p['chrom']}:{p['pos']:,}", n["symbol"], n["biotype"], f"{n['distance'] / 1000:.0f} kb away",
                  SCORE_LABELS.get(n["hi"], "–"), SCORE_LABELS.get(n["ts"], "–")] + extra(n) for p in points for n in p["nearby_dosage"]]
        view = View(kind="table", title="Genes at and near the breakpoints",
                    caption=f"OMIM: {omim['source']}." if omim is not None else None,
                    data={"columns": ["Breakpoint", "Gene", "Type", "Where", "HI", "TS"] + (["OMIM"] if omim is not None else []),
                          "rows": rows})
        links = [f"https://www.ensembl.org/Homo_sapiens/Location/View?r={c}:{max(1, p - 5000)}-{p + 5000}" for c, p in v.breakpoints()]
        return self.ok(self.evidence(" ".join(parts), {"breakpoints": points, "dosage_available": dosage_rows is not None},
                                     links, views=[view]))
