"""DGV Gold Standard: curated deletions and duplications from healthy controls.

The Database of Genomic Variants' Gold Standard set merges CNV calls from many control studies
(arrays and sequencing) into variants seen in at least two studies or two samples, each with a
frequency among the samples tested. It is a local GFF3, not an API: put DGV.GS.hg38.gff3 (from
dgv.tcag.ca, Downloads) in the DATA folder of the project, or set VARIANT_INTERPRETER_DGV_GS_PATH. Each variant
spans several rows (outer and inner boundaries); the inner one is matched to the CNV like
gnomAD-SV's (skills/gnomad_sv.summarize), so services/cnv_rules.py applies 4O to it as well.
"""

import asyncio
from typing import Any

import httpx

from normalization.sv import is_cnv

from ._cnv import bp, coverage
from ._sv_files import find, load_dgv_gs
from .base import CaseContext, Skill, SkillError, SkillResult, View
from .gnomad_sv import COMMON_AF, summarize

PATTERNS = ["DGV.GS.hg38.gff3", "DGV.GS*hg38*.gff3", "DGV.GS*.gff3", "*DGV*GS*.gff3*"]
MIN_SAMPLES = 100  # a frequency counts as common only among at least this many samples tested


class DgvGs(Skill):
    name = "dgv_gs"
    source_name = "DGV Gold Standard"
    description = (
        "Population frequency of a deletion or duplication in the DGV Gold Standard (curated CNVs from healthy controls "
        "seen in several studies): same-type variants by reciprocal overlap, and how much of the CNV common ones cover."
    )
    applies_to = ["cnv"]
    prefetchable = True
    timeout = 120.0
    data_files = ["DATA/DGV.GS.hg38.gff3"]

    def missing_files(self) -> list:
        path = find("DGV_GS_PATH", PATTERNS)
        return [] if path and path.exists() else ["DATA/DGV.GS.hg38.gff3 (python scripts/download_data.py dgv)"]

    async def run(self, ctx: CaseContext, http: httpx.AsyncClient, **args: Any) -> SkillResult:
        v = ctx.variant
        if not is_cnv(v):
            raise SkillError("only for CNVs")
        if v.build != "GRCh38":
            raise SkillError(f"The DGV Gold Standard file is GRCh38 (hg38); this CNV is on {v.build}.")
        path = find("DGV_GS_PATH", PATTERNS)
        if not path or not path.exists():
            raise SkillError("DGV Gold Standard file not found: put DGV.GS.hg38.gff3 in the DATA folder of the project, "
                             "or set VARIANT_INTERPRETER_DGV_GS_PATH.")
        records = (await asyncio.to_thread(load_dgv_gs, path)).get(v.chrom, [])
        s = summarize(v.pos, v.end, v.sv_type, records)
        s["common"] = [m for m in s["common"] if (m.get("an") or 0) >= MIN_SAMPLES]
        s["common_coverage"] = round(coverage(v.pos, v.end, [(m["start"], m["end"]) for m in s["common"]]), 3)
        s["max_af_similar"] = max((m["af"] for m in s["matches"] if m["reciprocal_overlap"] >= 0.5
                                   and (m.get("an") or 0) >= MIN_SAMPLES), default=0.0)
        s["dataset"] = "DGV Gold Standard"
        kind = "deletions" if v.sv_type == "DEL" else "duplications"
        if not s["matches"]:
            text = f"No DGV Gold Standard {kind} overlap this {bp(v.length)} {v.cnv}."
        else:
            best = s["best"]
            text = (f"{len(s['matches'])} DGV Gold Standard {kind} overlap this {bp(v.length)} {v.cnv}; the closest "
                    f"({best['variant_id']}) shares {best['reciprocal_overlap']:.0%} reciprocal overlap and is seen in "
                    f"{best['af']:.2%} of {best['an'] or '?'} samples tested.")
            if s["common"]:
                text += (f" Common {kind} (≥ {COMMON_AF:.0%} of at least {MIN_SAMPLES} samples) cover "
                         f"{s['common_coverage']:.0%} of it.")
        rows = [[m["variant_id"], f"{m['start']:,}-{m['end']:,}", m["relation"], f"{m['reciprocal_overlap']:.0%}",
                 f"{m['ac']} / {m['an']}" if m.get("an") else "–", f"{m['af']:.2%}"] for m in s["matches"][:25]]
        view = View(kind="table", title="DGV Gold Standard",
                    data={"columns": ["Variant", "Inner interval", "Relation", "Reciprocal overlap", "Samples", "Frequency"],
                          "rows": rows})
        links = [f"http://dgv.tcag.ca/gb2/gbrowse/dgv2_hg38/?name=chr{v.chrom}:{v.pos}-{v.end}"]
        return self.ok(self.evidence(text, s, links, views=[view]))
