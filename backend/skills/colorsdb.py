"""CoLoRSdb: structural variants from long-read genomes of healthy individuals.

The Consortium of Long Read Sequencing database (Zenodo; PacBio HiFi genomes from population
and control cohorts) calls insertions, deletions, inversions, duplications and breakends that
short reads miss, mostly in repeats. It is a local VCF, not an API: put the SV VCF
(e.g. CoLoRSdb.GRCh38.v1.x.pbsv.jasmine.vcf.gz or a sawfish one) in the DATA folder of the
project, or set VARIANT_INTERPRETER_COLORSDB_PATH. Records are matched like gnomAD-SV's (skills/gnomad_sv):
by reciprocal overlap for deletions, duplications and inversions, by breakpoint distance for
insertions and breakends, so services/cnv_rules.py and sv_rules.py use it for 4O beside gnomAD-SV.
"""

import asyncio
from typing import Any

import httpx

from ._cnv import bp, coverage
from ._sv_files import find, load_vcf
from .base import CaseContext, Skill, SkillError, SkillResult, View
from .gnomad_sv import COMMON_AF, POINT_TOLERANCE, summarize, summarize_points

PATTERNS = ["*CoLoRSdb*GRCh38*.vcf.gz", "*CoLoRSdb*GRCh38*.vcf", "*CoLoRSdb*.vcf.gz", "*CoLoRSdb*.vcf",
            "*colorsdb*.vcf.gz", "*colorsdb*.vcf"]
MIN_ALLELES = 200  # a frequency counts as common only from at least 100 genomes


class Colorsdb(Skill):
    name = "colorsdb"
    source_name = "CoLoRSdb"
    description = (
        "Population frequency of a structural variant in CoLoRSdb, long-read (PacBio HiFi) genomes of healthy "
        "individuals: same-type SVs by reciprocal overlap, or by breakpoint distance for insertions and breakends."
    )
    applies_to = ["cnv", "sv"]
    prefetchable = True
    timeout = 300.0  # the first read of the file takes a while; later ones use the cached index
    data_files = ["DATA/CoLoRSdb.GRCh38.*.pbsv.jasmine.vcf.gz"]

    def missing_files(self) -> list:
        path = find("COLORSDB_PATH", PATTERNS)
        return [] if path and path.exists() else ["the CoLoRSdb GRCh38 SV VCF in DATA (python scripts/download_data.py colorsdb)"]

    async def run(self, ctx: CaseContext, http: httpx.AsyncClient, **args: Any) -> SkillResult:
        v = ctx.variant
        if getattr(v, "kind", None) not in ("cnv", "sv"):
            raise SkillError("only for structural variants")
        if v.build != "GRCh38":
            raise SkillError(f"The CoLoRSdb file is GRCh38; this variant is on {v.build}.")
        path = find("COLORSDB_PATH", PATTERNS)
        if not path or not path.exists():
            raise SkillError("CoLoRSdb file not found: put the CoLoRSdb SV VCF (from Zenodo) in the DATA folder of the "
                             "project, or set VARIANT_INTERPRETER_COLORSDB_PATH.")
        svs = (await asyncio.to_thread(load_vcf, path)).get(v.chrom, [])
        point = v.sv_type in ("INS", "BND")
        s = summarize_points(v, svs) if point else summarize(v.pos, v.end, v.sv_type, svs)
        s["common"] = [m for m in s["common"] if (m.get("an") or 0) >= MIN_ALLELES]
        if not point:
            s["common_coverage"] = round(coverage(v.pos, v.end, [(m["start"], m["end"]) for m in s["common"]]), 3)
        else:
            s["common_coverage"] = 1.0 if s["common"] else 0.0
        s["dataset"] = "CoLoRSdb"
        s["file"] = path.name

        kind = {"DEL": "deletions", "DUP": "duplications", "INV": "inversions", "CPX": "complex SVs",
                "INS": "insertions", "BND": "translocations and breakends"}[v.sv_type]
        what = f"this {bp(v.length)} {v.cnv}" if v.sv_type in ("DEL", "DUP") else "this event"
        if not s["matches"]:
            text = f"No CoLoRSdb {kind} {'within ' + str(POINT_TOLERANCE) + ' bp of' if point else 'overlap'} {what}."
        else:
            best = s["best"]
            how = f"{best['distance']} bp away" if point else f"shares {best['reciprocal_overlap']:.0%} reciprocal overlap"
            text = (f"{len(s['matches'])} CoLoRSdb {kind} {'match' if point else 'overlap'} {what}; the closest "
                    f"({best['variant_id']}) {how} at allele frequency {best['af']:.2g}.")
            text += (f" {len(s['common'])} of them are common (AF ≥ {COMMON_AF:.0%})." if s["common"]
                     else f" None is common (AF ≥ {COMMON_AF:.0%}).")
        rows = [[m["variant_id"], f"{m['start']:,}-{m['end']:,}", m["type"],
                 f"{m['distance']} bp" if point else f"{m['reciprocal_overlap']:.0%}",
                 f"{m['ac']} / {m['an']}" if m.get("an") else "–", f"{m['af']:.2g}"] for m in s["matches"][:25]]
        view = View(kind="table", title="CoLoRSdb long-read SVs",
                    data={"columns": ["Record", "Interval", "Type", "Distance" if point else "Reciprocal overlap",
                                      "Alleles", "AF"], "rows": rows})
        return self.ok(self.evidence(text, s, ["https://colorsdb.org"], views=[view]))
