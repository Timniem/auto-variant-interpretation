"""DECIPHER population CNVs: how common a deletion or duplication is in control populations.

DECIPHER's public "population CNV" download (population_cnv_grch38.txt) collects CNVs
from control cohorts (DDD parents, Affymetrix 6.0 controls, the 42M-probe array
studies...) as intervals with deletion and duplication counts and frequencies per study.
It is a local file, not an API: put it at DATA/population_cnv_grch38.txt in the project
folder (or set VARIANT_INTERPRETER_DECIPHER_CNV_PATH). Columns:

    #population_cnv_id chr start end deletion_observations deletion_frequency deletion_standard_error
    duplication_observations duplication_frequency duplication_standard_error observations frequency
    standard_error type sample_size study

Frequencies are per individual in the study (observations / sample_size). Records of
the same type are matched to the CNV like gnomAD-SV's (skills/gnomad_sv.summarize), so
services/cnv_rules.py applies 4O to either source. A frequency counts as common only in
a study of at least MIN_SAMPLES people: the small array studies (40 samples) are listed
but too small to call anything common.
"""

import os
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import httpx

from normalization.sv import is_cnv
from appenv import env

from ._cnv import bp, coverage, reciprocal, relation
from .base import CaseContext, Skill, SkillError, SkillResult, View

BACKEND_DIR = Path(__file__).resolve().parent.parent
CANDIDATES = [BACKEND_DIR.parent / "DATA" / "population_cnv_grch38.txt", BACKEND_DIR / "DATA" / "population_cnv_grch38.txt"]
COMMON_FREQUENCY = 0.01
MIN_SAMPLES = 100
_index: Dict[str, Any] = {}  # path, mtime and records by chromosome


def data_path() -> Optional[Path]:
    path = env("DECIPHER_CNV_PATH")
    if path:
        return Path(path)
    return next((p for p in CANDIDATES if p.exists()), None)


def _float(x: str) -> float:
    try:
        return float(x)
    except ValueError:
        return 0.0


def load(path: Path) -> Dict[str, List[Dict[str, Any]]]:
    """Records by chromosome; read once and again only when the file changes."""
    mtime = path.stat().st_mtime
    if _index.get("path") == str(path) and _index.get("mtime") == mtime:
        return _index["by_chrom"]
    by_chrom: Dict[str, List[Dict[str, Any]]] = {}
    header: Optional[List[str]] = None
    with open(path, encoding="utf-8", errors="replace") as fh:
        for line in fh:
            fields = line.rstrip("\n\r").split("\t")
            if line.startswith("#"):
                header = [f.lstrip("#").strip() for f in fields]
                continue
            if not header or len(fields) < len(header):
                continue
            row = dict(zip(header, fields))
            chrom = row["chr"].removeprefix("chr")
            by_chrom.setdefault(chrom, []).append({
                "id": row["population_cnv_id"], "start": int(row["start"]), "end": int(row["end"]),
                "DEL": (int(_float(row["deletion_observations"])), _float(row["deletion_frequency"])),
                "DUP": (int(_float(row["duplication_observations"])), _float(row["duplication_frequency"])),
                "sample_size": int(_float(row["sample_size"])), "study": row["study"],
            })
    _index.update(path=str(path), mtime=mtime, by_chrom=by_chrom)
    return by_chrom


def summarize(start: int, end: int, sv_type: str, records: List[Dict[str, Any]]) -> Dict[str, Any]:
    """Same-type DECIPHER population CNVs overlapping start..end, in gnomad_sv.summarize's shape."""
    matches = []
    for r in records:
        observations, frequency = r[sv_type]
        if not observations:
            continue
        rel = relation(start, end, r["start"], r["end"])
        if rel is None:
            continue
        matches.append({"variant_id": f"DECIPHER {r['id']} ({r['study']}, n={r['sample_size']})", "type": sv_type,
                        "start": r["start"], "end": r["end"], "af": frequency, "ac": observations, "an": r["sample_size"],
                        "study": r["study"], "relation": rel, "reciprocal_overlap": round(reciprocal(start, end, r["start"], r["end"]), 3)})
    matches.sort(key=lambda m: (m["reciprocal_overlap"], m["af"]), reverse=True)
    common = [m for m in matches if m["af"] >= COMMON_FREQUENCY and m["an"] >= MIN_SAMPLES]
    return {
        "matches": matches[:50],
        "best": matches[0] if matches else None,
        "common": common[:20],
        "common_coverage": round(coverage(start, end, [(m["start"], m["end"]) for m in common]), 3),
        "max_af_similar": max((m["af"] for m in matches if m["reciprocal_overlap"] >= 0.5 and m["an"] >= MIN_SAMPLES), default=0.0),
        "dataset": "DECIPHER population CNVs",
        "frequency_unit": "individuals",
    }


class DecipherCnv(Skill):
    name = "decipher_cnv"
    source_name = "DECIPHER"
    description = (
        "Population frequency of a deletion or duplication from DECIPHER's population CNV data (control cohorts such as "
        "DDD parents and array studies): same-type CNVs by reciprocal overlap, and how much of the CNV common ones cover."
    )
    applies_to = ["cnv"]
    prefetchable = True
    timeout = 60.0
    data_files = ["DATA/population_cnv_grch38.txt"]

    def missing_files(self) -> list:
        path = data_path()
        return [] if path and path.exists() else ["DATA/population_cnv_grch38.txt (python scripts/download_data.py decipher)"]

    async def run(self, ctx: CaseContext, http: httpx.AsyncClient, **args: Any) -> SkillResult:
        v = ctx.variant
        if not is_cnv(v):
            raise SkillError("only for CNVs")
        if v.build != "GRCh38":
            raise SkillError(f"The DECIPHER population CNV file is GRCh38; this CNV is on {v.build}.")
        path = data_path()
        if not path or not path.exists():
            raise SkillError("DECIPHER population CNV file not found: put population_cnv_grch38.txt in the DATA folder "
                             "of the project, or set VARIANT_INTERPRETER_DECIPHER_CNV_PATH.")
        s = summarize(v.pos, v.end, v.sv_type, load(path).get(v.chrom, []))
        kind = "deletions" if v.sv_type == "DEL" else "duplications"
        if not s["matches"]:
            text = f"No DECIPHER population {kind} overlap this {bp(v.length)} {v.cnv}."
        else:
            best = s["best"]
            text = (f"{len(s['matches'])} DECIPHER population {kind} overlap this {bp(v.length)} {v.cnv}; the closest "
                    f"({best['variant_id']}) shares {best['reciprocal_overlap']:.0%} reciprocal overlap and is seen in "
                    f"{best['ac']} of {best['an']} people ({best['af']:.2%}).")
            if s["common"]:
                text += (f" Common {kind} (≥ {COMMON_FREQUENCY:.0%} of people in a study of ≥ {MIN_SAMPLES}) cover "
                         f"{s['common_coverage']:.0%} of it.")
        rows = [[m["variant_id"], f"{m['start']:,}-{m['end']:,}", m["relation"], f"{m['reciprocal_overlap']:.0%}",
                 f"{m['ac']} / {m['an']}", f"{m['af']:.2%}"] for m in s["matches"][:25]]
        view = View(kind="table", title="DECIPHER population CNVs",
                    data={"columns": ["Record", "Interval", "Relation", "Reciprocal overlap", "People", "Frequency"], "rows": rows})
        links = [f"https://www.deciphergenomics.org/browser#q/grch38:{v.chrom}:{v.pos}-{v.end}/location/{v.chrom}:{v.pos}-{v.end}"]
        return self.ok(self.evidence(text, s, links, views=[view]))
