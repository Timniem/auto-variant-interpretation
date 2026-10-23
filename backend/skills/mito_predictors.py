"""MitoTIP, the pathogenicity predictor for mitochondrial tRNA variants, from a local table (no API, no model
run here): a score from conservation, position in the tRNA structure and how often the variant and its
neighbours are seen (Sonney et al. 2017). Every possible tRNA SNV is scored.
DATA/mitotip_scores.txt (python scripts/download_data.py mitotip), or VARIANT_INTERPRETER_MITOTIP_PATH.

The nuclear predictors (REVEL, AlphaMissense, SpliceAI) do not cover mtDNA, and mtDNA genes are not spliced.
Missense variants in the 13 mtDNA-encoded proteins get no calibrated prediction here, so PP3/BP4 stay unset
for them. services/mito_rules.py turns the MitoTIP class into one PP3 or BP4 (supporting, ClinGen mtDNA
specification); gnomAD's MitoTIP score is used when this table is missing.
"""

import asyncio
from typing import Any, Optional, Tuple

import httpx

from ._mito_files import load_table, number
from ._sv_files import find
from .base import CaseContext, Score, Skill, SkillError, SkillResult

MITOTIP_PATTERNS = ["mitotip_scores.txt*", "*mitotip*.txt*", "*MitoTIP*", "*mitotip*"]
MITOTIP_COLUMNS = {"pos": ["position", "pos", "start"], "ref": ["rcrs", "ref", "reference"],
                   "alt": ["alt", "alternate", "alternative"], "score": ["mitotipscore", "mitotip", "score", "rawscore"],
                   "quartile": ["quartile"]}

# MitoTIP raw-score quartiles over all possible tRNA SNVs (MITOMAP, MitoTipInfo)
MITOTIP_BANDS = [(16.25, "likely pathogenic"), (12.66, "possibly pathogenic"), (8.44, "possibly benign")]
MITOTIP_THRESHOLD = "> 16.25 (top quartile, likely pathogenic) PP3; < 8.44 (bottom quartile, likely benign) BP4"


def mitotip_class(score: float) -> str:
    return next((label for cut, label in MITOTIP_BANDS if score > cut), "likely benign")


def direction(label: str) -> Tuple[Optional[str], Optional[str]]:
    """(direction, criterion) of a MitoTIP class."""
    if label == "likely pathogenic":
        return "pathogenic", "PP3"
    if label == "likely benign":
        return "benign", "BP4"
    return "neutral", None


class MitoPredictors(Skill):
    name = "mito_predictors"
    source_name = "MitoTIP"
    description = (
        "Predict the effect of a mitochondrial tRNA variant with MitoTIP (a score made for mtDNA tRNA genes), "
        "read from a local table."
    )
    applies_to = ["mito"]
    prefetchable = True
    data_files = ["DATA/mitotip_scores.txt"]

    def missing_files(self) -> list:
        return [] if find("MITOTIP_PATH", MITOTIP_PATTERNS) else ["DATA/mitotip_scores.txt (python scripts/download_data.py mitotip)"]

    async def run(self, ctx: CaseContext, http: httpx.AsyncClient, **args: Any) -> SkillResult:
        v = ctx.variant
        if v.chrom != "MT":
            raise SkillError("only for mitochondrial DNA variants")
        path = find("MITOTIP_PATH", MITOTIP_PATTERNS)
        if not path:
            raise SkillError("MitoTIP table not found: run python scripts/download_data.py mitotip, "
                             "or set VARIANT_INTERPRETER_MITOTIP_PATH.")
        row = (await asyncio.to_thread(load_table, path, MITOTIP_COLUMNS)).get((v.pos, v.ref.upper(), v.alt.upper()))
        score = number(row.get("score")) if row else None
        data: dict = {"mitotip": None, "files": [path.name]}
        scores = []
        if score is None:
            summary = "Not scored by MitoTIP (it scores tRNA SNVs only)."
        else:
            label = mitotip_class(score)
            d, acmg = direction(label)
            data["mitotip"] = {"score": score, "class": label, "quartile": row.get("quartile")}
            scores.append(Score(tool="MitoTIP", name="score", value=score, display=f"{score:.2f} ({label})",
                                direction=d, acmg=acmg, threshold=MITOTIP_THRESHOLD))
            summary = f"MitoTIP {score:.2f}, {label}."
        return self.ok(self.evidence(summary, data, ["https://www.mitomap.org/MITOMAP/MitoTipInfo"], scores))
