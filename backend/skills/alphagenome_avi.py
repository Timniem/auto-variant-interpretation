"""AlphaGenome Variant Impact (AVI) score from the AlphaGenome Atlas.

AVI is one number per single-nucleotide variant that combines AlphaGenome's
regulatory predictions with AlphaMissense, pre-computed for every possible SNV
on GRCh38. The Atlas also returns how much each modality (splicing,
AlphaMissense, RNA-seq, conservation, ...) contributed.

Needs alphagenome >= 0.9.0 (the first release with the Atlas client) and an AlphaGenome API key (ALPHAGENOME_API_KEY,
set in Settings or the environment). Docs: https://www.alphagenomedocs.com
"""

import asyncio
import math
import threading
from typing import Any, Dict, List, Optional, Tuple

import httpx

import settings

from .base import CaseContext, Score, Skill, SkillError, SkillResult

SCORERS = ["AVI_SCORE", "AVI_SCORE_FEATURE_IMPORTANCE"]
ATLAS_URL = "https://alphagenome.google/atlas"

# AVI Phred bands from DeepMind's AVI skill: Phred = -10 * log10(top fraction).
PHRED_BANDS = [(40, "top 0.01%, highest impact"), (30, "top 0.1%, very high impact"), (20, "top 1%, high impact"),
               (15, "top 3.2%, moderate-to-high impact"), (10, "top 10%, moderate impact"), (0, "bottom 90%, low impact")]

_clients: Dict[str, Any] = {}
_clients_lock = threading.Lock()


def _atlas_client(api_key: str) -> Any:
    """One gRPC channel per key, reused across variants."""
    with _clients_lock:
        if api_key not in _clients:
            from alphagenome.atlas import atlas

            _clients[api_key] = atlas.create(api_key, timeout=20)
        return _clients[api_key]


def phred_from_quantile(quantile: float) -> float:
    """Calibrated quantile (CDF, 1 = most extreme) to Phred scale."""
    tail = max(1.0 - float(quantile), 1e-7)
    return -10.0 * math.log10(tail)


def band(phred: float) -> str:
    return next(label for cutoff, label in PHRED_BANDS if phred >= cutoff)


def _first(matrix: Any) -> Optional[float]:
    try:
        value = float(matrix[0, 0])
    except (IndexError, TypeError, ValueError):
        return None
    return None if math.isnan(value) else value


def read_avi(results: Dict[str, Any]) -> Dict[str, Any]:
    """Pull the AVI numbers out of the Atlas result (one AnnData per scorer)."""
    out: Dict[str, Any] = {}
    avi = results.get("AVI_SCORE")
    if avi is not None and avi.n_obs:
        out["raw"] = _first(avi.X)
        quantiles = avi.layers.get("quantiles") if avi.layers is not None else None
        if quantiles is not None:
            out["quantile"] = _first(quantiles)
        if out.get("quantile") is not None:
            out["phred"] = phred_from_quantile(out["quantile"])
            out["top_percent"] = 100.0 * 10 ** (-out["phred"] / 10)

    fi = results.get("AVI_SCORE_FEATURE_IMPORTANCE")
    if fi is not None and fi.n_obs:
        names = _feature_names(fi)
        values = [float(v) for v in fi.X[0]]
        ranked = sorted(zip(names, values), key=lambda nv: abs(nv[1]), reverse=True)
        out["features"] = [{"feature": n, "importance": v} for n, v in ranked if not math.isnan(v)]
    return out


def _feature_names(adata: Any) -> List[str]:
    for column in ("name", "feature", "feature_name", "modality"):
        if column in adata.var.columns:
            return [str(x) for x in adata.var[column]]
    return [str(x) for x in adata.var.index]


def _pretty(feature: str) -> str:
    return feature.removeprefix("fi_").replace("_", " ").title().replace("Rna", "RNA").replace("Chip", "ChIP")


class AlphaGenomeAvi(Skill):
    name = "alphagenome_avi"
    source_name = "AlphaGenome"
    description = (
        "Get the AlphaGenome Variant Impact (AVI) score for this single-nucleotide variant from the "
        "AlphaGenome Atlas: a Phred-scaled genome-wide rank of predicted molecular impact that combines "
        "regulatory effects (expression, splicing, chromatin) with AlphaMissense, plus which modality "
        "drives it. Phred 20 means top 1% of all possible SNVs. Not calibrated for ACMG on its own."
    )
    required_secrets = ["ALPHAGENOME_API_KEY"]
    # The Atlas client arrived in alphagenome 0.9.0 (September 2026).
    required_packages = {"alphagenome.atlas": "alphagenome>=0.9.0"}
    prefetchable = True
    # Checked before the skill runs: an indel or a GRCh37-only variant is skipped, not an error.
    applies_to = ["snv", "grch38"]
    timeout = 60.0

    async def run(self, ctx: CaseContext, http: httpx.AsyncClient, **args: Any) -> SkillResult:
        v = ctx.variant
        if v.build != "GRCh38":
            raise SkillError("the AlphaGenome Atlas covers GRCh38 only")
        if len(v.ref) != 1 or len(v.alt) != 1:
            raise SkillError("AVI scores exist for single-nucleotide variants only")
        api_key = settings.get_secret("ALPHAGENOME_API_KEY")
        results = await asyncio.to_thread(self._query, api_key, v.ucsc_chrom, v.pos, v.ref, v.alt)
        avi = read_avi(results)
        if avi.get("phred") is None and avi.get("raw") is None:
            raise SkillError("the Atlas returned no AVI score for this variant")
        return self.ok(self.evidence(self._summary(avi), avi, [ATLAS_URL], self._scores(avi)))

    @staticmethod
    def _query(api_key: str, chrom: str, pos: int, ref: str, alt: str) -> Dict[str, Any]:
        from alphagenome.data import genome

        variant = genome.Variant(chromosome=chrom, position=pos, reference_bases=ref, alternate_bases=alt)
        try:
            return dict(_atlas_client(api_key).query_variant(variant, requested_scorers=SCORERS))
        except PermissionError as exc:
            raise SkillError(f"AlphaGenome rejected the API key: {exc}") from exc
        except (ValueError, IndexError) as exc:
            raise SkillError(f"AlphaGenome Atlas: {exc}") from exc
        except TimeoutError as exc:
            raise SkillError("AlphaGenome Atlas did not answer in time") from exc

    @staticmethod
    def _top(avi: Dict[str, Any], n: int = 3) -> List[Tuple[str, float]]:
        return [(_pretty(f["feature"]), f["importance"]) for f in avi.get("features", [])[:n]]

    def _summary(self, avi: Dict[str, Any]) -> str:
        parts = []
        if avi.get("phred") is not None:
            parts.append(f"AlphaGenome AVI Phred {avi['phred']:.1f} ({band(avi['phred'])}; top {avi['top_percent']:.3g}% of SNVs)")
        if avi.get("raw") is not None:
            parts.append(f"raw {avi['raw']:.3g}")
        top = self._top(avi)
        if top:
            parts.append("driven by " + ", ".join(f"{name} ({value:+.2f})" for name, value in top))
        return "; ".join(parts) + "."

    def _scores(self, avi: Dict[str, Any]) -> List[Score]:
        scores = []
        if avi.get("phred") is not None:
            phred = avi["phred"]
            direction = "pathogenic" if phred >= 20 else ("benign" if phred < 10 else "neutral")
            scores.append(Score(tool="AlphaGenome AVI", name="Phred", value=round(phred, 2),
                                display=f"{phred:.1f} (top {avi['top_percent']:.3g}%)", direction=direction,
                                threshold=">= 20 top 1% high impact, < 10 bottom 90% low impact "
                                          "(DeepMind bands; not calibrated for ACMG)"))
        if avi.get("raw") is not None:
            scores.append(Score(tool="AlphaGenome AVI", name="raw score", value=avi["raw"], display=f"{avi['raw']:.3g}"))
        top = self._top(avi, 1)
        if top:
            scores.append(Score(tool="AlphaGenome AVI", name="top modality", value=top[0][0],
                                display=f"{top[0][0]} ({top[0][1]:+.2f})",
                                threshold="feature importance (SHAP) of the modality that drives the score"))
        return scores

