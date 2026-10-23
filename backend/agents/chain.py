"""Loads chain definitions (agents/chains/*.yaml) and runs a chain for one variant: its skills in
order, then fixed rules over their results. No LLM is involved."""

import urllib.parse
from pathlib import Path
from typing import Any, Awaitable, Callable, Dict, List, Optional

import yaml
from pydantic import BaseModel, Field

from services.acmg_rules import FRAMEWORKS, RULES, apply_rules
from services.cnv_rules import score_cnv
from services.mito_rules import apply_mito_rules
from services.sv_rules import score_sv
from services.tr_rules import score_tr
from normalization.sv import is_cnv, is_mito, is_sv, is_tr
from skills import CaseContext, SkillResult
from skills import registry

Emit = Callable[[str, Dict[str, Any]], Awaitable[None]]

CHAINS_DIR = Path(__file__).parent / "chains"


class ChainSpec(BaseModel):
    name: str
    description: str = ""
    prefetch: List[str] = Field(default_factory=list)  # skills run in this order; their results are scored by rules
    listed: bool = True  # False: picked automatically (the CNV chain), not offered as a choice


def list_chains() -> List[Dict[str, str]]:
    chains = (load_chain(p.stem) for p in sorted(CHAINS_DIR.glob("*.yaml")))
    return [{"name": c.name, "description": c.description} for c in chains if c.listed]


def load_chain(name: str) -> ChainSpec:
    path = CHAINS_DIR / f"{name}.yaml"
    if not path.is_file():
        raise KeyError(f"Unknown chain '{name}'")
    return ChainSpec.model_validate(yaml.safe_load(path.read_text()))


def _literature_queries(results: List[Any]) -> List[Dict[str, Any]]:
    """The literature searches run for this variant: source, query, papers found and a link to see them."""
    out, seen = [], set()
    for r in results:
        if r.skill != "pubmed_literature" or not r.ok:
            continue
        for e in r.evidence:
            data = e.data or {}
            searches = data.get("searches") or ([data] if data.get("query") and "count" in data else [])
            for s in searches:
                if s.get("query") and s["query"] not in seen:
                    seen.add(s["query"])
                    link = s.get("link", "https://pubmed.ncbi.nlm.nih.gov/?" + urllib.parse.urlencode({"term": s["query"]}))
                    out.append({"source": s.get("source", "PubMed"), "query": s["query"], "count": s.get("count", 0),
                                "translation": s.get("translation"), "link": link, "note": s.get("note")})
    return out


def _literature(results: List[SkillResult]) -> List[Dict[str, Any]]:
    """Every paper the literature search found, newest first as the tool returned them."""
    out, seen = [], set()
    for r in results:
        for e in r.evidence:
            pmid = e.data.get("pmid")
            if not pmid or pmid in seen:
                continue
            seen.add(pmid)
            out.append({
                "pmid": pmid,
                "title": e.data.get("title"),
                "year": e.data.get("year"),
                "journal": e.data.get("journal"),
                "link": f"https://pubmed.ncbi.nlm.nih.gov/{pmid}/",
                "accessed": e.accessed,
            })
    return out


def score(ctx: CaseContext, results: List[SkillResult]) -> tuple:
    """(assessment under the default rule set, assessments under every rule set). Every rule set is scored,
    so the sidebar can switch between them without re-running the job."""
    if is_cnv(ctx.variant):  # CNVs have their own points system (Riggs 2020), with no alternative rule sets
        cnv = score_cnv(ctx, results)
        return cnv, {"cnv": cnv}
    if is_tr(ctx.variant):  # tandem repeats: repeat count against the disease locus' ranges (services/tr_rules.py)
        tr = score_tr(ctx, results)
        return tr, {"tr": tr}
    if is_sv(ctx.variant):  # other SVs: by their breakpoints (services/sv_rules.py)
        sv = score_sv(ctx, results)
        return sv, {"sv": sv}
    rules = apply_mito_rules if is_mito(ctx.variant) else apply_rules  # mtDNA: ClinGen mtDNA specification
    by_framework = {fw: rules(ctx, results, fw) for fw in FRAMEWORKS}
    return by_framework[RULES["framework"]], by_framework


def _record(ctx: CaseContext, results: List[SkillResult], failed: List[Dict[str, Any]]) -> Dict[str, Any]:
    acmg, by_framework = score(ctx, results)
    return {
        "variant": {**ctx.variant.model_dump(), "variant_id": ctx.variant.variant_id, "build_variant_id": ctx.variant.build_variant_id},
        "annotations": ctx.annotations,
        "evidence": [e.model_dump() for r in results for e in r.evidence],
        "scores": [sc.model_dump() for r in results for e in r.evidence for sc in e.scores],
        "failed_tools": failed,
        "literature": _literature(results),
        "literature_queries": _literature_queries(results),
        "acmg": acmg,
        "acmg_by_framework": by_framework,
    }


def rescore(ctx: CaseContext, results: List[SkillResult], previous: Dict[str, Any], failed: List[Dict[str, Any]]) -> Dict[str, Any]:
    """The variant's result record again after some tools were rerun."""
    return {**previous, **_record(ctx, results, failed)}


async def run_chain(chain: ChainSpec, ctx: CaseContext, emit: Emit,
                    keep: Optional[Callable[[SkillResult], None]] = None) -> Dict[str, Any]:
    """Run the chain's skills, then score their results by rules. Returns the variant's result record.
    `keep` receives each result (failed ones too), so the toolbox can show it without calling the
    tool again and a failed tool can be rerun later (rescore)."""
    results: List[SkillResult] = []
    errors: List[tuple] = []
    for name in chain.prefetch:
        if not registry.is_available(name) or registry.not_applicable(registry.get(name), ctx):
            continue
        # from_batch: the answer was fetched with the rest of the VCF (skills/_batch.py); no request is made now
        await emit("tool_call", {"agent": "prefetch", "skill": name, "arguments": {}, "from_batch": name in ctx.preloaded})
        result = await registry.run(name, ctx)
        if result.ok:
            results.append(result)
        else:
            errors.append((name, result.error))
        if keep:
            keep(result)
        await emit("tool_result", {"agent": "prefetch", **result.model_dump()})

    ok = {r.skill for r in results}
    record = _record(ctx, results, [{"skill": name, "error": error} for name, error in errors if name not in ok])
    await emit("acmg_rules", {"acmg": record["acmg"], "acmg_by_framework": record["acmg_by_framework"]})
    return record
