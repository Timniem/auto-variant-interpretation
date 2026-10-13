"""Loads chain definitions (agents/chains/*.yaml) and runs a chain for one variant."""

import urllib.parse
from pathlib import Path
from typing import Any, Callable, Dict, List, Optional

import yaml
from pydantic import BaseModel, Field

import settings
from request_log import describe_error
from services.acmg_rules import FRAMEWORKS, RULES, apply_rules
from services.acmg_scorer import classify
from services.cnv_rules import score_cnv
from services.sv_rules import score_sv
from services.tr_rules import score_tr
from normalization.sv import is_cnv, is_sv, is_tr
from skills import CaseContext, SkillResult
from skills import registry

from .llm import LLMError, profile_problem
from .runner import AgentSpec, CaseState, Emit, run_agent

CHAINS_DIR = Path(__file__).parent / "chains"


class ChainSpec(BaseModel):
    name: str
    description: str = ""
    prefetch: List[str] = Field(default_factory=list)
    agents: List[AgentSpec] = Field(default_factory=list)
    listed: bool = True  # False: picked automatically (the CNV chain), not offered as a choice


def list_chains() -> List[Dict[str, str]]:
    chains = (load_chain(p.stem) for p in sorted(CHAINS_DIR.glob("*.yaml")))
    return [{"name": c.name, "description": c.description} for c in chains if c.listed]


def load_chain(name: str) -> ChainSpec:
    path = CHAINS_DIR / f"{name}.yaml"
    if not path.is_file():
        raise KeyError(f"Unknown chain '{name}'")
    return ChainSpec.model_validate(yaml.safe_load(path.read_text()))


def llm_problems(chain: ChainSpec) -> Dict[str, str]:
    problems = {}
    for agent in chain.agents:
        try:
            problem = profile_problem(settings.llm_profile(agent.llm))
        except KeyError as exc:
            problem = str(exc)
        if problem:
            problems[agent.llm] = problem
    return problems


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


def _literature(review: Optional[Dict[str, Any]], case: CaseState) -> List[Dict[str, Any]]:
    """Every paper found, with the model's stance and finding when it gave one."""
    papers = {e.data.get("pmid"): e for r in case.results for e in r.evidence if e.data.get("pmid")}
    opinions = {item["pmid"]: item for item in (review or {}).get("literature", [])}
    out = []
    for pmid in list(papers) + [p for p in opinions if p not in papers]:
        paper, item = papers.get(pmid), opinions.get(pmid, {})
        out.append({
            "pmid": pmid,
            "stance": item.get("stance"),
            "finding": item.get("finding"),
            **{k: item.get(k) for k in ("functional", "probands", "de_novo", "meioses") if k in item},
            "title": paper.data.get("title") if paper else None,
            "year": paper.data.get("year") if paper else None,
            "journal": paper.data.get("journal") if paper else None,
            "link": f"https://pubmed.ncbi.nlm.nih.gov/{pmid}/",
            "accessed": paper.accessed if paper else None,
            "retrieved": paper is not None,  # False: the model cited a PMID no tool returned
        })
    return out


def score(ctx: CaseContext, results: List[SkillResult], literature: List[Dict[str, Any]]) -> tuple:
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
    by_framework = {fw: apply_rules(ctx, results, literature, fw) for fw in FRAMEWORKS}
    benign_papers = [p["pmid"] for p in literature if p["stance"] == "benign"]
    for scored in by_framework.values():
        if benign_papers:
            scored["notes"].append("Literature reports benign evidence for this variant (" + ", ".join(f"PMID {p}" for p in benign_papers)
                                   + "); review it before relying on the class.")
    return by_framework[RULES["framework"]], by_framework


def rescore(ctx: CaseContext, results: List[SkillResult], previous: Dict[str, Any], failed: List[Dict[str, Any]]) -> Dict[str, Any]:
    """The variant's result record again after some tools were rerun. The papers and the model's
    review and report are kept as they were."""
    acmg, by_framework = score(ctx, results, previous.get("literature") or [])
    return {
        **previous,
        "variant": {**ctx.variant.model_dump(), "variant_id": ctx.variant.variant_id, "build_variant_id": ctx.variant.build_variant_id},
        "annotations": ctx.annotations,
        "evidence": [e.model_dump() for r in results for e in r.evidence],
        "scores": [sc.model_dump() for r in results for e in r.evidence for sc in e.scores],
        "failed_tools": failed,
        "acmg": acmg,
        "acmg_by_framework": by_framework,
    }


async def run_chain(chain: ChainSpec, ctx: CaseContext, emit: Emit,
                    keep: Optional[Callable[[SkillResult], None]] = None) -> Dict[str, Any]:
    """Prefetch, then each agent in turn. Returns the variant's result record.
    `keep` receives each prefetch result (failed ones too), so the toolbox can show it without calling the
    tool again and a failed tool can be rerun later (rescore)."""
    case = CaseState(ctx=ctx)
    prefetch_errors: List[tuple] = []
    for name in chain.prefetch:
        if not registry.is_available(name) or registry.not_applicable(registry.get(name), ctx):
            continue
        await emit("tool_call", {"agent": "prefetch", "skill": name, "arguments": {}})
        result = await registry.run(name, ctx)
        if result.ok:
            case.results.append(result)
        else:
            prefetch_errors.append((name, result.error))
        if keep:
            keep(result)
        await emit("tool_result", {"agent": "prefetch", **result.model_dump()})

    ok = {r.skill for r in case.results}
    failed = [{"skill": name, "error": error} for name, error in prefetch_errors if name not in ok]
    has_papers = any(e.data.get("pmid") for r in case.results if r.skill == "pubmed_literature" for e in r.evidence)
    agents = [a for a in chain.agents if has_papers or not a.only_with_papers]
    errors: List[str] = []
    problems = llm_problems(chain) if agents else {}
    if problems:
        message = "; ".join(f"{profile}: {problem}" for profile, problem in problems.items())
        await emit("llm_unavailable", {"message": f"Literature summary skipped, LLM not configured ({message})."})
    else:
        for agent in agents:
            try:
                output = await run_agent(agent, case, emit)
            except (LLMError, ValueError) as exc:
                errors.append(f"{agent.name}: {exc}")
                await emit("agent_error", {"agent": agent.name, "error": str(exc)})
                continue
            except Exception as exc:  # provider SDK errors (auth, rate limit, connection)
                errors.append(f"{agent.name}: {describe_error(exc)}")
                await emit("agent_error", {"agent": agent.name, "error": describe_error(exc)})
                continue
            if agent.output == "acmg":
                output["classification"] = classify((c["code"], c.get("strength")) for c in output["criteria"])
            case.outputs[agent.name] = output
            await emit("agent_output", {"agent": agent.name, "output": output})

    # An older chain may still have a classifier agent; the rules decide regardless.
    review = next((case.outputs[a.name] for a in chain.agents if a.output in ("literature", "evidence") and a.name in case.outputs), None)
    report = next((case.outputs[a.name] for a in reversed(chain.agents) if not a.output and a.name in case.outputs), None)

    # ACMG criteria come from fixed rules over the tool results and the facts read from the papers.
    literature = _literature(review, case)
    acmg, by_framework = score(ctx, case.results, literature)
    await emit("acmg_rules", {"acmg": acmg, "acmg_by_framework": by_framework})
    return {
        "variant": {**ctx.variant.model_dump(), "variant_id": ctx.variant.variant_id, "build_variant_id": ctx.variant.build_variant_id},
        "annotations": ctx.annotations,
        "evidence": [e.model_dump() for r in case.results for e in r.evidence],
        "scores": [sc.model_dump() for r in case.results for e in r.evidence for sc in e.scores],
        "failed_tools": failed,
        "evidence_summary": review["summary"] if review and isinstance(review.get("summary"), list) else [],
        "literature_summary": review["summary"] if review and isinstance(review.get("summary"), str) else None,
        "literature": literature,
        "literature_queries": _literature_queries(case.results),
        "acmg": acmg,
        "acmg_by_framework": by_framework,
        "report": report,
        "outputs": case.outputs,
        "errors": errors,
        "usage": case.usage,
    }
