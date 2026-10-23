"""Finds skills, reports which are usable, and runs them."""

import asyncio
import importlib
import importlib.util
import inspect
import pkgutil
from datetime import datetime, timezone
from typing import Any, Dict, List, Optional

import httpx

import settings
from normalization.sv import is_mito, is_sv
from request_log import describe_error

from . import _polite
from ._retry import RetryTransport
from .base import CaseContext, Skill, SkillError, SkillResult

_skills: Dict[str, Skill] = {}


def _discover() -> None:
    package = importlib.import_module(__package__)
    for info in pkgutil.iter_modules(package.__path__):
        if info.name in {"base", "registry"} or info.name.startswith("_"):
            continue
        module = importlib.import_module(f"{__package__}.{info.name}")
        for _, obj in inspect.getmembers(module, inspect.isclass):
            if issubclass(obj, Skill) and obj is not Skill and obj.name:
                _skills[obj.name] = obj()


def all_skills() -> Dict[str, Skill]:
    if not _skills:
        _discover()
    return _skills


def get(name: str) -> Skill:
    skills = all_skills()
    if name not in skills:
        raise KeyError(f"Unknown skill '{name}'")
    return skills[name]


def missing_secrets(skill: Skill) -> List[str]:
    return [s for s in skill.required_secrets if not settings.get_secret(s)]


def _importable(module: str) -> bool:
    try:
        return importlib.util.find_spec(module) is not None
    except ModuleNotFoundError:  # parent package missing
        return False


def missing_packages(skill: Skill) -> List[str]:
    """pip requirements to install for this skill, e.g. ["alphagenome>=0.9.0"]."""
    return [req for module, req in skill.required_packages.items() if not _importable(module)]


STRUCTURAL = {"cnv": "CNVs (large deletions and duplications)", "sv": "structural variants (inversions, insertions, translocations)",
              "tr": "tandem repeats"}
NULL_TERMS = {"stop_gained", "frameshift_variant", "splice_donor_variant", "splice_acceptor_variant", "start_lost"}
_APPLIES = {
    "missense": (lambda ctx: "missense_variant" in (ctx.annotations.get("consequence") or []),
                 "only for missense variants (one amino acid changed)"),
    "protein": (lambda ctx: ctx.annotations.get("protein_start") is not None,
                "only for variants inside the protein-coding sequence"),
    "null": (lambda ctx: bool(NULL_TERMS & set(ctx.annotations.get("consequence") or [])),
             "only for nonsense, frameshift, canonical splice and start-loss variants"),
    "snv": (lambda ctx: len(ctx.variant.ref) == 1 and len(ctx.variant.alt) == 1, "only for single-nucleotide variants"),
    "gene": (lambda ctx: bool(ctx.annotations.get("gene")), "only for variants in a gene"),
    "grch38": (lambda ctx: ctx.variant.build == "GRCh38", "only for GRCh38 variants"),
    "mito": (lambda ctx: is_mito(ctx.variant), "only for mitochondrial DNA variants"),
}


def not_applicable(skill: Skill, ctx: CaseContext) -> Optional[str]:
    """Why the skill does not fit this variant's effect, or None when it does."""
    # Structural kinds: a skill lists the ones it handles ("cnv", "sv", "tr"); without any it is for small variants only.
    kinds = set(skill.applies_to) & set(STRUCTURAL)
    kind = getattr(ctx.variant, "kind", None) if is_sv(ctx.variant) else None
    if kind and kind not in kinds:
        return "Only for small variants" if not kinds else f"Only for {' and '.join(STRUCTURAL[k] for k in sorted(kinds))}"
    if not kind and kinds:
        return f"Only for {' and '.join(STRUCTURAL[k] for k in sorted(kinds))}"
    for need in skill.applies_to:
        if need in STRUCTURAL:
            continue
        check, reason = _APPLIES[need]
        if not check(ctx):
            return reason[0].upper() + reason[1:]
    return None


def is_available(name: str) -> bool:
    return name in all_skills() and not missing_secrets(get(name)) and not missing_packages(get(name))


def describe() -> List[Dict[str, Any]]:
    return [
        {
            "name": s.name,
            "description": s.description,
            "required_secrets": s.required_secrets,
            "optional_secrets": s.optional_secrets,
            "missing_secrets": missing_secrets(s),
            "missing_packages": missing_packages(s),
            "data_files": s.data_files,
            "missing_files": s.missing_files(),
            "available": not missing_secrets(s) and not missing_packages(s),
            # works only after extra setup: a key, an extra package or a local data file (an optional key alone does not count)
            "optional": bool(s.required_secrets or s.required_packages or s.data_files),
            "prefetchable": s.prefetchable,
            "toolbox": s.toolbox,
            "parameters": s.parameters,
            "labels": s.labels,
        }
        for s in all_skills().values()
    ]


def _check_args(skill: Skill, args: Dict[str, Any]) -> Optional[str]:
    props = skill.parameters.get("properties", {})
    unknown = [k for k in args if k not in props]
    if unknown:
        return f"unknown argument(s) {unknown}; allowed: {list(props)}"
    missing = [k for k in skill.parameters.get("required", []) if k not in args]
    if missing:
        return f"missing required argument(s) {missing}"
    return None


async def _stamp(skill: Skill, ctx: CaseContext, http: httpx.AsyncClient, result: SkillResult) -> None:
    """Record when the source was queried and which release it served, for the criteria and the report."""
    accessed = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    try:
        version = await skill.data_version(ctx, http)
    except Exception:
        version = skill.source_version
    for e in result.evidence:
        e.accessed = e.accessed or accessed
        e.version = e.version or version


async def _within_timeout(coro: Any, timeout: float) -> Any:
    """Like asyncio.wait_for, but time spent waiting for a service's rate limit (_polite) does not count."""
    box, expired = [0.0], [False]
    tokens = _polite.waited.set(box), _polite.timed_out.set(expired)
    try:
        task = asyncio.ensure_future(coro)  # copies the context, so the task adds its waits to box
    finally:
        _polite.waited.reset(tokens[0])
        _polite.timed_out.reset(tokens[1])
    loop = asyncio.get_running_loop()
    start = loop.time()
    try:
        while True:
            left = start + timeout + box[0] - loop.time()
            if left <= 0:
                expired[0] = True  # a request still hanging now marks its host unreachable (_retry.py)
                task.cancel()
                raise asyncio.TimeoutError
            done, _ = await asyncio.wait({task}, timeout=left)
            if done:
                return task.result()
    except BaseException:
        task.cancel()
        raise


async def run(name: str, ctx: CaseContext, args: Optional[Dict[str, Any]] = None,
              http: Optional[httpx.AsyncClient] = None) -> SkillResult:
    """Run a skill. Never raises: failures come back as ok=False results."""
    args = args or {}
    try:
        skill = get(name)
    except KeyError as exc:
        return SkillResult(skill=name, ok=False, error=str(exc))
    if missing_secrets(skill):
        return SkillResult(skill=name, ok=False, error=f"not configured, missing {missing_secrets(skill)}")
    if missing_packages(skill):
        return SkillResult(skill=name, ok=False, error="needs " + " ".join(f"`pip install -U '{r}'`" for r in missing_packages(skill)))
    problem = _check_args(skill, args)
    if problem:
        return SkillResult(skill=name, ok=False, error=problem)

    owns_client = http is None
    http = http or httpx.AsyncClient(timeout=skill.timeout,  # User-Agent, rate and cache: _polite.py
                                     transport=RetryTransport())
    try:
        for needed in skill.needs:
            if needed not in ctx.ran:
                first = await run(needed, ctx, http=http)
                if not first.ok:
                    return SkillResult(skill=name, ok=False, error=f"needs {needed} first, which failed: {first.error}")
        for wanted in skill.wants:  # helpful but optional: a failure here does not stop this skill
            if wanted not in ctx.ran:
                await run(wanted, ctx, http=http)
        result = await _within_timeout(skill.run(ctx, http, **args), skill.timeout)
        if result.ok and name not in ctx.ran:
            ctx.ran.append(name)
        if result.ok:
            await _stamp(skill, ctx, http, result)
        return result
    except SkillError as exc:
        return SkillResult(skill=name, ok=False, error=str(exc))
    except asyncio.TimeoutError:
        return SkillResult(skill=name, ok=False, error=f"timed out after {skill.timeout:.0f}s")
    except _polite.HostDown as exc:
        return SkillResult(skill=name, ok=False, error=str(exc))
    except httpx.HTTPError as exc:
        return SkillResult(skill=name, ok=False, error=f"service unreachable: {describe_error(exc)}")
    except Exception as exc:  # a broken skill must not take the job down
        return SkillResult(skill=name, ok=False, error=describe_error(exc))
    finally:
        if owns_client:
            await http.aclose()
