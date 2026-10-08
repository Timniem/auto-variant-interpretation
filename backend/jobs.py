"""Interpretation jobs: one per submitted variant or VCF, each with its own
event stream (Server-Sent Events), so users never see each other's progress."""

import asyncio
import gzip
import json
import re
import time
import uuid
from typing import Any, AsyncIterator, Dict, List, Optional

from fastapi import APIRouter, File, Form, HTTPException, UploadFile
from fastapi.responses import StreamingResponse
from pydantic import BaseModel, Field

import history
import settings
from agents.chain import load_chain, run_chain
from normalization import EnsemblReference, NormalizationError, NormalizedVariant, normalize
from skills import CaseContext, registry

router = APIRouter(tags=["jobs"])

MAX_JOBS = 200
MAX_VCF_BYTES = 50 * 1024 * 1024


class Job:
    def __init__(self, kind: str, chain: str, input: str = ""):
        self.id = uuid.uuid4().hex[:12]
        self.kind = kind
        self.chain = chain
        self.input = input  # the variant text, or the VCF's file name
        self.status = "running"
        self.created_at = time.time()
        self.events: List[Dict[str, Any]] = []
        self.results: List[Dict[str, Any]] = []
        self.cases: Dict[str, CaseContext] = {}  # by variant_id, for toolbox runs
        self.tools: Dict[str, Dict[str, Any]] = {}  # toolbox results by variant, tool and arguments
        self._changed = asyncio.Condition()

    async def emit(self, type_: str, data: Optional[Dict[str, Any]] = None) -> None:
        async with self._changed:
            self.events.append({"seq": len(self.events), "type": type_, "time": time.time(), **(data or {})})
            self._changed.notify_all()

    async def finish(self, status: str) -> None:
        self.status = status
        await self.emit("job_finished", {"status": status})
        self.save()

    def save(self) -> None:
        """Write the finished job to the history, so it can be reopened later."""
        try:
            history.save({**self.summary(), "input": self.input, "events": self.events, "tools": self.tools,
                          "cases": {vid: ctx.model_dump(mode="json") for vid, ctx in self.cases.items()}})
        except Exception:  # the history is a convenience; never fail the job over it
            pass

    @classmethod
    def restore(cls, record: Dict[str, Any]) -> "Job":
        job = cls(record.get("kind", "variant"), record.get("chain", "default"), record.get("input") or "")
        job.id, job.status, job.created_at = record["id"], record.get("status", "done"), record.get("created_at", 0)
        job.events, job.results, job.tools = record.get("events", []), record.get("results", []), record.get("tools", {})
        for vid, ctx in (record.get("cases") or {}).items():
            try:
                job.cases[vid] = CaseContext.model_validate(ctx)
            except Exception:
                continue
        return job

    async def stream(self) -> AsyncIterator[str]:
        sent = 0
        while True:
            async with self._changed:
                await self._changed.wait_for(lambda: len(self.events) > sent or self.status != "running")
                pending = self.events[sent:]
            for event in pending:
                yield f"data: {json.dumps(event, default=str)}\n\n"
            sent += len(pending)
            if self.status != "running" and sent == len(self.events):
                return

    def summary(self) -> Dict[str, Any]:
        return {"id": self.id, "kind": self.kind, "chain": self.chain, "status": self.status,
                "input": self.input, "created_at": self.created_at, "results": self.results}


_jobs: Dict[str, Job] = {}


def _new_job(kind: str, chain: str, input: str = "") -> Job:
    try:
        load_chain(chain)
    except KeyError as exc:
        raise HTTPException(404, str(exc))
    if len(_jobs) >= MAX_JOBS:
        oldest = min(_jobs.values(), key=lambda j: j.created_at)
        _jobs.pop(oldest.id, None)
    job = Job(kind, chain, input)
    _jobs[job.id] = job
    return job


def _get_job(job_id: str) -> Job:
    """A job from memory, or reopened from the history."""
    job = _jobs.get(job_id)
    if job:
        return job
    record = history.load(job_id)
    if not record:
        raise HTTPException(404, "unknown job")
    job = Job.restore(record)
    _jobs[job.id] = job
    return job


def _variant_event(v: NormalizedVariant) -> Dict[str, Any]:
    return {**v.model_dump(), "variant_id": v.variant_id, "build_variant_id": v.build_variant_id}


async def _interpret(job: Job, variants: List[NormalizedVariant], hpo_terms: List[str]) -> None:
    chain = load_chain(job.chain)
    for i, variant in enumerate(variants):
        await job.emit("variant_started", {"index": i, "total": len(variants), "variant_id": variant.variant_id})

        async def emit(type_: str, data: Dict[str, Any], _vid: str = variant.variant_id) -> None:
            await job.emit(type_, {"variant_id": _vid, **data})

        ctx = CaseContext(variant=variant, hpo_terms=hpo_terms)
        job.cases[variant.variant_id] = ctx
        result = await run_chain(chain, ctx, emit)
        job.results.append(result)
        await job.emit("variant_result", {"variant_id": variant.variant_id, "result": result})


async def _run_single(job: Job, text: str, build: Optional[str], hpo_terms: List[str]) -> None:
    try:
        await job.emit("normalizing", {"input": text})
        try:
            variants = await asyncio.to_thread(normalize, text, build=build)
        except NormalizationError as exc:
            await job.emit("normalization_error", {"input": text, "error": str(exc)})
            await job.finish("error")
            return
        await job.emit("normalized", {"input": text, "variants": [_variant_event(v) for v in variants]})
        await _interpret(job, variants, hpo_terms)
        await job.finish("done")
    except Exception as exc:
        await job.emit("job_error", {"error": f"{exc.__class__.__name__}: {exc}"})
        await job.finish("error")


_BUILD_HINTS = [(re.compile(r"grch37|hg19|b37|hs37", re.I), "GRCh37"), (re.compile(r"grch38|hg38|hs38", re.I), "GRCh38")]


def vcf_build(header_lines: List[str]) -> Optional[str]:
    for line in header_lines:
        if line.startswith(("##reference", "##assembly", "##contig")):
            for pattern, build in _BUILD_HINTS:
                if pattern.search(line):
                    return build
    return None


async def _run_vcf(job: Job, raw: bytes, build: Optional[str], hpo_terms: List[str], max_for_agents: int) -> None:
    try:
        text = (gzip.decompress(raw) if raw[:2] == b"\x1f\x8b" else raw).decode("utf-8", errors="replace")
        lines = text.splitlines()
        header = [l for l in lines if l.startswith("##")]
        records = [l for l in lines if l and not l.startswith("#")]
        build = build or vcf_build(header) or "GRCh38"
        await job.emit("vcf_parsed", {"records": len(records), "build": build})

        # One reference object per build, so Ensembl lookups are cached across records.
        reference = EnsemblReference("GRCh38")
        source_reference = EnsemblReference(build) if build != "GRCh38" else None
        variants: List[NormalizedVariant] = []
        for i, record in enumerate(records):
            fields = record.split("\t")
            if len(fields) < 5:
                await job.emit("normalization_error", {"line": i + 1, "input": record[:200], "error": "fewer than 5 columns"})
                continue
            line = "\t".join(fields[:5])
            try:
                normalized = await asyncio.to_thread(normalize, line, build=build, reference=reference, source_reference=source_reference)
            except NormalizationError as exc:
                await job.emit("normalization_error", {"line": i + 1, "input": line, "error": str(exc)})
                continue
            variants.extend(normalized)
            await job.emit("normalized", {"input": line, "line": i + 1, "variants": [_variant_event(v) for v in normalized],
                                          "progress": (i + 1) / len(records)})

        if len(variants) > max_for_agents:
            await job.emit("notice", {"message": f"{len(variants)} variants normalized; interpreting the first {max_for_agents}. "
                                                 "Raise the limit in Settings, or filter the VCF first."})
        await _interpret(job, variants[:max_for_agents], hpo_terms)
        await job.finish("done")
    except Exception as exc:
        await job.emit("job_error", {"error": f"{exc.__class__.__name__}: {exc}"})
        await job.finish("error")


def _hpo_list(value: Any) -> List[str]:
    if isinstance(value, list):
        return [str(v).strip() for v in value if str(v).strip()]
    return [t.strip() for t in re.split(r"[,;\s]+", value or "") if t.strip()]


class JobRequest(BaseModel):
    variant: str
    build: Optional[str] = None
    hpo_terms: List[str] = Field(default_factory=list)
    chain: str = "default"


@router.post("/jobs")
async def create_job(req: JobRequest) -> Dict[str, str]:
    if not req.variant.strip():
        raise HTTPException(422, "variant is empty")
    job = _new_job("variant", req.chain, req.variant.strip())
    asyncio.create_task(_run_single(job, req.variant.strip(), req.build or None, _hpo_list(req.hpo_terms)))
    return {"job_id": job.id}


@router.post("/jobs/vcf")
async def create_vcf_job(file: UploadFile = File(...), build: str = Form(""), hpo_terms: str = Form(""),
                         chain: str = Form("default"), max_variants: Optional[int] = Form(None)) -> Dict[str, str]:
    raw = await file.read(MAX_VCF_BYTES + 1)
    if len(raw) > MAX_VCF_BYTES:
        raise HTTPException(413, "VCF larger than 50 MB; filter it first")
    job = _new_job("vcf", chain, file.filename or "VCF")
    limit = max_variants or settings.load()["max_vcf_variants_for_agents"]
    asyncio.create_task(_run_vcf(job, raw, build or None, _hpo_list(hpo_terms), int(limit)))
    return {"job_id": job.id}


@router.get("/jobs/{job_id}")
async def get_job(job_id: str) -> Dict[str, Any]:
    job = _get_job(job_id)
    return {**job.summary(), "events": job.events}


@router.get("/jobs/{job_id}/events")
async def job_events(job_id: str) -> StreamingResponse:
    job = _get_job(job_id)
    return StreamingResponse(job.stream(), media_type="text/event-stream",
                             headers={"Cache-Control": "no-cache", "X-Accel-Buffering": "no"})


@router.get("/jobs/{job_id}/tools")
async def tool_applicability(job_id: str, variant_id: Optional[str] = None) -> Dict[str, Optional[str]]:
    """For each Toolbox skill: None when it fits the variant, else why it does not (e.g. not a missense variant)."""
    job = _get_job(job_id)
    ctx = job.cases.get(variant_id or "") or next(iter(job.cases.values()), None)
    if ctx is None:
        return {}
    return {name: registry.not_applicable(skill, ctx) for name, skill in registry.all_skills().items() if skill.toolbox}


class ToolRequest(BaseModel):
    variant_id: Optional[str] = None  # defaults to the job's first variant
    args: Dict[str, Any] = Field(default_factory=dict)


@router.post("/jobs/{job_id}/tools/{name}")
async def run_tool(job_id: str, name: str, req: ToolRequest) -> Dict[str, Any]:
    """Run a Toolbox skill on one of the job's variants. Results are cached per variant and arguments."""
    job = _get_job(job_id)
    if not job.cases:
        raise HTTPException(409, "the job has no interpreted variant yet")
    variant_id = req.variant_id or next(iter(job.cases))
    ctx = job.cases.get(variant_id)
    if ctx is None:
        raise HTTPException(404, f"variant {variant_id} is not in this job")
    if name in registry.all_skills() and (reason := registry.not_applicable(registry.get(name), ctx)):
        raise HTTPException(409, reason)
    key = f"{variant_id}|{name}|{json.dumps(req.args, sort_keys=True)}"
    if key not in job.tools or not job.tools[key]["ok"]:
        job.tools[key] = (await registry.run(name, ctx, req.args)).model_dump(mode="json")
        if job.status != "running":
            job.save()  # keep toolbox results with the saved job
    return job.tools[key]


@router.get("/history")
async def get_history() -> List[Dict[str, Any]]:
    """Saved jobs, newest first: input, time and each variant's gene and class."""
    return await asyncio.to_thread(history.listing)


@router.delete("/history/{job_id}")
async def delete_history(job_id: str) -> Dict[str, bool]:
    _jobs.pop(job_id, None)
    if not history.delete(job_id):
        raise HTTPException(404, "not in the history")
    return {"deleted": True}
