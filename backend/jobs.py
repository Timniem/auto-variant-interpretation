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
from fastapi.responses import HTMLResponse, Response, StreamingResponse
from pydantic import BaseModel, Field

import history
import variant_db
from request_log import describe_error
from agents.chain import load_chain, rescore, run_chain
from normalization import EnsemblReference, NormalizationError, NormalizedVariant
from normalization.sv import structural_chain
from normalization.sv import normalize_any as normalize  # SV notations become SVs (CNVs and others), the rest small variants
from services import annotated_vcf, report
from skills import CaseContext, SkillResult, _batch, registry

router = APIRouter(tags=["jobs"])

MAX_JOBS = 200
MAX_VCF_BYTES = 50 * 1024 * 1024
MAX_VCF_VARIANTS = 100  # the app is for interpreting a handful of variants in depth, not bulk prediction
LIFTOVER_CONCURRENCY = 6  # GRCh37 records normalized and lifted over at once (Ensembl allows 15 requests/s)
VCF_CONCURRENCY = 3  # variants scored at the same time (the public APIs rate-limit)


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
        self.prefetch: Dict[str, Dict[str, Dict[str, Any]]] = {}  # scoring tool results by variant and tool, failed ones too
        self._changed = asyncio.Condition()
        self.vcf: Optional[Dict[str, Any]] = None  # a VCF job's header and records, for the annotated VCF
        self.task: Optional["asyncio.Task[None]"] = None  # the running interpretation, so it can be cancelled
        self.force = False  # True: annotate every variant again, also those in the variant database
        self.reused: set = set()  # variants answered from the variant database
        self.persist = True  # False: a stored variant opened from the dashboard, not added to the history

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
        if not self.persist:
            return
        try:
            history.save({**self.summary(), "reused": sorted(self.reused), "input": self.input, "events": self.events, "tools": self.tools, "prefetch": self.prefetch, "vcf": self.vcf,
                          "cases": {vid: ctx.model_dump(mode="json") for vid, ctx in self.cases.items()}})
        except Exception:  # the history is a convenience; never fail the job over it
            pass

    @classmethod
    def restore(cls, record: Dict[str, Any]) -> "Job":
        job = cls(record.get("kind", "variant"), record.get("chain", "default"), record.get("input") or "")
        job.id, job.status, job.created_at = record["id"], record.get("status", "done"), record.get("created_at", 0)
        job.events, job.results, job.tools = record.get("events", []), record.get("results", []), record.get("tools", {})
        job.prefetch = record.get("prefetch", {})
        job.reused = set(record.get("reused") or [])
        job.vcf = record.get("vcf")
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
                yield f"data: {json.dumps(self.shown(event), default=str)}\n\n"
            sent += len(pending)
            if self.status != "running" and sent == len(self.events):
                return

    def current(self, result: Dict[str, Any]) -> Dict[str, Any]:
        """A result as shown: with the variant database's dates, comment and clinical evidence as they are now."""
        return variant_db.curated(result, reused=(result.get("variant") or {}).get("variant_id") in self.reused)

    def shown(self, event: Dict[str, Any]) -> Dict[str, Any]:
        if event.get("type") in ("variant_result", "variant_rescored") and event.get("result"):
            return {**event, "result": self.current(event["result"])}
        return event

    def summary(self) -> Dict[str, Any]:
        return {"id": self.id, "kind": self.kind, "chain": self.chain, "status": self.status,
                "input": self.input, "created_at": self.created_at, "results": self.results}


_jobs: Dict[str, Job] = {}


def _new_job(kind: str, chain: str, input: str = "") -> Job:
    try:
        load_chain(chain)
    except KeyError as exc:
        raise HTTPException(404, str(exc))
    finished = [j for j in _jobs.values() if j.status != "running"]
    if len(_jobs) >= MAX_JOBS and finished:  # never drop a job that is still running
        oldest = min(finished, key=lambda j: j.created_at)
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


def _keep(job: Job, variant_id: str, result: SkillResult) -> None:
    """Store a scoring tool's result: for rerunning failed tools, and (same key as a toolbox run with
    default arguments) so the toolbox shows it without calling the tool again."""
    _keep_data(job, variant_id, result.model_dump(mode="json"))


def _keep_data(job: Job, variant_id: str, data: Dict[str, Any]) -> None:
    job.prefetch.setdefault(variant_id, {})[data["skill"]] = data
    if data.get("ok") and data["skill"] in registry.all_skills() and registry.get(data["skill"]).toolbox:
        job.tools[f"{variant_id}|{data['skill']}|{{}}"] = data


def chain_for(job: Job, variant: Any) -> str:
    """The chain a variant is run with: structural variants always their own."""
    return structural_chain(variant) or job.chain


def _store(job: Job, variant_id: str, result: Dict[str, Any]) -> None:
    """Save a variant's result in the variant database; never fail the job over it."""
    ctx = job.cases.get(variant_id)
    if ctx is None:
        return
    try:
        variant_db.store(result, ctx.model_dump(mode="json"), job.prefetch.get(variant_id, {}), chain_for(job, ctx.variant), job.id)
    except Exception as exc:
        variant_db.log.warning("variant %s not saved in the variant database: %s", variant_id, describe_error(exc))


def restore_stored(job: Job, stored: Dict[str, Any]) -> Optional[Dict[str, Any]]:
    """Put a variant from the database in a job (case, tool results, result) as if it had just run.
    Returns the result; None when the stored case cannot be read (it is then annotated again)."""
    try:
        ctx = CaseContext.model_validate(stored["case"])
    except Exception:
        return None
    vid = ctx.variant.variant_id
    job.cases[vid] = ctx
    for data in (stored.get("prefetch") or {}).values():
        _keep_data(job, vid, data)
    job.reused.add(vid)
    job.results.append(stored["result"])
    return stored["result"]


async def _reuse(job: Job, variants: List[NormalizedVariant]) -> List[NormalizedVariant]:
    """Answer the variants already in the variant database from it (unless the job is a rerun). Returns the
    variants still to annotate."""
    if job.force:
        return variants
    todo = []
    for v in variants:
        stored = await asyncio.to_thread(variant_db.lookup, v.variant_id, chain_for(job, v))
        result = restore_stored(job, stored) if stored else None
        if result is None:
            todo.append(v)
            continue
        await job.emit("variant_from_database", {"variant_id": v.variant_id, "updated_at": stored["updated_at"],
                                                 "stale": variant_db.is_stale(stored["updated_at"])})
        await job.emit("variant_result", {"variant_id": v.variant_id, "result": result, "from_database": True})
    return todo


async def _interpret(job: Job, variants: List[NormalizedVariant], hpo_terms: List[str]) -> None:
    """Score each variant; a VCF's variants a few at a time. One variant failing does not stop the others."""
    chain = load_chain(job.chain)  # structural variants always use their own chain (normalization/sv.py CHAINS)
    total = len(variants)
    variants = await _reuse(job, variants)
    if total > 1 and len(variants) < total:
        await job.emit("notice", {"message": f"{total - len(variants)} of {total} variants were already in the variant database and "
                                             "were not annotated again; rerun them from the Variants tab or their card to refresh them."})
    limit = asyncio.Semaphore(VCF_CONCURRENCY if len(variants) > 1 else 1)

    contexts = {v.variant_id: CaseContext(variant=v, hpo_terms=hpo_terms) for v in variants}
    if len(variants) > 1:  # VEP and gnomAD answer many variants per request: ask them once for the whole VCF
        await _batch.preload(list(contexts.values()))
        got = {name: sum(name in c.preloaded for c in contexts.values()) for name in ("ensembl_vep", "gnomad")}
        await job.emit("batch_preloaded", {"message": f"Asked Ensembl VEP ({got['ensembl_vep']}/{len(variants)}) and gnomAD "
                                                      f"({got['gnomad']}/{len(variants)}) about all variants at once"})

    async def one(i: int, variant: NormalizedVariant) -> None:
        async with limit:
            await job.emit("variant_started", {"index": i, "total": total, "variant_id": variant.variant_id})

            async def emit(type_: str, data: Dict[str, Any], _vid: str = variant.variant_id) -> None:
                await job.emit(type_, {"variant_id": _vid, **data})

            ctx = contexts[variant.variant_id]
            job.cases[variant.variant_id] = ctx

            def keep(skill_result: SkillResult, _vid: str = variant.variant_id) -> None:
                _keep(job, _vid, skill_result)

            try:
                result = await run_chain(load_chain(structural_chain(variant)) if structural_chain(variant) else chain, ctx, emit, keep)
            except Exception as exc:
                if total == 1:
                    raise
                await job.emit("variant_error", {"variant_id": variant.variant_id, "error": describe_error(exc)})
                return
            job.results.append(result)
            await asyncio.to_thread(_store, job, variant.variant_id, result)
            await job.emit("variant_result", {"variant_id": variant.variant_id, "result": result})

    await asyncio.gather(*(one(i, v) for i, v in enumerate(variants)))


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
        await job.emit("job_error", {"error": describe_error(exc)})
        await job.finish("error")


_BUILD_HINTS = [(re.compile(r"grch37|hg19|b37|hs37", re.I), "GRCh37"), (re.compile(r"grch38|hg38|hs38", re.I), "GRCh38")]


def _sv_record(fields: List[str]) -> bool:
    # TRID: a TRGT tandem repeat, written as sequence alleles but read like an SV (normalization/sv.py)
    return fields[4].startswith("<") or "[" in fields[4] or "]" in fields[4] or (
        len(fields) > 7 and ("SVTYPE=" in fields[7] or "TRID=" in fields[7]))


def vcf_build(header_lines: List[str]) -> Optional[str]:
    for line in header_lines:
        if line.startswith(("##reference", "##assembly", "##contig")):
            for pattern, build in _BUILD_HINTS:
                if pattern.search(line):
                    return build
    return None


async def _run_vcf(job: Job, raw: bytes, build: Optional[str], hpo_terms: List[str], limit: int = MAX_VCF_VARIANTS) -> None:
    try:
        text = (gzip.decompress(raw) if raw[:2] == b"\x1f\x8b" else raw).decode("utf-8", errors="replace")
        lines = text.splitlines()
        header = [l for l in lines if l.startswith("##")]
        records = [l for l in lines if l and not l.startswith("#")]
        columns = next((l for l in lines if l.startswith("#CHROM")), None)
        build = build or vcf_build(header) or "GRCh38"
        await job.emit("vcf_parsed", {"records": len(records), "build": build})

        # Read records until `limit` variants are collected: records that cannot be read and
        # repeats of a variant already taken do not count towards the limit.
        reference = EnsemblReference("GRCh38")  # one per build, so Ensembl lookups are cached across records
        source_reference = EnsemblReference(build) if build != "GRCh38" else None
        variants: List[NormalizedVariant] = []
        seen: set = set()
        unreadable = duplicates = used_records = 0
        ids_by_line: Dict[str, List[str]] = {}  # record number -> its variants in ALT order, for the annotated VCF

        def prepare(record: str) -> Optional[str]:
            fields = record.split("\t")
            if len(fields) < 5:
                return None
            # SV records need INFO (END, SVTYPE, CIPOS, CHR2) and the first sample's CN; small variants only the first 5 columns.
            return "\t".join(fields[:10] if _sv_record(fields) else fields[:5])

        async def normalize_line(line: str) -> Any:
            # GRCh38 records are taken as the caller wrote them (no requests); other builds are checked and lifted over.
            try:
                return await asyncio.to_thread(normalize, line, build=build, reference=reference, source_reference=source_reference,
                                               trust_vcf=True)
            except NormalizationError as exc:
                return exc

        i = 0
        while i < len(records) and len(variants) < limit:
            # Liftover takes a request or two per record, so a window of records is normalized at once.
            window = records[i:i + (1 if build == "GRCh38" else LIFTOVER_CONCURRENCY)]
            lines = [prepare(r) for r in window]
            outcomes = await asyncio.gather(*(normalize_line(l) for l in lines if l is not None))
            outcome_iter = iter(outcomes)
            for j, (record, line) in enumerate(zip(window, lines)):
                n = i + j
                if len(variants) >= limit:
                    break
                used_records = n + 1
                if line is None:
                    unreadable += 1
                    await job.emit("normalization_error", {"line": n + 1, "input": record[:200], "error": "fewer than 5 columns"})
                    continue
                normalized = next(outcome_iter)
                if isinstance(normalized, NormalizationError):
                    unreadable += 1
                    await job.emit("normalization_error", {"line": n + 1, "input": line, "error": str(normalized)})
                    continue
                ids_by_line[str(n + 1)] = [v.variant_id for v in normalized]
                new = [v for v in normalized if v.variant_id not in seen][:limit - len(variants)]
                duplicates += len(normalized) - len([v for v in normalized if v.variant_id not in seen])
                seen.update(v.variant_id for v in new)
                variants.extend(new)
                if new:
                    await job.emit("normalized", {"input": line, "line": n + 1, "variants": [_variant_event(v) for v in new],
                                                  "progress": (n + 1) / len(records)})
            i += len(window)

        job.vcf = {"header": header, "columns": columns, "records": records[:used_records], "ids": ids_by_line}
        notes = []
        if used_records < len(records):
            notes.append(f"The VCF has {len(records)} variants; only the first {limit} are interpreted. This app interprets "
                         "variants in depth and is not made for bulk prediction: filter the VCF to the variants you want to look at.")
        if unreadable:
            notes.append(f"{unreadable} record{'s' if unreadable > 1 else ''} could not be read and {'were' if unreadable > 1 else 'was'} "
                         "skipped (see Steps).")
        if duplicates:
            notes.append(f"{duplicates} repeated variant{'s' if duplicates > 1 else ''} interpreted once.")
        for note in notes:
            await job.emit("notice", {"message": note})
        await _interpret(job, variants, hpo_terms)
        await job.finish("done")
    except Exception as exc:
        await job.emit("job_error", {"error": describe_error(exc)})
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
    force: bool = False  # annotate again, also when the variant is in the variant database


@router.post("/jobs")
async def create_job(req: JobRequest) -> Dict[str, str]:
    if not req.variant.strip():
        raise HTTPException(422, "variant is empty")
    job = _new_job("variant", req.chain, req.variant.strip())
    job.force = req.force
    job.task = asyncio.create_task(_run_single(job, req.variant.strip(), req.build or None, _hpo_list(req.hpo_terms)))
    return {"job_id": job.id}


@router.post("/jobs/vcf")
async def create_vcf_job(file: UploadFile = File(...), build: str = Form(""), hpo_terms: str = Form(""),
                         chain: str = Form("default"), max_variants: Optional[int] = Form(None),
                         force: bool = Form(False)) -> Dict[str, str]:
    raw = await file.read(MAX_VCF_BYTES + 1)
    if len(raw) > MAX_VCF_BYTES:
        raise HTTPException(413, "VCF larger than 50 MB; filter it first")
    job = _new_job("vcf", chain, file.filename or "VCF")
    job.force = force
    limit = min(max_variants or MAX_VCF_VARIANTS, MAX_VCF_VARIANTS)
    job.task = asyncio.create_task(_run_vcf(job, raw, build or None, _hpo_list(hpo_terms), int(limit)))
    return {"job_id": job.id}


@router.get("/jobs/{job_id}")
async def get_job(job_id: str) -> Dict[str, Any]:
    job = _get_job(job_id)
    summary = job.summary()
    return {**summary, "results": [job.current(r) for r in job.results], "events": [job.shown(e) for e in job.events]}


async def _cancel(job: Job) -> None:
    """Stop a running job. What it finished is kept in the history; a job with no result yet is dropped."""
    if job.status != "running":
        return
    if job.task and not job.task.done():
        job.task.cancel()
        await asyncio.wait([job.task], timeout=5)
    if job.status != "running":  # it finished on its own meanwhile
        return
    job.status = "cancelled"
    await job.emit("job_finished", {"status": "cancelled"})
    if job.results:
        job.save()
    else:
        _jobs.pop(job.id, None)


@router.post("/jobs/{job_id}/cancel")
async def cancel_job(job_id: str) -> Dict[str, str]:
    job = _get_job(job_id)
    await _cancel(job)
    return {"status": job.status}


class RerunRequest(BaseModel):
    skills: List[str] = Field(default_factory=list)  # empty: every tool that failed


@router.post("/jobs/{job_id}/variants/{variant_id}/rerun")
async def rerun_failed(job_id: str, variant_id: str, req: RerunRequest) -> Dict[str, Any]:
    """Run failed scoring tools again (e.g. after an Ensembl outage) and rescore the variant.
    Tools a rerun tool needs that also failed are rerun first. The papers and the model's review stay as they were."""
    job = _get_job(job_id)
    ctx, stored = job.cases.get(variant_id), job.prefetch.get(variant_id)
    index = next((i for i, r in enumerate(job.results) if (r.get("variant") or {}).get("variant_id") == variant_id), None)
    if ctx is None or index is None:
        raise HTTPException(404, f"variant {variant_id} has no result in this job")
    if not stored:
        raise HTTPException(409, "this job was saved before reruns were possible; run the variant again")
    order = load_chain(structural_chain(ctx.variant) or job.chain).prefetch
    failed = {name for name, r in stored.items() if not r.get("ok")}
    wanted = (set(req.skills) & failed) if req.skills else set(failed)
    if not wanted:
        raise HTTPException(409, "no failed tool to rerun")
    grown = True
    while grown:  # include failed tools a wanted tool depends on, and failed tools that depend on a wanted one
        related = {d for n in wanted for d in [*registry.get(n).needs, *registry.get(n).wants]}
        related |= {f for f in failed if set(registry.get(f).needs) & wanted}
        grown = bool((related & failed) - wanted)
        wanted |= related & failed

    rerun = []
    for name in order:
        # A tool skipped the first time because a failed one left it without input (no gene without
        # VEP) runs now if it applies.
        skipped = name not in stored and registry.is_available(name) and not registry.not_applicable(registry.get(name), ctx)
        if name not in wanted and not skipped:
            continue
        result = await registry.run(name, ctx)
        _keep(job, variant_id, result)
        rerun.append({"skill": name, "ok": result.ok, "error": result.error})
    results = [SkillResult.model_validate(stored[n]) for n in order if n in stored and stored[n].get("ok")]
    still = [{"skill": n, "error": stored[n].get("error")} for n in order if n in stored and not stored[n].get("ok")]
    new = rescore(ctx, results, job.results[index], still)
    job.results[index] = new
    _store(job, variant_id, new)
    job.reused.discard(variant_id)

    event = {"variant_id": variant_id, "result": new, "rerun": rerun}
    if job.status == "running":
        await job.emit("variant_rescored", event)
    else:
        # Before the job_finished event, so reopening the job replays the rescored result.
        at = max((i for i, e in enumerate(job.events) if e.get("type") == "job_finished"), default=len(job.events))
        job.events.insert(at, {"seq": at, "type": "variant_rescored", "time": time.time(), **event})
        for i, e in enumerate(job.events):
            e["seq"] = i
        job.save()
    return job.shown({"type": "variant_rescored", **event})


@router.get("/jobs/{job_id}/events")
async def job_events(job_id: str) -> StreamingResponse:
    job = _get_job(job_id)
    return StreamingResponse(job.stream(), media_type="text/event-stream",
                             headers={"Cache-Control": "no-cache", "X-Accel-Buffering": "no"})


@router.get("/jobs/{job_id}/variants/{variant_id}/report", response_class=HTMLResponse)
async def variant_report(job_id: str, variant_id: str, rule_set: Optional[str] = None, download: bool = False) -> HTMLResponse:
    """A standalone, interactive HTML report of one variant's result (print it to get a PDF)."""
    job = _get_job(job_id)
    result = next((r for r in job.results if (r.get("variant") or {}).get("variant_id") == variant_id), None)
    if result is None:
        raise HTTPException(404, "no result for this variant yet")
    page = report.render(job.current(result), job.summary(), rule_set)
    headers = {}
    if download:
        gene = (result.get("annotations") or {}).get("gene") or "variant"
        headers["Content-Disposition"] = f'attachment; filename="{re.sub(r"[^A-Za-z0-9._-]+", "_", f"{gene}_{variant_id}")}_report.html"'
    return HTMLResponse(page, headers=headers)


@router.get("/jobs/{job_id}/annotated.vcf")
async def annotated_vcf_download(job_id: str, rule_set: Optional[str] = None) -> Response:
    """The job's VCF with the scores and the predicted ACMG class added as INFO fields (VI_*).
    Only for VCF jobs; one saved before the VCF was kept gets a VCF of its variants."""
    job = _get_job(job_id)
    if job.kind != "vcf":
        raise HTTPException(409, "the annotated VCF is for jobs that started from a VCF")
    if not job.results:
        raise HTTPException(409, "no variant has a result yet")
    text = annotated_vcf.build({"vcf": job.vcf, "input": job.input}, [job.current(r) for r in job.results], rule_set)
    stem = re.sub(r"(\.vcf)?(\.gz)?$", "", job.input or "", flags=re.I)
    name = re.sub(r"[^A-Za-z0-9._-]+", "_", stem or job.id)[:80] + ".annotated.vcf"
    return Response(text, media_type="text/vcf", headers={"Content-Disposition": f'attachment; filename="{name}"'})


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
    """Jobs still running, then saved jobs, newest first: input, time and each variant's gene and class."""
    saved = await asyncio.to_thread(history.listing)
    running = [history.entry(j.summary()) for j in _jobs.values() if j.status == "running"]
    ids = {e["id"] for e in running}
    entries = sorted(running, key=lambda e: e["created_at"], reverse=True) + [e for e in saved if e["id"] not in ids]
    try:  # classes as they are now, clinical evidence added since counted
        classes = await asyncio.to_thread(variant_db.classes)
    except Exception:
        classes = {}
    for e in entries:
        for v in e["variants"]:
            if v.get("variant_id") in classes:
                v["classification"], v["classifications"] = classes[v["variant_id"]]
    return entries


@router.delete("/history/{job_id}")
async def delete_history(job_id: str) -> Dict[str, bool]:
    job = _jobs.get(job_id)
    if job and job.status == "running":  # removing a running job cancels it
        await _cancel(job)
        _jobs.pop(job_id, None)
        history.delete(job_id)
        return {"deleted": True}
    _jobs.pop(job_id, None)
    if not history.delete(job_id):
        raise HTTPException(404, "not in the history")
    return {"deleted": True}
