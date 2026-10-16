"""The variant database's API: the dashboard's Variants tab, the curator's comment and clinical evidence,
reruns, and opening a stored variant without annotating it again (variant_db.py)."""

import asyncio
import time
from collections import Counter
from typing import Any, Dict, List, Optional

from fastapi import APIRouter, HTTPException
from pydantic import BaseModel, Field

import jobs
import variant_db
from agents.chain import load_chain
from normalization.sv import structural_chain
from skills import CaseContext

router = APIRouter(tags=["variants"])
MAX_RERUN = jobs.MAX_VCF_VARIANTS


@router.get("/variants")
async def list_variants() -> Dict[str, Any]:
    """Every stored variant with its type, gene, class, dates, comment and evidence; the browser filters."""
    return await asyncio.to_thread(variant_db.listing)


@router.get("/variants/{variant_id}")
async def get_variant(variant_id: str) -> Dict[str, Any]:
    entry = await asyncio.to_thread(variant_db.get, variant_id)
    if not entry:
        raise HTTPException(404, "not in the variant database")
    return entry


class EvidenceItem(BaseModel):
    id: Optional[int] = None  # an existing item, so its date is kept when it did not change
    code: str
    strength: Optional[str] = None  # ACMG criteria; the code's default when not given
    points: Optional[float] = None  # CNV and SV items
    note: str = ""
    reference: str = ""  # PMID, family or case number, lab report


class Curation(BaseModel):
    comment: Optional[str] = None  # None: keep
    evidence: Optional[List[EvidenceItem]] = None  # None: keep; a list replaces all items


@router.put("/variants/{variant_id}/curation")
async def put_curation(variant_id: str, req: Curation) -> Dict[str, Any]:
    """Set the comment and clinical evidence. Returns the variant's result with the evidence counted."""
    evidence = None if req.evidence is None else [e.model_dump() for e in req.evidence]
    try:
        result = await asyncio.to_thread(variant_db.set_curation, variant_id, req.comment, evidence)
    except KeyError:
        raise HTTPException(404, "not in the variant database")
    except ValueError as exc:
        raise HTTPException(422, str(exc))
    return {"variant_id": variant_id, "result": result}


@router.delete("/variants/{variant_id}")
async def delete_variant(variant_id: str) -> Dict[str, bool]:
    if not await asyncio.to_thread(variant_db.delete, variant_id):
        raise HTTPException(404, "not in the variant database")
    return {"deleted": True}


def _stored_case(variant_id: str) -> Dict[str, Any]:
    stored = variant_db.lookup(variant_id)
    if not stored:
        raise HTTPException(404, f"{variant_id} is not in the variant database")
    return stored


class RerunRequest(BaseModel):
    variant_ids: List[str] = Field(default_factory=list)


async def _run_stored(job: jobs.Job, variants: List[Any]) -> None:
    try:
        await job.emit("normalized", {"input": job.input, "variants": [jobs._variant_event(v) for v in variants]})
        await jobs._interpret(job, variants, [])
        await job.finish("done")
    except Exception as exc:
        await job.emit("job_error", {"error": jobs.describe_error(exc)})
        await job.finish("error")


@router.post("/variants/rerun")
async def rerun_variants(req: RerunRequest) -> Dict[str, str]:
    """Annotate stored variants again (every tool, the papers and the model), as a new job in the history. The
    comment and clinical evidence stay with each variant."""
    ids = list(dict.fromkeys(req.variant_ids))
    if not ids:
        raise HTTPException(422, "no variant to rerun")
    if len(ids) > MAX_RERUN:
        raise HTTPException(422, f"at most {MAX_RERUN} variants at once")
    stored = await asyncio.to_thread(lambda: [_stored_case(v) for v in ids])
    variants = [CaseContext.model_validate(s["case"]).variant for s in stored]
    # The chain they were run with; structural variants pick their own anyway.
    chains = Counter(s["chain"] for s, v in zip(stored, variants) if not structural_chain(v) and s.get("chain"))
    chain = chains.most_common(1)[0][0] if chains else "default"
    try:
        load_chain(chain)
    except KeyError:
        chain = "default"
    label = variants[0].build_variant_id if len(variants) == 1 else f"Rerun of {len(variants)} variants"
    job = jobs._new_job("variant", chain, label)
    job.force = True
    job.task = asyncio.create_task(_run_stored(job, variants))
    return {"job_id": job.id}


@router.post("/variants/{variant_id}/open")
async def open_variant(variant_id: str) -> Dict[str, str]:
    """Show a stored variant as a finished job (Score and Toolbox tabs) without calling any service. Not added
    to the history; toolbox runs on it are kept only while the backend runs."""
    stored = await asyncio.to_thread(_stored_case, variant_id)
    chain = stored.get("chain") or "default"
    try:
        load_chain(chain)
    except KeyError:
        chain = "default"
    job = jobs._new_job("variant", chain, stored["result"]["variant"].get("build_variant_id") or variant_id)
    job.persist = False
    result = jobs.restore_stored(job, stored)
    if result is None:
        raise HTTPException(409, "the stored variant cannot be read; rerun it")
    ctx = job.cases[variant_id]
    job.events = [
        {"seq": 0, "type": "normalized", "time": time.time(), "input": job.input, "variants": [jobs._variant_event(ctx.variant)]},
        {"seq": 1, "type": "variant_from_database", "time": time.time(), "variant_id": variant_id, "updated_at": stored["updated_at"],
         "stale": variant_db.is_stale(stored["updated_at"])},
        {"seq": 2, "type": "variant_result", "time": time.time(), "variant_id": variant_id, "result": result, "from_database": True},
        {"seq": 3, "type": "job_finished", "time": time.time(), "status": "done"},
    ]
    job.status = "done"
    return {"job_id": job.id}
