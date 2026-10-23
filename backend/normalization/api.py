"""FastAPI router exposing normalization. Mount with app.include_router(router)."""

from typing import List, Optional

from fastapi import APIRouter, HTTPException
from pydantic import BaseModel

from .sv import normalize_any
from .models import NormalizationError

router = APIRouter(prefix="/variants", tags=["normalization"])


class NormalizeRequest(BaseModel):
    variant: str
    build: Optional[str] = None  # build of the input; output is always GRCh38


class NormalizedOut(BaseModel):
    variant_id: str
    chrom: str
    pos: int
    ref: str
    alt: str
    build: str
    input_format: str
    lifted_from: Optional[str]
    ref_matches_genome: Optional[bool]
    left_aligned: bool
    as_written: bool = False
    warnings: List[str]
    # CNVs only (normalization/sv.py): last affected base, DEL or DUP, copy number
    end: Optional[int] = None
    sv_type: Optional[str] = None
    copy_number: Optional[int] = None


@router.post("/normalize", response_model=List[NormalizedOut])
def normalize_endpoint(payload: NormalizeRequest) -> List[NormalizedOut]:
    try:
        variants = normalize_any(payload.variant, build=payload.build)
    except NormalizationError as exc:
        raise HTTPException(status_code=422, detail=str(exc))
    return [NormalizedOut(variant_id=v.variant_id, **v.model_dump(exclude={"input"})) for v in variants]
