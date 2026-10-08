"""FastAPI router exposing normalization. Mount with app.include_router(router)."""

from typing import List, Optional

from fastapi import APIRouter, HTTPException
from pydantic import BaseModel

from .core import normalize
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
    warnings: List[str]


@router.post("/normalize", response_model=List[NormalizedOut])
def normalize_endpoint(payload: NormalizeRequest) -> List[NormalizedOut]:
    try:
        variants = normalize(payload.variant, build=payload.build)
    except NormalizationError as exc:
        raise HTTPException(status_code=422, detail=str(exc))
    return [NormalizedOut(variant_id=v.variant_id, **v.model_dump(exclude={"input"})) for v in variants]
