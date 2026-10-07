from pydantic import BaseModel
from typing import Optional, List

class VariantResult(BaseModel):
    id: str
    chrom: str
    pos: int
    ref: str
    alt: str
    gene: Optional[List[str]] = None
    acmg_score: Optional[int] = None
    hpo_terms: Optional[List[str]] = None

class ProgressUpdate(BaseModel):
    progress: float
    message: str
    variant: Optional[VariantResult] = None