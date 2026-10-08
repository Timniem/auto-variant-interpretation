"""Structured outputs agents can be asked for, by name (`output:` in a chain)."""

import json
import re
from typing import Dict, List, Literal, Optional, Type

from pydantic import BaseModel, Field, field_validator

Strength = Literal["very_strong", "strong", "moderate", "supporting", "stand_alone"]

CODE_RE = re.compile(r"^(PVS1|PS[1-4]|PM[1-6]|PP[1-5]|BA1|BS[1-4]|BP[1-7])$")
_STRENGTH_SUFFIX = {
    "VERYSTRONG": "very_strong", "VERY_STRONG": "very_strong", "STRONG": "strong",
    "MODERATE": "moderate", "SUPPORTING": "supporting", "STANDALONE": "stand_alone",
}


class AcmgCriterion(BaseModel):
    code: str = Field(description="ACMG/AMP code, e.g. PM2 or PVS1")
    strength: Optional[Strength] = Field(None, description="Only when the default strength is changed")
    rationale: str = Field(description="One sentence citing the evidence")

    @field_validator("code", mode="before")
    @classmethod
    def _normalize_code(cls, value: str) -> str:
        return str(value).strip().upper().replace(" ", "_")

    def model_post_init(self, _ctx) -> None:
        # Accept the common "PM2_Supporting" spelling and turn it into a strength.
        if "_" in self.code:
            base, suffix = self.code.split("_", 1)
            if suffix in _STRENGTH_SUFFIX and self.strength is None:
                self.strength = _STRENGTH_SUFFIX[suffix]
            self.code = base
        if not CODE_RE.match(self.code):
            raise ValueError(f"'{self.code}' is not an ACMG/AMP criterion code")


class AcmgAssessment(BaseModel):
    criteria: List[AcmgCriterion] = Field(description="Only criteria that are met")
    rationale: str = Field(description="Two or three sentences on the overall picture")


Stance = Literal["pathogenic", "benign", "uncertain", "not_about_variant"]


class LiteratureOpinion(BaseModel):
    pmid: str = Field(description="PubMed ID of a paper returned by pubmed_literature")
    stance: Stance = Field(description="What the paper says about this variant's effect")
    finding: str = Field(description="One sentence: what the paper found about this variant")
    # Facts the ACMG rules count (services/acmg_rules.py); only about this exact variant.
    functional: Literal["damaging", "normal", "none"] = Field(
        "none", description="A functional (lab) study of this variant in the paper: damaging effect, normal function, or none")
    probands: int = Field(0, description="Unrelated affected patients with this variant reported in the paper (0 if none)")
    de_novo: Literal["confirmed", "assumed", "none"] = Field(
        "none", description="Reported de novo in a patient: confirmed (both parents tested), assumed, or none")
    meioses: int = Field(0, description="Informative meioses in which the variant segregates with disease (0 if none)")

    @field_validator("functional", mode="before")
    @classmethod
    def _functional(cls, value) -> str:
        v = str(value or "").lower()
        if any(w in v for w in ("damag", "loss", "abnormal", "reduc", "deleterious", "impair", "abolish")):
            return "damaging"
        if any(w in v for w in ("normal", "benign", "wild", "no effect", "neutral", "tolerat")):
            return "normal"
        return "none"

    @field_validator("de_novo", mode="before")
    @classmethod
    def _de_novo(cls, value) -> str:
        v = str(value or "").lower()
        if v in ("confirmed", "assumed"):
            return v
        if v in ("true", "yes", "de novo"):
            return "assumed"
        return "none"

    @field_validator("probands", "meioses", mode="before")
    @classmethod
    def _count(cls, value) -> int:
        try:
            return max(0, int(float(re.sub(r"[^\d.]", "", str(value)) or 0)))
        except ValueError:
            return 0

    @field_validator("pmid", mode="before")
    @classmethod
    def _pmid(cls, value) -> str:
        return re.sub(r"\D", "", str(value))

    @field_validator("stance", mode="before")
    @classmethod
    def _stance(cls, value) -> str:
        v = str(value).strip().lower().replace(" ", "_").replace("-", "_")
        if "benign" in v or "neutral" in v or "tolerated" in v:
            return "benign"
        if "not" in v and "about" in v or v in {"irrelevant", "unrelated", "n/a", "na"}:
            return "not_about_variant"
        if "pathogenic" in v or "damaging" in v or "deleterious" in v or "loss_of_function" in v:
            return "pathogenic"
        return "uncertain"


class EvidenceReview(BaseModel):
    summary: List[str] = Field(description="Short bullet points, each naming its source (gnomAD, ClinVar, PMID ...)")
    literature: List[LiteratureOpinion] = Field(default_factory=list, description="One entry per paper read")


class LiteratureSummary(BaseModel):
    summary: str = Field(description="At most two short sentences on what the papers say about this variant, "
                                     "citing each paper as (PMID 12345). Empty papers: say none discuss it.")
    literature: List[LiteratureOpinion] = Field(default_factory=list, description="One entry per paper in the prompt")


OUTPUTS: Dict[str, Type[BaseModel]] = {"acmg": AcmgAssessment, "evidence": EvidenceReview, "literature": LiteratureSummary}


def schema_instruction(name: str) -> str:
    schema = OUTPUTS[name].model_json_schema()
    return (
        "Reply with only one JSON object, no prose and no code fences, matching this JSON schema:\n"
        + json.dumps(schema, separators=(",", ":"))
    )


def extract_json(text: str) -> str:
    text = text.strip()
    fenced = re.search(r"```(?:json)?\s*(.*?)```", text, re.DOTALL)
    if fenced:
        text = fenced.group(1).strip()
    start, end = text.find("{"), text.rfind("}")
    return text[start:end + 1] if start != -1 and end > start else text
