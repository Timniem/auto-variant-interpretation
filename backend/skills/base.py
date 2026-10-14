"""What a skill is.

A skill is an external capability (a database, a model, an API) that agents
can call as a tool. Skills always act on the case's current, already
normalized variant, so a model never has to copy coordinates around; the
`parameters` schema only lists the extra arguments a model may pass.

To add a skill, drop a module in this package with a Skill subclass. The
registry finds it on startup.
"""

from typing import Annotated, Any, Dict, List, Literal, Optional, Union

import httpx
from pydantic import BaseModel, Field

from normalization import NormalizedVariant
from normalization.sv import NormalizedSV


Direction = Literal["pathogenic", "benign", "neutral"]


class Score(BaseModel):
    """One raw number or call from a tool, with what it points to.

    `direction` is the tool's own reading against a published threshold
    (in `threshold`), not a classification: the classifier agent weighs it.
    """

    tool: str  # e.g. "REVEL", "gnomAD v4"
    name: str  # e.g. "score", "allele frequency"
    value: Union[float, int, str, None]
    display: str  # value formatted for people, e.g. "0.82" or "2.1e-6"
    direction: Optional[Direction] = None
    threshold: Optional[str] = None  # e.g. ">= 0.644 supports PP3 (ClinGen)"
    acmg: Optional[str] = None  # criterion this score bears on, e.g. "PP3"


class View(BaseModel):
    """Something for people to look at, shown in the Toolbox tab.

    kind and data:
      table      {"columns": [str], "rows": [[value]]}
      chart      {"x_label": str, "y_label": str, "series": [{"name", "x": [num], "y": [num]}], "mark_x": num?, "y_range": [lo, hi]?}
      image      {"mime": "image/png", "base64": str}
      track      {"length": int, "mark": int?, "tracks": [{"label", "features": [{"start", "end", "name", "color"}]}]}
                 a protein (or region) map with one row per track
      genome_tracks  {"interval": {"chromosome", "start", "end"}, "variant": {"position", "label"},
                 "tracks": [{"label", "x0", "step", "ref": [num], "alt": [num]}],
                 "transcripts": [{"id", "name", "strand", "exons": [{"start", "end"}], "cds": [...]}]}
                 REF/ALT genome tracks drawn with Plotly, 1-based coordinates
      bars       {"items": [{"label", "value", "highlight"?, "role"?: "variant" | "wildtype"}], "y_label": str, "threshold": num?}
                 role "variant" is drawn in the variant colour, "wildtype" as the reference (often value 0)
      lollipop   {"length": int, "mark": int?, "domains": [{"start", "end", "name", "color"}],
                  "series": [{"name", "color", "side": "up" | "down", "visible": bool,
                              "points": [{"pos", "height", "label"}]}], "y_labels": {"up", "down"}}
                 variants along a protein, drawn with Plotly
      alignment  {"start": int, "mark": int, "wildtype": str, "mutant": str,
                  "rows": [{"name", "seq", "identity"}]}  a protein alignment window, first row the reference
      html       {"html": str, "height": int?, "legend": [[colour, label]]?}  a standalone page shown
                 in a sandboxed iframe, e.g. a py3Dmol structure view
    """

    kind: Literal["table", "chart", "image", "html", "track", "genome_tracks", "bars", "lollipop", "alignment"]
    title: str
    caption: Optional[str] = None
    data: Dict[str, Any] = Field(default_factory=dict)


class Evidence(BaseModel):
    """One finding, in a shape the classifier and report can cite."""

    source: str  # skill name
    summary: str  # one or two sentences a model can read
    data: Dict[str, Any] = Field(default_factory=dict)
    links: List[str] = Field(default_factory=list)
    scores: List[Score] = Field(default_factory=list)
    views: List[View] = Field(default_factory=list)  # never sent to a model
    # Provenance, shown with each criterion and in the report: the data release (when known) and the
    # UTC time the source was queried. The registry fills both after a skill runs.
    version: Optional[str] = None
    accessed: Optional[str] = None


class SkillResult(BaseModel):
    skill: str
    ok: bool
    evidence: List[Evidence] = Field(default_factory=list)
    error: Optional[str] = None

    def for_model(self, limit: int = 4000) -> str:
        """Compact text handed back to the model as the tool result."""
        if not self.ok:
            return f"ERROR from {self.skill}: {self.error}"
        lines = [f"- {e.summary}" + (f" ({', '.join(e.links[:3])})" if e.links else "") for e in self.evidence]
        text = "\n".join(lines) or "No findings."
        return text if len(text) <= limit else text[:limit] + "\n[truncated]"


class CaseContext(BaseModel):
    """Everything known about the case a skill may need."""

    model_config = {"arbitrary_types_allowed": True}

    # A CNV is a NormalizedSV; tried first, so a saved CNV case is restored as one.
    variant: Annotated[Union[NormalizedSV, NormalizedVariant], Field(union_mode="left_to_right")]
    hpo_terms: List[str] = Field(default_factory=list)
    # Facts earlier skills worked out (gene, HGVS, rsIDs), shared between skills.
    annotations: Dict[str, Any] = Field(default_factory=dict)
    # Skills that already ran successfully on this case.
    ran: List[str] = Field(default_factory=list)
    # Answers fetched for many variants at once (skills/_batch.py), by skill name; a skill takes its own once.
    preloaded: Dict[str, Any] = Field(default_factory=dict, exclude=True)


class SkillError(Exception):
    """Raised inside a skill for an expected failure; shown to the model as text."""


class Skill:
    name: str = ""
    description: str = ""  # read by the model: say when to use it and what it returns
    parameters: Dict[str, Any] = {"type": "object", "properties": {}, "additionalProperties": False}
    required_secrets: List[str] = []
    optional_secrets: List[str] = []
    # Modules the skill imports lazily, mapped to the pip requirement that provides
    # them, e.g. {"alphagenome.atlas": "alphagenome>=0.9.0"}.
    required_packages: Dict[str, str] = {}
    # Cheap, keyless lookups can run before any model is involved, so even a
    # small local model starts with the basic facts in its prompt.
    prefetchable: bool = False
    # Toolbox skills are heavier analyses people start from the Toolbox tab.
    # They return `views` (tables, charts, plots, structures) and do not run
    # in the chain unless an agent lists them.
    toolbox: bool = False
    # Skills whose annotations this one needs; run first when they have not.
    needs: List[str] = []
    # Skills worth running first when they have not run, but whose failure does not stop this one.
    wants: List[str] = []
    # What the variant must be for this skill to make sense: "missense" (one amino acid
    # changed), "protein" (inside the coding sequence), "null" (nonsense, frameshift,
    # canonical splice, start loss), "snv" or "gene". See registry.not_applicable.
    applies_to: List[str] = []
    # Display names for enum parameter values, e.g. {"UBERON:0002107": "Liver"}.
    labels: Dict[str, str] = {}
    timeout: float = 30.0
    # How criteria and the report name this skill's source, and its data release when it is fixed.
    source_name: str = ""
    source_version: Optional[str] = None

    # Local data files the skill reads (e.g. "DATA/DGV.GS.hg38.gff3"); missing_files says which are not there.
    data_files: List[str] = []

    def missing_files(self) -> List[str]:
        return []

    async def run(self, ctx: CaseContext, http: httpx.AsyncClient, **args: Any) -> SkillResult:
        raise NotImplementedError

    async def data_version(self, ctx: CaseContext, http: httpx.AsyncClient) -> Optional[str]:
        """The release of the data this skill read; override to look it up (see _versions.py)."""
        return self.source_version

    def ok(self, *evidence: Evidence) -> SkillResult:
        return SkillResult(skill=self.name, ok=True, evidence=list(evidence))

    def evidence(self, summary: str, data: Optional[Dict[str, Any]] = None, links: Optional[List[str]] = None,
                 scores: Optional[List[Score]] = None, views: Optional[List[View]] = None) -> Evidence:
        return Evidence(source=self.name, summary=summary, data=data or {}, links=links or [], scores=scores or [],
                        views=views or [])
