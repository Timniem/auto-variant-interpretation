"""Clinical evidence a curator adds by hand, counted with the criteria the rules applied.

Small variants: ACMG/AMP criteria (code and strength), e.g. PS4 from the lab's own probands or PP1 from a
family. Each is shown as manual and replaces a rule-applied criterion with the same code. CNVs and other SVs:
items of the ACMG/ClinGen CNV points system (e.g. 4A, 5D) with their points, added to the total. Tandem
repeats are classified by repeat length, so manual evidence does not apply to them.

apply() is idempotent: it first strips what an earlier call added, so the same result can be curated again
whenever the evidence changes. The rules' own outcome is kept in each assessment's "auto".
"""

import re
from copy import deepcopy
from typing import Any, Dict, List, Optional

from services.acmg_scorer import DEFAULT_STRENGTH, classify, classify_points, points
from services.cnv_rules import classify_cnv

MANUAL_SOURCE = "Manual (curator)"
NOTE_PREFIX = "Manual evidence:"
OVERRIDE_PREFIX = "Manual class:"
CLASSES = ("Pathogenic", "Likely pathogenic", "Uncertain significance", "Likely benign", "Benign")
ACMG_CODE = re.compile(r"^(PVS1|PS[1-4]|PM[1-6]|PP[1-5]|BA1|BS[1-4]|BP[1-7])$")
CNV_CODE = re.compile(r"^[1-5][A-Z]?$")
STRENGTHS = ("supporting", "moderate", "strong", "very_strong", "stand_alone")
POINT_FRAMEWORKS = ("cnv", "sv")


def kind(result: Dict[str, Any]) -> str:
    """'acmg', 'points' (CNVs, SVs) or 'none' (tandem repeats, no assessment): which evidence a result takes."""
    fw = (result.get("acmg") or {}).get("framework")
    if not fw or fw == "tr":
        return "none"
    return "points" if fw in POINT_FRAMEWORKS else "acmg"


def check(item: Dict[str, Any], evidence_kind: str) -> Dict[str, Any]:
    """One evidence item, cleaned; ValueError when it cannot be counted."""
    code = str(item.get("code") or "").strip().upper()
    note = str(item.get("note") or "").strip()
    reference = str(item.get("reference") or "").strip()
    if evidence_kind == "points":
        if not CNV_CODE.match(code):
            raise ValueError(f"'{code}' is not a CNV evidence item (e.g. 4A, 5D)")
        try:
            value = float(item.get("points"))
        except (TypeError, ValueError):
            raise ValueError(f"{code} needs points (e.g. 0.45 or -0.3)")
        if not -2 <= value <= 2:
            raise ValueError(f"{code}: points must be between -2 and 2")
        return {"code": code, "strength": None, "points": value, "note": note, "reference": reference}
    if evidence_kind != "acmg":
        raise ValueError("manual evidence does not apply to this variant type")
    if not ACMG_CODE.match(code):
        raise ValueError(f"'{code}' is not an ACMG/AMP criterion (e.g. PS4, PM3, PP1, BS2)")
    prefix = code.rstrip("0123456789")
    strength = str(item.get("strength") or DEFAULT_STRENGTH[prefix]).strip().lower().replace(" ", "_")
    if strength not in STRENGTHS or (strength == "stand_alone") != (prefix == "BA"):
        raise ValueError(f"{code}: strength must be supporting, moderate, strong or very strong")
    return {"code": code, "strength": strength, "points": None, "note": note, "reference": reference}


def _criterion(e: Dict[str, Any]) -> Dict[str, Any]:
    return {"code": e["code"], "strength": e.get("strength"), "points": e.get("points"),
            "rationale": e.get("note") or "Added by a curator.", "source": MANUAL_SOURCE,
            "ref": e.get("reference") or "", "departure": None, "sources": [], "manual": True,
            "added_at": e.get("updated_at") or e.get("created_at")}


def _strip(a: Dict[str, Any]) -> Dict[str, Any]:
    """The assessment as the rules gave it."""
    a = deepcopy(a)
    override = a.pop("override", None)
    if override:  # the class the evidence gave, before the curator set one
        a["classification"], a["classified_by"] = override.get("computed"), override.get("computed_by")
    a["criteria"] = [c for c in a.get("criteria") or [] if not c.get("manual")]
    a.pop("replaced", None)
    a["notes"] = [n for n in a.get("notes") or [] if not str(n).startswith((NOTE_PREFIX, OVERRIDE_PREFIX))]
    a.update(a.pop("auto", None) or {})
    a.pop("manual_count", None)
    for cat in a.get("categories") or []:
        cat["criteria"] = [c["code"] for c in a["criteria"] if c["code"] in cat.get("codes", [])]
    return a


def _assess(a: Dict[str, Any], evidence: List[Dict[str, Any]]) -> Dict[str, Any]:
    a = _strip(a)
    if not evidence:
        return a
    fw = a.get("framework")
    # The rules' own outcome, criteria included, so _strip can put it back exactly.
    auto = {k: deepcopy(a.get(k)) for k in ("classification", "rules_classification", "points", "table5", "criteria")}
    manual = [_criterion(e) for e in evidence]
    codes = {c["code"] for c in manual}
    # A rule-applied criterion with the same code as a curator's is replaced: shown aside, not counted.
    a["replaced"] = [c for c in a["criteria"] if c["code"] in codes]
    a["criteria"] = [c for c in a["criteria"] if c["code"] not in codes] + manual
    counted = a["criteria"]

    if fw in POINT_FRAMEWORKS:
        total = round(sum(float(c.get("points") or 0) for c in counted), 2)
        new = classify_cnv(total)
        a["points"] = total
    else:
        pairs = [(c["code"], c.get("strength")) for c in counted]
        new = classify_points(pairs) if fw == "clingen" else classify(pairs)
        a["points"], a["table5"] = points(pairs), classify(pairs)
    for cat in a.get("categories") or []:
        cat["criteria"] = [c["code"] for c in counted if c["code"] in cat.get("codes", [])]
    a["rules_classification"] = new
    if a.get("classified_by") != "clinvar_expert":
        a["classification"] = new
    a["auto"], a["manual_count"] = auto, len(manual)
    before = auto.get("rules_classification") or auto.get("classification")
    moved = f"the class moved from {before} to {new}" if before != new else f"the class stays {new}"
    replaced = sorted(c["code"] for c in a["replaced"])
    a["notes"].insert(0, f"{NOTE_PREFIX} {len(manual)} item{'s' if len(manual) > 1 else ''} added by a curator "
                         f"({', '.join(sorted(codes))}); {moved}."
                      + (f" Replaces the rules' {', '.join(replaced)}." if replaced else ""))
    return a


def check_override(override: Optional[Dict[str, Any]]) -> Optional[Dict[str, Any]]:
    """A manual class, cleaned (None: no override); ValueError without a five-tier class or a reason."""
    if not override or not override.get("classification"):
        return None
    cls = str(override["classification"]).strip()
    match = next((c for c in CLASSES if c.lower() == cls.lower()), None)
    if not match:
        raise ValueError(f"'{cls}' is not a class (Pathogenic, Likely pathogenic, Uncertain significance, Likely benign, Benign)")
    reason = str(override.get("reason") or "").strip()
    if not reason:
        raise ValueError("a manual class needs a reason")
    return {"classification": match, "reason": reason}


def _override(a: Dict[str, Any], override: Dict[str, Any]) -> Dict[str, Any]:
    """The curator's class in place of the computed one, which is kept under override.computed."""
    a["override"] = {**override, "computed": a.get("classification"), "computed_by": a.get("classified_by")}
    a["classification"], a["classified_by"] = override["classification"], "manual"
    a["notes"] = [f"{OVERRIDE_PREFIX} set to {override['classification']} by a curator ({override['reason']}); "
                  f"the evidence gives {a['override']['computed']}."] + list(a.get("notes") or [])
    return a


def apply(result: Dict[str, Any], evidence: Optional[List[Dict[str, Any]]],
          override: Optional[Dict[str, Any]] = None) -> Dict[str, Any]:
    """The result with the curator's evidence counted and their class, if they set one (none: the rules' result)."""
    if not result or not result.get("acmg"):
        return result
    if override:
        out = apply(result, evidence)
        out["acmg_by_framework"] = {fw: _override(a, override) for fw, a in out["acmg_by_framework"].items()}
        fw = out["acmg"].get("framework")
        out["acmg"] = out["acmg_by_framework"].get(fw) or _override(out["acmg"], override)
        return out
    usable = [e for e in evidence or [] if (e.get("points") is not None) == (kind(result) == "points")]
    if kind(result) == "none":
        usable = []
    out = dict(result)
    by_fw = {fw: _assess(a, usable) for fw, a in (result.get("acmg_by_framework") or {}).items()}
    out["acmg_by_framework"] = by_fw
    fw = result["acmg"].get("framework")
    out["acmg"] = by_fw.get(fw) or _assess(result["acmg"], usable)
    return out
