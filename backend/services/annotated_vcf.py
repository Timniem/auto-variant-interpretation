"""A job's results written back into its VCF: the original records with INFO fields for the
scores the tools returned and the ACMG class, each declared in the header.

All added fields start with VI_ (fields from an earlier run of this app are replaced). They are
Number=A: one value per ALT allele, "." where an allele was not interpreted. A tandem-repeat
record is interpreted as one locus, so its value is repeated for each allele. A VCF job saved
before its records were kept gets a VCF of its interpreted variants (GRCh38).
"""

import re
import time
from typing import Any, Dict, List, Optional, Tuple

PREFIX = "VI_"
SOURCE = "auto-variant-interpreter"

# Fixed fields: (key in the per-variant values, ID, Type, Description)
FIXED = [
    ("variant", "VI_VARIANT", "String", "Variant as interpreted: GRCh38 chrom-pos-ref-alt (after normalization and liftover)"),
    ("gene", "VI_GENE", "String", "Gene (Ensembl VEP, MANE Select transcript where there is one)"),
    ("hgvsc", "VI_HGVSC", "String", "HGVS c. description (Ensembl VEP)"),
    ("hgvsp", "VI_HGVSP", "String", "HGVS p. description (Ensembl VEP)"),
    ("consequence", "VI_CONSEQUENCE", "String", "Consequence terms, separated by |"),
    ("acmg_class", "VI_ACMG_CLASS", "String", "Predicted ACMG/AMP class"),
    ("acmg_criteria", "VI_ACMG_CRITERIA", "String", "ACMG/AMP criteria met as code_strength, separated by |"),
    ("acmg_points", "VI_ACMG_POINTS", "Float", "Sum of the points of the criteria met (ClinGen SVI Bayesian points)"),
    ("acmg_rules_class", "VI_ACMG_RULES_CLASS", "String",
     "Class from the criteria alone; differs from VI_ACMG_CLASS when a ClinVar expert panel class was adopted"),
    ("acmg_classified_by", "VI_ACMG_CLASSIFIED_BY", "String", "Where VI_ACMG_CLASS comes from: rules or clinvar_expert"),
    ("failed_tools", "VI_FAILED_TOOLS", "String", "Tools that failed for this variant (their scores are missing), separated by |"),
]


def encode(value: Any) -> str:
    """An INFO value: VCF's reserved characters percent-encoded, spaces as underscores."""
    text = f"{value:.6g}" if isinstance(value, float) else str(value)
    for char, code in (("%", "%25"), (";", "%3B"), ("=", "%3D"), (",", "%2C"), ("\t", "%09"), ("\n", "%0A"), ("\r", "%0D")):
        text = text.replace(char, code)
    return re.sub(r"\s+", "_", text.strip()) or "."


def score_id(tool: str, name: str) -> str:
    return PREFIX + (re.sub(r"[^A-Za-z0-9]+", "_", f"{tool}_{name}").strip("_") or "score")


def _number(value: Any) -> bool:
    return isinstance(value, (int, float)) and not isinstance(value, bool)


def variant_values(result: Dict[str, Any], rule_set: Optional[str] = None) -> Dict[str, Any]:
    """The values to write for one variant's result: the fixed fields, then one per score."""
    annotations = result.get("annotations") or {}
    by_framework = result.get("acmg_by_framework") or {}
    acmg = by_framework.get(rule_set) if rule_set in by_framework else result.get("acmg") or {}
    criteria = acmg.get("criteria") or []
    consequence = annotations.get("consequence")
    values: Dict[str, Any] = {
        "variant": (result.get("variant") or {}).get("variant_id"),
        "gene": annotations.get("gene"),
        "hgvsc": annotations.get("hgvsc"),
        "hgvsp": annotations.get("hgvsp"),
        "consequence": "|".join(consequence) if isinstance(consequence, list) else consequence,
        "acmg_class": acmg.get("classification"),
        "acmg_criteria": "|".join(f"{c['code']}_{c['strength']}" if c.get("strength") else c["code"] for c in criteria) or None,
        "acmg_points": acmg.get("points"),
        "acmg_rules_class": acmg.get("rules_classification"),
        "acmg_classified_by": acmg.get("classified_by"),
        "failed_tools": "|".join(f["skill"] for f in result.get("failed_tools") or [] if f.get("skill")) or None,
    }
    scores: Dict[Tuple[str, str], Any] = {}
    for s in result.get("scores") or []:
        key = (s.get("tool") or "", s.get("name") or "")
        if s.get("value") is not None and key not in scores:  # a tool can repeat a score; the first one counts
            scores[key] = s["value"]
    return {"fixed": values, "scores": scores, "framework": acmg.get("framework")}


def _score_header(per_variant: List[Dict[str, Any]], results: List[Dict[str, Any]]) -> Dict[Tuple[str, str], Tuple[str, str, str]]:
    """(tool, name) -> (ID, Type, Description) for every score any variant has, in first-seen order."""
    seen: Dict[Tuple[str, str], List[Any]] = {}
    about: Dict[Tuple[str, str], Dict[str, Any]] = {}
    for values, result in zip(per_variant, results):
        for key, value in values["scores"].items():
            seen.setdefault(key, []).append(value)
        for s in result.get("scores") or []:
            about.setdefault((s.get("tool") or "", s.get("name") or ""), s)
    header, used = {}, set()
    for key, vals in seen.items():
        id_ = score_id(*key)
        n = 2
        while id_ in used:  # two names that only differ in punctuation
            id_, n = f"{score_id(*key)}_{n}", n + 1
        used.add(id_)
        kind = "Integer" if all(isinstance(v, int) and not isinstance(v, bool) for v in vals) else \
            "Float" if all(_number(v) for v in vals) else "String"
        threshold = about.get(key, {}).get("threshold")
        description = f"{key[0]}: {key[1]}" + (f" ({threshold})" if threshold else "")
        header[key] = (id_, kind, description.replace('"', "'"))
    return header


def _info_line(id_: str, kind: str, description: str) -> str:
    return f'##INFO=<ID={id_},Number=A,Type={kind},Description="{description}",Source="{SOURCE}">'


def _alleles(alts: List[str], ids: List[str]) -> List[Optional[str]]:
    """The interpreted variant for each ALT allele of a record ('*' alleles are skipped by normalization)."""
    if not ids:
        return [None] * len(alts)
    if len(ids) == 1:  # one allele, or a tandem repeat interpreted as a locus
        return [ids[0] if a != "*" else None for a in alts] if len(alts) > 1 else [ids[0]]
    usable = [i for i, a in enumerate(alts) if a != "*"]
    out: List[Optional[str]] = [None] * len(alts)
    for i, vid in zip(usable, ids):
        out[i] = vid
    return out


def _strip_old(info: str) -> List[str]:
    return [f for f in info.split(";") if f and f != "." and not f.startswith(PREFIX)] if info else []


def build(job: Dict[str, Any], results: List[Dict[str, Any]], rule_set: Optional[str] = None) -> str:
    """The annotated VCF text. `job` holds `vcf` (header, records, ids by record) for a VCF job;
    other jobs get a VCF of their variants."""
    ordered = [r for r in results if (r.get("variant") or {}).get("variant_id")]
    per_variant = [variant_values(r, rule_set) for r in ordered]
    values_by_id = {(r.get("variant") or {}).get("variant_id"): v for r, v in zip(ordered, per_variant)}
    score_header = _score_header(per_variant, ordered)
    framework = next((v["framework"] for v in per_variant if v.get("framework")), rule_set)

    vcf = job.get("vcf")
    if vcf:
        header = [h for h in vcf.get("header") or [] if not (h.startswith("##INFO=<ID=" + PREFIX) or h.startswith("##VariantInterpreter"))]
        columns = vcf.get("columns") or "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO"
        records = [(r, (vcf.get("ids") or {}).get(str(n + 1), [])) for n, r in enumerate(vcf.get("records") or [])]
    else:
        header = ["##fileformat=VCFv4.2"]
        columns = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO"
        records = []
        for r in ordered:
            v = r.get("variant") or {}
            records.append(("\t".join([str(v.get("chrom")), str(v.get("pos")), ".", v.get("ref") or "N", v.get("alt") or ".",
                                       ".", ".", "."]), [v.get("variant_id")]))
        header.append("##reference=GRCh38")
    if not header or not header[0].startswith("##fileformat"):
        header.insert(0, "##fileformat=VCFv4.2")

    fixed_used = [f for f in FIXED if any(v["fixed"].get(f[0]) is not None for v in per_variant)]
    added = [_info_line(id_, kind, desc) for _, id_, kind, desc in fixed_used]
    added += [_info_line(*score_header[key]) for key in score_header]
    meta = [f"##VariantInterpreter_date={time.strftime('%Y-%m-%d')}",
            f'##VariantInterpreter_description="Annotated by {SOURCE}: tool scores and the predicted ACMG/AMP class '
            f'({framework or "default"} rules). A research prototype, not for clinical use."']
    if job.get("input"):
        meta.append(f'##VariantInterpreter_input="{str(job["input"]).replace(chr(34), chr(39))}"')
    lines = header[:1] + meta + header[1:] + added + [columns]

    for record, ids in records:
        fields = record.split("\t")
        while len(fields) < 8:
            fields.append(".")
        alleles = _alleles(fields[4].split(","), ids)
        own = _strip_old(fields[7])
        if any(alleles):
            chosen = [values_by_id.get(a) if a else None for a in alleles]
            for key, id_, _, _ in fixed_used:
                vals = [c["fixed"].get(key) if c else None for c in chosen]
                if any(v is not None for v in vals):
                    own.append(f"{id_}=" + ",".join("." if v is None else encode(v) for v in vals))
            for key, (id_, _, _) in score_header.items():
                vals = [c["scores"].get(key) if c else None for c in chosen]
                if any(v is not None for v in vals):
                    own.append(f"{id_}=" + ",".join("." if v is None else encode(v) for v in vals))
        fields[7] = ";".join(own) or "."
        lines.append("\t".join(fields))
    return "\n".join(lines) + "\n"
