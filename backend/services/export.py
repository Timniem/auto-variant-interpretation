"""Variants from the variant database as a table (CSV or TSV, one row per variant) or as JSON Lines (one stored
record per line), for analysis outside the app such as training a machine-learning model (variants.py
POST /variants/export).

The table has fixed columns first (identifiers, transcript and HGVS, gene, consequence), then the main
predictor scores and population frequencies under short names, ClinVar's and LOVD's calls, one column per
ACMG/AMP criterion with its points (0 when not met), the total points and the classes. Every other score a
tool returned follows as score_<tool>_<name>. Classes come in three steps:
  class_auto       from the automatically retrieved evidence alone (the rules' own result);
  class_computed   with the clinical evidence a curator added counted;
  class            the final class: a curator's manual class when one is set, else class_computed.
Curator comments and evidence notes can hold patient context, so they are only written when asked for.
"""

import csv
import io
import json
import re
from datetime import datetime, timezone
from typing import Any, Dict, Iterable, List, Optional, Tuple

from services.acmg_scorer import DEFAULT_STRENGTH, POINTS
from services.annotated_vcf import variant_values

ACMG_CODES = (["PVS1"] + [f"PS{i}" for i in range(1, 5)] + [f"PM{i}" for i in range(1, 7)] + [f"PP{i}" for i in range(1, 6)]
              + ["BA1"] + [f"BS{i}" for i in range(1, 5)] + [f"BP{i}" for i in range(1, 8)])

# (tool, score name) -> column, in this order after the fixed columns.
MAIN_SCORES: List[Tuple[str, str, str]] = [
    ("REVEL", "missense score", "revel"),
    ("CADD", "PHRED", "cadd_phred"),
    ("AlphaMissense", "pathogenicity", "alphamissense"),
    ("SpliceAI", "max delta score", "spliceai_max_delta"),
    ("SIFT", "prediction", "sift"),
    ("PolyPhen-2", "prediction", "polyphen2"),
    ("phyloP", "100 vertebrates", "phylop_100way"),
    ("phastCons", "100 vertebrates", "phastcons_100way"),
    ("AlphaGenome AVI", "Phred", "alphagenome_avi_phred"),
    ("MitoTIP", "score", "mitotip"),
    ("Protein change", "Grantham distance", "grantham"),
    ("Protein change", "BLOSUM62", "blosum62"),
    ("AlphaFold DB", "pLDDT at residue", "alphafold_plddt"),
    ("gnomAD v4", "allele frequency", "gnomad_af"),
    ("gnomAD v4", "allele count", "gnomad_ac"),
    ("gnomAD v4", "homozygotes", "gnomad_hom"),
    ("gnomAD v4", "hemizygotes", "gnomad_hemi"),
    ("gnomAD v4", "grpmax FAF95", "gnomad_grpmax_faf95"),
    ("gnomAD v3.1 mtDNA", "homoplasmic allele frequency", "gnomad_mt_af_hom"),
    ("gnomAD v3.1 mtDNA", "heteroplasmic allele frequency", "gnomad_mt_af_het"),
    ("MITOMAP", "GenBank frequency", "mitomap_genbank_af"),
    ("gnomAD constraint", "LOEUF", "gene_loeuf"),
    ("gnomAD constraint", "pLI", "gene_pli"),
    ("gnomAD constraint", "missense Z", "gene_missense_z"),
]
MAIN_KEYS = {(t, n): col for t, n, col in MAIN_SCORES}

FIXED = ["variant_id", "build_variant_id", "chrom", "pos", "ref", "alt", "end", "variant_type", "sv_type", "length",
         "gene", "transcript", "transcript_basis", "mane_select", "hgvsc", "hgvsp", "mane_hgvsc", "consequence"]
CLINICAL = ["clinvar_classification", "clinvar_stars", "clinvar_review_status", "clinvar_accession", "clinvar_agreement",
            "lovd_classification", "lovd_entries"]
CLASSES = ["rule_set", "acmg_points", "acmg_points_auto", "class_auto", "class_computed", "class", "classified_by",
           "manual_class_reason", "acmg_criteria", "curator_criteria", "failed_tools", "annotated_at", "first_annotated_at"]
NOTES = ["comment", "curator_notes"]


def _criterion_points(c: Dict[str, Any]) -> Optional[float]:
    """A criterion's points: ClinGen SVI points by strength for small variants (benign negative), its own for CNVs."""
    if c.get("points") is not None and not c.get("strength"):
        return c["points"]
    code = c.get("code") or ""
    prefix = code.rstrip("0123456789")
    if prefix not in DEFAULT_STRENGTH:
        return None
    value = POINTS.get(c.get("strength") or DEFAULT_STRENGTH[prefix], 0)
    return -value if prefix.startswith("B") else value


def _date(ts: Optional[float]) -> Optional[str]:
    return datetime.fromtimestamp(ts, timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ") if ts else None


def _column(text: str) -> str:
    return re.sub(r"[^a-z0-9]+", "_", text.lower()).strip("_") or "score"


def _lovd(calls: List[Dict[str, Any]]) -> Tuple[Optional[str], Optional[int]]:
    """LOVD's consensus (or concluded) classification over its instances, and how many entries they hold."""
    labels, entries = [], 0
    for c in calls or []:
        label = c.get("consensus") or ", ".join(str(x) for x in c.get("concluded") or [] if x)
        if label and label not in labels:
            labels.append(label)
        entries += int(c.get("entries") or 0)
    return ("; ".join(labels) or None), (entries or None)


def row(record: Dict[str, Any], rule_set: Optional[str] = None, notes: bool = False) -> Tuple[Dict[str, Any], Dict[Tuple[str, str], Any]]:
    """One variant's table row and its other scores ((tool, name) -> value)."""
    entry, result = record["entry"], record["result"] or {}
    variant, ann = result.get("variant") or {}, result.get("annotations") or {}
    by_fw = result.get("acmg_by_framework") or {}
    acmg = by_fw.get(rule_set) if rule_set in by_fw else result.get("acmg") or {}
    values = variant_values(result, rule_set)
    auto = acmg.get("auto") or {}
    override = acmg.get("override") or {}
    clinvar = acmg.get("clinvar") or {}
    lovd_class, lovd_entries = _lovd(acmg.get("lovd") or [])
    criteria = acmg.get("criteria") or []
    out: Dict[str, Any] = {
        "variant_id": entry["variant_id"], "build_variant_id": entry.get("build_variant_id"),
        "chrom": variant.get("chrom"), "pos": variant.get("pos"), "ref": variant.get("ref"), "alt": variant.get("alt"),
        "end": variant.get("end"), "variant_type": entry.get("variant_type"), "sv_type": entry.get("sv_type"),
        "length": entry.get("length"), "gene": ann.get("gene") or (", ".join(entry.get("genes") or []) or None),
        "transcript": ann.get("transcript"), "transcript_basis": ann.get("transcript_basis"),
        "mane_select": ann.get("mane_select"), "hgvsc": ann.get("hgvsc"), "hgvsp": ann.get("hgvsp"),
        "mane_hgvsc": values["fixed"].get("mane_hgvsc"), "consequence": values["fixed"].get("consequence"),
        "clinvar_classification": clinvar.get("classification"), "clinvar_stars": clinvar.get("stars"),
        "clinvar_review_status": clinvar.get("review_status"), "clinvar_accession": clinvar.get("accession"),
        "clinvar_agreement": clinvar.get("agreement"), "lovd_classification": lovd_class, "lovd_entries": lovd_entries,
        "rule_set": acmg.get("framework"), "acmg_points": acmg.get("points"),
        "acmg_points_auto": auto.get("points", acmg.get("points")),
        # from the automatically retrieved evidence alone: before the curator's evidence and manual class
        "class_auto": auto.get("classification") if auto else (override.get("computed") or acmg.get("classification")),
        "class_computed": override.get("computed") or acmg.get("classification"),
        "class": acmg.get("classification"), "classified_by": acmg.get("classified_by"),
        "manual_class_reason": (override.get("reason") if notes else ("set" if override else None)),
        "acmg_criteria": values["fixed"].get("acmg_criteria"),
        "curator_criteria": "|".join(c["code"] for c in criteria if c.get("manual")) or None,
        "failed_tools": values["fixed"].get("failed_tools"),
        "annotated_at": _date(entry.get("updated_at")), "first_annotated_at": _date(entry.get("created_at")),
    }
    if notes:
        out["comment"] = entry.get("comment") or None
        out["curator_notes"] = " | ".join(f"{e['code']}: {e.get('note') or ''}".strip(": ") + (f" ({e['reference']})" if e.get("reference") else "")
                                          for e in entry.get("evidence") or []) or None
    for c in criteria:
        code = c.get("code") or ""
        points = _criterion_points(c)
        if points is None:
            continue
        col = f"acmg_{code}" if code in ACMG_CODES else f"cnv_{code}"
        out[col] = round((out.get(col) or 0) + points, 4)
    others = {}
    for key, value in values["scores"].items():
        if key in MAIN_KEYS:
            out[MAIN_KEYS[key]] = value
        else:
            others[key] = value
    return out, others


POPULATION = {"gnomad_af", "gnomad_ac", "gnomad_hom", "gnomad_hemi", "gnomad_grpmax_faf95", "gnomad_mt_af_hom",
              "gnomad_mt_af_het", "mitomap_genbank_af"}
CONSTRAINT = {"gene_loeuf", "gene_pli", "gene_missense_z"}
RECORD = ["failed_tools", "annotated_at", "first_annotated_at"]


def _prepare(records: Iterable[Dict[str, Any]], rule_set: Optional[str], notes: bool) -> Tuple[List[Dict[str, Any]], List[Dict[str, Any]]]:
    """The rows (every column filled in) and the column groups, in the table's order, for the export dialog's picker."""
    rows = [row(r, rule_set, notes) for r in records]
    small = any(r.get("variant_type") not in ("CNV", "SV", "Repeat") for r, _ in rows)
    cnv_cols = sorted({k for r, _ in rows for k in r if k.startswith("cnv_")})
    other_cols: Dict[str, Tuple[str, str]] = {}
    for _, others in rows:
        for key in others:
            col = "score_" + _column(f"{key[0]}_{key[1]}")
            while col in other_cols and other_cols[col] != key:
                col += "_"
            other_cols.setdefault(col, key)
    acmg_cols = [f"acmg_{c}" for c in ACMG_CODES] if small else []
    out = []
    for r, others in rows:
        for col in acmg_cols:  # criteria not met count 0 for a small variant (blank for CNVs, SVs and repeats)
            if r.get("variant_type") not in ("CNV", "SV", "Repeat") and r.get("rule_set"):
                r.setdefault(col, 0)
        for col, key in other_cols.items():
            if key in others:
                r[col] = others[key]
        out.append(r)
    main = [col for _, _, col in MAIN_SCORES]
    groups = [
        ("identifiers", "Identifiers", "GRCh38 variant id, the id in the input build, position, alleles, type and size", FIXED[:10]),
        ("transcript", "Gene, transcript and HGVS", "The transcript the variant was interpreted on, MANE Select, HGVS c./p. and consequence", FIXED[10:]),
        ("predictors", "Predictor scores", "REVEL, CADD, AlphaMissense, SpliceAI, SIFT, PolyPhen-2, conservation, AlphaGenome, protein change",
         [c for c in main if c not in POPULATION and c not in CONSTRAINT]),
        ("population", "Population frequencies", "gnomAD v4 and gnomAD mtDNA frequencies and counts, MITOMAP", [c for c in main if c in POPULATION]),
        ("constraint", "Gene constraint", "gnomAD LOEUF, pLI and missense Z of the gene", [c for c in main if c in CONSTRAINT]),
        ("clinical", "ClinVar and LOVD", "Their classification of this exact variant, ClinVar's stars and review status", CLINICAL),
        ("criteria", "ACMG criteria", "One column per criterion with its points, 0 when not met (CNVs and SVs: their evidence items)",
         acmg_cols + cnv_cols),
        ("classes", "Points and classes", "Total points; the class from the automatically retrieved evidence alone, with curator evidence, and final",
         [c for c in CLASSES if c not in RECORD]),
        ("record", "Annotation details", "Tools that failed and when the variant was annotated", RECORD),
        ("other", "Other scores", "Every other score a tool returned, as score_<tool>_<name>", list(other_cols)),
        ("notes", "Curator notes", "Comments and evidence notes. They can hold patient context; leave them out for data that leaves the lab", NOTES),
    ]
    return out, [{"key": k, "label": label, "description": d, "columns": cols} for k, label, d, cols in groups if cols]


def column_groups(records: Iterable[Dict[str, Any]], rule_set: Optional[str] = None) -> List[Dict[str, Any]]:
    return _prepare(records, rule_set, True)[1]


def _chosen(groups: List[Dict[str, Any]], columns: Optional[List[str]], notes: bool) -> List[str]:
    """The columns to write, in the table's order: all (curator notes only with `notes`), or those asked for.
    variant_id is always written, so rows can be joined back."""
    every = [c for g in groups if notes or g["key"] != "notes" for c in g["columns"]]
    if columns is None:
        return every
    wanted = set(columns) | {"variant_id"}
    return [c for c in every if c in wanted]


def table(records: Iterable[Dict[str, Any]], rule_set: Optional[str] = None, notes: bool = False, delimiter: str = ",",
          columns: Optional[List[str]] = None) -> str:
    rows, groups = _prepare(records, rule_set, notes)
    chosen = _chosen(groups, columns, notes)
    buffer = io.StringIO()
    writer = csv.writer(buffer, delimiter=delimiter, lineterminator="\n")
    writer.writerow(chosen)
    for r in rows:
        writer.writerow(["" if r.get(c) is None else _cell(r[c], delimiter) for c in chosen])
    return buffer.getvalue()


def _cell(value: Any, delimiter: str) -> Any:
    if isinstance(value, float):
        return f"{value:.6g}"
    if isinstance(value, str) and delimiter == "\t":
        return re.sub(r"[\t\r\n]+", " ", value)  # TSV readers do not all handle quoted tabs
    return value


def _strip_notes(value: Any) -> Any:
    """The record without curator comments, evidence notes, a manual class's reason or the case's phenotype."""
    if isinstance(value, dict):
        out = {}
        for k, v in value.items():
            if k in ("comment", "note", "reason", "hpo_terms", "phenotype"):
                continue
            if k == "rationale" and value.get("manual"):  # a curator's criterion: its note
                continue
            out[k] = _strip_notes(v)
        if "notes" in out and isinstance(out["notes"], list):  # the assessment's notes repeat a manual class's reason
            out["notes"] = [n for n in out["notes"] if not str(n).startswith("Manual class:")]
        return out
    if isinstance(value, list):
        return [_strip_notes(v) for v in value]
    return value


def jsonl(records: Iterable[Dict[str, Any]], rule_set: Optional[str] = None, notes: bool = False,
          columns: Optional[List[str]] = None, full: bool = True) -> str:
    """One JSON object per variant: the table row's (chosen) values under "row" and, with `full`, the full stored
    result (curator evidence counted), the database entry, the case and the tool results as they were stored."""
    records = list(records)
    rows, groups = _prepare(records, rule_set, notes)
    chosen = _chosen(groups, columns, notes)
    lines = []
    for r, flat in zip(records, rows):
        record: Dict[str, Any] = {"row": {c: flat.get(c) for c in chosen}}
        if full:
            record.update({"database": r["entry"], "result": r["result"], "case": r.get("case"), "tool_results": r.get("prefetch")})
        if not notes:
            record = _strip_notes(record)
        lines.append(json.dumps(record, default=str, ensure_ascii=False))
    return "\n".join(lines) + ("\n" if lines else "")
