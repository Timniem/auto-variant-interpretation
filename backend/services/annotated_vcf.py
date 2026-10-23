"""A job's results written back into its VCF: the original records with INFO fields for the
scores the tools returned and the ACMG class, each declared in the header.

All added fields start with VI_ (fields from an earlier run of this app are replaced). They are
Number=A: one value per ALT allele, "." where an allele was not interpreted. A tandem-repeat
record is interpreted as one locus, so its value is repeated for each allele. A VCF job saved
before its records were kept gets a VCF of its interpreted variants (GRCh38).
"""

import re
import time
import unicodedata
from typing import Any, Dict, List, Optional, Tuple

PREFIX = "VI_"
SUMMARY = "summary"
SOURCE = "auto-variant-interpreter"

# Fixed fields: (key in the per-variant values, ID, Type, Description)
FIXED = [
    ("variant", "VI_VARIANT", "String", "Variant as interpreted: GRCh38 chrom-pos-ref-alt (after normalization and liftover)"),
    ("gene", "VI_GENE", "String", "Gene (Ensembl VEP, the transcript with the highest impact; MANE Select on a tie)"),
    ("hgvsc", "VI_HGVSC", "String", "HGVS c. description (Ensembl VEP)"),
    ("hgvsp", "VI_HGVSP", "String", "HGVS p. description (Ensembl VEP)"),
    ("mane_hgvsc", "VI_MANE_HGVSC", "String",
     "HGVS c. description on the MANE Select transcript, when the variant was interpreted on another transcript"),
    ("consequence", "VI_CONSEQUENCE", "String", "Consequence terms, separated by |"),
    ("acmg_class", "VI_ACMG_CLASS", "String", "Predicted class (ACMG/AMP; for CNVs and SVs the ACMG/ClinGen CNV points)"),
    ("acmg_criteria", "VI_ACMG_CRITERIA", "String",
     "Criteria met, separated by |: code_strength for small variants, code(points) for CNVs and SVs; "
     "_manual marks clinical evidence a curator added"),
    ("acmg_points", "VI_ACMG_POINTS", "Float", "Sum of the points of the criteria met (ClinGen SVI points; CNV/SV: ACMG/ClinGen CNV points)"),
    ("sv_genes", "VI_SV_GENES", "String",
     "CNV/SV: protein-coding genes overlapped (CNV) or at a breakpoint (other SVs), separated by |"),
    ("sv_gene_count", "VI_SV_GENE_COUNT", "Integer", "CNV/SV: number of protein-coding genes overlapped or at a breakpoint"),
    ("omim_morbid_genes", "VI_OMIM_MORBID_GENES", "String", "CNV/SV: OMIM morbid genes among them, separated by |"),
    ("repeat_locus", "VI_REPEAT_LOCUS", "String", "Tandem repeat: the known disease repeat locus"),
    ("acmg_rules_class", "VI_ACMG_RULES_CLASS", "String",
     "Class from the criteria alone; differs from VI_ACMG_CLASS when a ClinVar expert panel class was adopted"),
    ("acmg_classified_by", "VI_ACMG_CLASSIFIED_BY", "String", "Where VI_ACMG_CLASS comes from: rules or clinvar_expert"),
    ("failed_tools", "VI_FAILED_TOOLS", "String", "Tools that failed for this variant (their scores are missing), separated by |"),
]


ASCII = {"≥": ">=", "≤": "<=", "…": "...", "–": "-", "—": "-", "×": "x", "−": "-", "’": "'", "‘": "'", "“": "'", "”": "'",
         "µ": "u", "Δ": "delta", "→": "->"}


def ascii_text(text: str) -> str:
    """Plain ASCII, which every VCF reader accepts (VCF 4.2 and older tools reject other characters)."""
    for char, plain in ASCII.items():
        text = text.replace(char, plain)
    return unicodedata.normalize("NFKD", text).encode("ascii", "ignore").decode()


def encode(value: Any) -> str:
    """An INFO value: ASCII, VCF's reserved characters percent-encoded, spaces as underscores."""
    text = ascii_text(f"{value:.6g}" if isinstance(value, float) else str(value))
    for char, code in (("%", "%25"), (";", "%3B"), ("=", "%3D"), (",", "%2C"), ("\t", "%09"), ("\n", "%0A"), ("\r", "%0D")):
        text = text.replace(char, code)
    return re.sub(r"\s+", "_", text.strip()) or "."


def score_id(tool: str, name: str) -> str:
    return PREFIX + (re.sub(r"[^A-Za-z0-9]+", "_", f"{tool}_{name}").strip("_") or "score")


MAX_GENES = 100  # a large CNV lists its first genes and how many more
MAX_SUMMARY = 500


def _genes(annotations: Dict[str, Any]) -> List[str]:
    """Protein-coding genes a CNV overlaps, or that sit at an SV's breakpoints."""
    if isinstance(annotations.get("cnv_genes"), list):
        genes = [g.get("symbol") for g in annotations["cnv_genes"] if g.get("biotype") == "protein_coding"]
    else:
        genes = [g.get("symbol") for p in annotations.get("sv_breakpoints") or [] for g in p.get("genes") or []
                 if g.get("biotype") == "protein_coding"]
    return list(dict.fromkeys(g for g in genes if g))


def _capped(items: List[str], limit: int = MAX_GENES) -> Optional[str]:
    if not items:
        return None
    return "|".join(items[:limit]) + (f"|+{len(items) - limit}_more" if len(items) > limit else "")


def _criterion(c: Dict[str, Any]) -> str:
    manual = "_manual" if c.get("manual") else ""  # clinical evidence a curator added (services/manual_evidence.py)
    if c.get("strength"):
        return f"{c['code']}_{c['strength']}{manual}"
    if c.get("points") is not None:  # CNV/SV criteria carry points, not a strength
        return f"{c['code']}({c['points']:+g}){manual}"
    return c["code"] + manual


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
        "mane_hgvsc": (annotations.get("mane") or {}).get("hgvsc"),
        "consequence": "|".join(consequence) if isinstance(consequence, list) else consequence,
        "acmg_class": acmg.get("classification"),
        "acmg_criteria": "|".join(_criterion(c) for c in criteria) or None,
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
    if (result.get("variant") or {}).get("kind") in ("cnv", "sv", "tr"):
        # Structural variants: most evidence is overlaps with other records (gnomAD-SV, DECIPHER, DGV, ClinVar,
        # ClinGen regions) with few single numbers, so each tool's one-line finding goes in as well.
        genes = _genes(annotations)
        values.update({"sv_genes": _capped(genes), "sv_gene_count": annotations.get("protein_coding_genes", len(genes) or None),
                       "omim_morbid_genes": _capped(list(annotations.get("omim_morbid_genes") or [])),
                       "repeat_locus": annotations.get("repeat_locus")})
        for e in result.get("evidence") or []:
            summary = (e.get("summary") or "").strip()
            key = (e.get("source") or "", SUMMARY)
            if summary and e.get("source") and key not in scores:
                scores[key] = summary if len(summary) <= MAX_SUMMARY else summary[:MAX_SUMMARY - 3] + "..."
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
        description = (f"CNV/SV: what the {key[0]} tool found, in one line" if key[1] == SUMMARY else
                       f"{key[0]}: {key[1]}" + (f" ({threshold})" if threshold else ""))
        header[key] = (id_, kind, description.replace('"', "'"))
    return header


def _info_line(id_: str, kind: str, description: str) -> str:
    return f'##INFO=<ID={id_},Number=A,Type={kind},Description="{ascii_text(description)}",Source="{SOURCE}">'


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


def _tr_info(v: Dict[str, Any]) -> str:
    """INFO for a tandem repeat as a VCF 4.4 <CNV:TR> record. A locus with several motifs ("CAG+CCG") keeps the
    total copies under the first motif: the split per motif is not kept, the total is what is interpreted."""
    motifs = [m for m in (v.get("motif") or "").split("+") if m] or ["N"]
    count = v.get("repeat_count")
    fields = ["SVTYPE=CNV"] + ([f"END={v['end']}"] if v.get("end") else []) + [f"RN={len(motifs)}", "RUS=" + ",".join(motifs)]
    if count is not None:
        fields.append("RUC=" + ",".join([f"{count:g}"] + ["0"] * (len(motifs) - 1)))
    return ";".join(fields)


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
        sv = tr = False
        for r in ordered:
            v = r.get("variant") or {}
            pos, info, alt = v.get("pos"), ".", v.get("alt") or "."
            if v.get("kind") == "tr" or v.get("sv_type") == "TR":
                # VCF 4.4 tandem repeat: <CNV:TR> with the motif (RUS) and its copies (RUC); POS is the base before it.
                # The app's own allele label (<TR:locus>) means nothing to other readers, or to the app reading it back.
                tr = True
                pos, alt, info = (pos - 1 if pos else pos), "<CNV:TR>", _tr_info(v)
            elif v.get("kind") in ("cnv", "sv") and v.get("sv_type"):
                sv = True
                alt = v.get("alt") or ""
                if alt.startswith("<") and v["sv_type"] in ("DEL", "DUP", "INV", "CNV") and pos:
                    pos -= 1  # a symbolic allele's POS is the base before the event
                fields = [f"SVTYPE={v['sv_type']}"]
                if v["sv_type"] != "BND" and v.get("end"):
                    fields.append(f"END={v['end']}")
                if v.get("svlen"):
                    fields.append(f"SVLEN={v['svlen']}")
                info = ";".join(fields)
            records.append(("\t".join([str(v.get("chrom")), str(pos), ".", v.get("ref") or "N", alt,
                                       ".", ".", info]), [v.get("variant_id")]))
        header.append("##reference=GRCh38")
        header += [f"##contig=<ID={c},assembly=GRCh38>" for c in dict.fromkeys(str((r.get("variant") or {}).get("chrom")) for r in ordered)]
        if sv:
            header += ['##INFO=<ID=SVTYPE,Number=1,Type=String,Description="Type of structural variant">',
                       '##INFO=<ID=END,Number=1,Type=Integer,Description="End position of the variant">',
                       '##INFO=<ID=SVLEN,Number=1,Type=Integer,Description="Length of the structural variant">']
        if tr:
            header[0] = "##fileformat=VCFv4.4"  # <CNV:TR>, RUS, RUC and RN are VCF 4.4
            header += ['##ALT=<ID=CNV:TR,Description="Tandem repeat">',
                       '##INFO=<ID=RN,Number=A,Type=Integer,Description="Number of repeat units (motifs) in each allele">',
                       '##INFO=<ID=RUS,Number=.,Type=String,Description="Repeat unit sequence of each motif">',
                       '##INFO=<ID=RUC,Number=.,Type=Float,Description="Number of copies of each repeat unit">']
            if not sv:
                header += ['##INFO=<ID=SVTYPE,Number=1,Type=String,Description="Type of structural variant">',
                           '##INFO=<ID=END,Number=1,Type=Integer,Description="End position of the variant">']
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
