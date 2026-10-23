"""MITOMAP: the reference database of human mitochondrial DNA variants and the diseases reported with them.

Two local files, from MITOMAP's own VCF feeds (python scripts/download_data.py mitomap), in the DATA folder
of the project or named by VARIANT_INTERPRETER_MITOMAP_DISEASE_PATH / _POLYMORPHISMS_PATH:

    mitomap_disease.vcf         variants reported with disease: the disease, MITOMAP's status ("Cfrm" when
                                confirmed by several independent reports with functional evidence, "Reported"
                                otherwise), whether patients carried it homoplasmic or heteroplasmic, PubMed IDs
    mitomap_polymorphisms.vcf   every variant seen in the ~60,000 full-length GenBank sequences, with its count

MITOMAP's verdict is shown, not counted: ClinGen does not use PP5 (another source's classification) in the
mtDNA specification. services/mito_rules.py uses a confirmed disease variant at the same position in a
tRNA or rRNA gene for PM5 (supporting).
"""

import asyncio
from typing import Any, Dict, List, Optional

import httpx

from ._mito_files import load_vcf, number
from ._sv_files import find
from .base import CaseContext, Score, Skill, SkillError, SkillResult

DISEASE_PATTERNS = ["mitomap_disease.vcf*", "*mitomap*disease*.vcf*", "disease.vcf*"]
POLYMORPHISM_PATTERNS = ["mitomap_polymorphisms.vcf*", "*mitomap*polymorphism*.vcf*", "polymorphisms.vcf*"]
DISEASE_LINK = "https://www.mitomap.org/foswiki/bin/view/MITOMAP/MutationsRNA"
CODING_LINK = "https://www.mitomap.org/MITOMAP/MutationsCodingControl"


def _first(info: Dict[str, str], *keys: str) -> Optional[str]:
    return next((info[k] for k in keys if info.get(k) not in (None, "", ".")), None)


def _yes(x: Optional[str]) -> Optional[bool]:
    return None if x is None else x.strip().lower() in ("+", "y", "yes", "true", "1")


def confirmed(status: Optional[str]) -> bool:
    return (status or "").strip().lower().startswith("cfrm")


def disease_record(info: Dict[str, str]) -> Dict[str, Any]:
    pubmed = _first(info, "pubmedids", "pubmed") or ""
    status = _first(info, "diseasestatus", "status")
    return {"disease": _first(info, "disease"), "status": status, "confirmed": confirmed(status),
            "homoplasmy": _yes(_first(info, "homoplasmy")), "heteroplasmy": _yes(_first(info, "heteroplasmy")),
            "aa_change": _first(info, "aachange"), "pubmed": [p for p in pubmed.replace("|", ",").split(",") if p.strip()],
            "genbank_af": number(_first(info, "af")), "genbank_ac": number(_first(info, "ac"))}


class Mitomap(Skill):
    name = "mitomap"
    source_name = "MITOMAP"
    description = (
        "Look up a mitochondrial DNA variant in MITOMAP: diseases reported with it, MITOMAP's status (confirmed "
        "or reported), whether patients carried it homoplasmic or heteroplasmic, PubMed IDs, and how often it "
        "is seen in ~60,000 full-length GenBank sequences. Also lists confirmed disease variants at the same position."
    )
    applies_to = ["mito"]
    prefetchable = True
    data_files = ["DATA/mitomap_disease.vcf", "DATA/mitomap_polymorphisms.vcf"]

    def missing_files(self) -> list:
        missing = []
        if not find("MITOMAP_DISEASE_PATH", DISEASE_PATTERNS):
            missing.append("DATA/mitomap_disease.vcf (python scripts/download_data.py mitomap)")
        if not find("MITOMAP_POLYMORPHISMS_PATH", POLYMORPHISM_PATTERNS):
            missing.append("DATA/mitomap_polymorphisms.vcf (python scripts/download_data.py mitomap)")
        return missing

    async def run(self, ctx: CaseContext, http: httpx.AsyncClient, **args: Any) -> SkillResult:
        v = ctx.variant
        if v.chrom != "MT":
            raise SkillError("only for mitochondrial DNA variants")
        disease_path = find("MITOMAP_DISEASE_PATH", DISEASE_PATTERNS)
        poly_path = find("MITOMAP_POLYMORPHISMS_PATH", POLYMORPHISM_PATTERNS)
        if not disease_path and not poly_path:
            raise SkillError("MITOMAP files not found: run python scripts/download_data.py mitomap, or set "
                             "VARIANT_INTERPRETER_MITOMAP_DISEASE_PATH and _POLYMORPHISMS_PATH.")
        disease = await asyncio.to_thread(load_vcf, disease_path) if disease_path else {}
        poly = await asyncio.to_thread(load_vcf, poly_path) if poly_path else {}
        key = (v.pos, v.ref.upper(), v.alt.upper())

        record = disease_record(disease[key]) if key in disease else None
        same_position: List[Dict[str, Any]] = [
            {"allele": f"m.{pos}{ref}>{alt}", **disease_record(info)} for (pos, ref, alt), info in disease.items()
            if pos == v.pos and (ref, alt) != key[1:] and confirmed(_first(info, "diseasestatus", "status"))]
        seen = poly.get(key)
        genbank_af = number(_first(seen, "af")) if seen else (record or {}).get("genbank_af")
        genbank_ac = number(_first(seen, "ac")) if seen else (record or {}).get("genbank_ac")

        data = {"listed": record is not None, "disease_record": record, "polymorphism": seen is not None,
                "genbank_af": genbank_af, "genbank_ac": int(genbank_ac) if genbank_ac is not None else None,
                "same_position_confirmed": same_position[:10],
                "files": [p.name for p in (disease_path, poly_path) if p]}
        parts = []
        if record:
            parts.append(f"MITOMAP lists it with {record['disease'] or 'a disease'} (status {record['status'] or 'not given'}"
                         + (", seen homoplasmic" if record["homoplasmy"] else "")
                         + (", seen heteroplasmic" if record["heteroplasmy"] else "") + ").")
        else:
            parts.append("Not in MITOMAP's disease variants.")
        if genbank_af is not None:
            parts.append(f"In {genbank_af:.2%} of GenBank full-length sequences"
                         + (f" ({int(genbank_ac)})" if genbank_ac is not None else "") + ".")
        elif poly_path:
            parts.append("Not among MITOMAP's GenBank polymorphisms.")
        if same_position:
            parts.append("Confirmed disease variant(s) at the same position: "
                         + ", ".join(f"{s['allele']} ({s['disease']})" for s in same_position[:3]) + ".")
        scores = []
        if genbank_af is not None:
            scores.append(Score(tool="MITOMAP", name="GenBank frequency", value=genbank_af, display=f"{genbank_af:.2%}",
                                threshold="GenBank sequences include patients, so this is shown, not used for BA1/BS1"))
        if record:
            scores.append(Score(tool="MITOMAP", name="disease status", value=record["status"], display=record["status"] or "–",
                                threshold="shown, not counted (ClinGen mtDNA: PP5 not used)"))
        links = [DISEASE_LINK if (ctx.annotations.get("gene") or "").startswith(("MT-T", "MT-R")) else CODING_LINK]
        if record and record["pubmed"]:
            links += [f"https://pubmed.ncbi.nlm.nih.gov/{p.strip()}/" for p in record["pubmed"][:5]]
        return self.ok(self.evidence(" ".join(parts), data, links, scores))
