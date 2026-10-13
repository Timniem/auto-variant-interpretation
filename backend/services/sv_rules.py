"""Score an inversion, insertion, translocation or complex SV by its breakpoints.

There is no published ACMG/ClinGen standard for structural variants other than
CNVs. These rules carry the CNV standard (Riggs et al. 2020) over to breakpoints,
on the reasoning that a breakpoint that splits a gene is a loss of that gene,
and say so in every criterion (`departure`). Points and class thresholds are the
CNV ones (services/cnv_rules.classify_cnv).

    1A / 1B  a breakpoint cuts a gene or has a dosage-sensitive gene nearby / neither (-0.60)
    2E       a breakpoint splits a haploinsufficient gene (ClinGen HI 3) inside its coding
             sequence: the gene is lost, as for an intragenic deletion with PVS1 (+0.90). An
             insertion counts only inside a coding exon.
    2L       breakpoints in protein-coding genes with no established dosage sensitivity (0)
    PE       a dosage-sensitive gene (ClinGen HI or TS 3) within 1 Mb that is not cut: a
             possible position effect, for review (0, no published points)
    4O       a common same-type event in gnomAD-SV or CoLoRSdb (-1, counted once)

Not evaluated: published cases, de novo occurrence and segregation (CNV section 4),
inheritance (section 5), and whether the event is truly balanced (a translocation
often hides small losses at its junctions).
"""

from typing import Any, Dict, List, Optional

from skills import CaseContext, SkillResult

from .acmg_rules import _data, _source
from .cnv_rules import classify_cnv

REF = "Riggs 2020, applied to breakpoints"
ADAPTED = "No ACMG/ClinGen standard exists for this SV type; the CNV criterion is applied to the breakpoint."
HI_POINTS = 0.90

CATEGORIES = [
    ("Genomic content", ["Ensembl", "ClinGen Dosage Sensitivity"], ["1A", "1B"]),
    ("Genes cut by a breakpoint", ["Ensembl", "ClinGen Dosage Sensitivity"], ["2E", "2L"]),
    ("Dosage-sensitive genes nearby", ["ClinGen Dosage Sensitivity"], ["PE"]),
    ("Population", ["gnomAD-SV", "CoLoRSdb"], ["4O"]),
]
TYPE_WORDS = {"INV": "inversion", "INS": "insertion", "BND": "translocation or breakend", "CPX": "complex rearrangement"}


def _disrupts(v: Any, gene: Dict[str, Any]) -> Optional[str]:
    """Why the event knocks out this protein-coding gene, or None when it does not."""
    e = gene.get("effect")
    if not e:
        return None
    if gene.get("same_intron"):
        return None  # both inversion breakpoints in one intron: no exon is moved
    if v.sv_type == "INS":
        return f"inserted into coding exon {e['number']}" if e["part"] == "coding exon" else None
    if e["in_cds_span"]:
        where = f"{e['where']} {e['number']}" if e["number"] else e["where"]
        return f"splits the coding sequence ({where} of {e['exon_count']} exons)"
    return None


def score_sv(ctx: CaseContext, results: List[SkillResult]) -> Dict[str, Any]:
    v = ctx.variant
    met: List[Dict[str, Any]] = []
    notes: List[str] = []
    word = TYPE_WORDS.get(v.sv_type, "structural variant")

    def add(code: str, points: float, rationale: str, source: str, sources=None, departure: Optional[str] = ADAPTED) -> None:
        met.append({"code": code, "strength": None, "points": round(points, 2), "rationale": rationale, "source": source,
                    "ref": f"{REF} ({code})" if code != "PE" else "Position effect (no published points)",
                    "departure": departure, "sources": sources or []})

    data = _data(results, "sv_breakpoints")
    src = _source(results, "sv_breakpoints", name="Ensembl and ClinGen Dosage")
    points = data.get("breakpoints") or []

    if data:
        cut = {g["gene_id"]: g for p in points for g in p["genes"] if g.get("biotype") == "protein_coding"}
        near = {n["symbol"]: n for p in points for n in p.get("nearby_dosage") or []}
        if cut or near:
            add("1A", 0.0, f"A breakpoint lies in {len(cut)} protein-coding gene{'s' if len(cut) != 1 else ''}"
                + (f" and {len(near)} dosage-sensitive gene{'s' if len(near) != 1 else ''} lie within 1 Mb" if near else "") + ".",
                "Ensembl", src, None)
        else:
            add("1B", -0.60, "No breakpoint lies in a protein-coding gene and no dosage-sensitive gene lies within 1 Mb.",
                "Ensembl", src)

        hi_hits, plain = [], []
        for g in cut.values():
            why = _disrupts(v, g)
            if not why:
                if g.get("effect"):
                    notes.append(f"{g['symbol']}: the breakpoint lies {g['effect']['part']}"
                                 + (" (same intron at both ends)" if g.get("same_intron") else "") + ", so the coding sequence is "
                                 "not split; an effect on expression or splicing is not assessed.")
                continue
            if g.get("hi") == "3":
                hi_hits.append((g, why))
            else:
                plain.append((g, why))
                if g.get("hi") == "30":
                    notes.append(f"{g['symbol']} is an autosomal recessive gene: disrupting one copy makes a carrier "
                                 "unless the other copy also carries a pathogenic variant.")
                elif g.get("hi") in ("1", "2"):
                    notes.append(f"{g['symbol']} has little or emerging evidence of haploinsufficiency (ClinGen HI {g['hi']}).")
        for g, why in hi_hits:
            add("2E", HI_POINTS, f"The {word} {why} of the haploinsufficient gene {g['symbol']} (ClinGen HI 3): the gene is "
                "lost, as with an intragenic deletion meeting PVS1.", "Ensembl and ClinGen Dosage", src)
        if plain:
            add("2L", 0.0, "Breakpoint(s) split protein-coding gene(s) without established haploinsufficiency: "
                + ", ".join(f"{g['symbol']} ({why})" for g, why in plain[:5]) + ".", "Ensembl", src)

        cut_symbols = {g["symbol"] for g in cut.values()}
        candidates = [n for n in near.values() if n["symbol"] not in cut_symbols]
        if candidates:
            add("PE", 0.0, "Dosage-sensitive genes near a breakpoint, not cut: "
                + ", ".join(f"{n['symbol']} ({'HI' if n['hi'] == '3' else 'TS'} 3, {n['distance'] / 1000:.0f} kb)" for n in candidates[:5])
                + ". Moving a gene away from its enhancers (a position effect) can cause disease; check whether the breakpoint "
                  "separates the gene from its regulatory domain (TAD).", "ClinGen Dosage", src, None)
        if not data.get("dosage_available"):
            notes.append("ClinGen dosage scores could not be fetched, so 2E and position effects were not evaluated.")
    else:
        notes.append("No breakpoint genes (Ensembl failed), so sections 1 and 2 could not be evaluated.")

    # 4O from gnomAD-SV, then CoLoRSdb (long reads, which find insertions and SVs in repeats that short reads miss); met once
    pops = [(skill, name, _data(results, skill)) for skill, name in (("gnomad_sv", "gnomAD-SV"), ("colorsdb", "CoLoRSdb"))]
    for skill, name, pop in pops:
        common = (pop or {}).get("common") or []
        if common:
            best = common[0]
            add("4O", -1.0, f"Matches common population variation in {pop.get('dataset') or name}: {best['variant_id']} "
                f"(AF {best['af']:.2g}).", name, _source(results, skill, name=pop.get("dataset") or name),
                "Same-type events match within 500 bp for insertions and breakends, or by 50% reciprocal overlap.")
            break
    else:
        for skill, name, pop in pops:
            if pop and pop.get("max_af_similar", 0) >= 0.001:
                notes.append(f"A similar event is in {name} at allele frequency {pop['max_af_similar']:.2g}: below the 1% "
                             "used for 4O, but check whether it fits the disease.")
        if not any(pop for *_, pop in pops):
            notes.append("No gnomAD-SV or CoLoRSdb result, so 4O (common population variation) was not evaluated.")

    if v.sv_type == "BND" and not v.mate_chrom:
        notes.append("Single breakend: only one side of the junction is known.")
    if v.sv_type == "CPX":
        notes.append(f"Complex rearrangement{f' ({v.subtype})' if v.subtype else ''}: only its outer breakpoints were "
                     "assessed; deleted or duplicated segments inside it need CNV scoring of their own.")
    if v.sv_type in ("INV", "BND"):
        notes.append("Balanced rearrangements often carry small losses or gains at the junctions; check the read evidence "
                     "or an array before treating the event as balanced.")

    total = round(sum(c["points"] for c in met), 2)
    categories = [{"name": name, "sources": sources, "codes": codes, "criteria": [c["code"] for c in met if c["code"] in codes]}
                  for name, sources, codes in CATEGORIES]
    return {
        "criteria": met,
        "classification": classify_cnv(total),
        "framework": "sv",
        "points": total,
        "table5": None,
        "clinvar": None,
        "lovd": [],
        "categories": categories,
        "rationale": f"Scored by its breakpoints with the ACMG/ClinGen CNV criteria carried over ({REF}); no published "
                     f"standard exists for a {word}. Not evaluated: published cases, de novo occurrence and segregation, "
                     "and inheritance in this family.",
        "notes": notes,
        "source": "rules",
    }
