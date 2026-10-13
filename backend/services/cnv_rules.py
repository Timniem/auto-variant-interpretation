"""Score a CNV with the ACMG/ClinGen CNV technical standards by fixed rules.

Riggs ER et al. 2020, Genet Med 22:245, "Technical standards for the
interpretation and reporting of constitutional copy-number variants". Each
section adds points; the total gives the class:

    >= 0.99 Pathogenic, 0.90-0.98 Likely pathogenic, -0.89-0.89 VUS,
    -0.98 to -0.90 Likely benign, <= -0.99 Benign.

Evaluated here from the prefetched tool results (cnv_genes, clingen_cnv,
cnv_constraint, gnomad_sv, colorsdb, dgv_gs, decipher_cnv, clinvar_cnv):

    1A/1B  genomic content
    2A-2H  losses: haploinsufficient genes and regions, benign regions, predictors
    2A-2L  gains: triplosensitive genes and regions, benign gains, breakpoints in genes
    3A-3C  number of protein-coding genes
    4O     overlap with common population variation (gnomAD-SV, CoLoRSdb, DGV Gold Standard or DECIPHER's
           population CNVs; counted once)

Not evaluated (case data or curation): 4A-4N (case reports, de novo, segregation,
case-control) and section 5 (inheritance in this family). Where a criterion has a
point range, the default value is used and the range is stated.
"""

from typing import Any, Dict, List, Optional

from skills import CaseContext, SkillResult
from skills.clinvar import review_stars

from .acmg_rules import _data, _source

PATHOGENIC, LIKELY_PATHOGENIC, VUS, LIKELY_BENIGN, BENIGN = (
    "Pathogenic", "Likely pathogenic", "Uncertain significance", "Likely benign", "Benign")
REF = "Riggs 2020"

RULES: Dict[str, Any] = {
    # Section 3 gene-count bands: (minimum protein-coding genes, code, points), largest first
    "loss_gene_bands": [(35, "3C", 0.90), (25, "3B", 0.45), (0, "3A", 0.0)],
    "gain_gene_bands": [(50, "3C", 0.90), (35, "3B", 0.45), (0, "3A", 0.0)],
    # 4O: common same-type population events (AF >= 1%) that match the CNV by this reciprocal overlap,
    # or together cover this much of it
    "4O_reciprocal": 0.5,
    "4O_coverage": 0.9,
    # 2E/2I PVS1 strength -> points (Riggs 2020 Table 1, section 2E)
    "pvs1_points": {"very_strong": 0.90, "strong": 0.45, "moderate": 0.30, "supporting": 0.15},
}

CATEGORIES = [
    ("Genomic content", ["Ensembl", "ClinGen Dosage Sensitivity"], ["1A", "1B"]),
    ("Dosage-sensitive genes and regions", ["ClinGen Dosage Sensitivity", "Ensembl", "gnomAD constraint"],
     ["2A", "2B", "2C", "2D", "2E", "2F", "2G", "2H", "2I", "2J", "2K", "2L"]),
    ("Number of genes", ["Ensembl"], ["3A", "3B", "3C"]),
    ("Population", ["gnomAD-SV", "CoLoRSdb", "DGV Gold Standard", "DECIPHER"], ["4O"]),
]
NOT_EVALUATED = ("4A-4N (published cases, de novo occurrence, segregation, case-control data) and section 5 "
                 "(inheritance and family history of this patient)")


def classify_cnv(total: float) -> str:
    if total >= 0.99:
        return PATHOGENIC
    if total >= 0.90:
        return LIKELY_PATHOGENIC
    if total > -0.90:
        return VUS
    if total > -0.99:
        return LIKELY_BENIGN
    return BENIGN


def intragenic_pvs1(effect: Dict[str, Any], sv_type: str) -> tuple:
    """(strength or None, reason) for a deletion or duplication inside one gene, after the PVS1 decision tree
    for exon-level CNVs (Abou Tayoun et al. 2018). A duplication is assumed to be in tandem, which the tree
    counts one step lower than a proven tandem duplication."""
    if not effect.get("exons_hit"):
        return None, "no exon is affected"
    if not effect.get("coding_bases_hit"):
        return None, "only untranslated exon sequence is affected"
    frac = effect.get("coding_fraction") or 0
    if sv_type == "DEL":
        if effect.get("nmd_expected"):
            return "very_strong", "a frameshift with nonsense-mediated decay expected"
        if not effect.get("in_frame"):
            return ("strong" if frac > 0.1 else "moderate"), \
                f"a frameshift near the 3' end (no NMD expected), {frac:.0%} of the protein"
        return ("strong" if frac > 0.1 else "moderate"), \
            f"an in-frame deletion of {frac:.0%} of the protein (strong if the region is critical, else moderate)"
    if effect.get("nmd_expected"):
        return "strong", "a presumed tandem duplication that shifts the frame (NMD expected)"
    return None, "an in-frame duplication (PVS1 does not apply)"


def score_cnv(ctx: CaseContext, results: List[SkillResult]) -> Dict[str, Any]:
    v = ctx.variant
    loss = v.sv_type == "DEL"
    met: List[Dict[str, Any]] = []
    notes: List[str] = []

    def add(code: str, points: float, rationale: str, source: str, sources: Optional[List[Dict[str, Any]]] = None,
            departure: Optional[str] = None) -> None:
        met.append({"code": code, "strength": None, "points": round(points, 2), "rationale": rationale, "source": source,
                    "ref": f"{REF} {'loss' if loss else 'gain'} {code}", "departure": departure, "sources": sources or []})

    genes_res, clingen = _data(results, "cnv_genes"), _data(results, "clingen_cnv")
    pop, clinvar = _data(results, "gnomad_sv"), _data(results, "clinvar_cnv")
    constraint = _data(results, "cnv_constraint")
    genes = genes_res.get("genes") or []
    coding = [g for g in genes if g.get("biotype") == "protein_coding"]
    src_genes, src_clingen = _source(results, "cnv_genes", name="Ensembl"), _source(results, "clingen_cnv", name="ClinGen Dosage")
    key = "hi" if loss else "ts"
    dosage_word = "haploinsufficient" if loss else "triplosensitive"
    cg_genes, cg_regions = clingen.get("genes") or [], clingen.get("regions") or []
    by_symbol = {g["symbol"].upper(): g for g in genes}

    # Section 1: genomic content
    if genes_res or clingen:
        established_any = [x for x in cg_genes + cg_regions if x.get(key) == "3"]
        if coding or established_any:
            add("1A", 0.0, f"Contains protein-coding genes ({len(coding)})" + (" or curated dosage-sensitive regions" if established_any else "")
                + ".", "Ensembl", src_genes)
        else:
            add("1B", -0.60, "No protein-coding gene and no curated dosage-sensitive region in the CNV.", "Ensembl", src_genes)
    else:
        notes.append("No gene list (Ensembl failed), so sections 1-3 could not be evaluated.")

    # Section 2: dosage-sensitive genes and regions, and benign regions
    two_a = False
    if clingen:
        whole_genes = [g for g in cg_genes if g.get(key) == "3" and g["relation"] == "contained"]
        whole_regions = [r for r in cg_regions if r.get(key) == "3" and r["relation"] == "contained"]
        if whole_genes or whole_regions:
            two_a = True
            names = [g["name"] for g in whole_genes] + [r["name"] for r in whole_regions]
            add("2A", 1.0, f"Completely contains established {dosage_word} "
                + ("gene" if whole_genes and not whole_regions else "region" if not whole_genes else "genes/regions")
                + f" ({', '.join(names[:8])}).", "ClinGen Dosage", src_clingen)
        partial_regions = [r for r in cg_regions if r.get(key) == "3" and r["relation"] in ("partial", "contains")]
        if partial_regions and not two_a:
            add("2B", 0.0, f"Partly overlaps established {dosage_word} region(s) "
                + ", ".join(r["name"] for r in partial_regions[:5]) + " without its known critical gene; review the "
                "region's curation for whether the overlap includes the critical interval.", "ClinGen Dosage", src_clingen)

        # Genes cut by a breakpoint (losses 2C-2E, gains 2I-2L)
        cut_dosage = [g for g in cg_genes if g.get("hi") == "3" and g["relation"] in ("partial", "contains")]
        for cg in cut_dosage:
            eg = by_symbol.get(cg["name"].upper())
            effect = (eg or {}).get("effect")
            if not eg or not effect:
                notes.append(f"{cg['name']} is cut by a breakpoint but its exons could not be looked up; 2C-2E/2I-2L not evaluated.")
                continue
            if loss:
                _loss_breakpoint(add, eg, effect, src_genes + src_clingen, notes)
            else:
                _gain_breakpoint(add, eg, effect, src_genes + src_clingen)
        if not loss:
            whole_hi = [g["name"] for g in cg_genes if g.get("hi") == "3" and g["relation"] == "contained"]
            if whole_hi:
                add("2H", 0.0, f"Haploinsufficient gene(s) wholly inside the duplication ({', '.join(whole_hi[:6])}): "
                    "an extra intact copy is not expected to cause disease by haploinsufficiency.", "ClinGen Dosage", src_clingen)
            other_cut = [g for g in coding if g["overlap"] != "contained"
                         and g["symbol"].upper() not in {c["name"].upper() for c in cut_dosage}]
            if other_cut:
                add("2L", 0.0, "Breakpoint(s) within gene(s) of no established clinical significance ("
                    + ", ".join(g["symbol"] for g in other_cut[:5]) + ").", "Ensembl", src_genes)

        # Benign regions (score 40)
        benign = [r for r in cg_regions if r.get(key) == "40"]
        containing = [r for r in benign if r["relation"] == "contains"]
        if containing:
            name = containing[0]["name"]
            if loss:
                add("2F", -1.0, f"Completely contained within the established benign region {name}.", "ClinGen Dosage", src_clingen)
            else:
                interrupts = [g for g in coding if g["overlap"] != "contained"]
                if interrupts:
                    add("2E", 0.0, f"Smaller than the established benign gain {name}, but the breakpoints interrupt "
                        + ", ".join(g["symbol"] for g in interrupts[:4]) + ".", "ClinGen Dosage", src_clingen)
                else:
                    add("2D", -1.0, f"Contained within the established benign gain {name}, breakpoints not interrupting "
                        "protein-coding genes.", "ClinGen Dosage", src_clingen,
                        "Riggs 2C (identical gene content, -1) and 2D (smaller, -1) are scored alike here.")
        elif benign:
            r = benign[0]
            outside = [g for g in coding if not (r["start"] <= g["start"] and g["end"] <= r["end"])]
            if not loss and r["relation"] == "contained" and not outside:
                add("2F", -0.90, f"Larger than the established benign gain {r['name']}, with no additional protein-coding "
                    "genes.", "ClinGen Dosage", src_clingen)
            else:
                add("2G", 0.0, f"Overlaps the established benign region {r['name']} but includes "
                    "additional genomic material.", "ClinGen Dosage", src_clingen)
    else:
        notes.append("No ClinGen dosage result, so section 2 was not evaluated.")

    if loss and not two_a and constraint.get("predicted_hi"):
        flagged = constraint["predicted_hi"]
        add("2H", 0.15, f"Two predictors (gnomAD pLI and LOEUF) call {', '.join(flagged[:6])} haploinsufficient.",
            "gnomAD constraint", _source(results, "cnv_constraint", name="gnomAD constraint"))

    # Section 3: number of protein-coding genes, wholly or partly included
    if genes_res:
        n = len(coding)
        for minimum, code, pts in RULES["loss_gene_bands" if loss else "gain_gene_bands"]:
            if n >= minimum:
                add(code, pts, f"{n} protein-coding gene{'s' if n != 1 else ''} wholly or partly included.", "Ensembl", src_genes)
                break

    # Section 4O: common population variation, from gnomAD-SV, CoLoRSdb (long reads), DGV Gold Standard and DECIPHER's
    # population CNVs; met once, by the first source in this order.
    kind = "deletion" if loss else "duplication"
    populations = [("gnomad_sv", "gnomAD-SV", "allele frequency"), ("colorsdb", "CoLoRSdb", "allele frequency"),
                   ("dgv_gs", "DGV Gold Standard", "of samples"), ("decipher_cnv", "DECIPHER population CNVs", "of people")]
    seen = [(skill, name, unit, _data(results, skill)) for skill, name, unit in populations]
    for skill, name, unit, data in seen:
        if not data:
            continue
        common = data.get("common") or []
        best = max(common, key=lambda m: m["reciprocal_overlap"], default=None)
        cov = data.get("common_coverage") or 0.0
        if (best and best["reciprocal_overlap"] >= RULES["4O_reciprocal"]) or cov >= RULES["4O_coverage"]:
            freq = (f"AF {best['af']:.2g}" if unit == "allele frequency" else f"{best['af']:.2%} {unit}") if best else ""
            why = (f"{best['variant_id']} ({freq}, {best['reciprocal_overlap']:.0%} reciprocal overlap)"
                   if best and best["reciprocal_overlap"] >= RULES["4O_reciprocal"]
                   else f"common {kind}s covering {cov:.0%} of it")
            add("4O", -1.0, f"Overlaps common population variation in {data.get('dataset') or name}: {why}.",
                name, _source(results, skill, name=data.get("dataset") or name),
                "Riggs 2020 leaves the overlap needed to the curator; the thresholds here are "
                f"{RULES['4O_reciprocal']:.0%} reciprocal overlap or {RULES['4O_coverage']:.0%} coverage"
                + {"decipher_cnv": " (DECIPHER: at least 1% of people in a study of at least 100).",
                   "dgv_gs": " (DGV: at least 1% of at least 100 samples tested).",
                   "colorsdb": " (CoLoRSdb: AF at least 1% among at least 200 alleles)."}.get(skill, "."))
            break
    else:
        for skill, name, unit, data in seen:
            if data and data.get("max_af_similar", 0) >= 0.001:
                notes.append(f"A similar {kind} is in {name} at {data['max_af_similar']:.2g} {unit}: below the 1% used for 4O, "
                             "but check whether it fits the disease.")
        if not any(data for *_, data in seen):
            notes.append("No population result (gnomAD-SV, CoLoRSdb, DGV Gold Standard or DECIPHER), so 4O (common population "
                         "variation) was not evaluated.")

    total = round(sum(c["points"] for c in met), 2)
    classification = classify_cnv(total)

    clinvar_call = None
    best = clinvar.get("best") if clinvar else None
    if best:
        clinvar_call = {"classification": best.get("classification"), "review_status": best.get("review_status"),
                        "stars": review_stars(best.get("review_status")), "accession": best.get("accession"), "id": best.get("id"),
                        "match": f"{best['reciprocal_overlap']:.0%} reciprocal overlap",
                        "source": {"name": f"ClinVar {best.get('accession')}",
                                   "url": f"https://www.ncbi.nlm.nih.gov/clinvar/variation/{best['id']}/",
                                   **{k: (_source(results, 'clinvar_cnv') or [{}])[0].get(k) for k in ("version", "accessed")}}}
        ours, theirs = _direction(classification), _direction(best.get("classification") or "")
        clinvar_call["agreement"] = None if theirs is None else ("agrees" if ours == theirs else "differs")
        if clinvar_call["agreement"] == "differs":
            notes.insert(0, f"A similar ClinVar CNV ({best.get('accession')}, {best['reciprocal_overlap']:.0%} overlap) is "
                            f"{best.get('classification')}; these rules give {classification}. Check its evidence before reporting.")
    for r in (clinvar.get("pathogenic_contained") or [])[:1] if clinvar else []:
        notes.append(f"ClinVar has pathogenic {('losses' if loss else 'gains')} inside this CNV ({r.get('accession')}); "
                     "they may point to a critical gene or region.")

    categories = [{"name": name, "sources": sources, "codes": codes, "criteria": [c["code"] for c in met if c["code"] in codes]}
                  for name, sources, codes in CATEGORIES]
    return {
        "criteria": met,
        "classification": classification,
        "framework": "cnv",
        "points": total,
        "table5": None,
        "clinvar": clinvar_call,
        "lovd": [],
        "categories": categories,
        "rationale": f"Scored with the ACMG/ClinGen CNV standards ({REF}) for a copy-number "
                     f"{'loss' if loss else 'gain'}. Not evaluated (need case data or curation): {NOT_EVALUATED}.",
        "notes": notes,
        "source": "rules",
    }


def _direction(cls: str) -> Optional[str]:
    c = cls.lower()
    if "conflicting" in c or not c:
        return None
    if "pathogenic" in c:
        return "P"
    if "benign" in c:
        return "B"
    if "uncertain" in c:
        return "VUS"
    return None


def _loss_breakpoint(add, gene: Dict[str, Any], effect: Dict[str, Any], sources, notes: List[str]) -> None:
    sym, where = gene["symbol"], gene["overlap"]
    if where == "intragenic":
        strength, why = intragenic_pvs1(effect, "DEL")
        pts = RULES["pvs1_points"].get(strength, 0.0) if strength else 0.0
        add("2E", pts, f"Both breakpoints inside the haploinsufficient gene {sym}: {why}"
            + (f", PVS1 {strength.replace('_', ' ')}." if strength else "."), "Ensembl", sources,
            "Exon-level PVS1 is approximated: NMD from exon positions, the critical-region question is not checked."
            if strength in ("strong", "moderate") else None)
        return
    if where == "5prime":
        if effect.get("coding_bases_hit"):
            add("2C", 0.90, f"Removes the 5' end of the haploinsufficient gene {sym} including coding sequence "
                "(2C-1; range 0.45-1.00).", "Ensembl", sources)
        else:
            add("2C", 0.0, f"Removes only the 5' UTR of {sym} (2C-2; range 0-0.45): check whether the promoter is lost.",
                "Ensembl", sources)
        return
    # 3' end
    if effect.get("utr_only"):
        add("2D", 0.0, f"Removes only the 3' UTR of {sym} (2D-1).", "Ensembl", sources)
    elif effect.get("only_last_exon"):
        add("2D", 0.30, f"Removes only the last exon of {sym} (2D-3; 0.90 as 2D-2 if pathogenic variants are reported "
            "in this exon).", "Ensembl", sources)
        notes.append(f"Check ClinVar/LOVD for pathogenic variants in the last exon of {sym}: if any, 2D-2 gives 0.90.")
    else:
        add("2D", 0.90, f"Removes the 3' end of {sym} including exons before the last, NMD expected (2D-4).",
            "Ensembl", sources)


def _gain_breakpoint(add, gene: Dict[str, Any], effect: Dict[str, Any], sources) -> None:
    sym, where = gene["symbol"], gene["overlap"]
    if where == "intragenic":
        strength, why = intragenic_pvs1(effect, "DUP")
        pts = RULES["pvs1_points"].get(strength, 0.0) if strength else 0.0
        add("2I", pts, f"Both breakpoints inside the haploinsufficient gene {sym}: {why}"
            + (f", PVS1 {strength.replace('_', ' ')}." if strength else "."), "Ensembl", sources,
            "The duplication is assumed to be in tandem; confirm its position before relying on 2I." if strength else None)
    else:
        add("2J", 0.0, f"One breakpoint inside the haploinsufficient gene {sym}; the phenotype is not known to the "
            "rules (2K gives 0.45 when it is highly specific and consistent with the gene).", "Ensembl", sources)
