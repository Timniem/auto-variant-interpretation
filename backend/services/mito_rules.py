"""ACMG/AMP criteria for mitochondrial DNA variants, by the ClinGen mtDNA specification.

Mitochondrial genes differ from nuclear ones in ways the general rules get wrong: the genome is maternally
inherited and present in many copies (a variant can be homoplasmic or heteroplasmic), it is not spliced,
there is no nonsense-mediated decay, most disease variants sit in tRNA and rRNA genes, and the nuclear
predictors and population databases do not cover it. So chrM variants are scored here instead of by
acmg_rules.apply_rules. The criteria are combined the same way (Bayesian points, or ACMG 2015 Table 5),
so the rule-set switch in the sidebar still applies; the criteria and strengths are the specification's
under all three.

Reference: ClinGen Mitochondrial Disease Nuclear and Mitochondrial VCEP, Specifications to the ACMG/AMP
guidelines, Version 1_mtDNA, v1.0.0 (2020-04-30), CSpec GN015; McCormick et al. 2020, Hum Mutat 41:2028.

    BA1   stand-alone  homoplasmic AF > 1% (gnomAD v3.1 mtDNA). The spec's other BA1 (a top-level haplogroup
                       marker in a patient of that haplogroup) needs the patient's haplogroup: noted, not applied.
    BS1   strong       homoplasmic AF 0.5-0.99%
    PM2   supporting   AF (homoplasmic and heteroplasmic) below 0.002% (1 in 50,000), or absent
    PVS1  strong/mod.  nonsense or frameshift in one of the 13 protein genes: no NMD in mtDNA, so the
                       Abou Tayoun 2018 branch for transcripts escaping NMD (strong when more than 10% of
                       the protein is lost, else moderate). Large deletions (very strong) are not small variants.
    PS1   strong       same amino-acid change as a ClinVar pathogenic variant (protein genes)
    PM5   moderate     another pathogenic missense at the residue (ClinVar, protein genes), or supporting:
                       a MITOMAP-confirmed disease variant at the same position of a tRNA or rRNA gene
    PM4   moderate     in-frame indel or stop loss in a protein gene
    PP3   supporting   MitoTIP > 16.25 (tRNA variants); once
    BP4   supporting   MitoTIP < 8.44 (tRNA variants); once. Missense and rRNA variants have no calibrated
                       mtDNA predictor here, so PP3/BP4 stay unset for them.
    BP7   supporting   synonymous variant (mtDNA genes are not spliced)

Not applicable in the specification: PM3, BP3, PP5, BP6. Need case data (manual evidence): PS2, PS3, PS4,
PM6, PP1 (heteroplasmy must track with severity), PP4, BS2 (heteroplasmy in healthy maternal relatives),
BS3, BS4, BP2, BP5. The MitoTIP thresholds are its authors' quartile cut-offs; the
specification names no tools for PP3/BP4.
"""

from typing import Any, Dict, List, Optional

from skills import CaseContext, SkillResult
from skills.clinvar import review_stars

from .acmg_rules import (FRAMEWORKS, MISSENSE, RULES as GENERAL, _clinvar_label, _clinvar_records, _data, _evidence, _source,
                         _weaker, finish)

SPEC = "ClinGen mtDNA v1.0.0"
RULES: Dict[str, Any] = {
    "BA1_af_hom": 0.01,  # above
    "BS1_af_hom": 0.005,  # at least (up to BA1)
    "PM2_af": 0.00002,  # below, homoplasmic and heteroplasmic carriers together
    "MitoTIP_PP3": 16.25,  # above
    "MitoTIP_BP4": 8.44,  # below
    "PVS1_strong_fraction": 0.10,  # more of the protein lost than this: strong, else moderate
}
# Protein length in amino acids (UniProt), to tell how much of it a truncation removes.
PROTEIN_LENGTH = {"MT-ND1": 318, "MT-ND2": 347, "MT-CO1": 513, "MT-CO2": 227, "MT-ATP8": 68, "MT-ATP6": 226, "MT-CO3": 261,
                  "MT-ND3": 115, "MT-ND4L": 98, "MT-ND4": 459, "MT-ND5": 603, "MT-ND6": 174, "MT-CYB": 380}
TRUNCATING = {"stop_gained", "frameshift_variant"}
INFRAME = {"inframe_insertion", "inframe_deletion", "stop_lost"}
NOT_EVALUATED = ("PS2/PM6 (de novo, maternity and tissues), PS3/BS3 (cybrid or single-fibre studies), PS4 (unrelated probands), "
                 "PP1/BS4 (segregation with heteroplasmy), PP4 (enzyme activity), BS2 (heteroplasmy in healthy maternal "
                 "relatives), BP2 (another confirmed pathogenic mtDNA variant), BP5 (nuclear diagnosis); "
                 "not applicable for mtDNA: PM3, BP3, PP5, BP6")
CATEGORIES = [
    ("Population", ["gnomAD v3.1 mtDNA"], ["BA1", "BS1", "PM2"]),
    ("Null variant", ["Ensembl VEP"], ["PVS1"]),
    ("Computational (counted once)", ["MitoTIP"], ["PP3", "BP4"]),
    ("Same residue or position", ["ClinVar", "MITOMAP"], ["PS1", "PM5"]),
    ("Protein", ["Ensembl VEP"], ["PM4", "BP7"]),
    ("Patients and families", ["Manual evidence"], ["PS2", "PS4", "PM6", "PP1", "BS2", "BS4"]),
]


def _gene_kind(gene: str) -> Optional[str]:
    if gene in PROTEIN_LENGTH:
        return "protein"
    if gene.startswith("MT-T"):
        return "tRNA"
    if gene.startswith("MT-RNR"):
        return "rRNA"
    return None


def apply_mito_rules(ctx: CaseContext, results: List[SkillResult], framework: Optional[str] = None) -> Dict[str, Any]:
    framework = framework if framework in FRAMEWORKS else GENERAL["framework"]
    ann = ctx.annotations
    consequence = set(ann.get("consequence") or [])
    gene = ann.get("gene") or ""
    kind = _gene_kind(gene)
    met: List[Dict[str, Any]] = []
    notes: List[str] = [f"Mitochondrial DNA variant: criteria follow the {SPEC} specification"
                        + (f" ({gene}, {kind} gene)." if kind else ".")]

    def add(code: str, strength: str, rationale: str, source: str, ref: str, departure: Optional[str] = None,
            sources: Optional[List[Dict[str, Any]]] = None) -> None:
        met.append({"code": code, "strength": strength, "rationale": rationale, "source": source, "ref": ref,
                    "departure": departure, "sources": sources or []})

    # Population: gnomAD v3.1 mtDNA. BA1/BS1 on homoplasmic carriers (heteroplasmic ones may carry too little to matter),
    # PM2 on all carriers.
    pop = _data(results, "gnomad")
    src = _source(results, "gnomad", name="gnomAD v3.1 mtDNA")
    if pop.get("mito"):
        af_hom, af = pop.get("af_hom") or 0.0, pop.get("af") or 0.0
        if not pop.get("found"):
            add("PM2", "supporting", "Absent from gnomAD v3.1 mtDNA (calls below 10% heteroplasmy are not in gnomAD).",
                "gnomAD v3.1 mtDNA", f"{SPEC} PM2", sources=src)
        elif af_hom > RULES["BA1_af_hom"]:
            add("BA1", "stand_alone", f"Homoplasmic in {af_hom:.2%} of gnomAD v3.1 mtDNA, above 1%.",
                "gnomAD v3.1 mtDNA", f"{SPEC} BA1", sources=src)
        elif af_hom >= RULES["BS1_af_hom"]:
            add("BS1", "strong", f"Homoplasmic in {af_hom:.2%} of gnomAD v3.1 mtDNA (0.5-0.99%).",
                "gnomAD v3.1 mtDNA", f"{SPEC} BS1", sources=src)
        elif af < RULES["PM2_af"]:
            add("PM2", "supporting", f"{pop.get('ac', 0)} carrier(s) in {pop.get('an', 0):,} gnomAD v3.1 mtDNA genomes "
                                     f"(AF {af:.2e}), below 0.002%.", "gnomAD v3.1 mtDNA", f"{SPEC} PM2", sources=src)
        if pop.get("haplogroup_defining") and not any(c["code"] == "BA1" for c in met):
            notes.append("gnomAD marks this variant as haplogroup-defining: BA1 applies if the patient belongs to that "
                         "top-level haplogroup (check with the patient's haplogroup).")
    elif pop:
        notes.append("gnomAD answered from the nuclear dataset, so the population criteria were not evaluated; rerun gnomAD.")
    else:
        notes.append("No gnomAD result, so PM2, BS1 and BA1 were not evaluated.")
    mitomap = _data(results, "mitomap")
    if mitomap.get("genbank_af") is not None and mitomap["genbank_af"] > RULES["BA1_af_hom"] and not any(
            c["code"] in ("BA1", "BS1") for c in met):
        notes.append(f"In {mitomap['genbank_af']:.2%} of MITOMAP's GenBank sequences; not used for BA1 because GenBank "
                     "includes patients, but worth checking.")

    # Null variant: no NMD in mtDNA, so the strength follows from how much of the protein is lost.
    truncating = consequence & TRUNCATING
    if truncating and kind == "protein":
        start = ann.get("protein_start")
        length = PROTEIN_LENGTH[gene]
        lost = (length - start + 1) / length if isinstance(start, int) else None
        strength = "strong" if lost is None or lost > RULES["PVS1_strong_fraction"] else "moderate"
        add("PVS1", strength, f"{', '.join(sorted(truncating)).replace('_', ' ').capitalize()} in {gene}"
            + (f" at residue {start} of {length} ({lost:.0%} of the protein lost)" if lost is not None else "")
            + "; mtDNA has no NMD, so the truncated-protein branch applies.", "Ensembl VEP",
            f"{SPEC} PVS1; Abou Tayoun 2018",
            "Whether the lost region is critical to the protein was not checked." if strength == "moderate" else None,
            _source(results, "ensembl_vep"))
    elif "start_lost" in consequence and kind == "protein":
        notes.append("Start loss in a mtDNA protein gene: PVS1 not applied automatically; review alternative start codons.")
    pvs1 = any(c["code"] == "PVS1" for c in met)

    # Computational: one PP3 or BP4 (supporting), MitoTIP for tRNA variants
    pred = _data(results, "mito_predictors")
    pred_src = _source(results, "mito_predictors")
    tip = (pred.get("mitotip") or {}).get("score")
    if tip is None and pop.get("mitotip_score") is not None:
        tip, pred_src = pop["mitotip_score"], src
    pp3 = bp4 = None
    if kind == "tRNA" and tip is not None:
        pp3 = f"MitoTIP {tip:.2f} (above 16.25, likely pathogenic)" if tip > RULES["MitoTIP_PP3"] else None
        bp4 = f"MitoTIP {tip:.2f} (below 8.44, likely benign)" if tip < RULES["MitoTIP_BP4"] else None
    elif kind == "rRNA":
        notes.append("No calibrated predictor for rRNA variants, so PP3/BP4 were not evaluated.")
    if pp3 and not pvs1:
        add("PP3", "supporting", pp3 + ". Counted once.", pp3.split(" ")[0], f"{SPEC} PP3",
            "The specification names no tool; the tool's own class cut-off is used.", pred_src)
    elif bp4:
        add("BP4", "supporting", bp4 + ". Counted once.", bp4.split(" ")[0], f"{SPEC} BP4",
            "The specification names no tool; the tool's own class cut-off is used.", pred_src)
    if kind == "protein" and consequence & MISSENSE:
        notes.append("No calibrated mtDNA predictor for missense variants, so PP3/BP4 were not evaluated "
                     "(SIFT and PolyPhen from VEP are shown, not counted).")
    if kind == "tRNA" and tip is None:
        notes.append("No MitoTIP score for this tRNA variant, so PP3/BP4 were not evaluated.")

    # Same residue (ClinVar, protein genes) or same position (MITOMAP, tRNA/rRNA genes)
    clinvar = _evidence(results, "clinvar")
    residue = next((d for d in clinvar if d.get("match") == "residue"), {})
    same = [x for x in residue.get("same_change_plp") or [] if review_stars(x.get("review_status")) >= 1]
    other = [x for x in residue.get("other_change_plp") or [] if review_stars(x.get("review_status")) >= 1]
    if kind == "protein" and (same or other):
        code, records = ("PS1", same) if same else ("PM5", other)
        full = "strong" if code == "PS1" else "moderate"
        established = [x for x in records if (x.get("classification") or "").lower() == "pathogenic"
                       and review_stars(x.get("review_status")) >= 2]
        add(code, full if established else _weaker(full),
            ("Same amino-acid change, different nucleotide, is " if code == "PS1" else "Another missense at this residue is ")
            + "; ".join(_clinvar_label(x) for x in records[:3]) + "."
            + ("" if established else " Not an established pathogenic call (P with 2+ stars), so one step lower."),
            "ClinVar", f"{SPEC} {code}", sources=_clinvar_records(records[:3], results))
    position = mitomap.get("same_position_confirmed") or []
    if kind in ("tRNA", "rRNA") and position:
        add("PM5", "supporting", "Confirmed disease variant at the same position: "
            + "; ".join(f"{p['allele']} ({p.get('disease') or 'disease'}, MITOMAP {p.get('status')})" for p in position[:3]) + ".",
            "MITOMAP", f"{SPEC} PM5 (rRNA/tRNA)", sources=_source(results, "mitomap"))

    # Protein length change, and synonymous changes (mtDNA genes are not spliced)
    if kind == "protein" and consequence & INFRAME and not pvs1:
        add("PM4", "moderate", f"{', '.join(sorted(consequence & INFRAME)).replace('_', ' ')} changes the length of {gene}.",
            "Ensembl VEP", f"{SPEC} PM4", sources=_source(results, "ensembl_vep"))
    if kind == "protein" and "synonymous_variant" in consequence and not consequence - {"synonymous_variant"}:
        add("BP7", "supporting", f"Synonymous change in {gene}; mtDNA genes are not spliced.", "Ensembl VEP", f"{SPEC} BP7",
            sources=_source(results, "ensembl_vep"))

    if mitomap.get("disease_record"):
        d = mitomap["disease_record"]
        notes.append(f"MITOMAP lists this variant with {d.get('disease') or 'a disease'} (status {d.get('status') or 'not given'}); "
                     "shown, not counted (the specification does not use PP5).")
    out = finish(results, framework, met, notes, CATEGORIES, NOT_EVALUATED)
    out["specification"] = SPEC
    return out
