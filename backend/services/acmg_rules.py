"""Apply ACMG/AMP criteria by fixed rules from the prefetched tool results.

No model decides anything here. Each criterion is met
when the evidence passes a threshold in RULES below, carries the guideline it
comes from (`ref`), and says so when it departs from that guideline
(`departure`). Every line of evidence counts once: all predictors together give
one PP3 or BP4, all calibrated MaveDB assays together one PS3 or BS3.
Criteria that need patients and families (PS2, PS4, PM6, PP1) or uncalibrated
functional studies are added by the lab as manual evidence (services/manual_evidence.py).

References:
  ACMG 2015   Richards et al., Genet Med 17:405 (criteria, strengths, Table 5 combining rules)
  SVI PM2     ClinGen SVI recommendation for PM2, v1.0 (2020): PM2 at supporting
  SVI de novo ClinGen SVI recommendation for de novo (PS2/PM6), v1.1: points per proband
  Tavtigian   Tavtigian et al. 2018 Genet Med 20:1054; 2020 Hum Mutat 41:1734 (Bayesian points)
  Pejaver     Pejaver et al. 2022, AJHG 109:2163 (REVEL/CADD PP3/BP4 strength levels)
  Bergquist   Bergquist et al. 2025, Genet Med 27:101402 (AlphaMissense and other tools calibrated for PP3/BP4)
  Walker      Walker et al. 2023, AJHG 110:1046 (SpliceAI thresholds, PVS1 and PP3 together)
  Abou Tayoun Abou Tayoun et al. 2018, Hum Mutat 39:1517 (PVS1 decision tree)
  Brnich      Brnich et al. 2019, Genome Med 12:3 (PS3/BS3 strength from assay validation)
  Jarvik      Jarvik & Browning 2016, AJHG 98:1077 (PP1 strength from informative meioses)
"""

import re
from typing import Any, Dict, Iterable, List, Optional

from skills import CaseContext, SkillResult
from skills.clinvar import review_stars

from .acmg_scorer import classify, classify_points, points

RULES: Dict[str, Any] = {
    # Default rule set, a key of FRAMEWORKS below; the sidebar can switch to another per view.
    "framework": "clingen",
    # Population (gnomAD v4; the grpmax filtering allele frequency, FAF95, when there is one)
    "BA1_af": 0.05,
    "BS1_af_dominant": 0.001,  # generic cut-offs; a disease-specific maximum is better
    "BS1_af_recessive": 0.005,
    "PM2_af_dominant": 0.00001,  # absent or below this (dominant, X-linked or unknown inheritance)
    "PM2_af_recessive": 0.0001,
    # Missense predictors, REVEL then CADD (Pejaver 2022): (threshold, strength), strongest first
    "REVEL_PP3": [(0.932, "strong"), (0.773, "moderate"), (0.644, "supporting")],
    "REVEL_BP4": [(0.003, "very_strong"), (0.052, "strong"), (0.183, "moderate"), (0.290, "supporting")],
    "CADD_PP3": [(28.1, "moderate"), (25.3, "supporting")],
    "CADD_BP4": [(17.3, "moderate"), (22.7, "supporting")],
    # AlphaMissense, ClinGen calibration (Bergquist 2025); the 3-point bands are rounded down to the next ACMG level.
    # Not the deciding tool: a second opinion that can hold back REVEL's call (see "computational_conflict").
    "AlphaMissense_PP3": [(0.990, "strong"), (0.906, "moderate"), (0.792, "supporting")],
    "AlphaMissense_BP4": [(0.099, "moderate"), (0.169, "supporting")],
    # ClinGen asks for one missense tool chosen in advance (Pejaver 2022; REVEL here). "withhold": when the other
    # calibrated tool (AlphaMissense) reaches the opposite evidence level, neither PP3 nor BP4 is applied (a
    # cautious lab policy, not a ClinGen rule). "primary": REVEL alone decides, as ClinGen writes it.
    "computational_conflict": "withhold",
    # SpliceAI max delta (Walker 2023)
    "SpliceAI_PP3": 0.2,
    "SpliceAI_BP4": 0.1,
    # Gene constraint for PP2
    "PP2_missense_z": 3.09,
    # Walker 2023: PP3 is not added to PVS1 (at any strength) for the same predicted splice effect.
    "PP3_with_reduced_PVS1": False,
}

# The rule sets a user can pick in the sidebar; every job is scored with all of them.
#   clingen         ClinGen SVI criteria, classified with the Bayesian points (Tavtigian 2018, 2020)
#   clingen_table5  ClinGen SVI criteria, classified with the ACMG 2015 combining rules (Table 5)
#   acmg2015        Richards 2015 strengths and combining rules
FRAMEWORKS = {"clingen": "ClinGen SVI with Bayesian points", "clingen_table5": "ClinGen SVI with ACMG 2015 combining rules",
              "acmg2015": "ACMG/AMP 2015 (Richards)"}

STRENGTH_ORDER = ["supporting", "moderate", "strong", "very_strong"]
NOT_EVALUATED = ("PM3/BP2 (in trans / in cis), BS4 (non-segregation), "
                 "PP4 (phenotype), BS2 (healthy carriers), PM1 (hot spot), BP3 (repeat), BP5, BP7")

MISSENSE = {"missense_variant"}
INFRAME = {"inframe_insertion", "inframe_deletion", "stop_lost"}
SILENT = {"synonymous_variant", "intron_variant"}
SPLICE_CANONICAL = {"splice_donor_variant", "splice_acceptor_variant"}
PREDICTORS = ["REVEL", "CADD", "AlphaMissense", "SpliceAI", "SIFT", "PolyPhen-2", "AlphaGenome AVI"]

# What a category row says when no rule can fill it: the papers are listed, not read, since the LLM summary was removed.
CATEGORY_HINTS = {
    "Functional": "only calibrated MaveDB assays are counted; add RNA or other functional studies as a curator",
    "Patients and families": "needs case data (de novo, segregation, affected cases); add it as a curator",
}

# The evidence categories shown in the UI, each with the tools that feed it and the criteria it can give.
CATEGORIES = [
    ("Population", ["gnomAD v4"], ["BA1", "BS1", "PM2"]),
    ("Null variant", ["PVS1 helper"], ["PVS1"]),
    ("Computational (counted once)", PREDICTORS, ["PP3", "BP4"]),
    ("Functional", ["MaveDB"], ["PS3", "BS3"]),
    ("Patients and families", [], ["PS4", "PS2", "PM6", "PP1"]),
    ("Same residue", ["ClinVar"], ["PS1", "PM5"]),
    ("Protein and gene", ["Ensembl VEP", "gnomAD constraint", "ClinGen dosage"], ["PM4", "PP2"]),
]


def _weaker(strength: str) -> Optional[str]:
    i = STRENGTH_ORDER.index(strength) if strength in STRENGTH_ORDER else 0
    return STRENGTH_ORDER[i - 1] if i > 0 else None


def _data(results: Iterable[SkillResult], skill: str) -> Dict[str, Any]:
    for r in results:
        if r.skill == skill and r.ok and r.evidence:
            return r.evidence[0].data or {}
    return {}


def _score(results: Iterable[SkillResult], tool: str) -> Optional[float]:
    for r in results:
        for e in r.evidence:
            for s in e.scores:
                if s.tool == tool and isinstance(s.value, (int, float)):
                    return float(s.value)
    return None


def _band(value: float, bands: List, above: bool) -> Optional[str]:
    for threshold, strength in bands:
        if (value >= threshold) if above else (value <= threshold):
            return strength
    return None


def _evidence(results: Iterable[SkillResult], skill: str) -> List[Dict[str, Any]]:
    for r in results:
        if r.skill == skill and r.ok:
            return [e.data or {} for e in r.evidence]
    return []


# How a skill's source is named when its result has no source_name (older saved results).
SOURCE_NAMES = {"gnomad": "gnomAD", "clinvar": "ClinVar", "ensembl_vep": "Ensembl VEP", "mavedb_functional": "MaveDB",
                "pubmed_literature": "PubMed", "pvs1_helper": "PVS1 helper", "gene_context": "Gene context",
                "alphagenome_avi": "AlphaGenome", "lovd": "LOVD"}


def _source(results: Iterable[SkillResult], skill: str, url: Optional[str] = None, name: Optional[str] = None,
            match: Optional[str] = None) -> List[Dict[str, Any]]:
    """One source entry for a criterion: name, link, data release and when it was accessed.
    `url` overrides the link; `match` picks the first of the skill's links containing it."""
    for r in results:
        if r.skill == skill and r.ok and r.evidence:
            e = r.evidence[0]
            links = [link for ev in r.evidence for link in ev.links]
            link = url or next((x for x in links if match and match in x), None) or (links[0] if links else None)
            return [{"name": name or SOURCE_NAMES.get(skill, skill), "url": link, "version": e.version, "accessed": e.accessed}]
    return []


def _score_skill(results: Iterable[SkillResult], tool: str) -> Optional[str]:
    for r in results:
        if any(s.tool == tool for e in r.evidence for s in e.scores):
            return r.skill
    return None


def _clinvar_records(records: List[Dict[str, Any]], results: Iterable[SkillResult]) -> List[Dict[str, Any]]:
    base = (_source(results, "clinvar") or [{}])[0]
    return [{"name": f"ClinVar {x.get('accession') or x.get('id')}",
             "url": f"https://www.ncbi.nlm.nih.gov/clinvar/variation/{x['id']}/" if x.get("id") else base.get("url"),
             "version": base.get("version"), "accessed": base.get("accessed")} for x in records]


def lovd_calls(results: Iterable[SkillResult]) -> List[Dict[str, Any]]:
    """LOVD's entries for this exact variant, one row per LOVD instance, shown next to ours like ClinVar's."""
    base = (_source(results, "lovd") or [{}])[0]
    out = []
    for d in _evidence(results, "lovd"):
        if d.get("match") != "exact":
            continue
        records = d.get("records") or []
        url = records[0]["url"] if len(records) == 1 else f"{d.get('instance')}/genes/{d.get('gene')}"
        out.append({"instance": d.get("instance_name"), "entries": d.get("entries"), "times_reported": d.get("times_reported"),
                    "concluded": d.get("concluded") or [], "reported": d.get("reported") or [], "consensus": d.get("consensus"),
                    "classifications": d.get("classifications") or [], "classifications_read": d.get("classifications_read", False),
                    "records": [{"id": r.get("id"), "url": r.get("url"), "dna": r.get("dna"), "concluded": r.get("concluded"),
                                 "classification": r.get("classification"),
                                 "reported": r.get("reported"), "times_reported": r.get("times_reported"),
                                 "owned_by": r.get("owned_by"), "created": r.get("created")} for r in records[:10]],
                    "source": {"name": d.get("instance_name") or "LOVD", "url": url,
                               "version": base.get("version"), "accessed": base.get("accessed")}})
    return out


# Where the loss-of-function mechanism behind PVS1 was read (gene_context's lof_source).
LOF_LINKS = {"ClinGen dosage": "clinicalgenome", "ClinGen validity": "clinicalgenome", "Gene2Phenotype": "gene2phenotype",
             "gnomAD constraint": "gnomad"}


def _clinvar_label(r: Dict[str, Any]) -> str:
    stars = review_stars(r.get("review_status"))
    return f"{r.get('title')}, {r.get('classification')} ({'★' * stars or 'no stars'})"


def _direction(cls: str) -> Optional[str]:
    c = (cls or "").lower()
    if "conflicting" in c or not c:
        return None
    if "pathogenic" in c and "benign" not in c:
        return "pathogenic"
    if "benign" in c and "pathogenic" not in c:
        return "benign"
    return "uncertain" if "uncertain" in c else None


def _agreement(ours: str, clinvar: Dict[str, Any]) -> Optional[str]:
    """same / same_direction / differs, judged only for reviewed (2+ stars), non-conflicting ClinVar calls."""
    theirs = _direction(clinvar.get("classification"))
    if clinvar.get("stars", 0) < 2 or theirs is None:
        return None
    if (ours or "").lower() == (clinvar.get("classification") or "").lower():
        return "same"
    return "same_direction" if _direction(ours) == theirs else "differs"


FIVE_TIER = ["Pathogenic", "Likely pathogenic", "Uncertain significance", "Likely benign", "Benign"]


def expert_class(clinvar: Optional[Dict[str, Any]]) -> Optional[str]:
    """The five-tier class of a ClinGen expert panel (3 stars) or practice guideline (4 stars) ClinVar call, else None.
    "Pathogenic/Likely pathogenic" reads as the weaker of the two."""
    if not clinvar or clinvar.get("stars", 0) < 3:
        return None
    raw = (clinvar.get("classification") or "").lower()
    if "conflicting" in raw:
        return None
    named = [c for c in FIVE_TIER if any(part.strip() == c.lower() for part in raw.replace(",", "/").split("/"))]
    return min(named, key=lambda c: abs(FIVE_TIER.index(c) - 2)) if named else None


def apply_rules(ctx: CaseContext, results: List[SkillResult], framework: Optional[str] = None) -> Dict[str, Any]:
    """`framework`: a key of FRAMEWORKS; RULES["framework"] when not given."""
    framework = framework if framework in FRAMEWORKS else RULES["framework"]
    ann = ctx.annotations
    consequence = set(ann.get("consequence") or [])
    gene = ann.get("gene_context") or {}
    moi = set(gene.get("moi") or [])
    recessive_only = bool(moi) and moi <= {"AR"}
    met: List[Dict[str, Any]] = []
    notes: List[str] = []

    def add(code: str, strength: str, rationale: str, source: str, ref: str, departure: Optional[str] = None,
            sources: Optional[List[Dict[str, Any]]] = None) -> None:
        met.append({"code": code, "strength": strength, "rationale": rationale, "source": source, "ref": ref,
                    "departure": departure, "sources": sources or []})

    # Population
    pop = _data(results, "gnomad")
    gnomad_src = _source(results, "gnomad")
    clingen = framework in ("clingen", "clingen_table5")
    pm2_strength, pm2_ref = ("supporting", "ACMG 2015 PM2; SVI PM2 2020") if clingen else ("moderate", "ACMG 2015 PM2")
    x_linked = "XL" in moi
    if pop:
        af = pop.get("faf95") if pop.get("faf95") is not None else pop.get("af")
        label = "grpmax FAF95" if pop.get("faf95") is not None else "allele frequency"
        if not pop.get("found") or not pop.get("ac"):
            add("PM2", pm2_strength, "Absent from gnomAD v4 (coverage at the site not checked).", "gnomAD v4", pm2_ref, sources=gnomad_src)
        elif af is not None:
            bs1 = RULES["BS1_af_recessive"] if recessive_only or not moi else RULES["BS1_af_dominant"]
            if af >= RULES["BA1_af"]:
                add("BA1", "stand_alone", f"gnomAD {label} {af:.2%} is at least {RULES['BA1_af']:.0%}.", "gnomAD v4", "ACMG 2015 BA1", sources=gnomad_src)
            elif af >= bs1:
                add("BS1", "strong", f"gnomAD {label} {af:.2e} is above {bs1} (generic cut-off for "
                                     f"{'recessive' if recessive_only or not moi else 'dominant or X-linked'} disease).",
                    "gnomAD v4", "ACMG 2015 BS1", "Generic frequency cut-off; ACMG 2015 asks for a disease-specific maximum.", sources=gnomad_src)
            elif x_linked and pop.get("hemizygotes"):
                notes.append(f"PM2 not applied: {pop['hemizygotes']} hemizygous carrier(s) in gnomAD for an X-linked gene.")
            elif af <= (pm2 := RULES["PM2_af_recessive"] if recessive_only else RULES["PM2_af_dominant"]):
                add("PM2", pm2_strength, f"gnomAD {label} {af:.2e} is at most {pm2} (very rare).", "gnomAD v4", pm2_ref,
                    None if recessive_only else "ACMG 2015 asks for absence in dominant disease; a very low "
                                                "frequency is allowed here, as many ClinGen expert panels do.",
                    sources=gnomad_src)
    else:
        notes.append("No gnomAD result, so PM2, BS1 and BA1 were not evaluated.")

    # Null variant
    null = _data(results, "pvs1_helper")
    if null.get("applies") and null.get("strength"):
        strength, mechanism = null["strength"], null.get("lof_mechanism")
        term = str(null.get("consequence", "")).replace("_", " ")
        pvs1_src = _source(results, "pvs1_helper")
        if mechanism is True:
            source = gene.get("lof_source") or ("gnomAD constraint" if str(gene.get("lof_why") or "").startswith("gnomAD constraint") else None)
            add("PVS1", strength, f"{term.capitalize()}; PVS1 decision tree gives {strength.replace('_', ' ')}."
                + (f" Loss of function is a disease mechanism per {source}." if source else ""),
                "PVS1 helper", "ACMG 2015 PVS1; Abou Tayoun 2018",
                "Loss of function as the disease mechanism is inferred from gnomAD constraint only (no ClinGen dosage, "
                "Gene2Phenotype or ClinVar LoF evidence); Abou Tayoun 2018 asks for an established mechanism."
                if source == "gnomAD constraint" else None,
                pvs1_src + (_source(results, "gene_context", name=f"Gene context: {source}", match=LOF_LINKS.get(source),
                                    url=f"https://www.ncbi.nlm.nih.gov/clinvar/?term={ann.get('gene')}[gene]"
                                    if source == "ClinVar" and ann.get("gene") else None) if source else []))
        elif mechanism is None and _weaker(strength):
            add("PVS1", _weaker(strength), f"{term.capitalize()}; PVS1 tree gives {strength.replace('_', ' ')}, one step "
                                           "lower because loss of function is not established for this gene.",
                "PVS1 helper", "ACMG 2015 PVS1; Abou Tayoun 2018",
                "Abou Tayoun 2018 does not apply PVS1 until loss of function is an established mechanism.",
                pvs1_src + _source(results, "gene_context"))
        else:
            notes.append("PVS1 not applied: loss of function is not a disease mechanism for this gene.")
    pvs1 = next((c for c in met if c["code"] == "PVS1"), None)
    pp3_blocked = bool(pvs1) and (pvs1["strength"] == "very_strong" or not RULES["PP3_with_reduced_PVS1"])

    # Computational: one PP3 or BP4 for all predictors together (ACMG 2015: "can be used only once")
    revel, cadd, splice = _score(results, "REVEL"), _score(results, "CADD"), _score(results, "SpliceAI")
    pp3: List[tuple] = []
    bp4: List[tuple] = []
    is_missense = bool(consequence & MISSENSE)
    if is_missense:
        if revel is not None:
            s = _band(revel, RULES["REVEL_PP3"], True)
            if s:
                pp3.append((s, f"REVEL {revel:.3f}"))
            s = _band(revel, RULES["REVEL_BP4"], False)
            if s:
                bp4.append((s, f"REVEL {revel:.3f}"))
        elif cadd is not None:
            s = _band(cadd, RULES["CADD_PP3"], True)
            if s:
                pp3.append((s, f"CADD {cadd:.1f}"))
            s = _band(cadd, RULES["CADD_BP4"], False)
            if s:
                bp4.append((s, f"CADD {cadd:.1f}"))
    am = _score(results, "AlphaMissense") if is_missense else None
    computational_why = None
    if is_missense and (pp3 or bp4):
        primary = pp3[0][1] if pp3 else bp4[0][1]
        am_pp3 = _band(am, RULES["AlphaMissense_PP3"], True) if am is not None else None
        am_bp4 = _band(am, RULES["AlphaMissense_BP4"], False) if am is not None else None
        conflict = (bp4 and am_pp3) or (pp3 and am_bp4)
        if conflict and RULES["computational_conflict"] == "withhold":
            code, other = (("BP4", f"PP3 level (>= {RULES['AlphaMissense_PP3'][-1][0]})") if bp4 else
                           ("PP3", f"BP4 level (<= {RULES['AlphaMissense_BP4'][-1][0]})"))
            notes.append(f"{code} not applied: {primary} points {'benign' if bp4 else 'pathogenic'}, but AlphaMissense "
                         f"{am:.3f} reaches its ClinGen-calibrated {other}, so the calibrated predictors disagree and "
                         "neither counts. This is the app's cautious policy; ClinGen's single-tool rule (Pejaver 2022) "
                         f"would apply {code} {(bp4 or pp3)[0][0].replace('_', ' ')} from {primary.split(' ')[0]} alone.")
            pp3, bp4 = [], []
        else:
            tool = primary.split(" ")[0]
            agree = ("AlphaMissense agrees" if (pp3 and am_pp3) or (bp4 and am_bp4) else
                     f"AlphaMissense {am:.3f} {'disagrees (counted anyway: computational_conflict is primary)' if conflict else 'is in its neutral range'}"
                     if am is not None else "no AlphaMissense score")
            computational_why = (f"{tool} decides, the one tool ClinGen asks to choose in advance (Pejaver 2022); {agree}. "
                                 "SIFT and PolyPhen-2 are not calibrated and not counted")
    if splice is not None and splice >= RULES["SpliceAI_PP3"]:
        pp3.append(("supporting", f"SpliceAI {splice:.2f} predicts a splicing effect"))
    once = " Counted once for all predictors."
    predictor_src: List[Dict[str, Any]] = []
    for tool in ("REVEL", "CADD", "AlphaMissense", "SpliceAI"):
        skill = _score_skill(results, tool)
        if skill and not any(x["name"] == SOURCE_NAMES.get(skill, skill) for x in predictor_src):
            predictor_src += _source(results, skill)
    if pp3 and pp3_blocked:
        notes.append(f"PP3 not added: {'; '.join(why for _, why in pp3)}, but PVS1 already counts this predicted loss of "
                     "function, and ClinGen SVI does not combine PP3 with PVS1 at any strength (Walker 2023).")
    elif pp3:
        best = max(pp3, key=lambda x: STRENGTH_ORDER.index(x[0]))
        add("PP3", best[0], "; ".join(why for _, why in pp3) + "." + once,
            ", ".join(why.split(" ")[0] for _, why in pp3), "ACMG 2015 PP3; Pejaver 2022; Walker 2023",
            "Walker 2023 does not combine PP3 with PVS1 for the same splice effect; added because "
            "PP3_with_reduced_PVS1 is on." if pvs1 else None, predictor_src)
    elif is_missense and bp4 and (splice is None or splice <= RULES["SpliceAI_BP4"]):
        best = max(bp4, key=lambda x: STRENGTH_ORDER.index(x[0]))
        add("BP4", best[0], best[1] + (f" and SpliceAI {splice:.2f}" if splice is not None else "") + " predict no impact." + once,
            best[1].split(" ")[0] + (", SpliceAI" if splice is not None else ""), "ACMG 2015 BP4; Pejaver 2022; Walker 2023",
            sources=predictor_src)
    elif consequence & SILENT and not consequence & SPLICE_CANONICAL and splice is not None and splice <= RULES["SpliceAI_BP4"]:
        add("BP4", "supporting", f"SpliceAI {splice:.2f} predicts no splicing effect." + once, "SpliceAI",
            "ACMG 2015 BP4; Walker 2023", sources=predictor_src)

    # Same residue in ClinVar: PS1 (same amino-acid change) or PM5 (another missense), one of them.
    # Only ClinVar records with criteria (1+ star); "established" pathogenic (P, 2+ stars) gives the full
    # strength, likely pathogenic or a single submitter one step lower (as ClinGen expert panels do).
    # Walker 2023: not when a splice effect is predicted, since the protein change may not be the mechanism.
    clinvar = _evidence(results, "clinvar")
    residue = next((d for d in clinvar if d.get("match") == "residue"), {})
    same = [x for x in residue.get("same_change_plp") or [] if review_stars(x.get("review_status")) >= 1]
    other = [x for x in residue.get("other_change_plp") or [] if review_stars(x.get("review_status")) >= 1]
    if (same or other) and splice is not None and splice >= RULES["SpliceAI_PP3"]:
        notes.append("PS1/PM5 not applied: SpliceAI predicts a splicing effect, so the protein change may not be the mechanism.")
    elif same or other:
        code, records = ("PS1", same) if same else ("PM5", other)
        full = "strong" if code == "PS1" else "moderate"
        established = [x for x in records if (x.get("classification") or "").lower() == "pathogenic"
                       and review_stars(x.get("review_status")) >= 2]
        strength = full if established else _weaker(full)
        add(code, strength, ("Same amino-acid change, different nucleotide, is " if code == "PS1" else
                             "Another missense at this residue is ") + "; ".join(_clinvar_label(x) for x in records[:3]) + "."
            + ("" if established else " Not an established pathogenic call (P with 2+ stars), so one step lower."),
            "ClinVar", f"ACMG 2015 {code}" + ("" if code == "PS1" else " (check it is at least as damaging, e.g. Grantham)"),
            sources=_clinvar_records(records[:3], results))

    # Protein length change
    if consequence & INFRAME and not pvs1:
        add("PM4", "moderate", f"{', '.join(sorted(consequence & INFRAME)).replace('_', ' ')} changes the protein length "
                               "(not checked: repeat region, which would make it BP3).", "Ensembl VEP", "ACMG 2015 PM4",
            sources=_source(results, "ensembl_vep"))

    # Gene missense constraint
    mis_z = (gene.get("constraint") or {}).get("mis_z")
    if is_missense and mis_z is not None and mis_z >= RULES["PP2_missense_z"]:
        add("PP2", "supporting", f"Missense in a missense-constrained gene (gnomAD missense Z {mis_z:.2f}).",
            "gnomAD constraint", "ACMG 2015 PP2",
            "ACMG 2015 also asks that missense variants are a common disease mechanism in this gene; not checked.",
            _source(results, "gene_context", name="gnomAD v4.1 gene constraint", match="gnomad"))

    # Functional: one PS3 or BS3, the strongest of the calibrated MaveDB assays
    functional: List[tuple] = []  # (code, strength, rationale, source, ref, departure, sources)
    for s in _data(results, "mavedb_functional").get("score_sets") or []:
        fc = s.get("classification") or {}
        if s.get("match") == "this variant" and fc.get("criterion") in ("PS3", "BS3") and fc.get("strength"):
            strength = {"very strong": "very_strong"}.get(fc["strength"], fc["strength"])
            if strength in STRENGTH_ORDER:
                functional.append((fc["criterion"], strength, f"{s.get('title')}: score {s.get('score'):.3g}, {fc.get('label')} "
                                   "(calibrated assay).", "MaveDB", "ACMG 2015 PS3/BS3; Brnich 2019", None,
                                   _source(results, "mavedb_functional", name=f"MaveDB {s.get('urn')}",
                                           url=f"https://mavedb.org/score-sets/{s['urn']}" if s.get("urn") else None)))
    if functional:
        if {f[0] for f in functional} == {"PS3", "BS3"}:
            notes.append("Functional evidence conflicts (PS3 and BS3 sources); the stronger one is used. Review it.")
        code, strength, rationale, source, ref, departure, srcs = max(functional, key=lambda f: STRENGTH_ORDER.index(f[1]))
        add(code, strength, rationale + (" Counted once for all functional evidence." if len(functional) > 1 else ""),
            source, ref, departure, srcs)

    return finish(results, framework, met, notes,
                  explain={"Computational (counted once)": computational_why} if computational_why else None)


def _category_note(notes: List[str], codes: List[str]) -> Optional[str]:
    """The note that says why one of `codes` was held back (e.g. "PP3 not added on top of PVS1 ..."), if any."""
    for n in notes:
        m = re.match(r"([A-Z]{2,3}\d(?:/[A-Z]{2,3}\d)*) not (?:added|applied)", n)
        if m and set(m.group(1).split("/")) & set(codes):
            return n.rstrip(".")
    return None


def finish(results: List[SkillResult], framework: str, met: List[Dict[str, Any]], notes: List[str],
           categories_spec: Optional[List] = None, not_evaluated: str = NOT_EVALUATED,
           explain: Optional[Dict[str, str]] = None) -> Dict[str, Any]:
    """The assessment from the criteria met: the class under `framework`, ClinVar's and LOVD's calls beside it.
    `explain`: per category name, how its criterion was chosen, shown beside the criterion."""
    clinvar = _evidence(results, "clinvar")
    # ClinVar's own classification of this variant is shown next to ours, not counted: ClinGen SVI retired
    # PP5/BP6 (Biesecker 2018) because the submitters' evidence should be counted itself, not their verdict.
    # The one exception: a ClinGen expert panel (3 stars) or practice guideline (4 stars) has already
    # classified the variant with the full evidence, so its class is the class; the rules' own result is kept.
    exact = next((d for d in clinvar if d.get("match") == "exact"), None)
    clinvar_call = None
    if exact:
        stars = review_stars(exact.get("review_status"))
        clinvar_call = {"classification": exact.get("classification"), "review_status": exact.get("review_status"),
                        "stars": stars, "accession": exact.get("accession"), "id": exact.get("id"),
                        "source": (_clinvar_records([exact], results) or [None])[0]}

    pairs = [(c["code"], c["strength"]) for c in met]
    classification = classify_points(pairs) if framework == "clingen" else classify(pairs)
    rules_classification, classified_by = classification, "rules"
    expert = expert_class(clinvar_call)
    if expert:
        panel = "a practice guideline" if clinvar_call["stars"] >= 4 else "a ClinGen expert panel"
        classified_by = "clinvar_expert"
        notes.insert(0, f"Classified as {expert} by {panel} in ClinVar ({clinvar_call['stars']} stars), so that is the class "
                        f"given; the criteria below alone give {rules_classification}.")
        classification = expert
    if clinvar_call:
        clinvar_call["agreement"] = _agreement(classification, clinvar_call)
        if clinvar_call["agreement"] == "differs" and not expert:
            notes.insert(0, f"ClinVar ({clinvar_call['stars']} stars) classifies this variant as "
                            f"{clinvar_call['classification']}; these rules give {classification}. The submitters "
                            "likely had evidence the rules cannot see (case data, functional studies, segregation): "
                            "review their submissions before reporting.")
    categories = []
    for name, sources, codes in categories_spec or CATEGORIES:
        criteria = [c["code"] for c in met if c["code"] in codes]
        categories.append({"name": name, "sources": sources, "codes": codes, "criteria": criteria,
                           "note": (explain or {}).get(name) if criteria else _category_note(notes, codes) or CATEGORY_HINTS.get(name)})
    return {
        "criteria": met,
        "classification": classification,
        "classified_by": classified_by,  # "rules", or "clinvar_expert" (3-4 star ClinVar call adopted)
        "rules_classification": rules_classification,
        "framework": framework,
        "points": points(pairs),
        "table5": classify(pairs),
        "clinvar": clinvar_call,
        "lovd": lovd_calls(results),
        "categories": categories,
        "rationale": "Not evaluated (need case data or manual curation): " + not_evaluated + ".",
        "notes": notes,
        "source": "rules",
    }
