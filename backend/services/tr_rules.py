"""Classify a tandem repeat allele by its repeat count.

Repeat expansions are not scored with ACMG criteria. Sources, in order:

    gnomAD STR   disease loci: the diseases' repeat-size classifications (Normal, Intermediate, Pathogenic...),
                 pathogenic and benign repeat units, and gnomAD allele sizes   (skills/gnomad_str.py)
    STRchive     the same ranges for disease loci gnomAD does not cover, or when gnomAD cannot be reached;
                 also its locus notes (anticipation, length-dependent penetrance)   (skills/repeat_loci.py)
    TRExplorer   population allele sizes for every other repeat (TenK10K, HPRC, All of Us)   (skills/trexplorer.py)

At a disease locus the class follows from the range the count falls in, the way clinical
repeat testing reports it:

    pathogenic range (any associated disease)          Pathogenic
    intermediate / premutation / reduced penetrance    Uncertain significance
    normal range (every associated disease)            Benign
    outside the listed ranges, or a repeat unit        Uncertain significance
    of unknown effect
    a benign repeat unit (e.g. RFC1 AAAAG)             Benign

Elsewhere the population decides (no published standard; the analogue of BS1 for a
repeat length):

    alleles at least this long in >= 1% of a population   Likely benign
    otherwise                                             Uncertain significance (noted when longer than any allele seen)

Not evaluated: the other allele (recessive loci need both), interruptions, somatic
mosaicism and methylation, and the sizing error of the method that called the repeat.
"""

from typing import Any, Dict, List, Optional

from skills import CaseContext, SkillResult
from skills._repeats import COMMON_FRACTION

from .acmg_rules import _data, _source

SEVERITY = {"benign": 0, None: 1, "intermediate": 2, "pathogenic": 3}
MIN_ALLELES = 500  # a population needs this many called alleles to call a length common
CATEGORIES = [
    ("Repeat locus", ["gnomAD STR", "STRchive", "TRExplorer"], ["Locus"]),
    ("Repeat length", ["gnomAD STR", "STRchive"], ["Length"]),
    ("Repeat unit", ["gnomAD STR", "STRchive"], ["Motif"]),
    ("Population", ["gnomAD STR", "TRExplorer"], ["Population"]),
]


def _from_strchive(data: Dict[str, Any], count: float) -> List[Dict[str, Any]]:
    """STRchive's one disease per locus in gnomad_str's shape."""
    locus = data["locus"]
    ranges = []
    for key, label in (("benign", "Normal"), ("intermediate", "Intermediate"), ("pathogenic", "Pathogenic")):
        span = data["ranges"].get(key)
        if span:
            ranges.append({"label": label, "bucket": key, "min": span[0], "max": span[1]})
    hit = next((r for r in ranges if (r["min"] is None or count >= r["min"]) and (r["max"] is None or count <= r["max"])), None)
    return [{"name": locus["disease"], "symbol": locus.get("disease_id"), "inheritance": ", ".join(locus.get("inheritance") or []),
             "ranges": ranges, "this_allele": {"label": hit["label"], "bucket": hit["bucket"]} if hit else None}]


def _span(ranges: List[Dict[str, Any]], bucket: str) -> Optional[List[Optional[float]]]:
    hits = [r for r in ranges if r["bucket"] == bucket]
    if not hits:
        return None
    lows = [r["min"] for r in hits]
    highs = [r["max"] for r in hits]
    return [None if None in lows else min(lows), None if None in highs else max(highs)]


def _range_text(ranges: List[Dict[str, Any]]) -> str:
    def one(r):
        lo, hi = r["min"], r["max"]
        span = f"{lo:g}–{hi:g}" if lo is not None and hi is not None else f"{lo:g}+" if lo is not None else f"≤{hi:g}"
        return f"{r['label'].lower()} {span}"
    return ", ".join(one(r) for r in ranges)


def _recessive(inheritance: str) -> bool:
    low = (inheritance or "").lower()
    return "recessive" in low or any(code in (inheritance or "").replace(",", " ").split() for code in ("AR", "XR"))


def score_tr(ctx: CaseContext, results: List[SkillResult]) -> Dict[str, Any]:
    v = ctx.variant
    met: List[Dict[str, Any]] = []
    notes: List[str] = []
    gnomad, strchive, trex = _data(results, "gnomad_str"), _data(results, "repeat_loci"), _data(results, "trexplorer")
    sources = {"gnomAD STR": _source(results, "gnomad_str", name="gnomAD STR"),
               "STRchive": _source(results, "repeat_loci", name="STRchive"),
               "TRExplorer": _source(results, "trexplorer", name="TRExplorer")}
    classification = "Uncertain significance"
    summary: Optional[Dict[str, Any]] = None

    def add(code: str, rationale: str, source: str, ref: str) -> None:
        met.append({"code": code, "strength": None, "points": None, "rationale": rationale, "source": source, "ref": ref,
                    "departure": None, "sources": sources[source]})

    # The disease locus: gnomAD STR first, STRchive for loci gnomAD lacks or when gnomAD failed.
    if gnomad.get("locus"):
        source, count, motif_class, diseases = "gnomAD STR", gnomad["count"], gnomad["motif_class"], gnomad["diseases"]
        locus_id, gene = gnomad["locus"]["id"], gnomad["locus"]["gene"]
        pathogenic_units = [u["repeat_unit"] for u in gnomad["locus"].get("repeat_units") or [] if u["classification"] == "pathogenic"]
    elif strchive.get("locus"):
        source, count, motif_class = "STRchive", strchive["count"], strchive["motif_class"]
        diseases = _from_strchive(strchive, count)
        locus_id, gene = strchive["locus"]["id"], strchive["locus"]["gene"]
        pathogenic_units = strchive["locus"].get("pathogenic_motif_reference_orientation") or []
    else:
        source = None
    if not gnomad:
        notes.append("gnomAD STR could not be reached" + (", so STRchive's ranges were used." if source == "STRchive" else "."))

    trex_pops = [p for p in trex.get("population") or [] if p["alleles"] >= MIN_ALLELES]
    gnomad_pop = gnomad.get("population")

    if source:
        ref = f"{source} repeat-size ranges"
        add("Locus", f"{gene} repeat ({locus_id}): " + "; ".join(f"{d['name']} ({d['inheritance']})" for d in diseases) + ".",
            source, ref)
        if motif_class in ("benign", "unknown", "other"):
            what = {"benign": "a benign repeat unit", "unknown": "a repeat unit of unknown significance",
                    "other": "a repeat unit not listed"}[motif_class]
            add("Motif", f"{v.motif} is {what} at {gene} (pathogenic: {', '.join(pathogenic_units) or 'not listed'}).", source, ref)

        worst = max((d["this_allele"]["bucket"] if d["this_allele"] else None for d in diseases), key=lambda b: SEVERITY[b], default=None)
        lines = [f"{d['name']}: {d['this_allele']['label'].lower() if d['this_allele'] else 'outside the listed ranges'} "
                 f"({_range_text(d['ranges'])})" for d in diseases]
        if motif_class == "benign":
            classification, verdict = "Benign", "a benign repeat unit, whatever its length"
        elif motif_class in ("unknown", "other"):
            verdict = "a repeat unit whose effect is not established, so the ranges may not apply"
        elif worst == "pathogenic":
            classification, verdict = "Pathogenic", "in a pathogenic range"
        elif worst == "intermediate":
            verdict = "in an intermediate range"
            notes.append(f"Intermediate {gene} alleles can expand into the pathogenic range when passed on, and at some loci carry "
                         "their own disease risk (the FMR1 premutation, 55–200, causes FXTAS and FXPOI). Check GeneReviews.")
        elif worst == "benign" and all(d["this_allele"] for d in diseases):
            classification, verdict = "Benign", "in the normal range"
        else:
            verdict = "outside the listed ranges"
        add("Length", f"{count:g} repeat units, {verdict}. " + "; ".join(lines) + ".", source, ref)

        if classification == "Pathogenic" and any(_recessive(d["inheritance"]) for d in diseases if (d["this_allele"] or {}).get("bucket") == "pathogenic"):
            notes.append(f"{gene} expansions are recessive here: one expanded allele makes a carrier (or an affected male for "
                         "X-linked recessive). Check the other allele in the genotype.")
        tags = set((strchive.get("locus") or {}).get("locus_tags") or []) if strchive.get("locus") else set()
        if classification == "Pathogenic" and "length_affects_penetrance" in tags:
            notes.append("Penetrance depends on repeat length at this locus (STRchive): alleles just above the pathogenic "
                         "threshold may have reduced penetrance.")
        if "anticipation" in tags:
            notes.append("This locus shows anticipation (STRchive): the repeat tends to grow between generations.")
        unit_len = len(pathogenic_units[0]) if pathogenic_units else len((v.motif or "NNN").split("+")[0])
        if count * unit_len > 150:
            notes.append(f"The allele is about {count * unit_len:.0f} bp, longer than a short read: short-read callers estimate "
                         "such lengths, so confirm the size (long reads, PCR or Southern blot).")
        if gnomad_pop:
            add("Population", f"{gnomad_pop['at_least']:,} of {gnomad_pop['alleles']:,} gnomAD alleles ({gnomad_pop['fraction']:.2%}) "
                f"are {count:g} repeats or longer (most common {gnomad_pop['mode']}, longest {gnomad_pop['max']}).",
                "gnomAD STR", "gnomAD STR allele sizes")
            if classification == "Pathogenic" and gnomad_pop["fraction"] >= COMMON_FRACTION:
                notes.append(f"{gnomad_pop['fraction']:.1%} of gnomAD alleles are this long or longer, more than expected for a "
                             "pathogenic expansion: check penetrance at this size and the sizing of the call.")
        primary = next((d for d in diseases if d["this_allele"] and d["this_allele"]["bucket"] == worst), diseases[0] if diseases else None)
        summary = {"gene": gene, "disease": "; ".join(d["name"] for d in diseases), "locus_id": locus_id,
                   "inheritance": [d["inheritance"] for d in diseases], "count": count, "motif": v.motif, "motif_class": motif_class,
                   "ranges": {b: _span(primary["ranges"], b) for b in ("benign", "intermediate", "pathogenic")} if primary else
                   {"benign": None, "intermediate": None, "pathogenic": None},
                   "range_source": source, "diseases": diseases,
                   "population": ([gnomad_pop] if gnomad_pop else []) + trex_pops, "ref_copies": None}
    else:
        count = trex.get("count", v.repeat_count)
        catalog = gnomad.get("catalog_size") or strchive.get("catalog_size")
        locus = trex.get("locus")
        place = (f"TRExplorer locus {locus['LocusId']} ({locus['NumRepeatsInReference']} × {locus['ReferenceMotif']} in hg38"
                 f"{', ' + locus['ManeGeneName'] + ' ' + (locus['ManeGeneRegion'] or '') if locus.get('ManeGeneName') else ''})") if locus else "This repeat"
        add("Locus", f"{place} is not a known disease-associated repeat locus"
            + (f" (gnomAD STR and STRchive, {catalog} loci)." if catalog else "."), "TRExplorer" if locus else "STRchive",
            "gnomAD STR and STRchive disease loci")
        if not trex:
            notes.append("TRExplorer could not be reached, so the length was not compared with the population.")
        elif not locus:
            notes.append("TRExplorer has no catalog locus here with this repeat unit, so the length was not compared with the population.")
        elif trex_pops:
            common = [p for p in trex_pops if p["fraction"] >= COMMON_FRACTION]
            longest = max([p["max"] for p in trex_pops] + [float((trex.get("aou") or {}).get("max") or 0)])
            text = "; ".join(f"{p['cohort']}: {p['at_least']:,} of {p['alleles']:,} alleles ({p['fraction']:.1%}) are this long or "
                             f"longer, most common {p['mode']}" for p in trex_pops)
            if common:
                classification = "Likely benign"
                add("Population", f"{count:g} repeats is ordinary length variation. {text}.", "TRExplorer",
                    f"Alleles this long in ≥ {COMMON_FRACTION:.0%} of a population (no published standard; as BS1)")
            else:
                add("Population", f"{count:g} repeats is rare in the population. {text}.", "TRExplorer", "TRExplorer allele sizes")
                if count > longest:
                    notes.append(f"{count:g} repeats is longer than any allele seen (longest {longest:g}): a possible expansion "
                                 "at a repeat with no known disease. Check the read support.")
        else:
            notes.append("TRExplorer has too few called alleles at this locus to judge how common the length is.")
        summary = {"gene": (locus or {}).get("ManeGeneName"), "disease": None, "locus_id": (locus or {}).get("LocusId"),
                   "inheritance": None, "count": count, "motif": v.motif, "motif_class": "reference",
                   "ranges": {"benign": None, "intermediate": None, "pathogenic": None}, "range_source": None, "diseases": [],
                   "population": trex_pops, "ref_copies": (locus or {}).get("NumRepeatsInReference")}
    if trex.get("aou") and summary is not None:
        summary["population"] = summary["population"] + [trex["aou"]]

    categories = [{"name": name, "sources": srcs, "codes": codes, "criteria": [c["code"] for c in met if c["code"] in codes]}
                  for name, srcs, codes in CATEGORIES]
    return {
        "criteria": met,
        "classification": classification,
        "framework": "tr",
        "points": None,
        "table5": None,
        "clinvar": None,
        "lovd": [],
        "categories": categories,
        "repeat": summary,
        "rationale": "At a disease repeat locus: classified by the range the repeat count falls in (gnomAD STR, else STRchive), "
                     "as clinical repeat testing reports it. Elsewhere: by how common the length is in the population "
                     "(TRExplorer). ACMG criteria are not used for repeats. Not evaluated: the other allele, interruptions, "
                     "mosaicism and methylation.",
        "notes": notes,
        "source": "rules",
    }
