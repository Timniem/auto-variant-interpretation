"""What UniProt knows about the residue: domains, sites, PTMs, known variants.

Reads the UniProtKB entry for the transcript's Swiss-Prot accession and lists
the features at the residue and nearby (domains and regions, active and binding
sites, modified residues, disulfide bonds, natural variants and mutagenesis
results), draws a domain map of the whole protein, and shows the AlphaFold
model in py3Dmol coloured by domain with the sites as sticks.
"""

from typing import Any, Dict, List, Optional

import httpx

from ._isoform import canonical_position
from .base import CaseContext, Score, Skill, SkillError, SkillResult, View
from .protein_change import NAMES, parse_change
from .protein_structure import HIGHLIGHT, ProteinStructure, structure_view, view_html

UNIPROT_JSON = "https://rest.uniprot.org/uniprotkb/{acc}.json"
NEAR = 10  # residues either side counted as "nearby"

REGION_TYPES = {"Domain", "Zinc finger", "Repeat", "Region", "Motif", "DNA binding", "Topological domain",
                "Transmembrane", "Intramembrane", "Coiled coil", "Signal", "Transit peptide", "Propeptide",
                "Compositional bias"}
SITE_TYPES = {"Active site", "Binding site", "Site", "Modified residue", "Glycosylation", "Lipidation", "Cross-link",
              "Disulfide bond"}
VARIANT_TYPES = {"Natural variant", "Mutagenesis"}
# Drawn on the structure and as the domain map's first track.
STRUCTURE_REGIONS = {"Domain", "Zinc finger", "Repeat", "DNA binding", "Motif", "Transmembrane", "Intramembrane"}
REGION_COLOURS = ["#2563eb", "#16a34a", "#d97706", "#0891b2", "#7c3aed", "#dc2626", "#65a30d", "#db2777"]
SITE_COLOURS = {"Active site": "#dc2626", "Binding site": "#0284c7", "Site": "#0284c7", "Disulfide bond": "#ca8a04",
                "Modified residue": "#0f766e", "Glycosylation": "#0f766e", "Lipidation": "#0f766e", "Cross-link": "#0f766e"}


def _span(feature: Dict[str, Any]) -> Optional[tuple]:
    loc = feature.get("location") or {}
    start, end = (loc.get("start") or {}).get("value"), (loc.get("end") or {}).get("value")
    if start is None and end is None:
        return None
    return int(start or end), int(end or start)


def parse_features(entry: Dict[str, Any]) -> List[Dict[str, Any]]:
    """Flat feature list: type, start, end, description, and for variants the change and dbSNP IDs."""
    out = []
    for f in entry.get("features", []):
        kind = f.get("type")
        span = _span(f)
        if span is None or kind not in REGION_TYPES | SITE_TYPES | VARIANT_TYPES:
            continue
        item = {"type": kind, "start": span[0], "end": span[1], "description": f.get("description") or ""}
        alt = f.get("alternativeSequence") or {}
        if alt:
            item["change"] = f"{alt.get('originalSequence', '')}>{'/'.join(alt.get('alternativeSequences', [])) or 'missing'}"
        refs = [x["id"] for x in f.get("featureCrossReferences", []) if x.get("database") == "dbSNP"]
        if refs:
            item["dbsnp"] = refs
        out.append(item)
    return out


def touches(f: Dict[str, Any], pos: int) -> bool:
    """At the residue; a disulfide bond only at its two cysteines."""
    if f["type"] == "Disulfide bond":
        return pos in (f["start"], f["end"])
    return f["start"] <= pos <= f["end"]


def distance(f: Dict[str, Any], pos: int) -> int:
    if f["type"] == "Disulfide bond":
        return min(abs(f["start"] - pos), abs(f["end"] - pos))
    return 0 if f["start"] <= pos <= f["end"] else min(abs(f["start"] - pos), abs(f["end"] - pos))


def site_residues(f: Dict[str, Any]) -> List[int]:
    if f["type"] == "Disulfide bond":
        return [f["start"], f["end"]]
    return list(range(f["start"], f["end"] + 1))


def _where(f: Dict[str, Any]) -> str:
    if f["type"] == "Disulfide bond":
        return f"{f['start']} and {f['end']}"
    return str(f["start"]) if f["start"] == f["end"] else f"{f['start']}-{f['end']}"


def _what(f: Dict[str, Any]) -> str:
    text = f["description"] or f["type"].lower()
    if f.get("change"):
        text = f"{f['change']}: {text}"
    if f.get("dbsnp"):
        text += f" ({', '.join(f['dbsnp'])})"
    return text


class UniprotFeatures(Skill):
    name = "uniprot_features"
    description = (
        "Look up the protein in UniProt: which domains, regions, active/binding sites, modified residues and "
        "disulfide bonds this residue is in or near, and which natural variants and mutagenesis results UniProt "
        "lists at or near it. Useful context for PM1 (functional domain or hotspot) and PS3/PM5-like reasoning."
    )
    toolbox = True
    applies_to = ["protein"]
    needs = ["ensembl_vep"]
    timeout = 90.0

    async def run(self, ctx: CaseContext, http: httpx.AsyncClient, **args: Any) -> SkillResult:
        acc = ctx.annotations.get("uniprot")
        if not acc:
            raise SkillError("no UniProt (Swiss-Prot) accession for this transcript")
        ref, tx_pos, alt = parse_change(ctx.annotations)
        # UniProt numbers features along its canonical isoform; the transcript may be another one.
        mapping = await canonical_position(ctx, http, ref, tx_pos)
        entry, pos = mapping["entry"], mapping["position"]
        seq = (entry.get("sequence") or {}).get("value", "")

        features = parse_features(entry)
        here = [f for f in features if touches(f, pos)]
        near = sorted((f for f in features if not touches(f, pos) and distance(f, pos) <= NEAR
                       and f["type"] in SITE_TYPES | VARIANT_TYPES), key=lambda f: distance(f, pos))
        label = f"p.{NAMES[ref]}{tx_pos}{NAMES[alt]}"
        at = f"residue {pos} of {acc}" if pos != tx_pos else str(pos)
        protein = (((entry.get("proteinDescription") or {}).get("recommendedName") or {}).get("fullName") or {}).get("value", acc)

        rows = [[f["type"], _where(f), _what(f), "at residue"] for f in here]
        rows += [[f["type"], _where(f), _what(f), f"{distance(f, pos)} away"] for f in near]
        views = [View(kind="table", title=f"UniProt {acc} features at and within {NEAR} residues of {pos}",
                      caption=protein + (f"; {mapping['note']}" if mapping["note"] else ""),
                      data={"columns": ["Feature", "Position", "Description", "Where"], "rows": rows or [["–", "–", "No annotated features here", "–"]]})]

        # Domain map of the whole protein.
        regions = [f for f in features if f["type"] in STRUCTURE_REGIONS]
        colour_of = {}
        for f in regions:
            colour_of.setdefault(f["description"] or f["type"], REGION_COLOURS[len(colour_of) % len(REGION_COLOURS)])
        other = [f for f in features if f["type"] in REGION_TYPES - STRUCTURE_REGIONS]
        sites = [f for f in features if f["type"] in SITE_TYPES]
        variants = [f for f in features if f["type"] in VARIANT_TYPES]
        tracks = [
            {"label": "Domains", "features": [{"start": f["start"], "end": f["end"], "name": f["description"] or f["type"],
                                               "color": colour_of[f["description"] or f["type"]]} for f in regions]},
            {"label": "Regions", "features": [{"start": f["start"], "end": f["end"], "name": f["description"] or f["type"],
                                               "color": "#9ca3af"} for f in other]},
            {"label": "Sites", "features": [{"start": r, "end": r, "name": f"{f['type']} {_where(f)}: {f['description']}",
                                             "color": SITE_COLOURS.get(f["type"], "#6b7280")}
                                            for f in sites for r in site_residues(f)]},
            {"label": "Variants", "features": [{"start": f["start"], "end": f["end"], "name": f"{f['type']} {_where(f)} {_what(f)}",
                                                "color": "#6b7280" if f["type"] == "Mutagenesis" else "#9333ea"} for f in variants]},
        ]
        length = len(seq) or max((f["end"] for f in features), default=pos)
        views.append(View(kind="track", title="Domain map", caption=f"{protein}, {length} residues; {label} marked. Hover a feature for its name.",
                          data={"length": length, "mark": pos, "tracks": [t for t in tracks if t["features"]]}))

        # The AlphaFold model coloured by domain, with the sites as sticks.
        af = await ProteinStructure()._alphafold(ctx, http, ref, tx_pos)
        if not isinstance(af, str):
            pdb, _, pos = af
            region_res = [(colour_of[f["description"] or f["type"]], list(range(f["start"], f["end"] + 1))) for f in regions]
            by_colour: Dict[str, List[int]] = {}
            for f in sites:
                by_colour.setdefault(SITE_COLOURS.get(f["type"], "#6b7280"), []).extend(site_residues(f))
            view = structure_view([("AlphaFold", pdb, None)], highlight=pos, color_by="regions", zoom_around=20,
                                  regions=region_res, sites=list(by_colour.items()), width="100%", height="100%")
            legend = [[c, name] for name, c in colour_of.items()]
            legend += [[c, t] for t, c in SITE_COLOURS.items() if any(f["type"] == t for f in sites)]
            views.append(View(kind="html", title="AlphaFold model, domains and sites",
                              caption="Domains coloured, other residues light grey, UniProt sites as sticks; "
                                      f"{label} in light grey. Zoomed to 20 Å around the residue.",
                              data={"html": view_html(view), "height": 420, "legend": legend + [[HIGHLIGHT, "variant"]]}))

        in_regions = [f["description"] or f["type"] for f in here if f["type"] in REGION_TYPES]
        same = [f for f in here if f["type"] in VARIANT_TYPES]
        parts = [f"{label} in {protein} ({acc}" + (f", {at}" if pos != tx_pos else "") + ")"]
        parts.append("lies in " + ", ".join(in_regions) if in_regions else "lies outside annotated domains and regions")
        sites_here = [f for f in here if f["type"] in SITE_TYPES]
        if sites_here:
            parts.append("is itself " + "; ".join(f"{f['type'].lower()} ({f['description']})".replace(" ()", "") for f in sites_here))
        near_sites = [f for f in near if f["type"] in SITE_TYPES]
        if near_sites:
            parts.append(f"{len(near_sites)} site(s) within {NEAR} residues: " +
                         "; ".join(f"{f['type'].lower()} at {_where(f)}" for f in near_sites[:4]))
        if same:
            parts.append("UniProt lists at this residue: " + "; ".join(f"{f['type'].lower()} {_what(f)}" for f in same[:4]))
        summary = ", ".join(parts[:2]) + ("; " + "; ".join(parts[2:]) if parts[2:] else "") + "."

        scores = [Score(tool="UniProt", name="domain at residue", value=", ".join(in_regions) or None,
                        display=", ".join(in_regions) or "none", acmg="PM1 (context)",
                        threshold="PM1 needs a mutational hotspot or a well-established functional domain without benign variation; overlap alone is not enough")]
        data = {"accession": acc, "protein": protein, "at_residue": here, "nearby": near, "uniprot_position": pos,
                "isoform": mapping["isoform"], "isoform_note": mapping["note"]}
        return self.ok(self.evidence(summary, data, [f"https://www.uniprot.org/uniprotkb/{acc}/entry#family_and_domains"], scores, views))
