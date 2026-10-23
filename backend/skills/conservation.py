"""Evolutionary conservation of the variant, at the protein and the DNA level.

Protein (missense): Ensembl Compara orthologues of the gene in a panel of
species from chimpanzee to yeast, aligned to the human protein. Shows the
residues around the change in every species, which species keep the wildtype
residue, whether any species naturally has the mutant residue (which argues
against a damaging change), and a conservation profile along the whole
protein (share of orthologues with the human residue).

DNA (any variant): phyloP and phastCons scores from the 100-vertebrate
alignment (UCSC API) around the position. phyloP > 0 means conserved (slower
than neutral evolution), < 0 fast-evolving; its size is -log10 of the p-value.
"""

import asyncio
from typing import Any, Dict, List, Optional, Tuple

import httpx

from .base import CaseContext, Score, Skill, SkillError, SkillResult, View
from .protein_change import CLASS, NAMES, check_residue, parse_change, protein_sequence, sequence_note

COMPARA = "https://rest.ensembl.org/homology/id/human/{gene_id}"
UCSC_TRACK = "https://api.genome.ucsc.edu/getData/track"
# Closest first; the panel the alignment shows.
SPECIES = [
    ("pan_troglodytes", "Chimpanzee"), ("macaca_mulatta", "Macaque"), ("mus_musculus", "Mouse"),
    ("rattus_norvegicus", "Rat"), ("canis_lupus_familiaris", "Dog"), ("bos_taurus", "Cow"),
    ("monodelphis_domestica", "Opossum"), ("gallus_gallus", "Chicken"), ("xenopus_tropicalis", "Frog"),
    ("danio_rerio", "Zebrafish"), ("drosophila_melanogaster", "Fruit fly"), ("caenorhabditis_elegans", "Worm"),
    ("saccharomyces_cerevisiae", "Yeast"),
]
SHOW = 60  # residues either side sent to the UI, which shows as many as fit the card
DNA_WINDOW = 25  # bp either side for phyloP
SMOOTH = 7  # residues in the conservation profile's moving average


def map_columns(aligned_human: str, seq: str) -> Dict[int, int]:
    """Human residue number (1-based, in `seq`) -> alignment column, when Compara used the same protein."""
    plain = aligned_human.replace("-", "")
    offset = seq.find(plain) if plain != seq else 0
    if offset < 0:
        return {}
    cols, n = {}, offset
    for col, ch in enumerate(aligned_human):
        if ch != "-":
            n += 1
            cols[n] = col
    return cols


def orthologues(payload: Dict[str, Any], seq: str) -> List[Dict[str, Any]]:
    """Per panel species, the best (highest % identity) orthologue as {species, name, by_residue: {pos: aa}}."""
    best: Dict[str, Dict[str, Any]] = {}
    for entry in payload.get("data", []):
        for h in entry.get("homologies", []):
            src, tgt = h.get("source") or {}, h.get("target") or {}
            species = tgt.get("species")
            if species not in dict(SPECIES) or not src.get("align_seq") or not tgt.get("align_seq"):
                continue
            if species in best and best[species]["identity"] >= (tgt.get("perc_id") or 0):
                continue
            cols = map_columns(src["align_seq"], seq)
            if not cols:
                continue
            target = tgt["align_seq"]
            best[species] = {"species": species, "name": dict(SPECIES)[species], "identity": tgt.get("perc_id") or 0,
                             "protein_id": tgt.get("protein_id"),
                             "by_residue": {pos: target[col] for pos, col in cols.items() if col < len(target)}}
    order = [s for s, _ in SPECIES]
    return sorted(best.values(), key=lambda o: order.index(o["species"]))


def profile(seq: str, orths: List[Dict[str, Any]]) -> List[float]:
    """Share of orthologues with the human residue at each position, as a moving average."""
    raw = [sum(1 for o in orths if o["by_residue"].get(i + 1) == aa) / len(orths) for i, aa in enumerate(seq)]
    half = SMOOTH // 2
    return [round(sum(raw[max(0, i - half):i + half + 1]) / len(raw[max(0, i - half):i + half + 1]), 3) for i in range(len(raw))]


async def ucsc_scores(http: httpx.AsyncClient, track: str, chrom: str, start: int, end: int) -> Dict[int, float]:
    """1-based position -> value for a UCSC hg38 wiggle track between 0-based start and end."""
    r = await http.get(UCSC_TRACK, params={"genome": "hg38", "track": track, "chrom": chrom, "start": start, "end": end})
    r.raise_for_status()
    items = r.json().get(track, [])
    if isinstance(items, dict):  # some tracks nest the data by chromosome
        items = items.get(chrom, [])
    out = {}
    for item in items:
        for p in range(int(item["start"]) + 1, int(item["end"]) + 1):
            out[p] = float(item["value"])
    return out


class Conservation(Skill):
    name = "conservation"
    description = (
        "Show how conserved the variant is through evolution: for missense changes, the residue and its neighbours "
        "in orthologues from chimpanzee to yeast (Ensembl Compara), which species keep the wildtype and whether any "
        "naturally carries the mutant residue, plus a conservation profile along the protein; for every variant, "
        "phyloP and phastCons (100 vertebrates) at and around the position."
    )
    toolbox = True
    needs = ["ensembl_vep"]
    timeout = 90.0

    async def run(self, ctx: CaseContext, http: httpx.AsyncClient, **args: Any) -> SkillResult:
        v = ctx.variant
        views: List[View] = []
        scores: List[Score] = []
        parts: List[str] = []
        data: Dict[str, Any] = {}

        protein = await self._protein(ctx, http)
        if isinstance(protein, str):
            parts.append(protein)
        else:
            p_views, p_scores, p_summary, p_data = protein
            views += p_views
            scores += p_scores
            parts.append(p_summary)
            data["protein"] = p_data

        if v.build == "GRCh38":
            try:
                dna_views, dna_scores, dna_summary, dna_data = await self._dna(http, v.ucsc_chrom, v.pos, len(v.ref))
                views += dna_views
                scores += dna_scores
                parts.append(dna_summary)
                data["dna"] = dna_data
            except (httpx.HTTPError, ValueError, KeyError) as exc:
                parts.append(f"phyloP unavailable ({exc.__class__.__name__})")
        else:
            parts.append("phyloP needs GRCh38 coordinates")

        if not views:
            raise SkillError("; ".join(parts))
        links = [f"https://genome.ucsc.edu/cgi-bin/hgTracks?db=hg38&position={v.ucsc_chrom}:{v.pos - 50}-{v.pos + 50}"]
        if ctx.annotations.get("gene_id"):
            links.insert(0, f"https://www.ensembl.org/Homo_sapiens/Gene/Compara_Ortholog?g={ctx.annotations['gene_id']}")
        return self.ok(self.evidence("; ".join(parts) + ".", data, links, scores, views))

    async def _protein(self, ctx: CaseContext, http: httpx.AsyncClient) -> Any:
        """(views, scores, summary, data), or a note saying why there is no protein part."""
        try:
            ref, pos, alt = parse_change(ctx.annotations)
        except SkillError:
            return "no amino-acid substitution, so only DNA conservation is shown"
        gene_id = ctx.annotations.get("gene_id")
        if not gene_id:
            return "no Ensembl gene ID, so no orthologue alignment"
        seq = await protein_sequence(ctx, http)
        try:
            check_residue(seq, ref, pos, ctx)
        except SkillError as exc:
            return f"no orthologue comparison: {exc}"
        params = [("type", "orthologues"), ("sequence", "protein"), ("aligned", "1")] + [("target_species", s) for s, _ in SPECIES]
        try:
            r = await http.get(COMPARA.format(gene_id=gene_id), params=params, headers={"Accept": "application/json"})
            r.raise_for_status()
            orths = orthologues(r.json(), seq)
        except httpx.HTTPStatusError as exc:
            detail = " ".join(exc.response.text.split())[:120]
            return f"Ensembl Compara unavailable (HTTP {exc.response.status_code}{': ' + detail if detail else ''})"
        except (httpx.HTTPError, ValueError) as exc:
            return f"Ensembl Compara unavailable ({exc.__class__.__name__})"
        if not orths:
            return "no orthologues aligned to this protein isoform in Ensembl Compara"

        label = f"p.{NAMES[ref]}{pos}{NAMES[alt]}"
        at_site = {o["name"]: o["by_residue"].get(pos, "-") for o in orths}
        same = [n for n, aa in at_site.items() if aa == ref]
        mutant = [n for n, aa in at_site.items() if aa == alt]
        similar = [n for n, aa in at_site.items() if aa not in (ref, alt, "-") and CLASS.get(aa) == CLASS[ref]]
        gaps = [n for n, aa in at_site.items() if aa == "-"]
        furthest = next((n for n in reversed([o["name"] for o in orths]) if at_site[n] == ref), None)

        lo, hi = max(1, pos - SHOW), min(len(seq), pos + SHOW)
        rows = [{"name": "Human", "seq": seq[lo - 1:hi], "identity": 100.0}]
        rows += [{"name": o["name"], "seq": "".join(o["by_residue"].get(p, "-") for p in range(lo, hi + 1)),
                  "identity": round(o["identity"], 1)} for o in orths]
        views = [View(kind="alignment", title=f"Orthologues around {label}",
                      caption=f"Ensembl Compara orthologues aligned to the human protein around residue {pos} (highlighted). "
                              "Bold residues differ from human, dashes are gaps. % = identity of the whole protein.",
                      data={"start": lo, "mark": pos, "wildtype": ref, "mutant": alt, "rows": rows})]

        prof = profile(seq, orths)
        views.append(View(kind="chart", title="Conservation along the protein",
                          caption=f"Share of the {len(orths)} orthologues with the human residue, {SMOOTH}-residue moving average; "
                                  f"{label} marked.",
                          data={"x_label": "residue", "y_label": "conserved share",
                                "series": [{"name": "conservation", "x": list(range(1, len(seq) + 1)), "y": prof}],
                                "mark_x": pos, "y_range": [0, 1]}))

        summary = (f"{label}: the wildtype {NAMES[ref]} is kept in {len(same)} of {len(orths)} orthologues"
                   + (f" (as far as {furthest})" if furthest else ""))
        if mutant:
            summary += f"; {', '.join(mutant)} naturally {'has' if len(mutant) == 1 else 'have'} {NAMES[alt]} here"
        if similar:
            summary += f"; a similar ({CLASS[ref]}) residue in {', '.join(similar)}"
        summary += f"; regional conservation {prof[pos - 1]:.2f}"
        note = sequence_note(ctx).strip().rstrip(".")
        if note:
            summary += f" ({note[0].lower() + note[1:]})"
        direction = "benign" if mutant else ("pathogenic" if len(same) == len(orths) - len(gaps) and len(orths) >= 8 else None)
        scores = [Score(tool="Conservation", name="species with wildtype residue", value=len(same),
                        display=f"{len(same)} of {len(orths)}" + (f", mutant {NAMES[alt]} in {', '.join(mutant)}" if mutant else ""),
                        direction=direction,
                        threshold="invariant to distant species suggests the residue matters; the mutant residue occurring "
                                  "naturally in an orthologue argues against damage (supporting context, not ACMG-calibrated)")]
        data = {"orthologues": len(orths), "wildtype_in": same, "mutant_in": mutant, "similar_in": similar, "gap_in": gaps,
                "residue_by_species": at_site, "regional_conservation": prof[pos - 1],
                "protein": ctx.annotations.get("protein_source")}
        return views, scores, summary, data

    async def _dna(self, http: httpx.AsyncClient, chrom: str, pos: int, ref_len: int) -> Tuple[List[View], List[Score], str, Dict[str, Any]]:
        start, end = pos - 1 - DNA_WINDOW, pos - 1 + ref_len + DNA_WINDOW
        phylop, phastcons = await asyncio.gather(ucsc_scores(http, "phyloP100way", chrom, start, end),
                                                 ucsc_scores(http, "phastCons100way", chrom, start, end))
        site = [phylop[p] for p in range(pos, pos + ref_len) if p in phylop]
        if not site:
            raise KeyError("no phyloP score at the position")
        value = max(site)
        cons: Optional[float] = max((phastcons[p] for p in range(pos, pos + ref_len) if p in phastcons), default=None)
        x = sorted(phylop)
        views = [View(kind="chart", title="phyloP (100 vertebrates) around the variant",
                      caption="Above 0 conserved, below 0 fast-evolving; the size is -log10 of the p-value. Variant marked.",
                      data={"x_label": f"{chrom} position", "y_label": "phyloP",
                            "series": [{"name": "phyloP100way", "x": x, "y": [phylop[p] for p in x]}], "mark_x": pos})]
        reading = "strongly conserved" if value >= 4 else "conserved" if value >= 2 else "not conserved" if value > -1 else "fast-evolving"
        scores = [Score(tool="phyloP", name="100 vertebrates", value=round(value, 3), display=f"{value:.2f} ({reading})",
                        threshold="> 2 conserved (p < 0.01), > 4 strongly; < 0 fast-evolving. Not ACMG-calibrated on its own")]
        if cons is not None:
            scores.append(Score(tool="phastCons", name="100 vertebrates", value=round(cons, 3), display=f"{cons:.2f}",
                                threshold="probability of being in a conserved element (0-1)"))
        summary = f"phyloP {value:.2f} ({reading})" + (f", phastCons {cons:.2f}" if cons is not None else "")
        return views, scores, summary, {"phylop": value, "phastcons": cons}
