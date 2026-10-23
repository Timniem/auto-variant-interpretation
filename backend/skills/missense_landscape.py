"""Missense variants along the protein from ClinVar and gnomAD (a lollipop plot).

ClinVar missense variants of the gene go above the axis, coloured by
classification (stem height = review stars + 1); gnomAD v4 missense variants
go below it (stem length grows with allele frequency). UniProt domains are
drawn on the axis when the transcript has a Swiss-Prot accession. The counts
near the residue are the context for ACMG PM1 (hotspot or critical domain
without benign variation), PM5 (another pathogenic missense at the same
residue) and PS1 (the same amino-acid change already pathogenic).
"""

import asyncio
import math
import re
from typing import Any, Dict, List, Optional, Tuple

import httpx

import settings

from ._ncbi import eutil
from .base import CaseContext, Score, Skill, SkillError, SkillResult, View
from .clinvar import review_stars
from .gnomad import GNOMAD_API
from ._isoform import canonical_position
from .protein_change import NAMES, THREE, parse_change
from .uniprot_features import REGION_COLOURS, STRUCTURE_REGIONS, UNIPROT_JSON, parse_features

MAX_CLINVAR = 40_000  # TTN, the largest, has about 30,000 ClinVar missense records
BATCH = 500
PAGE_TRIES = 3
CLINVAR_BUDGET = 240.0  # seconds; later pages are skipped (and reported) rather than timing out the whole skill
NEAR = 10

GENE_QUERY = """
query GeneVariants($gene: String!) {
  gene(gene_symbol: $gene, reference_genome: GRCh38) {
    canonical_transcript_id
    variants(dataset: gnomad_r4) {
      variant_id
      consequence
      hgvsp
      transcript_id
      exome { ac an }
      genome { ac an }
    }
  }
}
"""

P_CHANGE = re.compile(r"p\.\(?([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2})\)?")
GROUPS = [  # (key, legend name, colour, shown by default)
    ("plp", "ClinVar pathogenic / likely pathogenic", "#dc2626", True),
    ("blb", "ClinVar benign / likely benign", "#16a34a", True),
    ("vus", "ClinVar uncertain / conflicting", "#9ca3af", False),
]


def protein_change(text: str) -> Optional[Tuple[str, int, str]]:
    """(wildtype, position, mutant) one-letter codes from a p. HGVS in `text`, missense only."""
    m = P_CHANGE.search(text or "")
    if not m or m.group(1) not in THREE or m.group(3) not in THREE or m.group(1) == m.group(3):
        return None
    return THREE[m.group(1)], int(m.group(2)), THREE[m.group(3)]


def clinvar_group(classification: str) -> str:
    c = (classification or "").lower()
    if "conflicting" in c:
        return "vus"
    if "pathogenic" in c:
        return "plp"
    if "benign" in c:
        return "blb"
    return "vus"


async def _summary_page(http: httpx.AsyncClient, history: Dict[str, str], start: int) -> Dict[str, Any]:
    """One page of ClinVar esummary records from the search history, tried a few times before giving up."""
    error: Exception = SkillError("no attempt")
    for attempt in range(PAGE_TRIES):
        if attempt:
            await asyncio.sleep(2.0 * attempt)
        try:
            payload = (await eutil(http, "esummary", db="clinvar", retstart=start, retmax=BATCH, retmode="json", **history)).json()
        except (httpx.HTTPError, ValueError) as exc:
            error = exc
            continue
        if isinstance(payload.get("result"), dict):
            return payload["result"]
        error = SkillError(str(payload.get("error") or payload.get("esummaryresult") or "no result"))  # e.g. a rate-limit message
    raise error


async def clinvar_missense(http: httpx.AsyncClient, gene: str, budget: float = CLINVAR_BUDGET) -> Tuple[List[Dict[str, Any]], Dict[str, Any]]:
    """ClinVar missense variants of the gene (change, classification, review stars) and how many records were read.

    The search is kept on NCBI's history server and the summaries are paged from it, so no list of ids
    travels in the URL. A page that keeps failing is skipped and the rest still load; `info` says how many
    of the records came through, so a partial plot is labelled as such instead of silently thinning out.
    """
    found = (await eutil(http, "esearch", db="clinvar", term=f'{gene}[gene] AND "missense variant"[molecular consequence]',
                         usehistory="y", retmax=0, retmode="json")).json().get("esearchresult", {})
    total = int(found.get("count") or 0)
    history = {"WebEnv": found.get("webenv", ""), "query_key": found.get("querykey", "")}
    if total and not history["WebEnv"]:
        raise SkillError("ClinVar search returned no history")
    wanted = min(total, MAX_CLINVAR)
    info = {"total": total, "wanted": wanted, "read": 0, "failed_pages": 0, "out_of_time": False}
    out: List[Dict[str, Any]] = []
    pause = 0.0 if settings.get_secret("NCBI_API_KEY") else 0.35  # NCBI allows 3 requests/s without a key
    deadline = asyncio.get_running_loop().time() + budget
    for start in range(0, wanted, BATCH):
        if asyncio.get_running_loop().time() > deadline:
            info["out_of_time"] = True
            break
        if start:
            await asyncio.sleep(pause)
        try:
            result = await _summary_page(http, history, start)
        except Exception:
            info["failed_pages"] += 1
            continue
        uids = result.get("uids", [])
        info["read"] += len(uids)
        for uid in uids:
            doc = result.get(uid, {})
            genes = {g.get("symbol") for g in doc.get("genes", [])}
            change = protein_change(doc.get("title", ""))
            if not change or (genes and gene not in genes):
                continue
            germline = doc.get("germline_classification") or doc.get("clinical_significance") or {}
            out.append({"id": doc.get("accession") or uid, "ref": change[0], "pos": change[1], "alt": change[2],
                        "classification": germline.get("description") or "not provided",
                        "stars": review_stars(germline.get("review_status")), "group": clinvar_group(germline.get("description"))})
    if wanted and not info["read"]:
        raise SkillError(f"none of the {wanted} ClinVar records could be read")
    return out, info


def clinvar_gap(info: Dict[str, Any]) -> Optional[str]:
    """A note when not every ClinVar missense record made it into the plot, with the reason."""
    if not info or info["read"] >= info["total"]:
        return None
    why = []
    if info["total"] > info["wanted"]:
        why.append(f"capped at {info['wanted']:,}")
    if info["failed_pages"]:
        why.append(f"{info['failed_pages']} page(s) of {BATCH} failed at NCBI")
    if info["out_of_time"]:
        why.append("time ran out")
    return f"ClinVar incomplete: {info['read']:,} of {info['total']:,} missense records loaded ({', '.join(why) or 'NCBI returned fewer'})"


async def gnomad_missense(http: httpx.AsyncClient, gene: str) -> List[Dict[str, Any]]:
    """gnomAD v4 missense variants of the gene on its canonical transcript, with allele frequency."""
    r = await http.post(GNOMAD_API, json={"query": GENE_QUERY, "variables": {"gene": gene}})
    r.raise_for_status()
    payload = r.json()
    g = (payload.get("data") or {}).get("gene")
    if not g:
        raise SkillError("; ".join(str(e.get("message")) for e in payload.get("errors", [])) or f"gnomAD has no gene {gene}")
    out = []
    for v in g.get("variants") or []:
        if v.get("consequence") != "missense_variant":
            continue
        change = protein_change(v.get("hgvsp") or "")
        if not change:
            continue
        ac = sum((v.get(p) or {}).get("ac") or 0 for p in ("exome", "genome"))
        an = sum((v.get(p) or {}).get("an") or 0 for p in ("exome", "genome"))
        if not an or not ac:
            continue
        out.append({"id": v["variant_id"], "ref": change[0], "pos": change[1], "alt": change[2], "af": ac / an, "ac": ac})
    return out


def _label(v: Dict[str, Any]) -> str:
    return f"p.{NAMES[v['ref']]}{v['pos']}{NAMES[v['alt']]}"


class MissenseLandscape(Skill):
    name = "missense_landscape"
    description = (
        "Show ClinVar and gnomAD missense variants along this protein as a lollipop plot and count those near "
        "this residue: pathogenic missense at the same residue (PM5) or with the same amino-acid change (PS1), "
        "pathogenic and benign missense within 10 residues (PM1 hotspot context), and common gnomAD missense nearby."
    )
    toolbox = True
    applies_to = ["protein"]
    needs = ["ensembl_vep"]
    timeout = 300.0

    async def run(self, ctx: CaseContext, http: httpx.AsyncClient, **args: Any) -> SkillResult:
        gene = ctx.annotations.get("gene")
        if not gene:
            raise SkillError("no gene for this variant")
        ref, pos, alt = parse_change(ctx.annotations)
        label = f"p.{NAMES[ref]}{pos}{NAMES[alt]}"
        notes: List[str] = []

        clinvar, gnomad, mapping = await asyncio.gather(clinvar_missense(http, gene), gnomad_missense(http, gene),
                                                        canonical_position(ctx, http, ref, pos), return_exceptions=True)
        # ClinVar, gnomAD and UniProt number residues along the canonical protein (MANE Select); this transcript
        # may be another isoform, numbered differently.
        entry = None
        if isinstance(mapping, BaseException):
            if isinstance(mapping, SkillError) and ctx.annotations.get("mane"):  # not on MANE Select
                notes.append(f"{mapping}; the plot is numbered along the canonical protein, so this residue is not marked reliably")
            try:
                entry = await self._uniprot(http, ctx.annotations.get("uniprot"))
            except httpx.HTTPError:
                entry = None
        else:
            entry = mapping["entry"]
            if mapping["note"]:
                notes.append(mapping["note"] + ", as ClinVar, gnomAD and UniProt number it")
                pos = mapping["position"]
        if isinstance(clinvar, Exception):
            notes.append(f"ClinVar unavailable ({clinvar.__class__.__name__}: {clinvar})")
            clinvar, clinvar_info = [], None
        else:
            clinvar, clinvar_info = clinvar
            gap = clinvar_gap(clinvar_info)
            if gap:
                notes.append(gap)
        if isinstance(gnomad, Exception):
            notes.append(f"gnomAD unavailable ({gnomad.__class__.__name__}: {gnomad})")
            gnomad = []
        if not clinvar and not gnomad:
            raise SkillError("; ".join(notes) or f"no missense variants found for {gene}")

        # Variants on a different residue than ours at this position come from another transcript; leave them out.
        clinvar = [v for v in clinvar if v["pos"] != pos or v["ref"] == ref]
        gnomad = [v for v in gnomad if v["pos"] != pos or v["ref"] == ref]

        plp = [v for v in clinvar if v["group"] == "plp"]
        blb = [v for v in clinvar if v["group"] == "blb"]
        same_change = [v for v in plp if v["pos"] == pos and v["alt"] == alt]
        same_residue = [v for v in plp if v["pos"] == pos and v["alt"] != alt]
        plp_near = [v for v in plp if 0 < abs(v["pos"] - pos) <= NEAR]
        blb_near = [v for v in blb if abs(v["pos"] - pos) <= NEAR]
        gnomad_near = [v for v in gnomad if abs(v["pos"] - pos) <= NEAR]
        common_near = [v for v in gnomad_near if v["af"] >= 1e-4]

        length = len(((entry or {}).get("sequence") or {}).get("value", "")) or max(
            [v["pos"] for v in clinvar + gnomad] + [pos]) + 10
        domains, colours = [], {}
        for f in parse_features(entry) if entry else []:
            if f["type"] in STRUCTURE_REGIONS:
                name = f["description"] or f["type"]
                colours.setdefault(name, REGION_COLOURS[len(colours) % len(REGION_COLOURS)])
                domains.append({"start": f["start"], "end": f["end"], "name": name, "color": colours[name]})

        series = []
        for key, name, colour, visible in GROUPS:
            points = [{"pos": v["pos"], "height": v["stars"] + 1,
                       "label": f"{_label(v)} {v['classification']} ({'★' * v['stars'] or 'no stars'}) {v['id']}"}
                      for v in clinvar if v["group"] == key]
            if points:
                series.append({"name": f"{name} ({len(points)})", "color": colour, "side": "up", "visible": visible, "points": points})
        if gnomad:
            series.append({"name": f"gnomAD v4 missense ({len(gnomad)})", "color": "#2563eb", "side": "down", "visible": True,
                           "points": [{"pos": v["pos"], "height": max(0.5, 7 + math.log10(v["af"])),
                                       "label": f"{_label(v)} AF {v['af']:.2g} (AC {v['ac']})"} for v in gnomad]})
        views = [View(kind="lollipop", title=f"Missense variants in {gene}",
                      caption=f"ClinVar above the axis (height = review stars + 1), gnomAD v4 below (longer = more common); "
                              f"{label} marked. Legend entries toggle a group; uncertain ClinVar variants start hidden."
                              + "".join(f" {n}." for n in notes),
                      data={"length": length, "mark": pos, "domains": domains, "series": series,
                            "y_labels": {"up": "ClinVar stars + 1", "down": "gnomAD AF"}})]

        rows = [
            ["Same amino-acid change, ClinVar P/LP (PS1 context)", len(same_change), ", ".join(v["id"] for v in same_change[:5])],
            ["Other missense at this residue, ClinVar P/LP (PM5 context)", len(same_residue),
             ", ".join(f"{_label(v)} {v['id']}" for v in same_residue[:5])],
            [f"ClinVar P/LP missense within {NEAR} residues", len(plp_near),
             ", ".join(sorted({_label(v) for v in plp_near}, key=lambda s: int(re.sub(r"\D", "", s)))[:8])],
            [f"ClinVar B/LB missense within {NEAR} residues", len(blb_near), ", ".join(sorted({_label(v) for v in blb_near})[:8])],
            [f"gnomAD missense within {NEAR} residues (AF >= 1e-4)", f"{len(gnomad_near)} ({len(common_near)})",
             ", ".join(f"{_label(v)} {v['af']:.1g}" for v in sorted(common_near, key=lambda v: -v["af"])[:5])],
        ]
        views.append(View(kind="table", title=f"Around {label}", caption="P/LP pathogenic or likely pathogenic, B/LB benign or likely benign.",
                          data={"columns": ["Count", "n", "Examples"], "rows": rows}))

        parts = [f"{gene}: {len(plp)} pathogenic/likely pathogenic and {len(blb)} benign/likely benign missense in ClinVar, "
                 f"{len(gnomad)} missense in gnomAD v4"]
        if same_change:
            parts.append(f"the same change {label} is already P/LP in ClinVar ({', '.join(v['id'] for v in same_change[:3])})")
        if same_residue:
            parts.append(f"{len(same_residue)} other P/LP missense at residue {pos} ({', '.join(_label(v) for v in same_residue[:3])})")
        parts.append(f"{len(plp_near)} P/LP and {len(blb_near)} B/LB missense within {NEAR} residues, "
                     f"{len(common_near)} gnomAD missense there with AF >= 1e-4")
        summary = "; ".join(parts + notes) + "."

        scores = [
            Score(tool="Missense landscape", name="P/LP at same residue, other change", value=len(same_residue),
                  display=str(len(same_residue)), direction="pathogenic" if same_residue else None, acmg="PM5",
                  threshold="another pathogenic missense at the same residue supports PM5 (check its review status)"),
            Score(tool="Missense landscape", name=f"P/LP vs B/LB missense within {NEAR} residues", value=len(plp_near),
                  display=f"{len(plp_near)} vs {len(blb_near)}",
                  direction="pathogenic" if len(plp_near) >= 4 and not blb_near else None, acmg="PM1 (context)",
                  threshold="a hotspot with several pathogenic and no benign missense supports PM1 (ClinGen: gene-specific)"),
        ]
        if same_change:
            scores.insert(0, Score(tool="Missense landscape", name="same amino-acid change P/LP", value=len(same_change),
                                   display=str(len(same_change)), direction="pathogenic", acmg="PS1",
                                   threshold="same amino-acid change already pathogenic supports PS1 if the nucleotide change differs"))
        data = {"gene": gene, "clinvar_counts": {"plp": len(plp), "blb": len(blb), "other": len(clinvar) - len(plp) - len(blb)},
                "clinvar_records": clinvar_info, "gnomad_missense": len(gnomad), "same_change": same_change, "same_residue": same_residue,
                "plp_near": plp_near, "blb_near": blb_near, "common_gnomad_near": common_near}
        links = [f"https://www.ncbi.nlm.nih.gov/clinvar/?term={gene}%5Bgene%5D",
                 f"https://gnomad.broadinstitute.org/gene/{gene}?dataset=gnomad_r4"]
        return self.ok(self.evidence(summary, data, links, scores, views))

    @staticmethod
    async def _uniprot(http: httpx.AsyncClient, acc: Optional[str]) -> Optional[Dict[str, Any]]:
        if not acc:
            return None
        r = await http.get(UNIPROT_JSON.format(acc=acc), headers={"Accept": "application/json"})
        return r.json() if r.status_code == 200 else None
