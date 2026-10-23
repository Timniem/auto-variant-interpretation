"""Gene, transcript and consequence via the Ensembl VEP REST API."""

import asyncio
from typing import Any, Dict, List, Optional

import httpx

from .base import CaseContext, Score, Skill, SkillError, SkillResult
from ._versions import ensembl_release

VEP_URL = "https://rest.ensembl.org/vep/homo_sapiens/region"
# Predictor plugins the Ensembl REST VEP can add (GRCh38). If the server rejects
# them, the request is repeated without, so the basic annotation still works.
PLUGINS = {"CADD": 1, "REVEL": 1, "SpliceAI": 1, "AlphaMissense": 1}
GRCH37_VEP_URL = "https://grch37.rest.ensembl.org/vep/homo_sapiens/region"
# The plugins make VEP slow, and Ensembl answers 500 now and then when one of them times out on its side:
# such a request is tried once more after a pause, then without the plugins.
SERVER_ERRORS = {500, 502, 503, 504}
PLUGIN_RETRY_PAUSE = 3.0


def vep_input(v: Any) -> str:
    """The variant as a VEP default-format line; VEP echoes it back as "input"."""
    return f"{v.chrom} {v.pos} . {v.ref} {v.alt} . . ."


def request_body() -> Dict[str, Any]:
    return {"mane": 1, "canonical": 1, "hgvs": 1, "symbol": 1, "numbers": 1, "protein": 1, "uniprot": 1}


HEADERS = {"Content-Type": "application/json", "Accept": "application/json"}


def vep_body(variants: List[Any], plugins: bool = False) -> Dict[str, Any]:
    """The POST body for these variants. The skill and skills/_batch.py build it the same way, so a variant's
    answer from a batch can be cached under the very request the skill sends for it alone."""
    return {"variants": [vep_input(v) for v in variants], **request_body(), **(PLUGINS if plugins else {})}


def _plugins_note(status: int) -> str:
    return (f"Ensembl VEP failed with its predictor plugins (HTTP {status}), so CADD, REVEL, SpliceAI and "
            "AlphaMissense are missing this time; rerun the tool to try again")


# Sequence Ontology consequence terms, most severe first: VEP's own ranking
# (ensembl.org/info/genome/variation/prediction/predicted_data.html).
SEVERITY = [
    "transcript_ablation", "splice_acceptor_variant", "splice_donor_variant", "stop_gained", "frameshift_variant",
    "stop_lost", "start_lost", "transcript_amplification", "feature_elongation", "feature_truncation",
    "inframe_insertion", "inframe_deletion", "missense_variant", "protein_altering_variant",
    "splice_donor_5th_base_variant", "splice_region_variant", "splice_donor_region_variant",
    "splice_polypyrimidine_tract_variant", "incomplete_terminal_codon_variant", "start_retained_variant",
    "stop_retained_variant", "synonymous_variant", "coding_sequence_variant", "mature_miRNA_variant",
    "5_prime_UTR_variant", "3_prime_UTR_variant", "non_coding_transcript_exon_variant", "intron_variant",
    "NMD_transcript_variant", "non_coding_transcript_variant", "coding_transcript_variant", "upstream_gene_variant",
    "downstream_gene_variant", "TFBS_ablation", "TFBS_amplification", "TF_binding_site_variant",
    "regulatory_region_ablation", "regulatory_region_amplification", "regulatory_region_variant",
    "intergenic_variant", "sequence_variant",
]
_RANK = {term: i for i, term in enumerate(SEVERITY)}


def severity(tc: Dict[str, Any]) -> int:
    """The rank of the transcript's most severe consequence; lower is more severe."""
    return min((_RANK.get(t, len(SEVERITY)) for t in tc.get("consequence_terms") or []), default=len(SEVERITY))


def _tie_break(tc: Dict[str, Any]) -> int:
    """Among transcripts hit as hard: MANE Select, then MANE Plus Clinical, then Ensembl canonical."""
    return 0 if tc.get("mane_select") else 1 if tc.get("mane_plus_clinical") else 2 if tc.get("canonical") else 3


def _same(tid: Optional[str], tc: Dict[str, Any]) -> bool:
    return bool(tid) and (tc.get("transcript_id") or "").split(".")[0] == tid.split(".")[0]


def _pick_transcript(consequences: List[Dict[str, Any]], preferred: Optional[str] = None) -> Dict[str, Any]:
    """The transcript the interpretation is on: the one asked for (a rerun on another transcript), otherwise the
    protein-coding transcript where the variant has the most severe consequence, ties going to MANE Select, MANE
    Plus Clinical, then the canonical transcript. The returned dict carries why it was picked under "_basis"."""
    if preferred:
        chosen = next((tc for tc in consequences if _same(preferred, tc)), None)
        if chosen:
            return {**chosen, "_basis": "chosen for this run"}
    coding = [tc for tc in consequences if tc.get("biotype") == "protein_coding"]
    pool = coding or consequences
    if not pool:
        return {"_basis": None}
    picked = min(pool, key=lambda tc: (severity(tc), _tie_break(tc)))  # min keeps VEP's order among equals
    most = severity(picked)
    hit_as_hard = [tc for tc in pool if severity(tc) == most]
    term = SEVERITY[most] if most < len(SEVERITY) else "unknown consequence"
    where = "protein-coding transcript" if coding else "transcript"
    label = {0: "MANE Select", 1: "MANE Plus Clinical", 2: "Ensembl canonical"}.get(_tie_break(picked))
    if len(hit_as_hard) == 1:
        basis = f"highest impact ({term.replace('_', ' ')})" + (f", {label}" if label else "")
    else:
        basis = (f"highest impact ({term.replace('_', ' ')}); {label or 'first ' + where} "
                 f"among {len(hit_as_hard)} {where}s hit as hard")
    return {**picked, "_basis": basis}


def _mane_of(consequences: List[Dict[str, Any]]) -> Optional[Dict[str, Any]]:
    return next((tc for tc in consequences if tc.get("mane_select")), None)


def transcript_options(consequences: List[Dict[str, Any]]) -> List[Dict[str, Any]]:
    """Every transcript VEP reports for the variant, most severe first, for choosing another one to rerun on."""
    out = [{
        "transcript": tc.get("transcript_id"),
        "gene": tc.get("gene_symbol"),
        "biotype": tc.get("biotype"),
        "consequence": tc.get("consequence_terms") or [],
        "impact": tc.get("impact"),
        "hgvsc": tc.get("hgvsc"),
        "hgvsp": tc.get("hgvsp"),
        "refseq": tc.get("mane_select") or tc.get("mane_plus_clinical"),
        "mane_select": bool(tc.get("mane_select")),
        "mane_plus_clinical": bool(tc.get("mane_plus_clinical")),
        "canonical": bool(tc.get("canonical")),
    } for tc in consequences if tc.get("transcript_id")]
    order = {id(o): (o["biotype"] != "protein_coding", severity({"consequence_terms": o["consequence"]}),
                     _tie_break({"mane_select": o["mane_select"], "mane_plus_clinical": o["mane_plus_clinical"],
                                 "canonical": o["canonical"]})) for o in out}
    return sorted(out, key=lambda o: order[id(o)])


def _isoform(tc: Dict[str, Any]) -> Optional[str]:
    """The UniProt isoform this transcript's protein is ("Q03001-3"), when VEP knows it."""
    ids = tc.get("uniprot_isoform") or []
    ids = [ids] if isinstance(ids, str) else ids
    return ids[0].split(".")[0] if ids else None


def _uniprot(tc: Dict[str, Any]) -> Any:
    """Swiss-Prot accession without its version suffix ("P38398.264" -> "P38398")."""
    ids = tc.get("swissprot") or tc.get("uniprot_isoform") or []
    ids = [ids] if isinstance(ids, str) else ids
    return ids[0].split(".")[0].split("-")[0] if ids else None


class EnsemblVep(Skill):
    name = "ensembl_vep"
    source_name = "Ensembl VEP"
    source_version = None
    description = (
        "Annotate the variant with Ensembl VEP: gene symbol, the transcript where the variant has the highest impact "
        "(MANE Select on a tie), "
        "HGVS c. and p. notation, molecular consequence and impact, SIFT/PolyPhen where available, "
        "and known rsIDs. Use first when the gene or consequence is unknown."
    )
    prefetchable = True
    timeout = 120.0  # VEP with the predictor plugins can take a minute when Ensembl is busy

    async def data_version(self, ctx: CaseContext, http: httpx.AsyncClient) -> Optional[str]:
        return await ensembl_release(http, ctx.variant.build)

    async def run(self, ctx: CaseContext, http: httpx.AsyncClient, **args: Any) -> SkillResult:
        v = ctx.variant
        preloaded = ctx.preloaded.pop(self.name, None)  # asked for with the rest of the VCF (skills/_batch.py)
        if preloaded:
            status = preloaded.get("plugins_status")
            return self._result(ctx, [preloaded["row"]], _plugins_note(status) if status else None)
        url = GRCH37_VEP_URL if v.build == "GRCh37" else VEP_URL
        headers = HEADERS
        response, plugins_note = None, None
        if v.build == "GRCh38":
            response = await http.post(url, json=vep_body([v], plugins=True), headers=headers)
            if response.status_code in SERVER_ERRORS:
                await asyncio.sleep(PLUGIN_RETRY_PAUSE)
                response = await http.post(url, json=vep_body([v], plugins=True), headers=headers)
            if response.status_code == 400 or response.status_code in SERVER_ERRORS:
                if response.status_code != 400:
                    plugins_note = _plugins_note(response.status_code)
                response = None
        if response is None:
            response = await http.post(url, json=vep_body([v]), headers=headers)
        response.raise_for_status()
        return self._result(ctx, response.json(), plugins_note)

    def _result(self, ctx: CaseContext, results: List[Dict[str, Any]], plugins_note: Optional[str]) -> SkillResult:
        v = ctx.variant
        if not results:
            raise SkillError("VEP returned no annotation")
        r = results[0]
        consequences = r.get("transcript_consequences", [])
        tc = _pick_transcript(consequences, ctx.transcript)
        mane = _mane_of(consequences)
        rsids = [c["id"] for c in r.get("colocated_variants", []) if str(c.get("id", "")).startswith("rs")]

        data = {
            "gene": tc.get("gene_symbol"),
            "gene_id": tc.get("gene_id"),
            "transcript": tc.get("transcript_id"),
            "mane_select": tc.get("mane_select"),  # the matching RefSeq (NM_) transcript
            "mane_plus_clinical": tc.get("mane_plus_clinical"),
            "transcript_basis": tc.get("_basis"),
            # The MANE Select transcript when the interpretation is on another one, so it stays in view.
            "mane": {"transcript": mane.get("transcript_id"), "refseq": mane.get("mane_select"), "gene": mane.get("gene_symbol"),
                     "hgvsc": mane.get("hgvsc"), "hgvsp": mane.get("hgvsp"), "consequence": mane.get("consequence_terms") or [],
                     "impact": mane.get("impact")} if mane and not _same(mane.get("transcript_id"), tc) else None,
            "transcripts": transcript_options(consequences),
            "hgvsc": tc.get("hgvsc"),
            "hgvsp": tc.get("hgvsp"),
            "consequence": tc.get("consequence_terms") or [r.get("most_severe_consequence")],
            "impact": tc.get("impact"),
            "exon": tc.get("exon"),
            "intron": tc.get("intron"),
            "sift": tc.get("sift_prediction"),
            "polyphen": tc.get("polyphen_prediction"),
            "rsids": rsids,
            "protein_id": tc.get("protein_id"),
            "protein_start": tc.get("protein_start"),
            "amino_acids": tc.get("amino_acids"),
            "uniprot": _uniprot(tc),
            "uniprot_isoform": _isoform(tc),
            "hgnc_id": tc.get("hgnc_id"),
            "strand": tc.get("strand"),
            "cds_start": tc.get("cds_start"),
            "cds_end": tc.get("cds_end"),
            "protein_end": tc.get("protein_end"),
        }
        # A rerun replaces what an earlier transcript left behind (a protein sequence, a MANE note).
        for k in ("transcript", "transcript_basis", "hgvsc", "mane_select", "mane_plus_clinical", "mane", "protein_sequence", "protein_source", "protein_id", "uniprot", "uniprot_isoform", "protein_start",
                  "protein_end", "amino_acids", "hgvsp", "exon", "intron", "cds_start", "cds_end"):
            ctx.annotations.pop(k, None)
        ctx.annotations.update({k: data[k] for k in ("gene", "gene_id", "hgvsc", "hgvsp", "rsids", "transcript", "mane_select",
                                                     "mane_plus_clinical", "mane", "transcripts", "transcript_basis", "protein_id",
                                                     "protein_start", "amino_acids", "uniprot", "uniprot_isoform", "hgnc_id", "consequence",
                                                     "exon", "intron", "strand", "cds_start", "cds_end",
                                                     "protein_end") if data[k]})

        hgvs = ", ".join(x.split(":", 1)[-1] for x in (data["hgvsc"], data["hgvsp"]) if x)
        parts = [f"{data['gene'] or 'intergenic'}", hgvs, ", ".join(data["consequence"]), f"impact {data['impact']}"]
        if data["sift"] or data["polyphen"]:
            parts.append(f"SIFT {data['sift']}, PolyPhen {data['polyphen']}")
        if rsids:
            parts.append("known as " + ", ".join(rsids[:3]))
        summary = "; ".join(p for p in parts if p and p != "impact None")
        if data["transcript"]:
            summary += f". On {data['transcript']} ({data['transcript_basis']})"
            if data["mane"]:
                m = data["mane"]
                summary += (f"; MANE Select {m['transcript']} has " + ", ".join(m["consequence"] or ["no consequence"])
                            + (f" ({m['hgvsc'].split(':', 1)[-1]})" if m.get("hgvsc") else ""))
        if ctx.transcript and not _same(ctx.transcript, tc):
            summary += f". VEP reports no consequence on {ctx.transcript}, so the transcript was picked by impact instead"
        links = [f"https://www.ensembl.org/Homo_sapiens/Location/View?r={v.chrom}:{v.pos}"]
        scores = predictor_scores(tc)
        if scores:
            summary += ". Predictors: " + "; ".join(f"{sc.tool} {sc.display}" for sc in scores)
        if plugins_note:
            summary += ". " + plugins_note
            data["plugins_missing"] = True
        return self.ok(self.evidence(summary, data, links, scores))


# ---------------------------------------------------------------------------
# Predictor scores, read against published thresholds. The PP3/BP4 cut-offs for
# REVEL and CADD are the ClinGen calibrations (Pejaver et al. 2022, supporting
# level); SpliceAI follows ClinGen SVI splicing guidance (Walker et al. 2023).
# ---------------------------------------------------------------------------


def _get(d: Dict[str, Any], *names: str) -> Any:
    lowered = {k.lower(): val for k, val in d.items()}
    for name in names:
        if name.lower() in lowered and lowered[name.lower()] not in (None, ""):
            return lowered[name.lower()]
    return None


def _num(value: Any) -> Any:
    if isinstance(value, list):
        value = value[0] if value else None
    try:
        return float(value)
    except (TypeError, ValueError):
        return None


def _band(value: float, pathogenic_at: float, benign_at: float) -> str:
    if value >= pathogenic_at:
        return "pathogenic"
    if value <= benign_at:
        return "benign"
    return "neutral"


def predictor_scores(tc: Dict[str, Any]) -> List[Score]:
    scores: List[Score] = []

    revel = _num(_get(tc, "revel", "revel_score"))
    if revel is not None:
        scores.append(Score(tool="REVEL", name="missense score", value=revel, display=f"{revel:.3f}",
                            direction=_band(revel, 0.644, 0.290), acmg="PP3/BP4",
                            threshold=">= 0.644 PP3, <= 0.290 BP4 (ClinGen, supporting)"))

    cadd = _num(_get(tc, "cadd_phred", "cadd_PHRED"))
    if cadd is not None:
        scores.append(Score(tool="CADD", name="PHRED", value=cadd, display=f"{cadd:.1f}",
                            direction=_band(cadd, 25.3, 22.7), acmg="PP3/BP4",
                            threshold=">= 25.3 PP3, <= 22.7 BP4 (ClinGen, supporting)"))

    am = _get(tc, "alphamissense")
    if isinstance(am, list):
        am = am[0] if am else None
    if isinstance(am, dict):
        am_score = _num(_get(am, "am_pathogenicity"))
        am_class = _get(am, "am_class") or ""
        if am_score is not None:
            # Direction from the ClinGen calibration (Bergquist 2025), not DeepMind's classes: 0.564 does not
            # reach even supporting evidence. The DeepMind class is still shown with the score.
            direction = "pathogenic" if am_score >= 0.792 else "benign" if am_score <= 0.169 else "neutral"
            scores.append(Score(tool="AlphaMissense", name="pathogenicity", value=am_score,
                                display=f"{am_score:.3f} ({str(am_class).replace('_', ' ') or 'no class'})",
                                direction=direction, acmg="PP3/BP4",
                                threshold=">= 0.792 PP3, <= 0.169 BP4 (ClinGen, supporting); second opinion to REVEL"
                                + ("" if tc.get("canonical") else
                                   ". AlphaMissense's VEP scores are for one protein per gene (UniProt's canonical "
                                   "isoform), so on this non-canonical transcript the score may be the canonical protein's")))

    splice = _get(tc, "spliceai")
    if isinstance(splice, list):
        splice = splice[0] if splice else None
    if isinstance(splice, dict):
        deltas = {k: _num(_get(splice, k)) for k in ("DS_AG", "DS_AL", "DS_DG", "DS_DL")}
        deltas = {k: val for k, val in deltas.items() if val is not None}
        if deltas:
            top = max(deltas, key=deltas.get)
            scores.append(Score(tool="SpliceAI", name="max delta score", value=deltas[top], display=f"{deltas[top]:.2f} ({top})",
                                direction=_band(deltas[top], 0.2, 0.1), acmg="PP3/BP4",
                                threshold=">= 0.2 splice effect (PP3), <= 0.1 none (BP4) (ClinGen SVI)"))

    sift, sift_score = tc.get("sift_prediction"), _num(tc.get("sift_score"))
    if sift:
        scores.append(Score(tool="SIFT", name="prediction", value=sift_score if sift_score is not None else sift,
                            display=f"{sift.replace('_', ' ')}" + (f" ({sift_score:.2f})" if sift_score is not None else ""),
                            direction="pathogenic" if sift.startswith("deleterious") else "benign",
                            threshold="< 0.05 deleterious (not calibrated for ACMG)"))

    pp, pp_score = tc.get("polyphen_prediction"), _num(tc.get("polyphen_score"))
    if pp:
        scores.append(Score(tool="PolyPhen-2", name="prediction", value=pp_score if pp_score is not None else pp,
                            display=f"{pp.replace('_', ' ')}" + (f" ({pp_score:.2f})" if pp_score is not None else ""),
                            direction={"probably_damaging": "pathogenic", "possibly_damaging": "neutral"}.get(pp, "benign"),
                            threshold="> 0.908 probably damaging (not calibrated for ACMG)"))
    return scores
