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


def _plugins_note(status: int) -> str:
    return (f"Ensembl VEP failed with its predictor plugins (HTTP {status}), so CADD, REVEL, SpliceAI and "
            "AlphaMissense are missing this time; rerun the tool to try again")


TRANSCRIPT_BASIS = {"mane_select": "MANE Select", "canonical": "Ensembl canonical"}


def _pick_transcript(consequences: List[Dict[str, Any]]) -> Dict[str, Any]:
    """MANE Select first, then Ensembl canonical, then the first protein-coding one.
    The returned dict carries why it was picked under "_basis"."""
    for key in ("mane_select", "canonical"):
        for tc in consequences:
            if tc.get(key):
                return {**tc, "_basis": TRANSCRIPT_BASIS[key]}
    coding = [tc for tc in consequences if tc.get("biotype") == "protein_coding"]
    picked = (coding or consequences or [{}])[0]
    return {**picked, "_basis": "first protein-coding transcript" if coding else ("first transcript" if picked else None)}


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
        "Annotate the variant with Ensembl VEP: gene symbol, MANE/canonical transcript, "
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
        body = {"variants": [vep_input(v)], **request_body()}
        headers = {"Content-Type": "application/json", "Accept": "application/json"}
        response, plugins_note = None, None
        if v.build == "GRCh38":
            response = await http.post(url, json={**body, **PLUGINS}, headers=headers)
            if response.status_code in SERVER_ERRORS:
                await asyncio.sleep(PLUGIN_RETRY_PAUSE)
                response = await http.post(url, json={**body, **PLUGINS}, headers=headers)
            if response.status_code == 400 or response.status_code in SERVER_ERRORS:
                if response.status_code != 400:
                    plugins_note = _plugins_note(response.status_code)
                response = None
        if response is None:
            response = await http.post(url, json=body, headers=headers)
        response.raise_for_status()
        return self._result(ctx, response.json(), plugins_note)

    def _result(self, ctx: CaseContext, results: List[Dict[str, Any]], plugins_note: Optional[str]) -> SkillResult:
        v = ctx.variant
        if not results:
            raise SkillError("VEP returned no annotation")
        r = results[0]
        tc = _pick_transcript(r.get("transcript_consequences", []))
        rsids = [c["id"] for c in r.get("colocated_variants", []) if str(c.get("id", "")).startswith("rs")]

        data = {
            "gene": tc.get("gene_symbol"),
            "gene_id": tc.get("gene_id"),
            "transcript": tc.get("transcript_id"),
            "mane_select": tc.get("mane_select"),  # the matching RefSeq (NM_) transcript
            "transcript_basis": tc.get("_basis"),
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
            "hgnc_id": tc.get("hgnc_id"),
            "strand": tc.get("strand"),
            "cds_start": tc.get("cds_start"),
            "cds_end": tc.get("cds_end"),
            "protein_end": tc.get("protein_end"),
        }
        ctx.annotations.update({k: data[k] for k in ("gene", "gene_id", "hgvsc", "hgvsp", "rsids", "transcript", "mane_select",
                                                     "transcript_basis", "protein_id",
                                                     "protein_start", "amino_acids", "uniprot", "hgnc_id", "consequence",
                                                     "exon", "intron", "strand", "cds_start", "cds_end",
                                                     "protein_end") if data[k]})

        hgvs = ", ".join(x.split(":", 1)[-1] for x in (data["hgvsc"], data["hgvsp"]) if x)
        parts = [f"{data['gene'] or 'intergenic'}", hgvs, ", ".join(data["consequence"]), f"impact {data['impact']}"]
        if data["sift"] or data["polyphen"]:
            parts.append(f"SIFT {data['sift']}, PolyPhen {data['polyphen']}")
        if rsids:
            parts.append("known as " + ", ".join(rsids[:3]))
        summary = "; ".join(p for p in parts if p and p != "impact None")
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
            direction = {"likely_pathogenic": "pathogenic", "likely_benign": "benign"}.get(str(am_class), "neutral")
            scores.append(Score(tool="AlphaMissense", name="pathogenicity", value=am_score,
                                display=f"{am_score:.3f} ({str(am_class).replace('_', ' ') or 'no class'})",
                                direction=direction, acmg="PP3/BP4",
                                threshold="> 0.564 likely pathogenic, < 0.34 likely benign (DeepMind)"))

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
