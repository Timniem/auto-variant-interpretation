"""AlphaGenome REF vs ALT tracks around the variant, for interactive plots.

Asks the AlphaGenome model (not the pre-computed Atlas) to predict RNA-seq
coverage and splice-site usage for the reference and the alternate sequence in
one tissue, keeps the tracks that change most, and returns them as a
`genome_tracks` view that the Toolbox draws with Plotly: one row per track,
REF grey and ALT red, a shared zoomable x-axis, the variant as a dashed line
and the Ensembl canonical transcripts underneath. The payload follows the
approach of molgenis/interAGt (backend/services.py build_track_payload and
frontend/src/trackFigure.ts). Needs alphagenome >= 0.9.0 and ALPHAGENOME_API_KEY.
"""

import asyncio
import math
import threading
from typing import Any, Dict, List

import httpx

import settings

from .base import CaseContext, Score, Skill, SkillError, SkillResult, View

TISSUES = {
    "UBERON:0013756": "Whole blood",
    "UBERON:0002107": "Liver",
    "UBERON:0000955": "Brain",
    "UBERON:0002084": "Heart left ventricle",
    "UBERON:0002048": "Lung",
    "UBERON:0000310": "Breast",
    "UBERON:0001157": "Transverse colon",
    "UBERON:0002113": "Kidney",
    "UBERON:0001134": "Skeletal muscle",
}
SEQUENCE_LENGTH = 2 ** 20  # 1 Mb context, the model's best setting
# (output type, attribute, label, plotted window in bp)
OUTPUTS = [("RNA_SEQ", "rna_seq", "RNA-seq coverage", 32_768), ("SPLICE_SITE_USAGE", "splice_site_usage", "Splice-site usage", 2_048)]
TOP_TRACKS = 3
MAX_POINTS = 4_000  # per track and allele, after binning
ENSEMBL_OVERLAP = "https://rest.ensembl.org/overlap/region/human/{chrom}:{start}-{end}"

_clients: Dict[str, Any] = {}
_clients_lock = threading.Lock()


def _client(api_key: str) -> Any:
    with _clients_lock:
        if api_key not in _clients:
            from alphagenome.models import dna_client

            _clients[api_key] = dna_client.create(api_key, timeout=20)
        return _clients[api_key]


def track_changes(ref: Any, alt: Any) -> List[Dict[str, Any]]:
    """Per track: largest |ALT - REF| and the log2 fold change of the summed signal, biggest first."""
    import numpy as np

    diff = np.abs(alt.values - ref.values).max(axis=0)
    sum_ref, sum_alt = ref.values.sum(axis=0), alt.values.sum(axis=0)
    rows = []
    for i, (name, strand) in enumerate(zip(ref.metadata["name"], ref.metadata["strand"])):
        lfc = math.log2((float(sum_alt[i]) + 1e-3) / (float(sum_ref[i]) + 1e-3))
        rows.append({"index": i, "track": str(name), "strand": str(strand), "max_abs_change": float(diff[i]),
                     "sum_ref": float(sum_ref[i]), "sum_alt": float(sum_alt[i]), "log2_fold_change": lfc})
    return sorted(rows, key=lambda r: r["max_abs_change"], reverse=True)


def binned(values: Any, size: int) -> List[float]:
    """Mean per bin of `size` positions, rounded so the JSON stays small."""
    import numpy as np

    if size > 1:
        n = len(values) // size * size
        values = values[:n].reshape(-1, size).mean(axis=1)
    return [round(float(v), 4) for v in np.asarray(values)]


def track_payload(label: str, ref: Any, alt: Any, index: int) -> Dict[str, Any]:
    """One plotted row: REF and ALT values with the 1-based genomic start of the first bin and the bin size."""
    meta = ref.metadata.iloc[index]
    width = ref.values.shape[0] * ref.resolution
    size = max(1, math.ceil(ref.values.shape[0] / MAX_POINTS))
    parts = [label, str(meta.get("name", "")), str(meta.get("biosample_name", "") or ""), f"strand {meta.get('strand', '.')}"]
    return {"label": " | ".join(p for p in parts if p and p not in ("None", "nan")),
            "x0": int(ref.interval.start) + 1 if ref.interval is not None else 1,
            "step": size * ref.resolution, "width": width,
            "ref": binned(ref.values[:, index], size), "alt": binned(alt.values[:, index], size)}


def parse_transcripts(features: List[Dict[str, Any]], canonical_only: bool = True) -> List[Dict[str, Any]]:
    """Ensembl overlap features (transcript, exon, cds) to [{id, name, strand, exons, cds}]."""
    txs = {f["id"]: {"id": f["id"], "name": f.get("external_name") or f["id"], "strand": "+" if f.get("strand", 1) > 0 else "-",
                     "biotype": f.get("biotype"), "canonical": bool(f.get("is_canonical")), "exons": [], "cds": []}
           for f in features if f.get("feature_type") == "transcript"}
    for f in features:
        tx = txs.get(f.get("Parent"))
        if tx is not None and f.get("feature_type") in ("exon", "cds"):
            tx["exons" if f["feature_type"] == "exon" else "cds"].append({"start": int(f["start"]), "end": int(f["end"])})
    out = [t for t in txs.values() if t["exons"] and (t["canonical"] or not canonical_only)]
    for t in out:
        t["exons"].sort(key=lambda e: e["start"])
        t["cds"].sort(key=lambda e: e["start"])
    return sorted(out, key=lambda t: t["exons"][0]["start"])


async def transcripts_in(http: httpx.AsyncClient, chrom: str, start: int, end: int) -> List[Dict[str, Any]]:
    """Canonical transcripts overlapping the window (Ensembl REST); empty when Ensembl is unreachable."""
    try:
        r = await http.get(ENSEMBL_OVERLAP.format(chrom=chrom.removeprefix("chr"), start=start, end=end),
                           params=[("feature", "transcript"), ("feature", "exon"), ("feature", "cds")],
                           headers={"Accept": "application/json"})
        r.raise_for_status()
        return parse_transcripts(r.json())
    except (httpx.HTTPError, ValueError, KeyError):
        return []


class AlphaGenomePlots(Skill):
    name = "alphagenome_plots"
    description = (
        "Predict with AlphaGenome how this variant changes RNA-seq coverage and splice-site usage in one tissue "
        "(reference vs alternate sequence, 1 Mb context) and plot the most affected tracks. Use to see a "
        "regulatory or splicing effect; not calibrated for ACMG."
    )
    parameters = {
        "type": "object",
        "properties": {"ontology_term": {"type": "string", "enum": list(TISSUES),
                                         "description": "Tissue (UBERON term): " + ", ".join(f"{k} {v}" for k, v in TISSUES.items())}},
        "additionalProperties": False,
    }
    labels = TISSUES
    required_secrets = ["ALPHAGENOME_API_KEY"]
    required_packages = {"alphagenome.models.dna_client": "alphagenome>=0.9.0"}
    toolbox = True
    timeout = 240.0

    async def run(self, ctx: CaseContext, http: httpx.AsyncClient, **args: Any) -> SkillResult:
        v = ctx.variant
        if v.build != "GRCh38":
            raise SkillError("AlphaGenome predictions here use GRCh38 coordinates")
        term = args.get("ontology_term") or "UBERON:0013756"
        if term not in TISSUES:
            raise SkillError(f"unknown tissue {term}; choose one of {', '.join(TISSUES)}")
        api_key = settings.get_secret("ALPHAGENOME_API_KEY")
        panels = await asyncio.to_thread(self._predict, api_key, v.ucsc_chrom, v.pos, v.ref, v.alt, term)
        if not panels:
            raise SkillError(f"AlphaGenome returned no tracks for {TISSUES[term]}")

        widest = max(p["window"][1] - p["window"][0] for p in panels)
        transcripts = await transcripts_in(http, v.chrom, max(1, v.pos - widest // 2), v.pos + widest // 2)
        variant_info = {"position": v.pos, "label": f"{v.ucsc_chrom}:{v.pos}:{v.ref}>{v.alt}"}

        views: List[View] = []
        summary_parts, scores, data = [], [], {"tissue": TISSUES[term], "ontology_term": term}
        for p in panels:
            label, rows, (start, end) = p["label"], p["rows"], p["window"]
            data[label] = rows[:10]
            span = f"{(end - start) // 1000} kb" if end - start >= 1000 else f"{end - start} bp"
            if p["tracks"]:
                shown = [t for t in transcripts if t["exons"][-1]["end"] >= start and t["exons"][0]["start"] <= end]
                which = "the track that changes most" if len(p["tracks"]) == 1 else f"the {len(p['tracks'])} tracks that change most"
                views.append(View(kind="genome_tracks", title=f"{label} ({TISSUES[term]})",
                                  caption=f"REF grey, ALT red for {which} within {span} of the variant. "
                                          "Drag to zoom, double-click to reset; legend entries toggle REF and ALT.",
                                  data={"interval": {"chromosome": v.ucsc_chrom, "start": start, "end": end},
                                        "variant": variant_info, "tracks": p["tracks"], "transcripts": shown}))
            views.append(View(kind="table", title=f"{label}: most affected tracks",
                              caption=None if p["tracks"] else f"No {label.lower()} track changes within {span} of the variant.",
                              data={"columns": ["Track", "Strand", "Max |ALT-REF|", "log2 fold change"],
                                    "rows": [[r["track"], r["strand"], round(r["max_abs_change"], 4), round(r["log2_fold_change"], 3)]
                                             for r in rows[:10]]}))
            if rows and rows[0]["max_abs_change"] == 0:
                summary_parts.append(f"{label}: no predicted change")
            elif rows:
                top = rows[0]
                summary_parts.append(f"{label}: largest change in {top['track']} ({top['strand']}), max |ALT-REF| "
                                     f"{top['max_abs_change']:.3g}, log2 fold change {top['log2_fold_change']:+.2f}")
                scores.append(Score(tool="AlphaGenome", name=f"{label} max |ALT-REF|", value=round(top["max_abs_change"], 4),
                                    display=f"{top['max_abs_change']:.3g} ({top['track']})",
                                    threshold=f"predicted in {TISSUES[term]}; not calibrated for ACMG"))
        summary = f"AlphaGenome in {TISSUES[term]}: " + "; ".join(summary_parts) + "."
        return self.ok(self.evidence(summary, data, ["https://www.alphagenomedocs.com"], scores, views))

    @staticmethod
    def _predict(api_key: str, chrom: str, pos: int, ref: str, alt: str, term: str) -> List[Dict[str, Any]]:
        from alphagenome.data import genome
        from alphagenome.models import dna_client

        variant = genome.Variant(chromosome=chrom, position=pos, reference_bases=ref, alternate_bases=alt)
        interval = genome.Interval(chrom, pos - 1, pos).resize(SEQUENCE_LENGTH)
        if interval.start < 0:
            interval = genome.Interval(chrom, 0, SEQUENCE_LENGTH)
        try:
            outputs = _client(api_key).predict_variant(
                interval=interval, variant=variant, ontology_terms=[term],
                requested_outputs=[getattr(dna_client.OutputType, o) for o, *_ in OUTPUTS])
        except PermissionError as exc:
            raise SkillError(f"AlphaGenome rejected the API key: {exc}") from exc
        except (ValueError, TimeoutError) as exc:
            raise SkillError(f"AlphaGenome: {exc}") from exc

        panels = []
        for _, attr, label, width in OUTPUTS:
            ref_td, alt_td = getattr(outputs.reference, attr, None), getattr(outputs.alternate, attr, None)
            if ref_td is None or alt_td is None or not ref_td.num_tracks:
                continue
            window = genome.Interval(chrom, pos - 1, pos).resize(width)
            if ref_td.interval is not None and ref_td.interval.contains(window):
                ref_td, alt_td = ref_td.slice_by_interval(window, match_resolution=True), alt_td.slice_by_interval(window, match_resolution=True)
            rows = track_changes(ref_td, alt_td)
            changed = [r["index"] for r in rows[:TOP_TRACKS] if r["max_abs_change"] > 0]
            start = int(ref_td.interval.start) + 1 if ref_td.interval is not None else pos - width // 2
            panels.append({"label": label, "rows": rows, "window": (start, start + ref_td.values.shape[0] * ref_td.resolution - 1),
                           "tracks": [track_payload(label, ref_td, alt_td, i) for i in changed]})
        return panels
