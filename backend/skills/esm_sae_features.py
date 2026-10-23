"""What the ESM C model "sees" at the residue, and what the mutation changes.

Runs the wildtype and mutant protein through ESM C 6B on the Biohub Platform
with its sparse autoencoder (SAE, layer 60, 16,384 features, top 64 per
residue). SAE features are directions in the model's internal representation
that tend to mean one thing: a motif, a binding site, a secondary-structure
element, a protein family. Biohub's feature descriptions are generated
automatically from activations across millions of proteins, so they are
hypotheses, not annotations.

Reports the features active at the residue in wildtype and mutant (which are
lost, gained or weakened), and how far along the sequence the change in
representation reaches. Context only, not ACMG evidence.
"""

import asyncio
from typing import Any, Dict, List

import httpx

from . import biohub
from .base import CaseContext, Skill, SkillError, SkillResult, View
from .esm_variant_score import window
from .protein_change import NAMES, check_residue, parse_change, protein_sequence, sequence_note

TOP = 12  # features in the table
SPREAD = 30  # residues either side in the charts
ACTIVE = 0.01


def compare(wt: Any, mut: Any, p: int) -> List[Dict[str, Any]]:
    """Features active at residue index `p` (0-based) in either array, strongest first."""
    import numpy as np

    a, b = wt[p], mut[p]
    idx = np.where((a > ACTIVE) | (b > ACTIVE))[0]
    rows = [{"feature": int(i), "wildtype": float(a[i]), "mutant": float(b[i]), "change": float(b[i] - a[i])} for i in idx]
    return sorted(rows, key=lambda r: -max(r["wildtype"], r["mutant"]))


def status(row: Dict[str, Any]) -> str:
    if row["wildtype"] > ACTIVE and row["mutant"] <= ACTIVE:
        return "lost"
    if row["mutant"] > ACTIVE and row["wildtype"] <= ACTIVE:
        return "gained"
    if abs(row["change"]) >= 0.5 * max(row["wildtype"], row["mutant"]):
        return "weaker" if row["change"] < 0 else "stronger"
    return "kept"


async def describe(http: httpx.AsyncClient, features: List[int]) -> Dict[int, str]:
    async def one(i: int) -> str:
        try:
            r = await http.get(biohub.FEATURE_API.format(idx=i), headers={"Authorization": f"Bearer {biohub.token()}"})
            r.raise_for_status()
            return r.json().get("description") or ""
        except (httpx.HTTPError, ValueError):
            return ""

    return dict(zip(features, await asyncio.gather(*(one(i) for i in features))))


class EsmSaeFeatures(Skill):
    name = "esm_sae_features"
    description = (
        "Interpret the residue with the ESM C 6B sparse autoencoder (Biohub Platform): which model features (motifs, "
        "sites, structure, family signals) are active at the residue in wildtype and mutant, which the change "
        "removes or adds, and how far the change in representation spreads. Context only, not ACMG evidence."
    )
    required_secrets = [biohub.SECRET]
    required_packages = biohub.PACKAGES
    toolbox = True
    applies_to = ["missense"]
    needs = ["ensembl_vep"]
    timeout = 300.0

    async def run(self, ctx: CaseContext, http: httpx.AsyncClient, **args: Any) -> SkillResult:
        import numpy as np

        ref, pos, alt = parse_change(ctx.annotations)
        if ref == alt:
            raise SkillError("synonymous change; the sequence does not change")
        seq = await protein_sequence(ctx, http)
        check_residue(seq, ref, pos, ctx)
        wt_seq, p1 = window(seq, pos)
        offset = pos - p1  # residue number = index in window + 1 + offset
        mut_seq = wt_seq[: p1 - 1] + alt + wt_seq[p1:]
        wt, mut = await asyncio.to_thread(biohub.sae_features, [wt_seq, mut_seq])
        p = p1 - 1

        rows = compare(wt, mut, p)
        if not rows:
            raise SkillError("no SAE features are active at this residue")
        shown = rows[:TOP]
        changed = sorted((r for r in rows if status(r) != "kept"), key=lambda r: -abs(r["change"]))
        for r in changed[:4]:
            if r not in shown:
                shown.append(r)
        desc = await describe(http, [r["feature"] for r in shown])
        counts = {s: sum(1 for r in rows if status(r) == s) for s in ("lost", "gained", "weaker", "stronger")}
        label = f"p.{NAMES[ref]}{pos}{NAMES[alt]}"

        a, b = wt[p], mut[p]
        cosine = float(a @ b / (np.linalg.norm(a) * np.linalg.norm(b))) if a.any() and b.any() else 0.0
        lo, hi = max(0, p - SPREAD), min(len(wt_seq), p + SPREAD + 1)
        x = [i + 1 + offset for i in range(lo, hi)]
        dist = [float(np.abs(wt[i] - mut[i]).sum()) for i in range(lo, hi)]
        reach = [r for r, d in zip(x, dist) if d > 0.25 * max(dist)] if max(dist) > 0 else [pos]

        views = [View(kind="table", title=f"SAE features at {NAMES[ref]}{pos}",
                      caption="",
                      data={"columns": ["Feature", "Description", "Wildtype", "Mutant", "Effect"],
                            "rows": [[r["feature"], desc.get(r["feature"]) or "(no description)", round(r["wildtype"], 3),
                                      round(r["mutant"], 3), status(r)] for r in shown]}),
                 View(kind="chart", title="How much the representation changes along the protein",
                      caption=f"Sum of |mutant - wildtype| over all SAE features per residue, {SPREAD} residues either side; "
                              f"{label} marked.",
                      data={"x_label": "residue", "y_label": "feature change",
                            "series": [{"name": "change", "x": x, "y": [round(d, 3) for d in dist]}], "mark_x": pos})]
        if changed:
            top = changed[0]["feature"]
            views.append(View(kind="chart", title=f"Feature {top} along the sequence",
                              caption=f"The feature the change affects most at {pos}. " + (desc.get(top) or "No description.").rstrip(".") + ".",
                              data={"x_label": "residue", "y_label": "activation",
                                    "series": [{"name": "wildtype", "x": x, "y": [round(float(wt[i][top]), 3) for i in range(lo, hi)]},
                                               {"name": "mutant", "x": x, "y": [round(float(mut[i][top]), 3) for i in range(lo, hi)]}],
                                    "mark_x": pos}))

        summary = ("Each row is a pattern the protein model recognises at this residue. Lost or gained means the "
                   "change switches it off or on, weaker or stronger that it shifts; the description is a guess at "
                   "what the pattern tracks. Context only, not ACMG evidence." + sequence_note(ctx))
        data = {"features": [dict(r, status=status(r), description=desc.get(r["feature"])) for r in shown],
                "counts": counts, "cosine": cosine, "reach": [min(reach), max(reach)],
                "protein": ctx.annotations.get("protein_source")}
        return self.ok(self.evidence(summary, data, ["https://biohub.ai/esm/protein/about"], [], views))
