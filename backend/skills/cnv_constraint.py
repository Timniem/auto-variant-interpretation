"""Haploinsufficiency predictors for the genes a deletion removes (CNV criterion 2H).

Riggs et al. 2020 give 2H (+0.15) when two or more haploinsufficiency predictors
suggest that at least one gene wholly inside the deletion is haploinsufficient.
The two predictors used here are gnomAD's pLI and LOEUF, with the same thresholds
as the gene context skill.
"""

from typing import Any, Dict, List

import httpx

from normalization.sv import is_cnv

from .base import CaseContext, Skill, SkillError, SkillResult, View
from .gene_context import GNOMAD_API, LOEUF_CONSTRAINED, PLI_INTOLERANT

BATCH = 25
MAX_GENES = 150


def _query(gene_ids: List[str], build: str) -> str:
    parts = [f'g{i}: gene(gene_id: "{gid}", reference_genome: {build}) {{ symbol gnomad_constraint {{ pli oe_lof_upper }} }}'
             for i, gid in enumerate(gene_ids)]
    return "query {\n  " + "\n  ".join(parts) + "\n}"


def predicted_hi(row: Dict[str, Any]) -> bool:
    pli, loeuf = row.get("pli"), row.get("loeuf")
    return pli is not None and loeuf is not None and pli >= PLI_INTOLERANT and loeuf < LOEUF_CONSTRAINED


class CnvConstraint(Skill):
    name = "cnv_constraint"
    source_name = "gnomAD constraint"
    description = (
        "gnomAD loss-of-function constraint (pLI, LOEUF) for the protein-coding genes a deletion removes entirely, "
        "flagging genes both predictors call haploinsufficient."
    )
    applies_to = ["cnv"]
    needs = ["cnv_genes"]
    prefetchable = True
    timeout = 90.0

    async def run(self, ctx: CaseContext, http: httpx.AsyncClient, **args: Any) -> SkillResult:
        v = ctx.variant
        if not is_cnv(v):
            raise SkillError("only for CNVs")
        genes = [g for g in ctx.annotations.get("cnv_genes") or []
                 if g["biotype"] == "protein_coding" and g["overlap"] == "contained"][:MAX_GENES]
        if not genes:
            return self.ok(self.evidence("No protein-coding gene lies wholly inside the CNV.", {"genes": [], "predicted_hi": []}))
        rows: List[Dict[str, Any]] = []
        for i in range(0, len(genes), BATCH):
            batch = genes[i:i + BATCH]
            r = await http.post(GNOMAD_API, json={"query": _query([g["gene_id"].split(".")[0] for g in batch], v.build)})
            r.raise_for_status()
            data = r.json().get("data") or {}
            for j, g in enumerate(batch):
                c = ((data.get(f"g{j}") or {}).get("gnomad_constraint")) or {}
                rows.append({"symbol": g["symbol"], "gene_id": g["gene_id"], "pli": c.get("pli"), "loeuf": c.get("oe_lof_upper")})
        flagged = [r for r in rows if predicted_hi(r)]
        text = (f"{len(flagged)} of {len(rows)} genes wholly inside the CNV are predicted haploinsufficient "
                f"(pLI ≥ {PLI_INTOLERANT} and LOEUF < {LOEUF_CONSTRAINED})"
                + (f": {', '.join(r['symbol'] for r in flagged[:15])}." if flagged else "."))
        table = View(kind="table", title="gnomAD constraint of genes inside the CNV",
                     data={"columns": ["Gene", "pLI", "LOEUF", "Predicted HI"],
                           "rows": [[r["symbol"], "–" if r["pli"] is None else f"{r['pli']:.2f}",
                                     "–" if r["loeuf"] is None else f"{r['loeuf']:.2f}", "yes" if predicted_hi(r) else ""]
                                    for r in rows]})
        return self.ok(self.evidence(text, {"genes": rows, "predicted_hi": [r["symbol"] for r in flagged]},
                                     ["https://gnomad.broadinstitute.org/"], views=[table]))
