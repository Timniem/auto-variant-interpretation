"""How surprised the ESM C protein language model is by the mutant residue.

Masks the residue in the protein sequence, asks ESM C (run on the Biohub
Platform, see biohub.py) for the probability of each amino acid there, and
reports the log-likelihood ratio LLR = log p(mutant) - log p(wildtype) (the
masked-marginal score of Meier et al. 2021). Strongly negative means ESM finds
the mutant residue unlikely in this context. Also shows the LLR of all 19
possible substitutions at the residue, so you can see whether the position
tolerates change at all.
"""

import asyncio
import math
from typing import Any

import httpx

from . import biohub
from .base import CaseContext, Score, Skill, SkillError, SkillResult, View
from .protein_change import NAMES, check_residue, parse_change, protein_sequence, sequence_note

MAX_RESIDUES = 2046  # ESM C context without the two special tokens
DAMAGING = -7.5  # ESM1b cut-off from Brandes et al. 2023 (Nat Genet); only a rough guide for ESM C


def window(seq: str, pos: int, size: int = MAX_RESIDUES) -> tuple:
    """A slice of at most `size` residues around `pos` (1-based), and pos within it (1-based)."""
    if len(seq) <= size:
        return seq, pos
    start = min(max(0, pos - 1 - size // 2), len(seq) - size)
    return seq[start:start + size], pos - start


class EsmVariantScore(Skill):
    name = "esm_variant_score"
    description = (
        "Score this missense change with the ESM C protein language model (Biohub Platform): the log-likelihood "
        "ratio of the mutant vs the wildtype residue at the masked position (more negative = less tolerated), and "
        "how all 19 substitutions at this residue compare. Zero-shot, not calibrated for ACMG on its own."
    )
    parameters = {
        "type": "object",
        "properties": {"model": {"type": "string", "enum": list(biohub.ESMC_MODELS),
                                 "description": "ESM C model: " + ", ".join(f"{k} ({v})" for k, v in biohub.ESMC_MODELS.items())}},
        "additionalProperties": False,
    }
    labels = biohub.ESMC_MODELS
    required_secrets = [biohub.SECRET]
    required_packages = biohub.PACKAGES
    toolbox = True
    applies_to = ["missense"]
    needs = ["ensembl_vep"]
    timeout = 300.0

    async def run(self, ctx: CaseContext, http: httpx.AsyncClient, **args: Any) -> SkillResult:
        ref, pos, alt = parse_change(ctx.annotations)
        if ref == alt:
            raise SkillError("synonymous change; nothing to score")
        model = args.get("model") or next(iter(biohub.ESMC_MODELS))
        if model not in biohub.ESMC_MODELS:
            raise SkillError(f"unknown model {model}; choose one of {', '.join(biohub.ESMC_MODELS)}")
        seq = await protein_sequence(ctx, http)
        check_residue(seq, ref, pos, ctx)
        sub, sub_pos = window(seq, pos)
        log_probs = await asyncio.to_thread(biohub.esmc_log_probs, model, sub, sub_pos)

        ranked = biohub.ranked_llr(log_probs, ref)
        llr = dict(ranked)
        rank = [aa for aa, _ in ranked].index(alt) + 1
        score = llr[alt]
        p_wt = math.exp(log_probs[ref])
        label = f"p.{NAMES[ref]}{pos}{NAMES[alt]}"
        name = biohub.ESMC_MODELS[model]
        direction = "pathogenic" if score <= DAMAGING else "neutral"
        tolerant = sum(1 for v in llr.values() if v > DAMAGING)

        summary = (f"{name} LLR for {label} is {score:.2f} "
                   f"({'below' if score <= DAMAGING else 'above'} the {DAMAGING} cut-off); "
                   f"it ranks {rank} of 19 substitutions here from most to least damaging, {tolerant} of 19 are above the cut-off, "
                   f"and ESM C gives the wildtype {NAMES[ref]} p = {p_wt:.2f}." + sequence_note(ctx))
        bars = biohub.llr_bars(ranked, ref, alt)
        views = [View(kind="bars", title=f"{name} LLR of every amino acid at {NAMES[ref]}{pos}",
                      caption=f"log p(substitute) - log p({ref}) with residue {pos} masked; {alt} (this variant) in orange, {ref} (the wildtype, LLR 0 by definition) in blue. "
                              f"Dashed line: {DAMAGING} (ESM1b cut-off, Brandes et al. 2023; a rough guide for ESM C).",
                      data={"items": bars, "y_label": "LLR", "threshold": DAMAGING})]
        scores = [Score(tool=name, name="LLR mutant vs wildtype", value=round(score, 3), display=f"{score:.2f}",
                        direction=direction,
                        threshold=f"<= {DAMAGING} likely damaging (ESM1b cut-off, Brandes et al. 2023; a rough guide for "
                                  "ESM C, not calibrated for ACMG)")]
        data = {"model": model, "llr": score, "rank_of_19": rank, "p_wildtype": p_wt, "llr_all": llr,
                "window": len(sub) < len(seq), "protein": ctx.annotations.get("protein_source")}
        return self.ok(self.evidence(summary, data, ["https://biohub.ai/esm/protein/about"], scores, views))
