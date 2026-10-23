"""Does the folded backbone still fit the mutant residue? ESM3 inverse folding.

Takes the AlphaFold DB model of the protein around the residue and asks ESM3
(Biohub Platform) two things:

1. Structure-conditioned score: the residue is masked and ESM3 sees the
   surrounding sequence plus the backbone coordinates. The log-likelihood ratio
   log p(mutant) - log p(wildtype) is compared with ESM3 given the sequence
   alone; if the structure makes the mutant much less likely, the residue is
   constrained by the fold (packing, a buried position, a turn).
2. Inverse folding: ESM3 designs new sequences for the same backbone. Whether
   the designs put the wildtype residue (or the mutant) at this position, and
   how much of the native sequence they recover around it, shows how strongly
   the structure dictates the residue.

Context only, not calibrated for ACMG. Unreliable where AlphaFold's pLDDT is
low (disordered regions have no fixed backbone to fit).
"""

import asyncio
from typing import Any, Dict, List

import httpx

from . import biohub
from .base import CaseContext, Score, Skill, SkillError, SkillResult, View
from .protein_change import NAMES, check_residue, parse_change, protein_sequence
from .protein_structure import ProteinStructure, plddt_by_residue

HALF = 150  # residues either side sent to ESM3
SHOW = 60  # residues either side sent for the alignment view (the card shows as many as fit)
SAMPLES = 4  # inverse-folding designs


def recovery(native: str, design: str) -> float:
    pairs = [(a, b) for a, b in zip(native, design)]
    return 100.0 * sum(a == b for a, b in pairs) / len(pairs) if pairs else 0.0


class EsmInverseFolding(Skill):
    name = "esm_inverse_folding"
    description = (
        "Ask ESM3 (Biohub Platform) whether the AlphaFold backbone around this missense residue still fits the "
        "mutant: the structure-conditioned log-likelihood ratio vs sequence alone, and which residue ESM3 designs "
        "at this position when inverse folding the backbone. Context only, not ACMG evidence."
    )
    required_secrets = [biohub.SECRET]
    required_packages = biohub.PACKAGES
    toolbox = True
    applies_to = ["missense"]
    needs = ["ensembl_vep"]
    timeout = 420.0

    async def run(self, ctx: CaseContext, http: httpx.AsyncClient, **args: Any) -> SkillResult:
        ref, pos, alt = parse_change(ctx.annotations)
        if ref == alt:
            raise SkillError("synonymous change; nothing to score")
        seq = await protein_sequence(ctx, http)
        check_residue(seq, ref, pos, ctx)
        af = await ProteinStructure()._alphafold(ctx, http, ref, pos)
        if isinstance(af, str):
            raise SkillError(f"{af}, which inverse folding needs")
        pdb, entry, af_pos = af
        label = f"p.{NAMES[ref]}{pos}{NAMES[alt]}"  # numbered along the transcript
        renumbered = f" (residue {af_pos} of the AlphaFold model, UniProt's canonical isoform)" if af_pos != pos else ""
        pos = af_pos  # from here on along the AlphaFold model (UniProt's canonical isoform)
        plddt = plddt_by_residue(pdb)
        af_seq = entry.get("uniprotSequence") or entry.get("sequence") or seq
        lo, hi = max(1, pos - HALF), min(len(af_seq), pos + HALF)
        native = af_seq[lo - 1:hi]

        seq_lp, struct_lp, folded = await asyncio.gather(
            asyncio.to_thread(biohub.esm3_log_probs, None, af_seq, pos, lo, hi),
            asyncio.to_thread(biohub.esm3_log_probs, pdb, af_seq, pos, lo, hi),
            asyncio.to_thread(biohub.inverse_fold, pdb, lo, hi, SAMPLES),
            return_exceptions=True,
        )
        for r in (seq_lp, struct_lp):
            if isinstance(r, BaseException):
                raise r
        # Without designs the structure-conditioned score still stands; say why the designs are missing.
        designs, if_model, if_error = ([], None, str(folded)) if isinstance(folded, BaseException) else (*folded, None)
        seq_llr, struct_llr = dict(biohub.ranked_llr(seq_lp, ref)), biohub.ranked_llr(struct_lp, ref)
        s_alt, q_alt = dict(struct_llr)[alt], seq_llr[alt]
        at_site = [d[pos - lo] if len(d) > pos - lo else "-" for d in designs]
        rec = [recovery(native, d) for d in designs]
        site_plddt = plddt.get(pos)

        def count(aa: str) -> str:
            return f"{sum(c == aa for c in at_site)} of {len(at_site)}"

        designed = ", ".join(f"{aa} ×{at_site.count(aa)}" for aa in sorted(set(at_site), key=lambda a: -at_site.count(a)))
        summary = (f"With the AlphaFold backbone of residues {lo}-{hi}, ESM3's LLR for {label}{renumbered} is {s_alt:.2f}, vs "
                   f"{q_alt:.2f} from sequence alone ({'the structure makes the mutant less likely' if s_alt < q_alt - 1 else 'the structure adds little'}). ")
        if designs:
            summary += (f"Inverse folding the backbone {len(designs)} times puts {designed} at {pos} "
                        f"(wildtype {ref} in {count(ref)}, mutant {alt} in {count(alt)}); mean sequence recovery {sum(rec) / len(rec):.0f}%.")
        else:
            summary += f"Inverse folding was not available: {if_error}"
        if site_plddt is not None and site_plddt < 70:
            summary += f" AlphaFold pLDDT here is only {site_plddt:.0f}, so the backbone is uncertain."

        start = max(lo, pos - SHOW)
        end = min(hi, pos + SHOW)
        rows = [{"name": "Native", "seq": native[start - lo:end - lo + 1], "identity": 100.0}]
        rows += [{"name": f"Design {i + 1}", "seq": d[start - lo:end - lo + 1], "identity": round(r, 1)}
                 for i, (d, r) in enumerate(zip(designs, rec))]
        views = [
            View(kind="bars", title=f"ESM3 with structure: LLR of every amino acid at {NAMES[ref]}{pos}",
                 caption=f"log p(substitute) - log p({ref}) with residue {pos} masked, given residues {lo}-{hi} and their "
                         f"AlphaFold backbone; {alt} (this variant) in orange, {ref} (the wildtype, LLR 0) in blue.",
                 data={"items": biohub.llr_bars(struct_llr, ref, alt),
                       "y_label": "LLR"}),
        ]
        if designs:
            views.append(View(kind="alignment", title=f"Sequences ESM3 designs for the backbone around {pos}",
                              caption=f"Inverse folding ({if_model}) of the AlphaFold backbone of residues {lo}-{hi}; column {pos} "
                                      "highlighted. Bold residues differ from the native sequence. % = sequence recovery over the whole window.",
                              data={"start": start, "mark": pos, "wildtype": ref, "mutant": alt, "rows": rows}))
        scores = [
            Score(tool="ESM3 + AlphaFold backbone", name="structure-conditioned LLR", value=round(s_alt, 3),
                  display=f"{s_alt:.2f} (sequence only {q_alt:.2f})",
                  threshold="more negative = less compatible with the fold; no calibrated cut-off"),
        ]
        if designs:
            scores.append(Score(tool="ESM3 inverse folding", name=f"designs with wildtype {ref}", value=count(ref), display=count(ref),
                                threshold="the backbone favours the wildtype residue when most designs recover it"))
        data: Dict[str, Any] = {"window": [lo, hi], "llr_structure": s_alt, "llr_sequence": q_alt,
                                "llr_structure_all": dict(struct_llr), "designed_at_site": at_site, "recovery": rec,
                                "plddt_at_site": site_plddt, "model": entry.get("entryId"),
                                "inverse_fold_model": if_model, "inverse_fold_error": if_error}
        links: List[str] = ["https://biohub.ai/esm/protein/about", f"https://alphafold.ebi.ac.uk/entry/{ctx.annotations.get('uniprot')}"]
        return self.ok(self.evidence(summary, data, links, scores, views))
