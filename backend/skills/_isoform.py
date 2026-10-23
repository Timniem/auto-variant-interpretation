"""Residue numbering between the interpreted transcript and UniProt's canonical sequence.

The variant can be interpreted on any transcript (skills/ensembl_vep.py), but UniProt's features, the
AlphaFold DB model and the gnomAD/ClinVar missense positions are numbered along UniProt's canonical
isoform. When the transcript's protein is another isoform (e.g. Q03001-3 against Q03001), its residue
number differs. The transcript's protein is aligned to the canonical sequence and the residue mapped
through the alignment; a residue in a stretch only that isoform has has no canonical position.
"""

import asyncio
import difflib
from typing import Any, Dict, List, Optional, Tuple

import httpx

from .base import CaseContext, SkillError
from .protein_change import protein_sequence

UNIPROT_JSON = "https://rest.uniprot.org/uniprotkb/{acc}.json"


def _blocks(query: str, target: str) -> List[Tuple[int, int, int]]:
    """Matching stretches (query start, target start, length), 0-based, from a global alignment."""
    try:
        from Bio import Align

        aligner = Align.PairwiseAligner(mode="global", match_score=2, mismatch_score=-1,
                                        open_gap_score=-10, extend_gap_score=-0.5)
        aligner.end_gap_score = 0  # isoforms often differ at their ends
        best = aligner.align(query, target)[0]
        in_query, in_target = best.aligned  # matching stretches as (start, end) in each sequence
        return [(int(q0), int(t0), int(q1 - q0)) for (q0, q1), (t0, _) in zip(in_query, in_target)]
    except ImportError:  # Biopython is optional: difflib finds the shared stretches of two isoforms well enough
        matcher = difflib.SequenceMatcher(None, query, target, autojunk=False)
        return [(a, b, n) for a, b, n in matcher.get_matching_blocks() if n]


def map_position(query: str, target: str, pos: int) -> Optional[int]:
    """`pos` (1-based) in `query` as a position in `target`; None when the alignment puts it in a gap."""
    if query == target:
        return pos
    for q0, t0, n in _blocks(query, target):
        if q0 <= pos - 1 < q0 + n:
            return t0 + (pos - 1 - q0) + 1
    return None


async def uniprot_entry(http: httpx.AsyncClient, acc: str) -> Dict[str, Any]:
    r = await http.get(UNIPROT_JSON.format(acc=acc), headers={"Accept": "application/json"})
    if r.status_code == 404:
        raise SkillError(f"UniProt has no entry {acc}")
    r.raise_for_status()
    return r.json()


async def canonical_position(ctx: CaseContext, http: httpx.AsyncClient, ref: str, pos: int,
                             entry: Optional[Dict[str, Any]] = None) -> Dict[str, Any]:
    """Where residue `pos` of the transcript's protein lies in UniProt's canonical sequence:
    {"accession", "isoform", "position", "note", "entry"}. "note" says how the numbering differs (None when
    it does not). Raises SkillError when there is no UniProt entry or the residue is not in the canonical isoform."""
    acc = ctx.annotations.get("uniprot")
    if not acc:
        raise SkillError("no UniProt (Swiss-Prot) accession for this transcript")
    entry = entry or await uniprot_entry(http, acc)
    canonical = (entry.get("sequence") or {}).get("value", "")
    isoform = ctx.annotations.get("uniprot_isoform")
    out = {"accession": acc, "isoform": isoform, "position": pos, "note": None, "entry": entry}
    if not canonical:
        return out
    try:
        seq = await protein_sequence(ctx, http)
    except SkillError:
        seq = None
    transcript = ctx.annotations.get("transcript") or "this transcript"
    if seq is None or seq == canonical:
        if pos <= len(canonical) and canonical[pos - 1] == ref:
            return out
        raise SkillError(f"UniProt {acc} has a different residue at {pos} than {transcript}, and the transcript's protein "
                         "sequence could not be fetched to align them")
    mapped = await asyncio.to_thread(map_position, seq, canonical, pos)
    of = f"{isoform} ({transcript})" if isoform and isoform.split("-")[0] == acc else transcript
    if mapped is None:
        raise SkillError(f"residue {pos} of {of} lies in a stretch the canonical UniProt isoform {acc} does not have, "
                         "so UniProt's features and the AlphaFold model do not cover it")
    if canonical[mapped - 1] != ref:
        raise SkillError(f"residue {pos} of {of} aligns to {canonical[mapped - 1]}{mapped} of UniProt {acc}, not {ref}")
    if mapped != pos:
        out["note"] = f"residue {pos} of {of} is residue {mapped} of UniProt's canonical {acc}"
    out["position"] = mapped
    return out
