"""Interval helpers shared by the CNV skills: a CNV is matched to database records by overlap, not by an exact key."""

import re
from typing import Iterable, List, Optional, Tuple

ENSEMBL = {"GRCh38": "https://rest.ensembl.org", "GRCh37": "https://grch37.rest.ensembl.org"}
ENSEMBL_MAX_REGION = 5_000_000  # the overlap endpoint refuses larger regions
MAX_CNV_LENGTH = 60_000_000  # larger events (chromosome arms) are out of scope for gene-by-gene lookups

_LOCATION = re.compile(r"^(?:chr)?([0-9]{1,2}|X|Y):\s*([\d,]+)\s*-\s*([\d,]+)$", re.IGNORECASE)


def overlap(a_start: int, a_end: int, b_start: int, b_end: int) -> int:
    """Shared bases of two 1-based inclusive intervals."""
    return max(0, min(a_end, b_end) - max(a_start, b_start) + 1)


def reciprocal(a_start: int, a_end: int, b_start: int, b_end: int) -> float:
    """Reciprocal overlap: the shared part as a fraction of the longer interval (0..1)."""
    shared = overlap(a_start, a_end, b_start, b_end)
    return shared / max(a_end - a_start + 1, b_end - b_start + 1) if shared else 0.0


def relation(q_start: int, q_end: int, o_start: int, o_end: int) -> Optional[str]:
    """How another interval sits against the query CNV:
    'contained' (wholly inside the CNV), 'contains' (the CNV is wholly inside it), 'partial', or None."""
    if not overlap(q_start, q_end, o_start, o_end):
        return None
    if q_start <= o_start and o_end <= q_end:
        return "contained"
    if o_start <= q_start and q_end <= o_end:
        return "contains"
    return "partial"


def coverage(q_start: int, q_end: int, intervals: Iterable[Tuple[int, int]]) -> float:
    """Fraction of the query covered by the union of `intervals`."""
    clipped = sorted((max(s, q_start), min(e, q_end)) for s, e in intervals if overlap(q_start, q_end, s, e))
    covered, cur_s, cur_e = 0, None, None
    for s, e in clipped:
        if cur_e is None or s > cur_e + 1:
            if cur_e is not None:
                covered += cur_e - cur_s + 1
            cur_s, cur_e = s, e
        else:
            cur_e = max(cur_e, e)
    if cur_e is not None:
        covered += cur_e - cur_s + 1
    return covered / (q_end - q_start + 1)


def parse_location(text: str) -> Optional[Tuple[str, int, int]]:
    """'chr7:117480025-117668665' -> ('7', 117480025, 117668665); None for 'tbd' and the like."""
    m = _LOCATION.match((text or "").strip())
    if not m:
        return None
    return m.group(1).upper(), int(m.group(2).replace(",", "")), int(m.group(3).replace(",", ""))


def chunks(start: int, end: int, size: int = ENSEMBL_MAX_REGION) -> List[Tuple[int, int]]:
    out, s = [], start
    while s <= end:
        out.append((s, min(end, s + size - 1)))
        s += size
    return out


def bp(n: int) -> str:
    """Human-readable length: 950 bp, 12.3 kb, 2.55 Mb."""
    if n >= 1_000_000:
        return f"{n / 1_000_000:.2f} Mb"
    if n >= 1_000:
        return f"{n / 1_000:.1f} kb"
    return f"{n} bp"
