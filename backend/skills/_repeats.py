"""Shared helpers for the tandem repeat skills (gnomad_str, trexplorer, repeat_loci)."""

from typing import Dict, Iterable, List, Optional, Tuple

_COMP = str.maketrans("ACGTN", "TGCAN")
COMMON_FRACTION = 0.01  # alleles at least this long in >= 1% of a population: ordinary length variation


def motif_key(motif: str) -> str:
    """The same key for every rotation of a motif on either strand: CAG, AGC, GCA, CTG, TGC and GCT all give AGC.
    (TRExplorer's CanonicalMotif is computed the same way.)"""
    m = motif.upper()
    rc = m.translate(_COMP)[::-1]
    return min(s[i:] + s[:i] for s in (m, rc) for i in range(len(s))) if m else ""


def in_units(count: Optional[float], motif: str, unit_len: int) -> Optional[float]:
    """A repeat count in the caller's motif expressed in units of another motif length (CAGCAG x 20 = CAG x 40)."""
    if count is None or not motif or not unit_len or "+" in motif:
        return count
    return round(count * len(motif) / unit_len, 2)


def parse_histogram(text: Optional[str]) -> Dict[int, int]:
    """TRExplorer allele histograms: "14x:1203,15x:310" (repeat count: alleles)."""
    out: Dict[int, int] = {}
    for item in (text or "").split(","):
        size, _, n = item.partition(":")
        try:
            out[int(float(size.strip().rstrip("x")))] = out.get(int(float(size.strip().rstrip("x"))), 0) + int(n)
        except ValueError:
            continue
    return out


def population(cohort: str, histogram: Dict[int, int], count: float, description: str) -> Optional[Dict]:
    """How common an allele of `count` repeats or longer is in one population (allele-size histogram)."""
    alleles = sum(histogram.values())
    if not alleles:
        return None
    at_least = sum(n for size, n in histogram.items() if size >= count)
    sizes = sorted(histogram)
    running, p99 = 0, sizes[-1]
    for size in sizes:
        running += histogram[size]
        if running >= 0.99 * alleles:
            p99 = size
            break
    mode = max(histogram, key=lambda s: histogram[s])
    return {"cohort": cohort, "description": description, "alleles": alleles, "at_least": at_least,
            "fraction": round(at_least / alleles, 5), "max": sizes[-1], "p99": p99, "mode": mode}


def overlap(a: Tuple[int, int], b: Tuple[int, int]) -> int:
    return min(a[1], b[1]) - max(a[0], b[0])


def best_match(candidates: Iterable[Tuple[Tuple[int, int], str, Dict]], span: Tuple[int, int], motif: str,
               tolerance: int = 50) -> Optional[Dict]:
    """The candidate (interval, motif, record) overlapping `span` within `tolerance` the most, preferring the same motif."""
    keys = {motif_key(m) for m in motif.split("+") if m}
    scored: List[Tuple[int, int, Dict]] = []
    for (s, e), m, record in candidates:
        if s > span[1] + tolerance or e < span[0] - tolerance:
            continue
        scored.append((motif_key(m) in keys if m else False, overlap((s, e), span), record))
    if not scored:
        return None
    return max(scored, key=lambda x: (x[0], x[1]))[2]
