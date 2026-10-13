"""Combine met ACMG/AMP criteria into a classification.

Two methods:
  classify         Richards et al. 2015, Table 5 combining rules.
  classify_points  ClinGen SVI Bayesian points (Tavtigian et al. 2018, 2020):
                   supporting 1, moderate 2, strong 4, very strong 8 (benign negative);
                   >= 10 P, 6-9 LP, 0-5 VUS, -1 to -6 LB, <= -7 B; BA1 is Benign on its own.
"""

from collections import Counter
from typing import Dict, Iterable, Optional, Tuple

DEFAULT_STRENGTH = {"PVS": "very_strong", "PS": "strong", "PM": "moderate", "PP": "supporting",
                    "BA": "stand_alone", "BS": "strong", "BP": "supporting"}

PATHOGENIC = "Pathogenic"
LIKELY_PATHOGENIC = "Likely pathogenic"
VUS = "Uncertain significance"
LIKELY_BENIGN = "Likely benign"
BENIGN = "Benign"


def _effective(code: str, strength: Optional[str]) -> Tuple[str, str]:
    """(direction, strength) for one criterion; direction is 'P' or 'B'."""
    prefix = code.rstrip("0123456789")
    return ("B" if prefix.startswith("B") else "P"), (strength or DEFAULT_STRENGTH[prefix])


def tally(criteria: Iterable[Tuple[str, Optional[str]]]) -> Dict[str, Counter]:
    counts = {"P": Counter(), "B": Counter()}
    for code, strength in criteria:
        direction, s = _effective(code, strength)
        counts[direction][s] += 1
    return counts


def _pathogenic_class(c: Counter) -> Optional[str]:
    pvs, ps, pm, pp = c["very_strong"], c["strong"], c["moderate"], c["supporting"]
    if pvs >= 2 \
            or (pvs >= 1 and (ps >= 1 or pm >= 2 or (pm == 1 and pp == 1) or pp >= 2)) \
            or ps >= 2 \
            or (ps == 1 and (pm >= 3 or (pm == 2 and pp >= 2) or (pm == 1 and pp >= 4))):
        return PATHOGENIC
    # PVS1 + one supporting: ClinGen SVI (2020) rates this Likely pathogenic, mainly so
    # PVS1 + PM2_Supporting keeps its original outcome after PM2 was downgraded.
    if (pvs >= 1 and (pm == 1 or pp >= 1)) \
            or (ps == 1 and pm in (1, 2)) \
            or (ps == 1 and pp >= 2) \
            or pm >= 3 \
            or (pm == 2 and pp >= 2) \
            or (pm == 1 and pp >= 4):
        return LIKELY_PATHOGENIC
    return None


def _benign_class(c: Counter) -> Optional[str]:
    # Table 5 has no very strong benign level (e.g. BP4_VeryStrong, Pejaver 2022); it counts as two strong.
    strong = c["strong"] + 2 * c["very_strong"]
    if c["stand_alone"] >= 1 or strong >= 2:
        return BENIGN
    if (strong == 1 and c["supporting"] >= 1) or c["supporting"] >= 2:
        return LIKELY_BENIGN
    return None


def classify(criteria: Iterable[Tuple[str, Optional[str]]]) -> str:
    """criteria: (code, strength-or-None) pairs for the criteria that are met."""
    counts = tally(criteria)
    pathogenic, benign = _pathogenic_class(counts["P"]), _benign_class(counts["B"])
    if pathogenic and benign:
        return VUS  # conflicting evidence
    return pathogenic or benign or VUS


POINTS = {"supporting": 1, "moderate": 2, "strong": 4, "very_strong": 8, "stand_alone": 8}  # BA1 as -8 so the total matches its Benign


def points(criteria: Iterable[Tuple[str, Optional[str]]]) -> int:
    total = 0
    for code, strength in criteria:
        direction, s = _effective(code, strength)
        total += (1 if direction == "P" else -1) * POINTS.get(s, 0)
    return total


def classify_points(criteria: Iterable[Tuple[str, Optional[str]]]) -> str:
    criteria = list(criteria)
    if any(_effective(code, s) == ("B", "stand_alone") for code, s in criteria):
        return BENIGN
    total = points(criteria)
    if total >= 10:
        return PATHOGENIC
    if total >= 6:
        return LIKELY_PATHOGENIC
    if total >= 0:
        return VUS
    return LIKELY_BENIGN if total >= -6 else BENIGN


def score_variant(variant: Dict) -> str:
    """Kept for the old call site: classify from variant["acmg_criteria"] codes."""
    return classify((code, None) for code in variant.get("acmg_criteria", []))
