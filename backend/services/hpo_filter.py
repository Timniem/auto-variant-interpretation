from typing import List, Dict

def filter_by_hpo(variants: List[Dict], hpo_terms: List[str]) -> List[Dict]:
    return [v for v in variants if any(term in v.get("hpo_terms", []) for term in hpo_terms)]