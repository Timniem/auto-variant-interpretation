"""Whether the variant's gene is OMIM morbid, and with which phenotypes (skills/_omim.py).

From OMIM's genemap2.txt or NCBI's gene_condition_source_id in the DATA folder; without
either, from Monarch's causal gene-disease links whose source is OMIM. The result goes in
the case annotations ("omim"), shown next to the gene on the variant card.
"""

from typing import Any, Dict, List, Optional

import httpx

from . import _omim
from .base import CaseContext, Skill, SkillError, SkillResult, View
from .gene_context import MONARCH_ASSOCIATIONS


class Omim(Skill):
    name = "omim"
    source_name = "OMIM"
    description = ("Whether the gene is OMIM morbid (linked to at least one phenotype in OMIM), with the phenotypes, their "
                   "mapping keys and inheritance.")
    applies_to = ["gene"]
    needs = ["ensembl_vep"]
    prefetchable = True
    timeout = 60.0
    data_files = ["DATA/gene_condition_source_id and DATA/mim2gene.txt (both free, no OMIM key)"]

    def missing_files(self) -> List[str]:
        if _omim.source_file():
            return []
        return ["DATA/gene_condition_source_id and DATA/mim2gene.txt (free, no key: python scripts/download_data.py ncbi omim); "
                "until then Monarch's OMIM links are used"]

    async def run(self, ctx: CaseContext, http: httpx.AsyncClient, **args: Any) -> SkillResult:
        gene = ctx.annotations.get("gene")
        if not gene:
            raise SkillError("no gene at this position, so no OMIM phenotypes")
        result = _omim.lookup(gene)
        if result is None:
            result = _omim.summary(await self._monarch(http, ctx.annotations.get("hgnc_id")), "OMIM via Monarch")
        ctx.annotations["omim"] = {k: result[k] for k in ("morbid", "in_omim", "gene_mim", "count", "source",
                                                          "molecular_basis_known")} | {
            "phenotypes": [{k: p[k] for k in ("name", "mim", "key", "kind", "inheritance")} for p in result["phenotypes"][:8]]}
        if result["morbid"]:
            names = "; ".join(p["name"] + (f" ({p['inheritance']})" if p["inheritance"] else "") for p in result["phenotypes"][:3])
            text = f"{gene} is OMIM morbid: {result['count']} phenotype{'s' if result['count'] != 1 else ''} ({names})."
            if result["molecular_basis_known"] is False:
                text += " None has a known molecular basis (mapping key 3)."
        else:
            text = {True: f"{gene} has an OMIM entry (MIM {result['gene_mim']}) but is not OMIM morbid: no phenotype is linked "
                          f"to it ({result['source']}).",
                    False: f"{gene} has no OMIM entry ({result['source']}).",
                    None: f"{gene} is not OMIM morbid: OMIM links it to no phenotype ({result['source']})."}[result["in_omim"]]
        rows = [[p["name"], p["mim"] or "–", p["inheritance"] or "–", str(p["key"]) if p["key"] else "–",
                 p["kind"]] for p in result["phenotypes"]]
        view = View(kind="table", title=f"{gene}: OMIM phenotypes",
                    caption=f"From {result['source']}. Mapping key 3: molecular basis known; 1-2: mapped by association or "
                            "linkage; 4: contiguous gene syndrome.",
                    data={"columns": ["Phenotype", "MIM", "Inheritance", "Key", "Kind"], "rows": rows})
        mim = result["gene_mim"]
        links = [f"https://omim.org/entry/{mim}" if mim else f"https://omim.org/search?search={gene}"]
        return self.ok(self.evidence(text, result, links, views=[view]))

    @staticmethod
    async def _monarch(http: httpx.AsyncClient, hgnc: Optional[str]) -> List[Dict[str, Any]]:
        if not hgnc:
            raise SkillError("no OMIM file in DATA and no HGNC id for the Monarch fallback")
        hgnc = hgnc if str(hgnc).startswith("HGNC:") else f"HGNC:{hgnc}"
        r = await http.get(MONARCH_ASSOCIATIONS, params={"subject": hgnc, "category": "biolink:CausalGeneToDiseaseAssociation",
                                                          "limit": 100})
        r.raise_for_status()
        out = []
        for item in r.json().get("items") or []:
            if (item.get("primary_knowledge_source") or "").replace("infores:", "") != "omim":
                continue
            mim = next((x.split(":")[1] for x in [item.get("object") or ""] + (item.get("object_closure") or [])
                        if str(x).startswith("OMIM:")), None)
            out.append({"name": item.get("object_label") or item.get("object") or "", "mim": mim, "key": None,
                        "kind": "disease", "inheritance": ""})
        return out
