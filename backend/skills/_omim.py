"""Is a gene OMIM morbid: does OMIM link it to at least one phenotype (its morbid map)?

No OMIM API key is needed. Read from free files in the DATA folder (scripts/download_data.py ncbi omim):

- NCBI's gene_condition_source_id (from ClinVar's FTP): the gene-disease pairs NCBI takes from OMIM,
  with the disease's MIM number. This decides morbid.
- OMIM's own mim2gene.txt (a free static file on omim.org): every OMIM entry with its type, gene
  symbol and MIM number. This tells a gene that has an OMIM entry but no phenotype (in OMIM, not
  morbid) from one OMIM does not have, and gives the gene's MIM number for the link.
- OMIM's genemap2.txt is still read when one is already there (it needs a licensed download key, so
  it is not fetched): it adds each phenotype's mapping key and inheritance. Mapping key 3 means the
  molecular basis is known; 1 and 2 are weaker; 4 is a contiguous gene deletion or duplication
  syndrome. A phenotype in [brackets] is a non-disease trait, in {braces} a susceptibility, and with
  a leading ? provisional.

Without the NCBI file, skills/omim.py falls back to Monarch's causal links with OMIM as source,
one gene at a time; the CNV and SV gene lists (many genes) then show no OMIM column.
"""

import re
from pathlib import Path
from typing import Any, Dict, List, Optional

from ._sv_files import _cached, _open, find

GENEMAP = ["genemap2.txt", "genemap2.txt.gz"]
NCBI = ["gene_condition_source_id", "gene_condition_source_id.txt"]
MIM2GENE = ["mim2gene.txt"]
_PHENOTYPE = re.compile(r"^(?P<name>.*?)(?:,\s*(?P<mim>\d{6}))?\s*\((?P<key>[1-4])\)(?:,\s*(?P<moi>.*))?$")
MOI_SHORT = {"Autosomal dominant": "AD", "Autosomal recessive": "AR", "X-linked dominant": "XLD", "X-linked recessive": "XLR",
             "X-linked": "XL", "Y-linked": "YL", "Mitochondrial": "Mi", "Digenic dominant": "DD", "Digenic recessive": "DR",
             "Somatic mutation": "SMu", "Multifactorial": "Mu", "Isolated cases": "IC", "Pseudoautosomal dominant": "PD",
             "Pseudoautosomal recessive": "PR", "Somatic mosaicism": "SMo", "Inherited chromosomal imbalance": "ICB"}


def source_file() -> Optional[Path]:
    """genemap2.txt if one is there (VARIANT_INTERPRETER_OMIM_GENEMAP_PATH or DATA), else NCBI's gene_condition_source_id."""
    for env, names in (("OMIM_GENEMAP_PATH", GENEMAP), ("NCBI_GENE_CONDITION_PATH", NCBI)):
        path = find(env, names)
        if path and path.exists():
            return path
    return None


def parse_phenotype(text: str) -> Optional[Dict[str, Any]]:
    m = _PHENOTYPE.match(text.strip())
    if not m:
        return None
    name = m.group("name").strip()
    kind = "non-disease" if name.startswith("[") else "susceptibility" if name.startswith("{") else \
        "provisional" if name.startswith("?") else "disease"
    moi = [x.strip() for x in (m.group("moi") or "").split(",") if x.strip()]
    return {"name": name.strip("[]{}?").strip(), "mim": m.group("mim"), "key": int(m.group("key")), "kind": kind,
            "inheritance": ", ".join(MOI_SHORT.get(x, x) for x in moi)}


def _genemap(path: Path) -> Dict[str, Any]:
    """Phenotypes by gene symbol, and the gene MIM number of every gene OMIM has an entry for (morbid or not)."""
    by_gene: Dict[str, List[Dict[str, Any]]] = {}
    mims: Dict[str, str] = {}
    header: Optional[List[str]] = None
    with _open(path) as fh:
        for line in fh:
            fields = line.rstrip("\n\r").split("\t")
            if line.startswith("#"):
                if "Phenotypes" in line:
                    header = [f.lstrip("# ").strip() for f in fields]
                continue
            if not header or len(fields) < len(header):
                continue
            row = dict(zip(header, fields))
            symbol = row.get("Approved Gene Symbol") or (row.get("Gene/Locus And Other Related Symbols") or "").split(",")[0].strip()
            phenotypes = [p for p in (parse_phenotype(x) for x in (row.get("Phenotypes") or "").split(";") if x.strip()) if p]
            if symbol and row.get("MIM Number"):
                mims.setdefault(symbol.upper(), row["MIM Number"])
            if symbol and phenotypes:
                for p in phenotypes:
                    p["gene_mim"] = row.get("MIM Number")
                by_gene.setdefault(symbol.upper(), []).extend(phenotypes)
    return {"genes": by_gene, "mims": mims}


def _ncbi(path: Path) -> Dict[str, Any]:
    """Phenotypes by gene symbol; this file lists only genes with a phenotype, so no entry list ("mims" None)."""
    by_gene: Dict[str, List[Dict[str, Any]]] = {}
    header: Optional[List[str]] = None
    with _open(path) as fh:
        for line in fh:
            fields = line.rstrip("\n\r").split("\t")
            if header is None:
                header = [f.lstrip("#").strip() for f in fields]
                continue
            row = dict(zip(header, fields))
            symbol, mim = (row.get("AssociatedGenes") or "").strip(), (row.get("DiseaseMIM") or "").strip()
            if symbol and mim:
                entry = {"name": row.get("DiseaseName") or "", "mim": mim, "key": None, "kind": "disease", "inheritance": ""}
                if entry not in by_gene.get(symbol.upper(), []):
                    by_gene.setdefault(symbol.upper(), []).append(entry)
    return {"genes": by_gene, "mims": None}


def _mim2gene(path: Path) -> Dict[str, Any]:
    """The gene MIM number of every gene symbol with an OMIM gene entry ("gene" or "gene/phenotype")."""
    mims: Dict[str, str] = {}
    with _open(path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n\r").split("\t")
            if len(f) >= 4 and f[1].strip() in ("gene", "gene/phenotype") and f[3].strip():
                mims.setdefault(f[3].strip().upper(), f[0].strip())
    return {"mims": mims}


def load() -> Optional[Dict[str, Any]]:
    """{"source": ..., "file": ..., "genes": {SYMBOL: [phenotype, ...]}, "mims": {SYMBOL: gene MIM} or None},
    or None without a phenotype file."""
    path = source_file()
    if not path:
        return None
    genemap = path.name.startswith("genemap2")
    parsed = _cached(path, _genemap if genemap else _ncbi)
    mims, files = parsed["mims"], [path.name]
    entries = None if genemap else find("OMIM_MIM2GENE_PATH", MIM2GENE)
    if entries and entries.exists():
        mims, files = _cached(entries, _mim2gene)["mims"], files + [entries.name]
    source = "OMIM genemap2" if genemap else "OMIM via NCBI (gene_condition_source_id)" + (" and OMIM mim2gene" if mims else "")
    return {"source": source, "file": ", ".join(files), "genes": parsed["genes"], "mims": mims}


def summary(phenotypes: List[Dict[str, Any]], source: str, gene_mim: Optional[str] = None,
            entries_known: bool = False) -> Dict[str, Any]:
    """Morbid when OMIM links the gene to at least one phenotype; disease ones (key 3, no brackets) listed first.
    in_omim: the gene has an OMIM entry; None when the source only lists morbid genes and this one is not."""
    ranked = sorted(phenotypes, key=lambda p: (p["kind"] != "disease", p["key"] != 3 if p["key"] else False))
    gene_mim = gene_mim or next((p.get("gene_mim") for p in phenotypes if p.get("gene_mim")), None)
    in_omim = True if phenotypes or gene_mim else (False if entries_known else None)
    return {"morbid": bool(phenotypes), "in_omim": in_omim, "gene_mim": gene_mim,
            "phenotypes": ranked[:20], "count": len(phenotypes), "source": source,
            "molecular_basis_known": any(p["key"] == 3 for p in phenotypes) if any(p["key"] for p in phenotypes) else None}


def lookup(symbol: Optional[str], table: Optional[Dict[str, Any]] = None) -> Optional[Dict[str, Any]]:
    """The gene's OMIM summary from the local file; None when no file is there."""
    table = table if table is not None else load()
    if table is None or not symbol:
        return None
    mims = table.get("mims")
    return summary(table["genes"].get(symbol.upper(), []), table["source"],
                   gene_mim=(mims or {}).get(symbol.upper()), entries_known=mims is not None)


def gene_flag(symbol: Optional[str], table: Optional[Dict[str, Any]]) -> Optional[Dict[str, Any]]:
    """Short OMIM status for a gene list (CNV and SV genes); None without a local file."""
    s = lookup(symbol, table) if table is not None else None
    if s is None:
        return None
    moi = sorted({m.strip() for p in s["phenotypes"] if p["kind"] != "non-disease" for m in p["inheritance"].split(",") if m.strip()})
    return {"morbid": s["morbid"], "inheritance": moi, "phenotypes": [p["name"] for p in s["phenotypes"][:3]]}


def cell(flag: Optional[Dict[str, Any]]) -> str:
    if not flag:
        return "–"
    if not flag["morbid"]:
        return "no"
    return "morbid" + (f" ({', '.join(flag['inheritance'])})" if flag["inheritance"] else "")
