"""Genomic sequence from the UCSC Genome Browser API: the fallback when Ensembl's sequence service is down."""

import asyncio
from typing import List, Tuple

import httpx

UCSC_SEQUENCE = "https://api.genome.ucsc.edu/getData/sequence"
GENOMES = {"GRCh38": "hg38", "GRCh37": "hg19"}


def ucsc_chrom(chrom: str) -> str:
    c = str(chrom).removeprefix("chr")
    return "chrM" if c in ("M", "MT") else f"chr{c}"


def ucsc_params(chrom: str, start: int, end: int, build: str = "GRCh38") -> dict:
    """Query for 1-based inclusive start..end (UCSC takes 0-based start, exclusive end)."""
    chrom = ucsc_chrom(chrom)
    # hg19's chrM is the Yoruba sequence (NC_001807); hg38's is rCRS, the MT of both GRCh37 and GRCh38.
    genome = "hg38" if chrom == "chrM" else GENOMES.get(build, "hg38")
    return {"genome": genome, "chrom": chrom, "start": start - 1, "end": end}


async def sequence(http: httpx.AsyncClient, chrom: str, start: int, end: int, build: str = "GRCh38") -> str:
    r = await http.get(UCSC_SEQUENCE, params=ucsc_params(chrom, start, end, build))
    r.raise_for_status()
    dna = (r.json() or {}).get("dna") or ""
    if len(dna) != end - start + 1:
        raise ValueError(f"UCSC returned {len(dna)} bases for {chrom}:{start}-{end}")
    return dna.upper()  # UCSC soft-masks repeats in lower case


def revcomp(seq: str) -> str:
    return seq[::-1].translate(str.maketrans("ACGTNacgtn", "TGCANtgcan"))


async def cds_from_genome(http: httpx.AsyncClient, chrom: str, lookup: dict) -> str:
    """A transcript's coding sequence (start codon to stop codon) assembled from the genome and
    the exon and translation coordinates of an Ensembl lookup."""
    strand = lookup.get("strand", 1)
    tl = lookup["Translation"]
    lo, hi = min(tl["start"], tl["end"]), max(tl["start"], tl["end"])
    parts: List[Tuple[int, int]] = sorted((max(e["start"], lo), min(e["end"], hi)) for e in lookup.get("Exon") or []
                                          if e["end"] >= lo and e["start"] <= hi)
    limit = asyncio.Semaphore(8)

    async def one(a: int, b: int) -> str:
        async with limit:
            return await sequence(http, chrom, a, b)

    seq = "".join(await asyncio.gather(*(one(a, b) for a, b in parts)))
    return revcomp(seq) if strand == -1 else seq
