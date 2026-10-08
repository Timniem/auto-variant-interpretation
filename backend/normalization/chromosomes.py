"""Chromosome names, RefSeq accessions and genome-build labels."""

from typing import Optional, Tuple

from .models import NormalizationError

DEFAULT_BUILD = "GRCh38"

_BUILD_ALIASES = {
    "grch38": "GRCh38",
    "hg38": "GRCh38",
    "b38": "GRCh38",
    "38": "GRCh38",
    "grch37": "GRCh37",
    "hg19": "GRCh37",
    "b37": "GRCh37",
    "37": "GRCh37",
}

_CANONICAL = [str(i) for i in range(1, 23)] + ["X", "Y", "MT"]
_ALIASES = {"M": "MT", "MT": "MT", "23": "X", "24": "Y", "25": "MT"}

# RefSeq NC_ accession versions per build. The number identifies the
# chromosome, the version identifies the assembly it belongs to.
_NC_NUMBER = {**{str(i): i for i in range(1, 23)}, "X": 23, "Y": 24}
_NC_VERSION = {
    "GRCh37": {
        "1": 10, "2": 11, "3": 11, "4": 11, "5": 9, "6": 11, "7": 13, "8": 10,
        "9": 11, "10": 10, "11": 9, "12": 11, "13": 10, "14": 8, "15": 9,
        "16": 9, "17": 10, "18": 9, "19": 9, "20": 10, "21": 8, "22": 10,
        "X": 10, "Y": 9,
    },
}
# Every GRCh38 accession is exactly one version ahead of its GRCh37 one.
_NC_VERSION["GRCh38"] = {c: v + 1 for c, v in _NC_VERSION["GRCh37"].items()}
_MT_ACCESSION = "NC_012920"  # rCRS, used for MT in both builds


def canonical_build(build: Optional[str]) -> str:
    if not build:
        return DEFAULT_BUILD
    label = _BUILD_ALIASES.get(build.strip().lower())
    if label is None:
        # Unknown builds (e.g. a toy reference) are passed through untouched.
        return build.strip()
    return label


def canonical_chrom(name: str) -> str:
    """'chr1' -> '1', 'chrM' -> 'MT', 'x' -> 'X'. Unknown contigs pass through."""
    raw = name.strip()
    stripped = raw[3:] if raw.lower().startswith("chr") else raw
    upper = stripped.upper()
    if upper in _ALIASES:
        return _ALIASES[upper]
    if upper in _CANONICAL:
        return upper
    return raw


def is_primary_chrom(chrom: str) -> bool:
    return chrom in _CANONICAL


def chrom_from_accession(accession: str) -> Tuple[str, Optional[str]]:
    """'NC_000017.11' -> ('17', 'GRCh38'). The build is None if the version is unknown."""
    acc, _, version = accession.upper().partition(".")
    if acc == _MT_ACCESSION:
        return "MT", None
    if not acc.startswith("NC_0000"):
        raise NormalizationError(f"Not a chromosome accession: {accession}")
    number = int(acc[3:])
    chrom = next((c for c, n in _NC_NUMBER.items() if n == number), None)
    if chrom is None:
        raise NormalizationError(f"Unknown chromosome accession: {accession}")
    build = None
    if version.isdigit():
        for label, versions in _NC_VERSION.items():
            if versions[chrom] == int(version):
                build = label
    return chrom, build


def accession_for(chrom: str, build: str) -> Optional[str]:
    if chrom == "MT":
        return f"{_MT_ACCESSION}.1"
    versions = _NC_VERSION.get(build)
    if not versions or chrom not in versions:
        return None
    return f"NC_{_NC_NUMBER[chrom]:06d}.{versions[chrom]}"
