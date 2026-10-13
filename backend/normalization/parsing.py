"""Recognise the input notation and split it into its parts.

Nothing here touches the network or the reference genome; that happens in
core.py, which turns these parsed inputs into normalized variants.
"""

import re
from dataclasses import dataclass
from typing import List, Optional, Union

from .chromosomes import canonical_chrom, chrom_from_accession
from .models import NormalizationError

_BASES = "ACGTN"


@dataclass
class VcfLike:
    """chrom/pos/ref/alt as given. Empty ref or alt means insertion or deletion."""

    chrom: str
    pos: int
    ref: str
    alt: str
    build_hint: Optional[str] = None


@dataclass
class GenomicHgvs:
    """HGVS on a chromosome (g. or m.), e.g. NC_000017.11:g.43045712_43045713del."""

    chrom: str
    start: int
    end: int
    edit: str  # sub | del | dup | ins | delins | inv
    ref: str  # bases stated in the description, may be empty
    alt: str  # inserted / substituted bases
    build_hint: Optional[str] = None


@dataclass
class TranscriptHgvs:
    """HGVS on a transcript (c./n./r.) or protein; needs a remote mapper."""

    description: str


@dataclass
class RsId:
    rsid: str


Parsed = Union[VcfLike, GenomicHgvs, TranscriptHgvs, RsId]


@dataclass
class ParsedInput:
    format: str  # vcf_like | vcf_line | hgvs_genomic | hgvs_transcript | rsid
    items: List[Parsed]
    warnings: List[str]


_RSID_RE = re.compile(r"^rs\d+$", re.IGNORECASE)
_HGVS_RE = re.compile(r"^(?P<ref_seq>[^:\s]+):(?P<type>[gmcnrp])\.(?P<body>\S+)$")
_G_BODY_RE = re.compile(
    r"^(?P<start>\d+)(?:_(?P<end>\d+))?"
    r"(?:(?P<sub_ref>[ACGTN]+)>(?P<sub_alt>[ACGTN]+)"
    r"|del(?P<del_ref>[ACGTN]*)ins(?P<delins_alt>[ACGTN]+)"
    r"|del(?P<del_seq>[ACGTN]*)"
    r"|dup(?P<dup_seq>[ACGTN]*)"
    r"|ins(?P<ins_seq>[ACGTN]+)"
    r"|(?P<inv>inv)"
    r"|(?P<same>=))$",
    re.IGNORECASE,
)
_CHROM = r"(?P<chrom>NC_\d+(?:\.\d+)?|[^\s:_-]+)"
_ALLELE = r"[ACGTN]+|[-.]"
_VCF_LIKE_RE = re.compile(
    rf"^{_CHROM}(?:[:_-]|\s+)(?P<pos>\d+)(?:[:_-]|\s+)"
    rf"(?P<ref>{_ALLELE})?(?:\s*>\s*|[:_/-]|\s+)(?P<alt>(?:{_ALLELE}|\*|<[^>]+>)(?:,(?:{_ALLELE}|\*|<[^>]+>))*)$",
    re.IGNORECASE,
)


# A protein change after c./n./g. HGVS, as ClinVar and reports write it: "... c.5123C>A (p.Ala1708Glu)",
# "c.5123C>A p.(Ala1708Glu)", "c.5123C>A [p.A1708E]". It is dropped: the protein change is derived from the DNA change.
_PROTEIN_SUFFIX = re.compile(r"(?<=\S)\s*[(\[]?\s*p\.\(?[^\s()\[\]]*\)?\s*[)\]]?\s*$", re.IGNORECASE)


def _without_protein(raw: str) -> str:
    if not re.search(r":[cngm]\.", raw, re.IGNORECASE):
        return raw
    return _PROTEIN_SUFFIX.sub("", raw)


def parse(text: str) -> ParsedInput:
    raw = text.strip()
    if not raw:
        raise NormalizationError("Empty input")

    if _RSID_RE.match(raw):
        return ParsedInput("rsid", [RsId(raw.lower())], [])

    if "\t" in raw:
        fields = raw.split("\t")
        if len(fields) >= 5 and fields[1].strip().isdigit():
            items, warnings = _split_alts(fields[0], int(fields[1]), fields[3], fields[4])
            return ParsedInput("vcf_line", items, warnings)

    compact = _without_protein(raw).replace(" ", "")
    hgvs = _HGVS_RE.match(compact)
    if hgvs:
        if hgvs.group("type").lower() in "gm":
            return ParsedInput("hgvs_genomic", [_parse_genomic(hgvs)], [])
        return ParsedInput("hgvs_transcript", [TranscriptHgvs(compact)], [])

    vcf = _VCF_LIKE_RE.match(raw)
    if vcf:
        items, warnings = _split_alts(vcf.group("chrom"), int(vcf.group("pos")), vcf.group("ref") or "", vcf.group("alt"))
        return ParsedInput("vcf_like", items, warnings)

    raise NormalizationError(
        f"Unrecognised variant notation: {raw!r}. Expected chrom-pos-ref-alt, a VCF line, "
        "HGVS (g./c./n.) or an rsID."
    )


def _resolve_chrom(name: str):
    if name.upper().startswith("NC_"):
        return chrom_from_accession(name)
    return canonical_chrom(name), None


def _clean_allele(allele: str) -> str:
    allele = allele.strip().upper()
    return "" if allele in ("-", ".") else allele


def _split_alts(chrom_name: str, pos: int, ref: str, alts: str):
    chrom, build_hint = _resolve_chrom(chrom_name)
    ref = _clean_allele(ref)
    items: List[Parsed] = []
    warnings: List[str] = []
    for alt in alts.split(","):
        alt = alt.strip()
        if alt == "*":
            warnings.append("Skipped '*' allele (spanning deletion, described by another record).")
            continue
        if alt.startswith("<"):
            raise NormalizationError(f"Symbolic allele {alt} cannot be normalized to sequence.")
        if alt == "." and len(alts.split(",")) == 1:
            raise NormalizationError("ALT is '.', so this record is not a variant.")
        items.append(VcfLike(chrom, pos, ref, _clean_allele(alt), build_hint))
    if not items:
        raise NormalizationError("No usable ALT allele.")
    return items, warnings


def _parse_genomic(match: re.Match) -> GenomicHgvs:
    chrom, build_hint = _resolve_chrom(match.group("ref_seq"))
    body = _G_BODY_RE.match(match.group("body"))
    if not body:
        raise NormalizationError(
            f"Unsupported HGVS genomic edit: {match.group('body')}. "
            "Supported: substitution, del, dup, ins, delins, inv."
        )
    start = int(body.group("start"))
    end = int(body.group("end") or start)
    if end < start:
        raise NormalizationError(f"HGVS range {start}_{end} is reversed.")

    def up(name: str) -> str:
        return (body.group(name) or "").upper()

    if body.group("sub_ref"):
        edit, ref, alt = "sub", up("sub_ref"), up("sub_alt")
        if len(ref) != end - start + 1:
            raise NormalizationError(f"Reference {ref} does not span {start}_{end}.")
    elif body.group("delins_alt"):
        edit, ref, alt = "delins", up("del_ref"), up("delins_alt")
    elif body.group("del_seq") is not None:
        edit, ref, alt = "del", up("del_seq"), ""
    elif body.group("dup_seq") is not None:
        edit, ref, alt = "dup", up("dup_seq"), ""
    elif body.group("ins_seq"):
        edit, ref, alt = "ins", "", up("ins_seq")
        if end != start + 1:
            raise NormalizationError("An HGVS insertion must sit between two adjacent positions (e.g. 100_101insA).")
    elif body.group("inv"):
        edit, ref, alt = "inv", "", ""
    else:
        raise NormalizationError("'=' means no change, so there is no variant to normalize.")
    return GenomicHgvs(chrom, start, end, edit, ref, alt, build_hint)
