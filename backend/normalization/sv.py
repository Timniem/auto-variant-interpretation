"""Structural variants: parsing and normalization.

A large deletion or duplication has no single canonical spelling the way a small
variant does: callers report imprecise breakpoints, symbolic alleles (<DEL>) carry
no sequence to left-align, and arrays report probe boundaries. So a structural
variant is normalized to a breakpoint record instead of chrom-pos-ref-alt:

    build, chrom, start..end (1-based, inclusive, the affected bases), the type, copy
    number, the uncertainty around each breakpoint (outer/inner intervals), and for
    a breakend its mate (the other side of the junction).

Types and how they are interpreted:

    DEL, DUP   CNVs (kind "cnv"): copy-number change of start..end, scored with the
               ACMG/ClinGen CNV points (services/cnv_rules.py)
    INV        inversion of start..end: the sequence is kept, the two breakpoints may cut genes
    INS        insertion after `pos` (mobile element or other sequence), `svlen` bases
    BND        a junction between chrom:pos and mate_chrom:mate_pos (translocation, or a
               rearrangement the caller wrote as breakends)
    CPX        complex rearrangement over start..end (GATK-SV CPX, with CPX_TYPE in `subtype`)
    INV, INS, BND and CPX are kind "sv", interpreted by their breakpoints (services/sv_rules.py).
    TR         tandem repeat at start..end with `repeat_count` copies of `motif` in this allele (kind "tr"),
               interpreted against known disease repeat loci (services/tr_rules.py)

Databases are matched by overlap or breakpoint distance, not by an exact key.
Accepted inputs, one event each:

    VCF record with a symbolic ALT   7  117480024  .  N  <DEL>  .  PASS  SVTYPE=DEL;END=117668665  GT:CN  0/1:1
                                     (<DEL>, <DUP>, <DUP:TANDEM>, <CNV>, <CN0>, <CN1>, <CN3>..., <INV>, <INS>,
                                     <INS:ME:ALU>, <CPX>, <BND>/<TRA>/<CTX> with CHR2; END or SVLEN,
                                     CIPOS/CIEND, FORMAT or INFO CN)
    VCF tandem repeat                4  3074876  .  C  <CNV:TR>  .  PASS  END=3074933;RUS=CAG;RUC=45  (VCF 4.4: RUS with
                                     RUC or RB, RN per allele); ExpansionHunter <STR45> with RU; TRGT sequence
                                     alleles with TRID and MOTIFS (count from FORMAT MC, else allele length / motif)
    VCF breakend                     2  321681  bnd_W  G  G]17:198982]  .  PASS  SVTYPE=BND;MATEID=bnd_Y
    sequence-resolved VCF record     a deletion or insertion of at least SV_MIN_LENGTH bases
    ISCN (array or sequencing)       arr[GRCh38] 7q31.2(117480025_117668665)x1
    region and type                  chr7:117,480,025-117,668,665 del   (del, dup, loss, gain, inv, x1, cn=3, <DEL>)
    genomic HGVS                     NC_000007.14:g.(117470000_117480025)_(117668665_117680000)del
                                     NC_000007.14:g.117480025_117668665dup / inv  (at least SV_MIN_LENGTH long)
"""

import re
import urllib.error
import urllib.parse
from typing import Dict, List, Literal, Optional, Tuple

from .chromosomes import canonical_build, canonical_chrom, chrom_from_accession, is_primary_chrom
from .models import NormalizationError, NormalizedVariant

# Exact-coordinate deletions, duplications, inversions and insertions at least this long are interpreted as
# structural variants; shorter ones stay small variants (VEP, SpliceAI and the ACMG sequence-variant rules
# handle them better).
SV_MIN_LENGTH = 1000

SvType = Literal["DEL", "DUP", "INV", "INS", "BND", "CPX", "TR"]
CNV_TYPES = ("DEL", "DUP")
CHAINS = {"cnv": "cnv", "sv": "sv", "tr": "tr"}  # the chain each structural kind is interpreted with


class NormalizedSV(NormalizedVariant):
    """A structural variant. `pos` is the first affected base, `end` the last (for INS and BND both are the
    breakpoint; an insertion lies between `pos` and `pos + 1`).

    `ref` is the base before the event when the input gave one (VCF padding base), else "N";
    `alt` is the symbolic allele, e.g. "<DEL>", or the breakend notation as written.
    """

    kind: Literal["cnv", "sv", "tr"] = "cnv"
    end: int
    sv_type: SvType
    copy_number: Optional[int] = None
    ploidy: int = 2  # expected copies at this locus (assumed: the sex is not known)
    outer_start: Optional[int] = None  # earliest possible start (None: unknown, "?")
    inner_start: Optional[int] = None  # latest possible start
    inner_end: Optional[int] = None
    outer_end: Optional[int] = None
    precise: bool = False
    mate_chrom: Optional[str] = None  # BND: the other side of the junction
    mate_pos: Optional[int] = None
    svlen: Optional[int] = None  # INS: inserted bases, when known
    subtype: Optional[str] = None  # INS: mobile element (ALU, LINE1, SVA) or "sequence"; CPX: CPX_TYPE
    motif: Optional[str] = None  # TR: repeat unit as written (several joined with "+")
    repeat_count: Optional[float] = None  # TR: copies of the motif in this allele
    ref_count: Optional[float] = None  # TR: copies in the reference, when the caller gives it

    @property
    def length(self) -> int:
        if self.sv_type == "INS":
            return self.svlen or 0
        if self.sv_type == "BND":
            return 0
        return self.end - self.pos + 1

    @property
    def cnv(self) -> str:
        return {"DEL": "loss", "DUP": "gain"}.get(self.sv_type, self.sv_type.lower())

    @property
    def variant_id(self) -> str:
        """7-117480025-117668665-DEL, 3-1000-INS-ALU-300, 2-321681-17-198982-BND, 4-3074877-3074933-TR-CAG-45"""
        if self.sv_type == "TR":
            return f"{self.chrom}-{self.pos}-{self.end}-TR-{self.motif or 'N'}-{self.repeat_count or 0:g}"
        if self.sv_type == "BND":
            return f"{self.chrom}-{self.pos}-{self.mate_chrom or '?'}-{self.mate_pos or '?'}-BND"
        if self.sv_type == "INS":
            return "-".join(str(p) for p in (self.chrom, self.pos, "INS", self.subtype if self.subtype != "sequence" else None,
                                             self.svlen) if p)
        return f"{self.chrom}-{self.pos}-{self.end}-{self.sv_type}"

    @property
    def region(self) -> str:
        return f"{self.chrom}:{self.pos}-{self.end}"

    def breakpoints(self) -> List[Tuple[str, int]]:
        """(chrom, position) of each breakpoint: both ends of an interval, the insertion site, both sides of a junction."""
        if self.sv_type == "INS":
            return [(self.chrom, self.pos)]
        if self.sv_type == "BND":
            return [(self.chrom, self.pos)] + ([(self.mate_chrom, self.mate_pos)] if self.mate_chrom and self.mate_pos else [])
        return [(self.chrom, self.pos), (self.chrom, self.end)]


def is_sv(variant: NormalizedVariant) -> bool:
    """Any structural variant (CNV or other)."""
    return getattr(variant, "kind", None) in CHAINS


def is_cnv(variant: NormalizedVariant) -> bool:
    return getattr(variant, "kind", None) == "cnv"


def is_tr(variant: NormalizedVariant) -> bool:
    return getattr(variant, "kind", None) == "tr"


def is_mito(variant: NormalizedVariant) -> bool:
    """A small variant in the mitochondrial genome (chrM, rCRS)."""
    return not getattr(variant, "kind", None) and getattr(variant, "chrom", None) == "MT"


def structural_chain(variant: NormalizedVariant) -> Optional[str]:
    """The chain a structural or mitochondrial variant is always interpreted with; None for a nuclear small variant."""
    return CHAINS.get(getattr(variant, "kind", None) or "") or ("mito" if is_mito(variant) else None)


# ---------------------------------------------------------------- parsing

_TYPE_WORDS = {
    "del": "DEL", "deletion": "DEL", "loss": "DEL", "<del>": "DEL", "cnv_loss": "DEL", "copy_number_loss": "DEL",
    "dup": "DUP", "duplication": "DUP", "gain": "DUP", "<dup>": "DUP", "<dup:tandem>": "DUP", "cnv_gain": "DUP",
    "copy_number_gain": "DUP", "amp": "DUP", "amplification": "DUP",
    "inv": "INV", "inversion": "INV", "<inv>": "INV", "cpx": "CPX", "complex": "CPX", "<cpx>": "CPX",
}
_BND_TYPES = {"BND", "TRA", "CTX"}
_ME = {"ALU": "ALU", "LINE1": "LINE1", "L1": "LINE1", "SVA": "SVA", "HERV": "HERV", "MT": "NUMT"}

_ISCN_RE = re.compile(
    r"^(?:arr|seq)\s*\[\s*(?P<build>[^\]]+?)\s*\]\s*"
    r"(?P<band>(?P<chrom>[1-9]|1\d|2[0-2]|X|Y)(?:[pq][\d.]*)*)\s*"
    r"\(\s*(?P<start>[\d,]+)\s*[_-]\s*(?P<end>[\d,]+)\s*\)\s*x\s*(?P<cn>\d+)\s*$",
    re.IGNORECASE,
)
_REGION_RE = re.compile(
    r"^(?:(?P<t1>[<>:\w=]+)\s+)?(?:chr)?(?P<chrom>[0-9]{1,2}|[XYxy]|MT|M)\s*:\s*(?:g\.)?"
    r"(?P<start>[\d,]+)\s*(?:-|_|\.\.)\s*(?P<end>[\d,]+)\s*(?P<t2>[<>:\w=]+)?\s*$",
    re.IGNORECASE,
)
_HGVS_RE = re.compile(
    r"^(?P<seq>[^:\s]+):g\."
    r"(?:\((?P<os>\?|\d+)_(?P<is>\?|\d+)\)|(?P<s>\d+))"
    r"_"
    r"(?:\((?P<ie>\?|\d+)_(?P<oe>\?|\d+)\)|(?P<e>\d+))"
    r"(?P<edit>del|dup|inv)(?:[ACGTN]*)$",
    re.IGNORECASE,
)
_CN_WORD = re.compile(r"^(?:x|cn=?|copy_number=?)(\d+)$", re.IGNORECASE)
_BRACKET = re.compile(r"([\[\]])(?:chr)?([^:\[\]]+):(\d+)([\[\]])")


def _int(text: str) -> int:
    return int(text.replace(",", ""))


def _ploidy(chrom: str) -> int:
    return 1 if chrom == "Y" else 2


def _type_from_cn(cn: int, chrom: str, warnings: List[str]) -> str:
    ploidy = _ploidy(chrom)
    if chrom == "X":
        warnings.append("Copy number on X read against two copies (female); in a male one copy of X is normal.")
    if cn < ploidy:
        return "DEL"
    if cn > ploidy:
        return "DUP"
    raise NormalizationError(f"Copy number {cn} is the normal number of copies of chromosome {chrom}, so there is no CNV.")


def _type_word(word: Optional[str]) -> Tuple[Optional[str], Optional[int]]:
    """(SV type or None, copy number or None) from a region's type word."""
    if not word:
        return None, None
    w = word.strip().lower()
    if w in _TYPE_WORDS:
        return _TYPE_WORDS[w], None
    m = _CN_WORD.match(w)
    if m:
        return None, int(m.group(1))
    raise NormalizationError(f"Unknown SV type '{word}': use del, dup, inv, loss, gain or a copy number such as x1.")


def _info(field: str) -> Dict[str, str]:
    out = {}
    for part in field.split(";"):
        if part:
            key, _, value = part.partition("=")
            out[key.strip().upper()] = value.strip() if value else "true"
    return out


def _pair(text: Optional[str]) -> Optional[Tuple[int, int]]:
    try:
        a, b = (int(x) for x in (text or "").split(",")[:2])
        return a, b
    except ValueError:
        return None


def _sample_cn(fields: List[str]) -> Optional[int]:
    if len(fields) < 10:
        return None
    keys, values = fields[8].split(":"), fields[9].split(":")
    if "CN" in keys and keys.index("CN") < len(values):
        try:
            return int(float(values[keys.index("CN")]))
        except ValueError:
            return None
    return None


def _chrom(name: str) -> str:
    chrom = canonical_chrom(name)
    if not is_primary_chrom(chrom) or chrom == "MT":
        raise NormalizationError(f"Structural variants on {chrom} are not supported (chromosomes 1-22, X and Y only).")
    return chrom


def _event(chrom: str, start: int, end: int, sv_type: str, cn: Optional[int], fmt: str, warnings: List[str],
           ref: str = "N", build: Optional[str] = None, outer: Tuple[Optional[int], Optional[int]] = (None, None),
           inner: Tuple[Optional[int], Optional[int]] = (None, None), precise: bool = False, alt: Optional[str] = None,
           mate: Tuple[Optional[str], Optional[int]] = (None, None), svlen: Optional[int] = None,
           subtype: Optional[str] = None, repeat: Optional[Dict] = None) -> Dict:
    chrom = _chrom(chrom)
    if end < start:
        raise NormalizationError(f"The event ends ({end}) before it starts ({start}).")
    return {"chrom": chrom, "start": start, "end": end, "sv_type": sv_type, "copy_number": cn, "format": fmt,
            "warnings": warnings, "ref": ref, "build": build, "outer": outer, "inner": inner, "precise": precise,
            "alt": alt or f"<{sv_type}>", "mate": (_chrom(mate[0]) if mate[0] else None, mate[1]), "svlen": svlen,
            "subtype": subtype, "repeat": repeat or {}}


def _cis(info: Dict[str, str], start: int, end: int) -> Tuple[Tuple, Tuple, bool]:
    cipos, ciend = _pair(info.get("CIPOS")), _pair(info.get("CIEND"))
    outer = (start + cipos[0] if cipos else None, end + ciend[1] if ciend else None)
    inner = (start + cipos[1] if cipos else None, end + ciend[0] if ciend else None)
    precise = "IMPRECISE" not in info and not cipos and not ciend
    return outer, inner, precise


def _breakend(chrom: str, pos: int, ref: str, alt: str, info: Dict[str, str]) -> Dict:
    m = _BRACKET.search(alt)
    mate: Tuple[Optional[str], Optional[int]] = (None, None)
    if m:
        mate = (m.group(2), int(m.group(3)))
    elif info.get("CHR2") and (info.get("POS2") or info.get("END2") or info.get("END", "")).isdigit():
        mate = (info["CHR2"], int(info.get("POS2") or info.get("END2") or info["END"]))
    warnings = [] if mate[0] else ["Single breakend: the other side of the junction is unknown."]
    outer, inner, precise = _cis(info, pos, pos)
    return _event(chrom, pos, pos, "BND", None, "vcf_breakend", warnings, ref=ref[:1].upper() or "N", alt=alt,
                  mate=mate, outer=outer, inner=inner, precise=precise)


def _floats(text: Optional[str]) -> List[Optional[float]]:
    out: List[Optional[float]] = []
    for x in (text or "").split(","):
        try:
            out.append(float(x))
        except ValueError:
            out.append(None)
    return out if text else []


def _sample(fields: List[str]) -> Dict[str, str]:
    """The first sample's FORMAT values by key."""
    return dict(zip(fields[8].split(":"), fields[9].split(":"))) if len(fields) > 9 else {}


def _repcn(sample: Dict[str, str], allele: int) -> Optional[float]:
    """ExpansionHunter FORMAT REPCN ("14/15", in GT order): the copies of alt allele `allele` (1-based)."""
    gt, counts = re.split(r"[/|]", sample.get("GT", "")), sample.get("REPCN", "").split("/")
    if str(allele) in gt and len(counts) == len(gt):
        return _floats(counts[gt.index(str(allele))])[0]
    return None


def _tr_symbolic(chrom: str, pos: int, ref: str, label: str, alt: str, i: int, info: Dict[str, str],
                 sample: Optional[Dict[str, str]] = None) -> Dict:
    """<CNV:TR> (VCF 4.4, or ExpansionHunter's fields under a <CNV:TR> allele as written by e.g. the VIP pipeline)
    or ExpansionHunter <STRn>. POS is the padding base before the repeat."""
    end_text = info.get("END", "")
    if not end_text.isdigit():
        raise NormalizationError(f"<{label}> without END: the repeat's reference span is unknown.")
    start, end = pos + 1, int(end_text)
    ref_count = _floats(info.get("REF"))[0] if info.get("REF") else None  # ExpansionHunter: reference copies
    m = re.fullmatch(r"STR(\d+)", label)
    if m:  # ExpansionHunter: <STR45> is 45 copies of RU
        motifs, count = [info.get("RU", "").upper()], float(m.group(1))
    else:
        # VCF 4.4: RN repeat sequences per allele; RUS/RUC/RB list them allele after allele.
        rns = [int(x) if x is not None else 1 for x in _floats(info.get("RN"))] or None
        n = rns[i] if rns and i < len(rns) else 1
        first = sum(rns[:i]) if rns else i
        all_rus = [u.upper() for u in info.get("RUS", "").split(",") if u]
        if len(all_rus) == 1 and first > 0:
            first = 0  # one motif written once for every allele
        motifs = all_rus[first:first + n]
        rucs = _floats(info.get("RUC"))[first:first + n] if info.get("RUC") else []
        rbs = _floats(info.get("RB"))[first:first + n] if info.get("RB") else []
        repcn = _repcn(sample or {}, i + 1)
        if rucs and None not in rucs:
            count = sum(rucs)
        elif rbs and None not in rbs and motifs:
            count = sum(b / len(u) for b, u in zip(rbs, motifs))
        elif repcn is not None and info.get("RU"):  # ExpansionHunter fields: RU motif, FORMAT REPCN per allele
            motifs, count = [info["RU"].upper()], repcn
        else:
            raise NormalizationError(f"<{label}> without RUC, RB or FORMAT REPCN: the number of repeat units in the allele "
                                     "is unknown.")
    if not motifs or not all(motifs):
        raise NormalizationError(f"<{label}> without a repeat unit (RUS or RU).")
    return _event(chrom, start, end, "TR", None, "vcf_repeat", [], ref=ref[:1].upper() or "N", alt=alt, precise=True,
                  repeat={"motif": "+".join(motifs), "count": round(count, 2), "ref_count": ref_count})


def _tr_trgt(fields: List[str], info: Dict[str, str]) -> List[Dict]:
    """TRGT: REF and ALT are the whole repeat region; MOTIFS names the units, FORMAT MC counts them per allele."""
    chrom, pos, ref, alts = fields[0], int(fields[1]), fields[3], fields[4].split(",")
    motifs = [m.upper() for m in info["MOTIFS"].split(",") if m]
    end = int(info["END"]) if info.get("END", "").isdigit() else pos + len(ref) - 1
    gt, mc = [], []
    if len(fields) > 9:
        keys, values = fields[8].split(":"), fields[9].split(":")
        sample = dict(zip(keys, values))
        gt, mc = re.split(r"[/|]", sample.get("GT", "")), sample.get("MC", "").split(",")
    events = []
    for i, alt in enumerate(alts, 1):
        if alt in (".", "*"):
            continue
        count, warnings = None, []
        if str(i) in gt and len(mc) == len(gt):
            parts = [x for x in re.split(r"[_]", mc[gt.index(str(i))]) if x.isdigit()]
            count = float(sum(int(x) for x in parts)) if parts else None
        if count is None:
            count = round(len(alt) / len(motifs[0]), 2)
            warnings.append("Repeat count estimated from the allele length (no MC field).")
        ref_count = round(len(ref) / len(motifs[0]), 2)
        events.append(_event(chrom, pos, end, "TR", None, "vcf_repeat", warnings, ref=ref[:1].upper() or "N",
                             alt=f"<TR:{info.get('TRID', '')}>", precise=True,
                             repeat={"motif": "+".join(motifs), "count": count, "ref_count": ref_count}))
    return events


def _from_vcf(fields: List[str]) -> Optional[List[Dict]]:
    chrom, pos_text, _id, ref, alt_field = fields[:5]
    if not pos_text.isdigit():
        return None
    pos = int(pos_text)
    info = _info(fields[7]) if len(fields) > 7 else {}
    alts = alt_field.split(",")
    symbolic = [a for a in alts if a.startswith("<") and a.endswith(">")]
    svtype = info.get("SVTYPE", "").upper()
    if any(c in alt_field for c in "[]") or (svtype == "BND" and not symbolic):
        return [_breakend(chrom, pos, ref, a, info) for a in alts]
    if not symbolic and info.get("TRID") and info.get("MOTIFS"):
        return _tr_trgt(fields, info)
    if not symbolic:
        # Sequence-resolved: only a large deletion or insertion is an SV; everything else is a small variant.
        if len(alts) == 1 and set((ref + alts[0]).upper()) <= set("ACGTN") and ref[:1].upper() == alts[0][:1].upper():
            alt = alts[0]
            if len(ref) - len(alt) >= SV_MIN_LENGTH:
                return [_event(chrom, pos + len(alt), pos + len(ref) - 1, "DEL", None, "vcf_sequence", [],
                               ref=ref[0].upper(), precise=True)]
            if len(alt) - len(ref) >= SV_MIN_LENGTH and len(ref) == 1:
                return [_event(chrom, pos, pos, "INS", None, "vcf_sequence", [], ref=ref.upper(), precise=True,
                               svlen=len(alt) - 1, subtype="sequence", alt="<INS>")]
        return None

    warnings: List[str] = []
    svlens = [s for s in info.get("SVLEN", "").split(",") if s and s != "."]
    sample_cn = _sample_cn(fields)
    events = []
    for i, alt in enumerate(alts):
        label = alt.strip("<>").upper()
        parts = label.split(":")
        base = parts[0]
        svlen = abs(int(float(svlens[min(i, len(svlens) - 1)]))) if svlens else None
        padding = ref[:1].upper() or "N"
        if base in _BND_TYPES:
            events.append(_breakend(chrom, pos, ref, alt, info))
            continue
        if label.startswith("CNV:TR") or re.fullmatch(r"STR\d+", label):
            events.append(_tr_symbolic(chrom, pos, ref, label, alt, i, info, _sample(fields)))
            continue
        if base == "INS":
            me = _ME.get(parts[2]) if len(parts) > 2 and parts[1] == "ME" else None
            me = me or (_ME.get(parts[1]) if len(parts) > 1 else None)
            outer, inner, precise = _cis(info, pos, pos)
            events.append(_event(chrom, pos, pos, "INS", None, "vcf_symbolic", list(warnings), ref=padding, alt=alt,
                                 svlen=svlen,
                                 subtype=me or "sequence", outer=outer, inner=inner, precise=precise))
            continue
        cn: Optional[int] = None
        if re.fullmatch(r"CN\d+", base):
            cn = int(base[2:])
        elif base in ("DEL", "DUP", "CNV"):
            cn = sample_cn if sample_cn is not None else (int(float(info["CN"])) if re.fullmatch(r"\d+(\.\d+)?", info.get("CN", "")) else None)
        elif base not in ("INV", "CPX"):
            raise NormalizationError(f"Unknown symbolic allele <{label}>.")
        if base in ("DEL", "DUP", "INV", "CPX"):
            sv_type = base
        elif cn is None:
            raise NormalizationError(f"<{label}> without a copy number (FORMAT or INFO CN): cannot tell a loss from a gain.")
        else:
            sv_type = _type_from_cn(cn, canonical_chrom(chrom), warnings)
        if info.get("END", "").isdigit():
            end = int(info["END"])
        elif svlen is not None:
            end = pos + svlen
        else:
            raise NormalizationError(f"<{label}> without END or SVLEN: the end of the event is unknown.")
        start = pos + 1  # POS is the padding base before the event
        outer, inner, precise = _cis(info, start, end)
        events.append(_event(chrom, start, end, sv_type, cn if sv_type in CNV_TYPES else None, "vcf_symbolic",
                             list(warnings), ref=padding, outer=outer, inner=inner, precise=precise,
                             subtype=info.get("CPX_TYPE") if sv_type == "CPX" else None))
    return events


def parse_sv(text: str) -> Optional[List[Dict]]:
    """The structural variants `text` describes, or None when it is not an SV notation (then it is a small variant)."""
    s = text.strip()
    fields = s.split("\t") if "\t" in s else s.split()
    if len(fields) >= 5 and fields[1].isdigit():
        return _from_vcf(fields)

    m = _ISCN_RE.match(s)
    if m:
        warnings: List[str] = []
        chrom, cn = m.group("chrom").upper(), int(m.group("cn"))
        sv_type = _type_from_cn(cn, chrom, warnings)
        return [_event(chrom, _int(m.group("start")), _int(m.group("end")), sv_type, cn, "iscn", warnings,
                       build=canonical_build(m.group("build")))]

    m = _HGVS_RE.match(s)
    if m:
        seq = m.group("seq")
        if seq.upper().startswith("NC_"):
            chrom, build = chrom_from_accession(seq)
        else:
            chrom, build = canonical_chrom(seq), None
        num = lambda g: None if m.group(g) in (None, "?") else int(m.group(g))  # noqa: E731
        if m.group("s"):
            start = num("s")
            outer_s = inner_s = start
        else:
            outer_s, inner_s = num("os"), num("is")
            start = inner_s if inner_s is not None else outer_s
        if m.group("e"):
            end = num("e")
            outer_e = inner_e = end
        else:
            inner_e, outer_e = num("ie"), num("oe")
            end = inner_e if inner_e is not None else outer_e
        if start is None or end is None:
            raise NormalizationError("Both breakpoints need at least one known position.")
        exact = bool(m.group("s") and m.group("e"))
        if exact and end - start + 1 < SV_MIN_LENGTH:
            return None  # a small deletion, duplication or inversion: the sequence-variant path handles it
        return [_event(chrom, start, end, m.group("edit").upper(), None, "hgvs_genomic", [],
                       build=build, outer=(outer_s, outer_e), inner=(inner_s, inner_e), precise=exact)]

    m = _REGION_RE.match(s)
    if m:
        t1, cn1 = _type_word(m.group("t1"))
        t2, cn2 = _type_word(m.group("t2"))
        sv_type, cn = t1 or t2, cn1 if cn1 is not None else cn2
        warnings = []
        chrom = canonical_chrom(m.group("chrom"))
        if sv_type is None and cn is not None:
            sv_type = _type_from_cn(cn, chrom, warnings)
        if sv_type is None:
            raise NormalizationError("A region needs a type to be an SV: add del, dup, inv, loss, gain or a copy number such as x1.")
        return [_event(chrom, _int(m.group("start")), _int(m.group("end")), sv_type, cn, "region", warnings)]
    return None


# ---------------------------------------------------------------- liftover

def _lift_point(chrom: str, pos: int, source: str, target: str) -> Tuple[str, int]:
    from . import remote  # network access only when lifting over

    region = urllib.parse.quote(f"{chrom}:{pos}..{pos}:1")
    url = f"{remote.ENSEMBL['GRCh38']}/map/human/{source}/{region}/{target}"
    try:
        data = remote._get_json(url, 30.0)
    except (urllib.error.URLError, TimeoutError, ConnectionError) as exc:
        raise NormalizationError(f"Ensembl assembly mapper unreachable for liftover: {exc}")
    mappings = data.get("mappings") or []
    if len(mappings) != 1:
        raise NormalizationError(f"{chrom}:{pos} does not map one-to-one from {source} to {target}.")
    mapped = mappings[0]["mapped"]
    return canonical_chrom(str(mapped["seq_region_name"])), int(mapped["start"])


def lift_interval(chrom: str, start: int, end: int, source: str, target: str) -> Tuple[str, int, int, List[str]]:
    """Lift both breakpoints separately; refuse when they land on different chromosomes."""
    c1, s = _lift_point(chrom, start, source, target)
    c2, e = (c1, s) if end == start else _lift_point(chrom, end, source, target)
    warnings = []
    if c1 != c2:
        raise NormalizationError(f"The breakpoints of {chrom}:{start}-{end} lift to different chromosomes in {target}.")
    if e < s:
        s, e = e, s
        warnings.append(f"The region is inverted in {target}; breakpoints swapped.")
    old, new = end - start + 1, e - s + 1
    if abs(new - old) > 0.1 * old:
        warnings.append(f"The event is {new:,} bp in {target} but {old:,} bp in {source}; check the breakpoints.")
    return c1, s, e, warnings


# ---------------------------------------------------------------- normalize

def normalize_sv(text: str, build: Optional[str] = None, target_build: Optional[str] = None,
                 allow_remote: bool = True) -> Optional[List[NormalizedSV]]:
    """SV notation -> NormalizedSV records on the target build (GRCh38), or None when `text` is not an SV."""
    events = parse_sv(text)
    if events is None:
        return None
    target = canonical_build(target_build)
    out: List[NormalizedSV] = []
    for ev in events:
        source = canonical_build(ev["build"] or build or target)
        chrom, start, end, warnings = ev["chrom"], ev["start"], ev["end"], list(ev["warnings"])
        (outer_s, outer_e), (inner_s, inner_e) = ev["outer"], ev["inner"]
        mate_chrom, mate_pos = ev["mate"]
        lifted_from = None
        if source != target:
            if not allow_remote:
                raise NormalizationError(f"{text.strip()} is on {source}; liftover to {target} needs remote access.")
            lifted_from = f"{source}:{chrom}-{start}-{end}-{ev['sv_type']}"
            new_chrom, new_start, new_end, lift_warnings = lift_interval(chrom, start, end, source, target)
            shift_s, shift_e = new_start - start, new_end - end
            outer_s, inner_s = (x + shift_s if x is not None else None for x in (outer_s, inner_s))
            inner_e, outer_e = (x + shift_e if x is not None else None for x in (inner_e, outer_e))
            chrom, start, end = new_chrom, new_start, new_end
            if mate_chrom and mate_pos:
                mate_chrom, mate_pos = _lift_point(mate_chrom, mate_pos, source, target)
            warnings += lift_warnings + ["Lifted over by breakpoint; uncertainty ranges shifted with them."]
        sv_type = ev["sv_type"]
        if sv_type == "BND" and mate_chrom and (_order(mate_chrom), mate_pos) < (_order(chrom), start):
            # The same junction is written once per side; keep the lower side first so both records match.
            chrom, start, end, mate_chrom, mate_pos = mate_chrom, mate_pos, mate_pos, chrom, start
        if sv_type == "DUP" and ev["copy_number"] is not None and ev["copy_number"] > _ploidy(chrom) + 1:
            warnings.append(f"Copy number {ev['copy_number']}: an amplification, scored as a duplication.")
        out.append(NormalizedSV(
            kind="cnv" if sv_type in CNV_TYPES else "tr" if sv_type == "TR" else "sv",
            chrom=chrom, pos=start, end=end, ref=ev["ref"], alt=ev["alt"], build=target,
            input=text.strip(), input_format=ev["format"], lifted_from=lifted_from, ref_matches_genome=None,
            left_aligned=False, warnings=warnings, sv_type=sv_type, copy_number=ev["copy_number"],
            ploidy=_ploidy(chrom), outer_start=outer_s, inner_start=inner_s, inner_end=inner_e, outer_end=outer_e,
            precise=ev["precise"], mate_chrom=mate_chrom, mate_pos=mate_pos, svlen=ev["svlen"], subtype=ev["subtype"],
            motif=ev["repeat"].get("motif"), repeat_count=ev["repeat"].get("count"), ref_count=ev["repeat"].get("ref_count"),
        ))
    return out


def _order(chrom: str) -> int:
    return int(chrom) if chrom.isdigit() else {"X": 23, "Y": 24}.get(chrom, 25)


def normalize_any(text: str, build: Optional[str] = None, **kwargs) -> List[NormalizedVariant]:
    """A structural variant when `text` is an SV notation, else the small-variant normalization (core.normalize)."""
    from .core import normalize

    sv = normalize_sv(text, build=build, target_build=kwargs.get("target_build"),
                      allow_remote=kwargs.get("allow_remote", True))
    if sv is not None:
        return sv
    return normalize(text, build=build, **kwargs)
