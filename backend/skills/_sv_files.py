"""Readers for population SV files kept on disk (DATA folder): a VCF of structural variants with
allele frequencies (CoLoRSdb) and the DGV Gold Standard GFF3. Both give records in the shape
gnomad_sv.summarize and gnomad_sv.summarize_points match against, so the CNV and SV rules treat
every population source alike. Files are read once and again only when they change.
"""

import gzip
import re
from pathlib import Path
from typing import Any, Dict, Iterable, List, Optional

from appenv import env as app_env

BACKEND_DIR = Path(__file__).resolve().parent.parent
DATA_DIRS = [BACKEND_DIR.parent / "DATA", BACKEND_DIR / "DATA"]
MIN_SV_LENGTH = 50  # sequence-resolved records shorter than this are small variants, not SVs
_cache: Dict[str, Dict[str, Any]] = {}  # path -> {mtime, by_chrom}

_BND = re.compile(r"[\[\]](?:chr)?([^:\[\]]+):(\d+)[\[\]]")
_TYPES = {"DEL": "DEL", "DUP": "DUP", "DUP:TANDEM": "DUP", "INS": "INS", "INV": "INV", "BND": "BND", "TRA": "BND",
          "CTX": "BND", "CPX": "CPX", "CNV": None}


def find(env: str, patterns: Iterable[str]) -> Optional[Path]:
    """The file named by VARIANT_INTERPRETER_<env>, else the first DATA-folder file matching a pattern."""
    if app_env(env):
        return Path(app_env(env))
    for folder in DATA_DIRS:
        for pattern in patterns:
            hits = sorted(p for p in folder.glob(pattern) if not p.name.endswith((".tbi", ".csi")))
            if hits:
                return hits[0]
    return None


def _open(path: Path):
    with open(path, "rb") as fh:
        magic = fh.read(2)
    return gzip.open(path, "rt", encoding="utf-8", errors="replace") if magic == b"\x1f\x8b" else \
        open(path, encoding="utf-8", errors="replace")


def _cached(path: Path, parse) -> Dict[str, List[Dict[str, Any]]]:
    mtime = path.stat().st_mtime
    hit = _cache.get(str(path))
    if hit and hit["mtime"] == mtime:
        return hit["by_chrom"]
    by_chrom = parse(path)
    _cache[str(path)] = {"mtime": mtime, "by_chrom": by_chrom}
    return by_chrom


def _num(x: Optional[str]) -> Optional[float]:
    try:
        return float(x.split(",")[0]) if x not in (None, "", ".") else None
    except ValueError:
        return None


def _count_genotypes(fmt: str, samples: List[str]):
    """ALT and called alleles over the samples' GT, for a VCF without AC/AN/AF."""
    keys = fmt.split(":")
    if "GT" not in keys:
        return None, None
    i = keys.index("GT")
    ac = an = 0
    for sample in samples:
        parts = sample.split(":")
        for allele in re.split(r"[/|]", parts[i] if i < len(parts) else "."):
            if allele not in (".", ""):
                an += 1
                ac += allele != "0"
    return (ac, an) if an else (None, None)


def _vcf_record(fields: List[str]) -> Optional[Dict[str, Any]]:
    chrom, pos, vid, ref, alt, _, filt, info = fields[:8]
    if filt not in ("PASS", "."):
        return None
    alt = alt.split(",")[0]
    kv: Dict[str, str] = {}
    for item in info.split(";"):
        k, _, val = item.partition("=")
        kv[k] = val
    raw = (kv.get("SVTYPE") or "").upper()
    if not raw and alt.startswith("<") and alt.endswith(">"):
        raw = alt[1:-1].upper()
    if not raw:  # a sequence-resolved record: the length change decides
        diff = len(alt) - len(ref)
        raw = "INS" if diff >= MIN_SV_LENGTH else "DEL" if -diff >= MIN_SV_LENGTH else ""
    sv_type = _TYPES.get(raw, _TYPES.get(raw.split(":")[0]))
    if not sv_type:
        return None
    start = int(pos) + (1 if sv_type in ("DEL", "DUP", "INV", "CPX") else 0)  # the base after the VCF padding base
    end = _num(kv.get("END"))
    svlen = _num(kv.get("SVLEN"))
    if end is None:
        if sv_type == "DEL" and not alt.startswith("<") and len(ref) > len(alt):
            end = int(pos) + len(ref) - 1
        elif svlen is not None and sv_type in ("DEL", "DUP", "INV", "CPX"):
            end = start + abs(svlen) - 1
        else:
            end = int(pos)
    chrom2, pos2 = kv.get("CHR2"), _num(kv.get("END2") or kv.get("POS2"))
    if sv_type == "BND":
        m = _BND.search(alt)
        if m:
            chrom2, pos2 = m.group(1), int(m.group(2))
        elif chrom2 and pos2 is None:
            pos2 = end
    af = _num(kv.get("AF"))
    ac, an = _num(kv.get("AC")), _num(kv.get("AN"))
    if af is None and ac is None and len(fields) > 9:  # no frequency in INFO: count the genotypes
        ac, an = _count_genotypes(fields[8], fields[9:])
    if af is None and ac is not None and an:
        af = ac / an
    if af is None:
        return None
    return {"variant_id": vid if vid != "." else f"{chrom}-{pos}-{sv_type}", "type": sv_type, "chrom": chrom,
            "chrom2": chrom2.removeprefix("chr") if chrom2 else None, "pos": start, "end": int(end),
            "pos2": int(pos2) if pos2 is not None else None, "af": af,
            "ac": int(ac) if ac is not None else None, "an": int(an) if an is not None else None, "filters": ["PASS"]}


def load_vcf(path: Path) -> Dict[str, List[Dict[str, Any]]]:
    """PASS structural variants with an allele frequency, by chromosome (no 'chr' prefix)."""
    def parse(p: Path) -> Dict[str, List[Dict[str, Any]]]:
        by_chrom: Dict[str, List[Dict[str, Any]]] = {}
        with _open(p) as fh:
            for line in fh:
                if line.startswith("#"):
                    continue
                fields = line.rstrip("\n\r").split("\t")
                if len(fields) < 8:
                    continue
                rec = _vcf_record(fields)
                if rec:
                    rec["chrom"] = rec["chrom"].removeprefix("chr")
                    by_chrom.setdefault(rec["chrom"], []).append(rec)
        return by_chrom
    return _cached(path, parse)


def _attrs(text: str) -> Dict[str, str]:
    out = {}
    for item in text.split(";"):
        k, _, val = item.partition("=")
        out[k.strip().lower()] = val.strip()
    return out


def _percent(x: Optional[str]) -> Optional[float]:
    if not x:
        return None
    try:
        v = float(x.rstrip("%"))
    except ValueError:
        return None
    return v / 100 if x.endswith("%") or v > 1 else v


def load_dgv_gs(path: Path) -> Dict[str, List[Dict[str, Any]]]:
    """DGV Gold Standard variants (one per ID; its rows give the outer and inner boundaries), by chromosome.
    The inner boundary (smallest region shared by the merged calls) is used; Loss is DEL, Gain is DUP."""
    def parse(p: Path) -> Dict[str, List[Dict[str, Any]]]:
        seen: Dict[str, Dict[str, Any]] = {}
        with _open(p) as fh:
            for line in fh:
                if line.startswith("#"):
                    continue
                f = line.rstrip("\n\r").split("\t")
                if len(f) < 9:
                    continue
                a = _attrs(f[8])
                sub = (a.get("variant_sub_type") or "").lower()
                sv_type = "DEL" if sub in ("loss", "deletion") else "DUP" if sub in ("gain", "duplication") else None
                vid = a.get("id") or a.get("name") or f"{f[0]}:{f[3]}-{f[4]}"
                if not sv_type or vid in seen:
                    continue
                start = int(_num(a.get("inner_start")) or f[3])
                end = int(_num(a.get("inner_end")) or f[4])
                tested = _num(a.get("number_of_unique_samples_tested") or a.get("num_unique_samples_tested"))
                carriers = _num(a.get("num_samples") or a.get("number_of_samples"))
                freq = _percent(a.get("frequency"))
                if freq is None and carriers is not None and tested:
                    freq = carriers / tested
                if freq is None:
                    continue
                seen[vid] = {"variant_id": vid, "type": sv_type, "chrom": f[0].removeprefix("chr"), "chrom2": None,
                             "pos": start, "end": end, "af": freq, "ac": int(carriers) if carriers is not None else None,
                             "an": int(tested) if tested is not None else None, "filters": ["PASS"],
                             "studies": a.get("num_studies")}
        by_chrom: Dict[str, List[Dict[str, Any]]] = {}
        for rec in seen.values():
            by_chrom.setdefault(rec["chrom"], []).append(rec)
        return by_chrom
    return _cached(path, parse)
