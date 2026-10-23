"""Readers for the mitochondrial tables kept on disk (DATA folder): MITOMAP's disease and polymorphism
VCFs and MitoTIP's tRNA scores. All are keyed by rCRS position, reference and alternate allele, and
read once and again only when the file changes.

Headers differ between releases, so table columns are found by a normalized name: lower case with
everything but letters and digits removed.
"""

import io
import re
import urllib.parse
import zipfile
from pathlib import Path
from typing import Any, Dict, Iterable, List, Optional, Tuple

from ._sv_files import _open

Key = Tuple[int, str, str]  # (rCRS position, ref, alt)
_cache: Dict[str, Dict[str, Any]] = {}  # path -> {mtime, table}


def _norm(name: str) -> str:
    return re.sub(r"[^a-z0-9]", "", name.lower())


def _cached(path: Path, parse) -> Any:
    mtime = path.stat().st_mtime
    hit = _cache.get(str(path))
    if hit and hit["mtime"] == mtime:
        return hit["table"]
    table = parse(path)
    _cache[str(path)] = {"mtime": mtime, "table": table}
    return table


def _lines(path: Path) -> Iterable[str]:
    """The text lines of a plain, gzipped or zipped (first member) file."""
    if zipfile.is_zipfile(path):
        with zipfile.ZipFile(path) as z:
            name = next(n for n in z.namelist() if not n.endswith("/"))
            with z.open(name) as fh:
                yield from io.TextIOWrapper(fh, encoding="utf-8", errors="replace")
        return
    with _open(path) as fh:
        yield from fh


def _info(field: str) -> Dict[str, str]:
    out = {}
    for part in field.split(";"):
        key, _, value = part.partition("=")
        if key:
            out[_norm(key)] = urllib.parse.unquote(value) if value else "true"
    return out


def load_vcf(path: Path) -> Dict[Key, Dict[str, str]]:
    """A VCF's INFO by (pos, ref, alt), INFO keys normalized; multi-allelic rows are split."""
    def parse(p: Path) -> Dict[Key, Dict[str, str]]:
        table: Dict[Key, Dict[str, str]] = {}
        for line in _lines(p):
            if line.startswith("#") or not line.strip():
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 8 or not fields[1].isdigit():
                continue
            info = _info(fields[7])
            for alt in fields[4].split(","):
                table[(int(fields[1]), fields[3].upper(), alt.upper())] = info
        return table
    return _cached(path, parse)


def load_table(path: Path, columns: Dict[str, List[str]]) -> Dict[Key, Dict[str, str]]:
    """A tab-separated table by (pos, ref, alt). `columns` maps each wanted field to header names it may
    have (normalized); "pos", "ref" and "alt" are required. Rows keep only the wanted fields."""
    def parse(p: Path) -> Dict[Key, Dict[str, str]]:
        table: Dict[Key, Dict[str, str]] = {}
        index: Optional[Dict[str, int]] = None
        for line in _lines(p):
            fields = [f.strip() for f in line.rstrip("\n").split("\t")]
            if index is None:
                header = [_norm(f.lstrip("#")) for f in fields]
                found = {want: next((header.index(n) for n in names if n in header), None) for want, names in columns.items()}
                if None in (found["pos"], found["ref"], found["alt"]):
                    continue  # a comment or title line before the header
                index = {k: i for k, i in found.items() if i is not None}
                continue
            try:
                key = (int(float(fields[index["pos"]])), fields[index["ref"]].upper(), fields[index["alt"]].upper())
            except (ValueError, IndexError):
                continue
            table[key] = {k: fields[i] for k, i in index.items() if i < len(fields)}
        if index is None:
            raise ValueError(f"{p.name}: no header with position, reference and alternate columns")
        return table
    return _cached(path, parse)


def number(x: Optional[str]) -> Optional[float]:
    try:
        return float(x) if x not in (None, "", ".", "-", "NA") else None
    except ValueError:
        return None
