#!/usr/bin/env python3
"""Download the local population files the CNV and SV tools read into the DATA folder (next to backend/).

    python scripts/download_data.py            # all of them, skipping files already there
    python scripts/download_data.py --force    # download again
    python scripts/download_data.py dgv        # only some: decipher, dgv, colorsdb, ncbi, omim

Files:
  decipher  DECIPHER population CNVs  -> DATA/population_cnv_grch38.txt   (deciphergenomics.org, decompressed)
  dgv       DGV Gold Standard         -> DATA/DGV.GS.hg38.gff3            (dgv.tcag.ca)
  colorsdb  CoLoRSdb long-read SVs    -> DATA/CoLoRSdb.GRCh38.<version>.pbsv.jasmine.vcf.gz (+ .tbi; Zenodo,
                                         the latest version of the record, else v1.2.0)
  ncbi      OMIM gene-disease pairs   -> DATA/gene_condition_source_id    (NCBI/ClinVar FTP: OMIM morbid status)
  omim      OMIM entries              -> DATA/mim2gene.txt                (omim.org, the one file OMIM offers without
                                         registration: which genes have an OMIM entry, and their MIM numbers)

No API key is needed for any of them.

Only the Python standard library is used. Check each source's terms of use before redistributing the files.
"""

import argparse
import gzip
import json
import re
import shutil
import sys
import urllib.error
import urllib.request
from pathlib import Path

DATA = Path(__file__).resolve().parent.parent / "DATA"
DECIPHER_URL = "https://www.deciphergenomics.org/files/downloads/population_cnv_grch38.txt.gz"
DGV_URL = "http://dgv.tcag.ca/dgv/docs/DGV.GS.hg38.gff3"
COLORSDB_RECORD = "14814308"  # CoLoRSdb v1.2.0 on Zenodo (Feb 2025); newer versions are found through the API
NCBI_URL = "https://ftp.ncbi.nlm.nih.gov/pub/clinvar/gene_condition_source_id"
OMIM_URL = "https://omim.org/static/omim/data/mim2gene.txt"
COLORSDB_FILE = re.compile(r"^CoLoRSdb\.GRCh38\.(v[\d.]+)\.pbsv\.jasmine\.vcf\.gz(\.tbi)?$")
HEADERS = {"User-Agent": "auto-variant-interpreter/0.1 data download (python-urllib)"}


def fetch(url: str, dest: Path, shown: str = "") -> None:
    """Stream url to dest through a .part file, so an interrupted download never looks complete."""
    part = dest.with_name(dest.name + ".part")
    print(f"  {shown or url}\n  -> {dest}")
    with urllib.request.urlopen(urllib.request.Request(url, headers=HEADERS), timeout=120) as r, open(part, "wb") as out:
        total = int(r.headers.get("Content-Length") or 0)
        done = 0
        while chunk := r.read(1 << 20):
            out.write(chunk)
            done += len(chunk)
            if total:
                print(f"\r  {done / total:6.1%} of {total / 1e6:,.0f} MB", end="", flush=True)
    print()
    part.replace(dest)


def decipher(force: bool) -> None:
    dest = DATA / "population_cnv_grch38.txt"
    if dest.exists() and not force:
        return print(f"DECIPHER: {dest.name} already there")
    print("DECIPHER population CNVs")
    gz = DATA / "population_cnv_grch38.txt.gz"
    fetch(DECIPHER_URL, gz)
    with gzip.open(gz, "rb") as src, open(dest, "wb") as out:
        shutil.copyfileobj(src, out)
    gz.unlink()


def dgv(force: bool) -> None:
    dest = DATA / "DGV.GS.hg38.gff3"
    if dest.exists() and not force:
        return print(f"DGV Gold Standard: {dest.name} already there")
    print("DGV Gold Standard")
    fetch(DGV_URL, dest)


def colorsdb_files() -> list:
    """(name, url) of the GRCh38 SV VCF and its index in the latest CoLoRSdb record, else the pinned one."""
    for api in (f"https://zenodo.org/api/records/{COLORSDB_RECORD}/versions/latest",
                f"https://zenodo.org/api/records/{COLORSDB_RECORD}"):
        try:
            with urllib.request.urlopen(urllib.request.Request(api, headers=HEADERS), timeout=60) as r:
                record = json.load(r)
        except Exception as e:  # noqa: BLE001
            print(f"  Zenodo API {api}: {e}")
            continue
        files = [(f["key"], f["links"]["self"]) for f in record.get("files", []) if COLORSDB_FILE.match(f["key"])]
        if files:
            return files
    return [(name, f"https://zenodo.org/records/{COLORSDB_RECORD}/files/{name}?download=1")
            for name in ("CoLoRSdb.GRCh38.v1.2.0.pbsv.jasmine.vcf.gz", "CoLoRSdb.GRCh38.v1.2.0.pbsv.jasmine.vcf.gz.tbi")]


def colorsdb(force: bool) -> None:
    files = colorsdb_files()
    vcf = next(name for name, _ in files if name.endswith(".vcf.gz"))
    if (DATA / vcf).exists() and not force:
        return print(f"CoLoRSdb: {vcf} already there")
    print(f"CoLoRSdb ({COLORSDB_FILE.match(vcf).group(1)})")
    for name, url in files:
        fetch(url, DATA / name)
    for old in DATA.glob("CoLoRSdb.GRCh38.*.pbsv.jasmine.vcf.gz*"):  # the app reads the first match, so keep one version
        if old.name not in {name for name, _ in files}:
            print(f"  removing older {old.name}")
            old.unlink()


def ncbi(force: bool) -> None:
    dest = DATA / "gene_condition_source_id"
    if dest.exists() and not force:
        return print(f"NCBI gene-condition pairs: {dest.name} already there")
    print("NCBI gene-condition pairs (OMIM morbid status)")
    fetch(NCBI_URL, dest)


def omim(force: bool) -> None:
    dest = DATA / "mim2gene.txt"
    if dest.exists() and not force:
        return print(f"OMIM mim2gene: {dest.name} already there")
    print("OMIM mim2gene (OMIM entries, no registration needed)")
    fetch(OMIM_URL, dest)


SOURCES = {"decipher": decipher, "dgv": dgv, "colorsdb": colorsdb, "ncbi": ncbi, "omim": omim}


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("sources", nargs="*", metavar="source", help="decipher, dgv, colorsdb, ncbi and/or omim (default: all)")
    ap.add_argument("--force", action="store_true", help="download again even if the file is there")
    args = ap.parse_args()
    unknown = [s for s in args.sources if s not in SOURCES]
    if unknown:
        ap.error(f"unknown source {', '.join(unknown)}; choose from {', '.join(SOURCES)}")
    DATA.mkdir(exist_ok=True)
    failed = []
    for name in args.sources or SOURCES:
        try:
            SOURCES[name](args.force)
        except Exception as e:  # noqa: BLE001
            print(f"{name}: download failed: {e}", file=sys.stderr)
            failed.append(name)
    print(f"\nFiles are in {DATA}" + (f"; failed: {', '.join(failed)}" if failed else ""))
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
