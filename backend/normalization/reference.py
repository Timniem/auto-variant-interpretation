"""Reference genome access, needed to check REF bases and to left-align indels."""

import json
import os
import time
import urllib.error
import urllib.parse
import urllib.request
from typing import Dict, Optional, Protocol, Tuple

from request_log import timed

from .chromosomes import canonical_build, canonical_chrom
from .models import NormalizationError, ReferenceUnavailable


class ReferenceProvider(Protocol):
    build: str

    def fetch(self, chrom: str, start: int, end: int) -> str:
        """Return bases start..end (1-based, inclusive), uppercase.

        Raises NormalizationError when the region does not exist.
        """
        ...


class DictReference:
    """In-memory reference, handy for tests: {"17": "ACGT..."}."""

    def __init__(self, sequences: Dict[str, str], build: str):
        self.build = canonical_build(build)
        self._seqs = {canonical_chrom(k): v.upper() for k, v in sequences.items()}

    def fetch(self, chrom: str, start: int, end: int) -> str:
        seq = self._seqs.get(canonical_chrom(chrom))
        if seq is None:
            raise NormalizationError(f"Contig {chrom} not in reference {self.build}")
        if start < 1 or end > len(seq) or start > end:
            raise NormalizationError(f"{chrom}:{start}-{end} is outside the reference")
        return seq[start - 1:end]


class FastaReference:
    """Indexed FASTA reader (samtools .fai), no third-party dependencies.

    Point it at a local GRCh38/GRCh37 FASTA. If no .fai exists next to the
    file, one is built in memory on first use (slow for a whole genome; run
    `samtools faidx` once to avoid that).
    """

    def __init__(self, path: str, build: str):
        self.path = path
        self.build = canonical_build(build)
        self._index: Optional[Dict[str, Tuple[int, int, int, int]]] = None

    def _load_index(self) -> Dict[str, Tuple[int, int, int, int]]:
        if self._index is not None:
            return self._index
        fai = self.path + ".fai"
        index: Dict[str, Tuple[int, int, int, int]] = {}
        if os.path.exists(fai):
            with open(fai) as fh:
                for line in fh:
                    name, length, offset, line_bases, line_bytes = line.split("\t")[:5]
                    index[canonical_chrom(name)] = (int(length), int(offset), int(line_bases), int(line_bytes))
        else:
            index = self._build_index()
        self._index = index
        return index

    def _build_index(self) -> Dict[str, Tuple[int, int, int, int]]:
        index: Dict[str, Tuple[int, int, int, int]] = {}
        with open(self.path, "rb") as fh:
            name, length, offset, line_bases, line_bytes = None, 0, 0, 0, 0
            while True:
                line = fh.readline()
                if not line or line.startswith(b">"):
                    if name is not None:
                        index[canonical_chrom(name)] = (length, offset, line_bases, line_bytes)
                    if not line:
                        break
                    name = line[1:].split()[0].decode()
                    length, offset, line_bases, line_bytes = 0, fh.tell(), 0, 0
                    continue
                if line_bases == 0:
                    line_bases, line_bytes = len(line.rstrip(b"\r\n")), len(line)
                length += len(line.rstrip(b"\r\n"))
        return index

    def fetch(self, chrom: str, start: int, end: int) -> str:
        entry = self._load_index().get(canonical_chrom(chrom))
        if entry is None:
            raise NormalizationError(f"Contig {chrom} not in {self.path}")
        length, offset, line_bases, line_bytes = entry
        if start < 1 or end > length or start > end:
            raise NormalizationError(f"{chrom}:{start}-{end} is outside the reference")

        def byte_at(pos0: int) -> int:
            return offset + (pos0 // line_bases) * line_bytes + pos0 % line_bases

        first, last = byte_at(start - 1), byte_at(end - 1)
        with open(self.path, "rb") as fh:
            fh.seek(first)
            raw = fh.read(last - first + 1)
        return raw.replace(b"\n", b"").replace(b"\r", b"").decode().upper()


class EnsemblReference:
    """Fetches reference bases from the Ensembl REST API (UCSC when Ensembl is down), cached per block."""

    BLOCK = 2048
    RETRY_AFTER = 60.0  # seconds to skip Ensembl after it was unreachable
    SERVERS = {"GRCh38": "https://rest.ensembl.org", "GRCh37": "https://grch37.rest.ensembl.org"}
    UCSC = "https://api.genome.ucsc.edu/getData/sequence"
    UCSC_GENOMES = {"GRCh38": "hg38", "GRCh37": "hg19"}

    def __init__(self, build: str = "GRCh38", timeout: float = 20.0):
        self.build = canonical_build(build)
        if self.build not in self.SERVERS:
            raise NormalizationError(f"Ensembl has no reference for build {build}")
        self.timeout = timeout
        self._blocks: Dict[Tuple[str, int], str] = {}
        self._down_until = 0.0  # Ensembl skipped until then
        self._ucsc_down_until = 0.0
        self._down_reason = ""

    def _block(self, chrom: str, index: int) -> str:
        key = (chrom, index)
        if key in self._blocks:
            return self._blocks[key]
        start = index * self.BLOCK + 1
        end = start + self.BLOCK - 1
        ensembl_error: Optional[Exception] = None
        if time.monotonic() >= self._down_until:
            region = urllib.parse.quote(f"{chrom}:{start}..{end}:1")
            url = (
                f"{self.SERVERS[self.build]}/sequence/region/human/{region}"
                f"?coord_system_version={self.build}"
            )
            req = urllib.request.Request(url, headers={"Content-Type": "application/json"})
            try:
                with timed("GET", url), urllib.request.urlopen(req, timeout=self.timeout) as resp:
                    self._blocks[key] = json.load(resp)["seq"].upper()
                    return self._blocks[key]
            except urllib.error.HTTPError as exc:
                if exc.code == 400:  # unknown contig or region past the chromosome end
                    raise NormalizationError(f"Ensembl has no sequence for {chrom}:{start}-{end}: {exc}")
                ensembl_error = exc
            except Exception as exc:  # DNS, proxy, timeout, malformed response
                ensembl_error = exc
            # Skip Ensembl for a while so a whole VCF does not wait on one timeout per record.
            self._down_until = time.monotonic() + self.RETRY_AFTER
            self._down_reason = f"Ensembl sequence service unreachable: {ensembl_error}"
        # Fallback: the same GRCh38/GRCh37 sequence from the UCSC Genome Browser API.
        if time.monotonic() < self._ucsc_down_until:
            raise ReferenceUnavailable(self._down_reason)  # both down: fail fast
        try:
            self._blocks[key] = self._ucsc(chrom, start, end)
            return self._blocks[key]
        except NormalizationError:
            raise
        except Exception as exc:
            self._ucsc_down_until = time.monotonic() + self.RETRY_AFTER
            self._down_reason = f"{self._down_reason or 'Ensembl sequence service unreachable'}; UCSC fallback failed too: {exc}"
            raise ReferenceUnavailable(self._down_reason)

    def _ucsc(self, chrom: str, start: int, end: int) -> str:
        c = chrom.removeprefix("chr")
        # hg19's chrM is the Yoruba sequence (NC_001807); hg38's is rCRS, the MT of both GRCh37 and GRCh38.
        params = {"genome": "hg38" if c in ("M", "MT") else self.UCSC_GENOMES[self.build], "chrom": "chrM" if c in ("M", "MT") else f"chr{c}",
                  "start": start - 1, "end": end}
        url = f"{self.UCSC}?{urllib.parse.urlencode(params)}"
        try:
            with timed("GET", url), urllib.request.urlopen(url, timeout=self.timeout) as resp:
                dna = json.load(resp).get("dna") or ""
        except urllib.error.HTTPError as exc:
            if exc.code == 400:  # unknown contig or region past the chromosome end
                raise NormalizationError(f"no sequence for {chrom}:{start}-{end} in UCSC {params['genome']}: {exc}")
            raise
        return dna.upper()  # UCSC soft-masks repeats in lower case

    def fetch(self, chrom: str, start: int, end: int) -> str:
        chrom = canonical_chrom(chrom)
        if start < 1 or start > end:
            raise NormalizationError(f"{chrom}:{start}-{end} is not a valid region")
        parts = []
        for index in range((start - 1) // self.BLOCK, (end - 1) // self.BLOCK + 1):
            block = self._block(chrom, index)
            block_start = index * self.BLOCK + 1
            lo = max(start, block_start) - block_start
            hi = min(end, block_start + len(block) - 1) - block_start + 1
            parts.append(block[lo:hi])
        seq = "".join(parts)
        if len(seq) != end - start + 1:
            raise NormalizationError(f"{chrom}:{start}-{end} runs past the end of the chromosome")
        return seq
