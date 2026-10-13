"""Remote mappers for notations that need a database to place on the genome.

rsIDs go through Ensembl, transcript HGVS (c./n.) through VariantValidator with
Ensembl's variant_recoder as fallback, mirroring molgenis/interAGt. Liftover
between builds goes through VariantValidator with Ensembl's assembly mapper as
fallback.
Every result comes back as a VcfLike and is normalized locally afterwards, so
remote services never decide the final representation.
"""

import json
import re
import time
import urllib.error
import urllib.parse
import urllib.request
from typing import Any, Iterable, List

from request_log import timed

from .chromosomes import canonical_chrom, is_primary_chrom
from .models import NormalizationError
from .parsing import VcfLike

VV_BASE = "https://rest.variantvalidator.org/VariantValidator"
ENSEMBL = {"GRCh38": "https://rest.ensembl.org", "GRCh37": "https://grch37.rest.ensembl.org"}
_VV_LOCI_KEYS = {"GRCh38": ("grch38", "hg38"), "GRCh37": ("grch37", "hg19")}
_COMPLEMENT = str.maketrans("ACGTN", "TGCAN")


RETRY_DELAYS = (1.0, 3.0)  # brief outages of VariantValidator and Ensembl are common


def _get_json(url: str, timeout: float) -> Any:
    """GET JSON; retries twice on 429/5xx, timeouts and dropped connections before giving up."""
    req = urllib.request.Request(url, headers={"Content-Type": "application/json", "Accept": "application/json"})
    with timed("GET", url) as rec:
        for n, delay in enumerate((*RETRY_DELAYS, None)):
            rec["retries"] = n
            try:
                with urllib.request.urlopen(req, timeout=timeout) as resp:
                    rec["status"] = getattr(resp, "status", 200)
                    rec["attempts"].append(str(rec["status"]))
                    return json.load(resp)
            except urllib.error.HTTPError as exc:
                rec["status"] = exc.code
                rec["attempts"].append(str(exc.code))
                if exc.code not in (429, 500, 502, 503, 504) or delay is None:
                    raise
            except (urllib.error.URLError, TimeoutError, ConnectionError) as exc:
                rec["status"] = None
                rec["attempts"].append(type(exc).__name__)
                if delay is None:
                    raise
            time.sleep(delay)


def _without_gene(description: str) -> str:
    """NM_000321.3(RB1):c.2490-3C>G -> NM_000321.3:c.2490-3C>G (the mappers want the bare accession)."""
    return re.sub(r"^([^:(\s]+)\([^)]*\)(?=:)", r"\1", description.strip())


def _ensembl(build: str) -> str:
    if build not in ENSEMBL:
        raise NormalizationError(f"Remote lookups only support GRCh38 and GRCh37, not {build}.")
    return ENSEMBL[build]


def resolve_rsid(rsid: str, build: str, timeout: float = 20.0) -> List[VcfLike]:
    url = f"{_ensembl(build)}/variation/human/{urllib.parse.quote(rsid)}"
    try:
        data = _get_json(url, timeout)
    except urllib.error.HTTPError as exc:
        if exc.code in (400, 404):
            raise NormalizationError(f"{rsid} is not known to Ensembl.")
        raise NormalizationError(f"Ensembl lookup for {rsid} failed: {exc}")
    except Exception as exc:
        raise NormalizationError(f"Ensembl lookup for {rsid} failed: {exc}")

    variants: List[VcfLike] = []
    for m in data.get("mappings") or []:
        chrom = canonical_chrom(str(m.get("seq_region_name", "")))
        if m.get("assembly_name") != build or not is_primary_chrom(chrom):
            continue  # skip other assemblies, patches and alt haplotypes
        alleles = [a for a in str(m.get("allele_string", "")).split("/")]
        if len(alleles) < 2:
            continue
        if m.get("strand") == -1:
            alleles = [a if a == "-" else a.translate(_COMPLEMENT)[::-1] for a in alleles]
        # Ensembl places insertions with start = end + 1, i.e. before `start`.
        ref = "" if alleles[0] == "-" else alleles[0]
        for alt in alleles[1:]:
            variants.append(VcfLike(chrom, int(m["start"]), ref, "" if alt == "-" else alt))
    if not variants:
        raise NormalizationError(f"{rsid} has no mapping on {build}.")
    return variants


def resolve_transcript_hgvs(description: str, build: str, timeout: float = 60.0) -> List[VcfLike]:
    bare = _without_gene(description)
    try:
        return _variant_validator(bare, build, build, timeout)
    except _Unreachable as exc:
        try:
            return _variant_recoder(bare, build, timeout)
        except _Unreachable as exc2:
            raise NormalizationError(f"No HGVS mapper reachable ({exc}; {exc2}). Try again later.")
        except NormalizationError as exc2:
            # Say that the main mapper was down, so a recoder miss is not read as "this variant does not exist".
            raise NormalizationError(f"VariantValidator was unreachable ({exc}), and the fallback failed: {exc2} "
                                     "Try again later, or enter the variant as chrom-pos-ref-alt.")


class _Unreachable(Exception):
    pass


def liftover(chrom: str, pos: int, ref: str, alt: str, source: str, target: str, timeout: float = 60.0) -> List[VcfLike]:
    """Lift a normalized source-build variant onto the target build.

    A single-base substitution goes through Ensembl's assembly map first: one quick
    coordinate lookup gives the same answer VariantValidator would, much faster.
    """
    if len(ref) == 1 and len(alt) == 1:
        try:
            return _ensembl_map(chrom, pos, ref, alt, source, target, min(timeout, 20.0))
        except (_Unreachable, NormalizationError):
            pass  # VariantValidator below gives the full answer or the proper error
    try:
        # VariantValidator accepts pseudo-VCF input and reports the variant on both builds.
        return _variant_validator(f"{chrom}-{pos}-{ref}-{alt}", source, target, timeout)
    except _Unreachable as exc:
        try:
            return _ensembl_map(chrom, pos, ref, alt, source, target, timeout)
        except _Unreachable as exc2:
            raise NormalizationError(f"No liftover service reachable ({exc}; {exc2}).")


def _ensembl_map(chrom: str, pos: int, ref: str, alt: str, source: str, target: str, timeout: float) -> List[VcfLike]:
    """Coordinate-only liftover of the REF span; alleles are kept (or flipped on - strand)."""
    region = urllib.parse.quote(f"{chrom}:{pos}..{pos + len(ref) - 1}:1")
    url = f"{ENSEMBL['GRCh38']}/map/human/{source}/{region}/{target}"
    try:
        data = _get_json(url, timeout)
    except urllib.error.HTTPError as exc:
        raise NormalizationError(f"Ensembl could not lift {chrom}-{pos}-{ref}-{alt} from {source} to {target}: {exc}")
    except Exception as exc:
        raise _Unreachable(f"Ensembl assembly map: {exc}")
    mappings = data.get("mappings") or []
    if len(mappings) != 1:
        raise NormalizationError(f"{chrom}-{pos}-{ref}-{alt} does not map one-to-one from {source} to {target}.")
    mapped = mappings[0]["mapped"]
    if mapped["end"] - mapped["start"] + 1 != len(ref):
        raise NormalizationError(f"{chrom}-{pos}-{ref}-{alt} changes length when lifted to {target}.")
    if mapped.get("strand") == -1:
        ref, alt = ref.translate(_COMPLEMENT)[::-1], alt.translate(_COMPLEMENT)[::-1]
    return [VcfLike(canonical_chrom(str(mapped["seq_region_name"])), int(mapped["start"]), ref, alt)]


def _variant_validator(description: str, build: str, target: str, timeout: float) -> List[VcfLike]:
    if build not in _VV_LOCI_KEYS or target not in _VV_LOCI_KEYS:
        raise NormalizationError(f"VariantValidator only maps between GRCh37 and GRCh38.")
    url = f"{VV_BASE}/variantvalidator/{build}/{urllib.parse.quote(description)}/select"
    try:
        data = _get_json(url, timeout)
    except Exception as exc:
        raise _Unreachable(f"VariantValidator: {exc}")

    warnings: List[str] = []
    for key, record in data.items():
        if key in ("flag", "metadata") or not isinstance(record, dict):
            continue
        warnings.extend(str(w) for w in record.get("validation_warnings") or [])
        loci = record.get("primary_assembly_loci") or {}
        for loci_key in _VV_LOCI_KEYS[target]:
            vcf = (loci.get(loci_key) or {}).get("vcf") or {}
            if all(vcf.get(k) for k in ("chr", "pos", "ref", "alt")):
                return [VcfLike(canonical_chrom(vcf["chr"]), int(vcf["pos"]), vcf["ref"], vcf["alt"])]
    meaningful = [w for w in warnings if not w.startswith("Lovd")]
    reason = meaningful[0] if meaningful else "no genomic mapping returned"
    reason = re.sub(r"^[A-Za-z]+(?:Error|Warning):\s*", "", reason)
    raise NormalizationError(f"VariantValidator could not map {description}: {reason}")


def _variant_recoder(description: str, build: str, timeout: float) -> List[VcfLike]:
    url = f"{_ensembl(build)}/variant_recoder/human/{urllib.parse.quote(description)}?fields=vcf_string"
    try:
        data = _get_json(url, timeout)
    except urllib.error.HTTPError as exc:
        raise NormalizationError(f"Ensembl variant_recoder rejected {description}: {exc}")
    except Exception as exc:
        raise _Unreachable(f"Ensembl variant_recoder: {exc}")

    variants = []
    if isinstance(data, dict) and data.get("error"):
        raise NormalizationError(f"Ensembl variant_recoder could not map {description}: {data['error']}")
    for vcf_string in _find_values(data, "vcf_string"):
        chrom, pos, ref, alt = vcf_string.split("-", 3)
        chrom = canonical_chrom(chrom)
        if is_primary_chrom(chrom):
            variants.append(VcfLike(chrom, int(pos), ref, alt))
    if not variants:
        notes = [str(w) for w in _find_values(data, "warnings")]
        raise NormalizationError(f"Ensembl variant_recoder could not map {description} to {build}"
                                 + (f": {notes[0]}" if notes else "."))
    return variants


def _find_values(node: Any, key: str) -> Iterable[str]:
    if isinstance(node, dict):
        for k, v in node.items():
            if k == key:
                yield from (v if isinstance(v, list) else [v])
            else:
                yield from _find_values(v, key)
    elif isinstance(node, list):
        for v in node:
            yield from _find_values(v, key)
