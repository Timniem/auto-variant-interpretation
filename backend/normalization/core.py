"""Always-on normalization: any supported notation -> chrom-pos-ref-alt + build.

Left-alignment and trimming follow Tan, Abecasis & Kang (2015), "Unified
representation of genetic variants", the same algorithm as `vt normalize` and
`bcftools norm`.
"""

from typing import List, Optional, Tuple

from . import remote
from .chromosomes import canonical_build
from .models import NormalizationError, NormalizedVariant, ReferenceUnavailable
from .parsing import GenomicHgvs, RsId, TranscriptHgvs, VcfLike, parse
from .reference import EnsemblReference, ReferenceProvider

_COMPLEMENT = str.maketrans("ACGTN", "TGCAN")


def normalize(
    text: str,
    build: Optional[str] = None,
    reference: Optional[ReferenceProvider] = None,
    allow_remote: bool = True,
    target_build: Optional[str] = None,
    source_reference: Optional[ReferenceProvider] = None,
    trust_vcf: bool = False,
) -> List[NormalizedVariant]:
    """Normalize one variant description onto the target build (GRCh38).

    Returns a list because one input can describe several alleles (a
    multi-allelic VCF record, or an rsID with more than one ALT).

    target_build: build of the output; defaults to the reference's build, else GRCh38.
    build: build of the input; defaults to the target. An NC_ accession in the
        input overrides it. Input on another build is normalized there first
        and then lifted over (VariantValidator, Ensembl as fallback).
    reference: reference bases for the target build. Without one, and with
        allow_remote, Ensembl is used. With neither, indels are trimmed but
        not left-aligned and REF is not checked.
    source_reference: reference bases for the input build when it differs.
    allow_remote: permit Ensembl/VariantValidator calls (rsIDs, c./n. HGVS,
        liftover, and the default references).
    trust_vcf: for VCF records, which variant callers already write anchored and
        left-aligned, skip the reference lookups on the target build: alleles are
        only split and trimmed. A record on another build still has its REF
        checked there before liftover. This makes a GRCh38 VCF need no requests.
    """
    target = canonical_build(target_build or (reference.build if reference else None))
    if reference is not None and reference.build != target:
        raise NormalizationError(f"Reference is {reference.build} but the target build is {target}.")
    default_source = canonical_build(build or target)
    references = {target: reference}
    if source_reference is not None:
        references[source_reference.build] = source_reference

    def reference_for(b: str) -> Optional[ReferenceProvider]:
        if references.get(b) is None and allow_remote and b in EnsemblReference.SERVERS:
            references[b] = EnsemblReference(b)
        return references.get(b)

    parsed = parse(text)
    warnings = list(parsed.warnings)
    trusted = trust_vcf and parsed.format == "vcf_line"  # a typed chrom-pos-ref-alt is still checked

    # Remote resolvers place rsIDs and transcript HGVS straight onto the target build.
    raw: List[Tuple[VcfLike, str]] = []
    for item in parsed.items:
        if isinstance(item, (RsId, TranscriptHgvs)):
            if not allow_remote:
                raise NormalizationError(f"{text.strip()} needs a remote lookup, which is disabled.")
            if isinstance(item, RsId):
                raw.extend((v, target) for v in remote.resolve_rsid(item.rsid, target))
            else:
                raw.extend((v, target) for v in remote.resolve_transcript_hgvs(item.description, target))
        else:
            source = item.build_hint or default_source
            if isinstance(item, GenomicHgvs):
                item = _genomic_hgvs_to_vcf(item, reference_for(source))
            raw.append((item, source))

    results: List[NormalizedVariant] = []
    seen = set()
    for v, source in raw:
        item_warnings = list(warnings)
        lifted_from = None
        if source != target:
            if not allow_remote:
                raise NormalizationError(f"{text.strip()} is on {source}; liftover to {target} needs remote access.")
            pos, ref, alt, ref_ok, _ = normalize_alleles(v.chrom, v.pos, v.ref, v.alt, reference_for(source), item_warnings)
            if ref_ok is False:
                raise NormalizationError(
                    f"REF {ref} does not match {source} at {v.chrom}:{pos}, so it cannot be lifted over. "
                    "Check the input build."
                )
            lifted_from = f"{source}:{v.chrom}-{pos}-{ref}-{alt}"
            lifted = remote.liftover(v.chrom, pos, ref, alt, source, target)
        else:
            lifted = [v]
        for lv in lifted:
            lv_warnings = list(item_warnings)
            if trusted and lv.ref and lv.alt:
                pos, ref, alt = _trim(lv.pos, lv.ref.upper(), lv.alt.upper())
                ref_ok, aligned = None, False
                if ref == alt or set(ref + alt) - set("ACGTN"):
                    raise NormalizationError(f"{ref}>{alt} is not a variant with plain A, C, G, T, N alleles.")
            else:
                pos, ref, alt, ref_ok, aligned = normalize_alleles(lv.chrom, lv.pos, lv.ref, lv.alt, reference_for(target), lv_warnings)
            key = (lv.chrom, pos, ref, alt)
            if key in seen:
                continue
            seen.add(key)
            results.append(
                NormalizedVariant(
                    chrom=lv.chrom, pos=pos, ref=ref, alt=alt, build=target,
                    input=text.strip(), input_format=parsed.format, lifted_from=lifted_from,
                    ref_matches_genome=ref_ok, left_aligned=aligned, as_written=trusted and ref_ok is None and not aligned,
                    warnings=lv_warnings,
                )
            )
    return results


def normalize_alleles(
    chrom: str,
    pos: int,
    ref: str,
    alt: str,
    reference: Optional[ReferenceProvider],
    warnings: List[str],
) -> Tuple[int, str, str, Optional[bool], bool]:
    """Left-align and trim one biallelic variant.

    Returns (pos, ref, alt, ref_matches_genome, left_aligned).
    """
    ref, alt = ref.upper(), alt.upper()
    if pos < 1:
        raise NormalizationError("Position must be 1 or greater.")
    if ref == alt:
        raise NormalizationError(f"REF and ALT are identical ({ref or '-'}), so this is not a variant.")
    for allele in (ref, alt):
        if set(allele) - set("ACGTN"):
            raise NormalizationError(f"Allele {allele} contains characters other than A, C, G, T, N.")

    if reference is not None:
        try:
            return _left_align(chrom, pos, ref, alt, reference, warnings)
        except ReferenceUnavailable as exc:
            if not ref or not alt:
                raise
            # Keep offline users going: fall through to trim-only, flagged.
            warnings.append(f"{exc}.")
    if not ref or not alt:
        raise NormalizationError("An indel without an anchor base needs a reference genome to normalize.")
    warnings.append("No reference available: trimmed only, not left-aligned, REF not checked.")
    pos, ref, alt = _trim(pos, ref, alt)
    return pos, ref, alt, None, False


def _left_align(
    chrom: str, pos: int, ref: str, alt: str, reference: ReferenceProvider, warnings: List[str]
) -> Tuple[int, str, str, Optional[bool], bool]:
    ref_ok: Optional[bool] = None
    if ref:
        genome = reference.fetch(chrom, pos, pos + len(ref) - 1)
        ref_ok = _bases_match(genome, ref)
        if not ref_ok:
            warnings.append(
                f"REF {ref} does not match the {reference.build} reference ({genome}) at {chrom}:{pos}. "
                "Kept the given REF; please confirm the input and build."
            )

    while True:
        if ref and alt and ref[-1] == alt[-1]:
            ref, alt = ref[:-1], alt[:-1]
        elif (not ref or not alt) and pos > 1:
            base = reference.fetch(chrom, pos - 1, pos - 1)
            ref, alt, pos = base + ref, base + alt, pos - 1
        else:
            break
    if not ref or not alt:
        # Variant at the very start of the contig: VCF anchors on the next base.
        base = reference.fetch(chrom, pos + len(ref), pos + len(ref))
        ref, alt = ref + base, alt + base
    while len(ref) > 1 and len(alt) > 1 and ref[0] == alt[0]:
        ref, alt, pos = ref[1:], alt[1:], pos + 1
    return pos, ref, alt, ref_ok, True


def _trim(pos: int, ref: str, alt: str) -> Tuple[int, str, str]:
    while len(ref) > 1 and len(alt) > 1 and ref[-1] == alt[-1]:
        ref, alt = ref[:-1], alt[:-1]
    while len(ref) > 1 and len(alt) > 1 and ref[0] == alt[0]:
        ref, alt, pos = ref[1:], alt[1:], pos + 1
    return pos, ref, alt


def _bases_match(genome: str, given: str) -> bool:
    return len(genome) == len(given) and all(g == r or "N" in (g, r) for g, r in zip(genome, given))


def _genomic_hgvs_to_vcf(h: GenomicHgvs, reference: Optional[ReferenceProvider]) -> VcfLike:
    """Turn an HGVS g. edit into an (unanchored) VCF-like record."""

    def span() -> str:
        if reference is None:
            if h.ref and h.edit != "dup":
                return h.ref
            raise NormalizationError(f"HGVS {h.edit} without stated bases needs a reference genome.")
        seq = reference.fetch(h.chrom, h.start, h.end)
        if h.ref and h.ref != seq and h.edit in ("del", "delins", "dup"):
            raise NormalizationError(
                f"HGVS states {h.ref} at {h.chrom}:{h.start}-{h.end}, but the reference has {seq}."
            )
        return seq

    if h.edit == "sub":
        return VcfLike(h.chrom, h.start, h.ref, h.alt, h.build_hint)
    if h.edit == "del":
        return VcfLike(h.chrom, h.start, span(), "", h.build_hint)
    if h.edit == "delins":
        return VcfLike(h.chrom, h.start, span(), h.alt, h.build_hint)
    if h.edit == "dup":
        return VcfLike(h.chrom, h.end + 1, "", span(), h.build_hint)
    if h.edit == "ins":
        return VcfLike(h.chrom, h.end, "", h.alt, h.build_hint)
    if h.edit == "inv":
        seq = span()
        return VcfLike(h.chrom, h.start, seq, seq.translate(_COMPLEMENT)[::-1], h.build_hint)
    raise NormalizationError(f"Unsupported HGVS edit {h.edit}")
