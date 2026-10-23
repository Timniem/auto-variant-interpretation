from typing import List, Optional

from pydantic import BaseModel, Field


class NormalizationError(ValueError):
    """Raised when an input cannot be turned into a normalized variant."""


class ReferenceUnavailable(NormalizationError):
    """The reference sequence service could not be reached (network, outage)."""


class NormalizedVariant(BaseModel):
    """A variant in the universal notation: chrom-pos-ref-alt on a genome build.

    Coordinates are 1-based, VCF style. Indels carry the left anchor base, the
    representation is left-aligned and parsimonious (Tan et al., 2015), and the
    chromosome is named without a "chr" prefix ("1".."22", "X", "Y", "MT").
    """

    chrom: str
    pos: int
    ref: str
    alt: str
    build: str
    input: str
    input_format: str
    lifted_from: Optional[str] = None  # "<source build>:<chrom>-<pos>-<ref>-<alt>" when lifted over
    ref_matches_genome: Optional[bool] = None  # None: reference not checked
    left_aligned: bool = False  # False when no reference sequence was available, or the record was taken as written
    as_written: bool = False  # a VCF record taken as the caller wrote it (trust_vcf): REF not re-checked, not re-aligned
    warnings: List[str] = Field(default_factory=list)

    @property
    def variant_id(self) -> str:
        """gnomAD-style key, e.g. 17-43045712-G-A."""
        return f"{self.chrom}-{self.pos}-{self.ref}-{self.alt}"

    @property
    def build_variant_id(self) -> str:
        """Key that is unique across builds, e.g. GRCh38-17-43045712-G-A."""
        return f"{self.build}-{self.variant_id}"

    @property
    def ucsc_chrom(self) -> str:
        return "chrM" if self.chrom == "MT" else f"chr{self.chrom}"
