"""Core variant normalization, run on every variant before any skill sees it.

    from normalization import normalize
    normalize("NM_007294.4:c.68_69del")   # -> [NormalizedVariant(chrom='17', ...)]

See README.md in this folder for supported inputs and options.
"""

from .chromosomes import DEFAULT_BUILD
from .core import normalize, normalize_alleles
from .models import NormalizationError, NormalizedVariant, ReferenceUnavailable
from .reference import DictReference, EnsemblReference, FastaReference, ReferenceProvider

__all__ = [
    "DEFAULT_BUILD",
    "DictReference",
    "EnsemblReference",
    "FastaReference",
    "NormalizationError",
    "NormalizedVariant",
    "ReferenceProvider",
    "ReferenceUnavailable",
    "normalize",
    "normalize_alleles",
]
