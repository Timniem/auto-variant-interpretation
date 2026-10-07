import cyvcf2
from typing import Generator
from schemas import ProgressUpdate, VariantResult

def process_vcf(vcf_path: str) -> Generator[ProgressUpdate, None, None]:
    vcf = cyvcf2.VCF(vcf_path)
    total_variants = sum(1 for _ in vcf)
    vcf = cyvcf2.VCF(vcf_path)  # Reopen after counting

    for i, variant in enumerate(vcf):
        annotated_variant = VariantResult(
            id=variant.ID or f"{variant.CHROM}:{variant.POS}:{variant.REF}:{','.join(variant.ALT)}",
            chrom=variant.CHROM,
            pos=variant.POS,
            ref=variant.REF,
            alt=",".join(variant.ALT),
            gene=variant.INFO.get("GENE", []),
            acmg_score=0,
            hpo_terms=[],
        )
        yield ProgressUpdate(
            progress=(i + 1) / total_variants * 100,
            message=f"Processed variant {i + 1}/{total_variants}",
            variant=annotated_variant,
        )
    yield ProgressUpdate(progress=100, message="Processing complete", variant=None)