"""Population allele frequency from gnomAD (GraphQL API, no key needed)."""

from typing import Any, Optional

import httpx

from .base import CaseContext, Score, Skill, SkillError, SkillResult

GNOMAD_API = "https://gnomad.broadinstitute.org/api"

VARIANT_FIELDS = ("variant_id "
                  "exome { ac an homozygote_count hemizygote_count faf95 { popmax popmax_population } } "
                  "genome { ac an homozygote_count hemizygote_count faf95 { popmax popmax_population } }")
QUERY = """
query Variant($variantId: String!, $dataset: DatasetId!) {
  variant(variantId: $variantId, dataset: $dataset) { %s }
}
""" % VARIANT_FIELDS


ABSENT_THRESHOLD = "absent or very rare supports PM2 (supporting, ClinGen SVI)"
AF_THRESHOLD = ">= 5% BA1; above the disease-specific maximum BS1; absent or very rare PM2"


def _af(ac: int, an: int) -> Optional[float]:
    return ac / an if an else None


class Gnomad(Skill):
    name = "gnomad"
    source_name = "gnomAD"
    source_version = "gnomAD v4.1 (gnomad_r4)"
    description = (
        "Look up how common the variant is in the general population (gnomAD v4 exomes and genomes): "
        "allele count, allele number, allele frequency and homozygotes. Absence or a very low frequency "
        "supports pathogenicity (ACMG PM2); a high frequency supports benign (BA1/BS1)."
    )
    prefetchable = True

    async def run(self, ctx: CaseContext, http: httpx.AsyncClient, **args: Any) -> SkillResult:
        v = ctx.variant
        if v.build != "GRCh38":
            raise SkillError("gnomAD v4 lookups need GRCh38 coordinates")
        variant_id = f"{v.chrom}-{v.pos}-{v.ref}-{v.alt}"
        link = f"https://gnomad.broadinstitute.org/variant/{variant_id}?dataset=gnomad_r4"
        payload = ctx.preloaded.pop(self.name, None)  # asked for with the rest of the VCF (skills/_batch.py)
        if payload is None:
            response = await http.post(GNOMAD_API, json={"query": QUERY, "variables": {"variantId": variant_id, "dataset": "gnomad_r4"}})
            response.raise_for_status()
            payload = response.json()
        errors = payload.get("errors") or []
        record = (payload.get("data") or {}).get("variant")
        if not record:
            if any("not found" in str(e.get("message", "")).lower() for e in errors) or not errors:
                score = Score(tool="gnomAD v4", name="allele frequency", value=0.0, display="absent",
                              direction="pathogenic", acmg="PM2", threshold=ABSENT_THRESHOLD)
                return self.ok(self.evidence(
                    "Absent from gnomAD v4 (exomes and genomes).",
                    {"found": False, "af": 0.0}, [link], [score]))
            raise SkillError("; ".join(str(e.get("message")) for e in errors))

        ac = an = hom = hemi = 0
        fafs = []  # grpmax filtering allele frequency (95% CI), used for BA1/BS1
        for part in ("exome", "genome"):
            d = record.get(part) or {}
            ac += d.get("ac") or 0
            an += d.get("an") or 0
            hom += d.get("homozygote_count") or 0
            hemi += d.get("hemizygote_count") or 0
            faf = (d.get("faf95") or {}).get("popmax")
            if faf is not None:
                fafs.append((faf, (d.get("faf95") or {}).get("popmax_population")))
        af = _af(ac, an)
        faf95, faf_group = max(fafs) if fafs else (None, None)
        data = {"found": True, "ac": ac, "an": an, "af": af, "homozygotes": hom, "hemizygotes": hemi,
                "faf95": faf95, "faf95_group": faf_group, "exome": record.get("exome"), "genome": record.get("genome")}
        summary = (f"gnomAD v4: AC {ac} / AN {an} (AF {af:.2e}), {hom} homozygotes"
                   + (f", {hemi} hemizygotes" if hemi else "")
                   + (f", grpmax FAF95 {faf95:.2e} ({faf_group})" if faf95 is not None else "") + ".") if af is not None else \
            "In gnomAD v4 but without allele number."
        scores = []
        if af is not None:
            direction = "benign" if af >= 0.05 else ("neutral" if af >= 0.0001 else "pathogenic")
            acmg = "BA1" if af >= 0.05 else ("BS1?" if af >= 0.0001 else "PM2")
            scores = [
                Score(tool="gnomAD v4", name="allele frequency", value=af, display=f"{af:.2e}",
                      direction=direction, acmg=acmg, threshold=AF_THRESHOLD),
                Score(tool="gnomAD v4", name="allele count", value=ac, display=f"{ac} / {an}"),
                Score(tool="gnomAD v4", name="homozygotes", value=hom, display=str(hom),
                      direction="benign" if hom > 0 else None,
                      threshold="homozygotes in healthy adults can support BS2 for recessive-acting severe disease"),
            ]
            if hemi:
                scores.append(Score(tool="gnomAD v4", name="hemizygotes", value=hemi, display=str(hemi),
                                    threshold="hemizygous males in healthy adults argue against a fully penetrant X-linked disease"))
            if faf95 is not None:
                scores.append(Score(tool="gnomAD v4", name="grpmax FAF95", value=faf95, display=f"{faf95:.2e} ({faf_group})",
                                    threshold=">= 5% BA1; above the disease maximum BS1 (filtering allele frequency)"))
        return self.ok(self.evidence(summary, data, [link], scores))
