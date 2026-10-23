"""Population allele frequency from gnomAD (GraphQL API, no key needed).

Nuclear variants are looked up in gnomAD v4. gnomAD has no mitochondrial DNA in v4: chrM variants are
in v3.1 (56,434 genomes) behind a separate query, with homoplasmic and heteroplasmic carriers counted
apart, the highest heteroplasmy seen, whether the variant defines a haplogroup and its MitoTIP score
(tRNA variants). gnomAD only calls mtDNA variants at 10% heteroplasmy or more.
services/mito_rules.py turns these into the ClinGen mtDNA criteria.
"""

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


MITO_DATASET = "gnomad_r3"
MITO_VERSION = "gnomAD v3.1 mtDNA (gnomad_r3)"
MITO_FIELDS = "variant_id an ac_hom ac_het max_heteroplasmy haplogroup_defining mitotip_score mitotip_trna_prediction"
MITO_QUERY = """
query MitoVariant($variantId: String!, $dataset: DatasetId!) {
  mitochondrial_variant(variant_id: $variantId, dataset: $dataset) { %s }
}
""" % MITO_FIELDS
# ClinGen mtDNA specification v1.0.0 (Mitochondrial Disease VCEP, 2020): BA1 > 1%, BS1 0.5-0.99%, PM2 < 0.002%
MITO_THRESHOLD = "> 1% BA1; 0.5-0.99% BS1 (homoplasmic); below 0.002% (1 in 50,000) PM2 (ClinGen mtDNA)"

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
        "supports pathogenicity (ACMG PM2); a high frequency supports benign (BA1/BS1). Mitochondrial variants "
        "are looked up in gnomAD v3.1 mtDNA instead: homoplasmic and heteroplasmic carriers, highest heteroplasmy, "
        "haplogroup-defining flag and MitoTIP score."
    )
    prefetchable = True

    async def run(self, ctx: CaseContext, http: httpx.AsyncClient, **args: Any) -> SkillResult:
        v = ctx.variant
        if v.chrom == "MT":  # rCRS in both builds, so no build check
            result = await self._mito(v, http)
            for e in result.evidence:
                e.version = MITO_VERSION
            return result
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

    async def _mito(self, v: Any, http: httpx.AsyncClient) -> SkillResult:
        variant_id = f"M-{v.pos}-{v.ref}-{v.alt}"
        link = f"https://gnomad.broadinstitute.org/variant/{variant_id}?dataset={MITO_DATASET}"
        response = await http.post(GNOMAD_API, json={"query": MITO_QUERY,
                                                      "variables": {"variantId": variant_id, "dataset": MITO_DATASET}})
        response.raise_for_status()
        payload = response.json()
        errors = payload.get("errors") or []
        record = (payload.get("data") or {}).get("mitochondrial_variant")
        if not record:
            if errors and not any("not found" in str(e.get("message", "")).lower() for e in errors):
                raise SkillError("; ".join(str(e.get("message")) for e in errors))
            score = Score(tool="gnomAD v3.1 mtDNA", name="allele frequency", value=0.0, display="absent",
                          direction="pathogenic", acmg="PM2", threshold=MITO_THRESHOLD)
            return self.ok(self.evidence(
                "Absent from gnomAD v3.1 mtDNA (56,434 genomes; only calls at 10% heteroplasmy or more are counted).",
                {"found": False, "mito": True, "af": 0.0, "af_hom": 0.0, "af_het": 0.0}, [link], [score]))

        an = record.get("an") or 0
        ac_hom, ac_het = record.get("ac_hom") or 0, record.get("ac_het") or 0
        af_hom, af_het = _af(ac_hom, an), _af(ac_het, an)
        af = _af(ac_hom + ac_het, an)
        data = {"found": True, "mito": True, "an": an, "ac": ac_hom + ac_het, "ac_hom": ac_hom, "ac_het": ac_het,
                "af": af, "af_hom": af_hom, "af_het": af_het, "max_heteroplasmy": record.get("max_heteroplasmy"),
                "haplogroup_defining": bool(record.get("haplogroup_defining")),
                "mitotip_score": record.get("mitotip_score"), "mitotip_prediction": record.get("mitotip_trna_prediction")}
        if af_hom is None:
            return self.ok(self.evidence("In gnomAD v3.1 mtDNA but without allele number.", data, [link]))
        summary = (f"gnomAD v3.1 mtDNA: {ac_hom} homoplasmic and {ac_het} heteroplasmic carriers of {an:,} "
                   f"(homoplasmic AF {af_hom:.2e}, heteroplasmic AF {af_het:.2e})"
                   + (f", highest heteroplasmy {data['max_heteroplasmy']:.0%}" if data["max_heteroplasmy"] is not None else "")
                   + (", haplogroup-defining" if data["haplogroup_defining"] else "") + ".")
        direction = "benign" if af_hom >= 0.005 else ("pathogenic" if af < 0.00002 else "neutral")
        acmg = "BA1" if af_hom > 0.01 else ("BS1" if af_hom >= 0.005 else ("PM2" if af < 0.00002 else None))
        scores = [
            Score(tool="gnomAD v3.1 mtDNA", name="homoplasmic allele frequency", value=af_hom, display=f"{af_hom:.2e}",
                  direction=direction, acmg=acmg, threshold=MITO_THRESHOLD),
            Score(tool="gnomAD v3.1 mtDNA", name="heteroplasmic allele frequency", value=af_het, display=f"{af_het:.2e}"),
            Score(tool="gnomAD v3.1 mtDNA", name="carriers", value=ac_hom + ac_het,
                  display=f"{ac_hom} homoplasmic, {ac_het} heteroplasmic / {an:,}"),
        ]
        if data["max_heteroplasmy"] is not None:
            scores.append(Score(tool="gnomAD v3.1 mtDNA", name="highest heteroplasmy", value=data["max_heteroplasmy"],
                                display=f"{data['max_heteroplasmy']:.0%}"))
        return self.ok(self.evidence(summary, data, [link], scores))
