"""The pseudogene warning on the variant card (services/pseudogenes.py)."""

import asyncio

import httpx

from services import pseudogenes


def small(gene):
    return {"variant": {"variant_id": "x"}, "annotations": {"gene": gene}}


def test_curated_gene_warns_with_its_pseudogene():
    w = pseudogenes.warning(small("PMS2"))
    assert w["genes"][0]["gene"] == "PMS2" and "PMS2CL" in w["genes"][0]["pseudogenes"]
    assert "orthogonal" in w["why"] and w["structural"] is False
    assert pseudogenes.warning(small("GBA"))["genes"][0]["pseudogenes"] == ["GBAP1"]  # older symbol
    assert pseudogenes.warning(small("BRCA1")) is None


def test_cnv_overlapping_a_pseudogene_warns_about_its_gene():
    cnv = {"variant": {"variant_id": "x"}, "annotations": {"cnv_genes": [
        {"symbol": "AIMP2", "biotype": "protein_coding"}, {"symbol": "PMS2CL", "biotype": "transcribed_unprocessed_pseudogene"}]}}
    w = pseudogenes.warning(cnv)
    assert [g["gene"] for g in w["genes"]] == ["PMS2"] and w["structural"] is True


def test_hgnc_finds_pseudogenes_named_after_the_gene():
    def answer(request):
        assert "symbol:SDHDP*" in str(request.url) and "locus_group:pseudogene" in str(request.url)
        return httpx.Response(200, json={"response": {"docs": [{"symbol": "SDHDP2"}, {"symbol": "SDHDP10"}, {"symbol": "SDHDPX"}]}})

    async def go():
        async with httpx.AsyncClient(transport=httpx.MockTransport(answer)) as http:
            return await pseudogenes._real_hgnc_lookup("SDHD", http)

    pseudogenes._hgnc.pop("SDHD", None)
    assert asyncio.run(go()) == ["SDHDP2", "SDHDP10"]
    w = pseudogenes.warning(small("SDHD"), {"SDHD": ["SDHDP2", "SDHDP10"]})
    assert w["genes"][0]["source"] == "HGNC"


def test_failed_lookup_keeps_the_curated_list():
    async def fail(gene, http):
        raise httpx.ConnectError("down")

    real, pseudogenes._hgnc_lookup = pseudogenes._hgnc_lookup, fail
    try:
        assert asyncio.run(pseudogenes.lookup(small("TP53"), http=object())) is None
        assert asyncio.run(pseudogenes.lookup(small("CYP21A2"), http=object()))["genes"][0]["pseudogenes"] == ["CYP21A1P"]
    finally:
        pseudogenes._hgnc_lookup = real
