"""Ask the services that take many variants per request about all of a VCF's variants at once, before the
variants are interpreted one by one: Ensembl VEP (POST, up to 200 variants; sent in chunks of VEP_CHUNK)
and gnomAD (one GraphQL request with an aliased query per variant, GNOMAD_CHUNK at a time). Each
variant's answer goes into its CaseContext.preloaded, where the skill takes it instead of calling the
service again. Whatever fails here is simply not preloaded: the skill then asks for its variant alone.

ClinVar and LOVD are not batched: ClinVar is searched by each variant's own names and position window,
and LOVD's API answers one search per request.
"""

import logging
from typing import Any, Dict, List

import httpx

from .base import CaseContext
from .ensembl_vep import GRCH37_VEP_URL, PLUGINS, SERVER_ERRORS, VEP_URL, request_body, vep_input
from .gnomad import GNOMAD_API, VARIANT_FIELDS
from ._retry import RetryTransport

log = logging.getLogger("variant_interpreter.batch")
VEP_CHUNK = 50  # Ensembl takes 200, but with the predictor plugins a smaller request answers in time
GNOMAD_CHUNK = 20  # gnomAD refuses more than 25 variants in one query
TIMEOUT = 180.0


def _small(ctx: CaseContext) -> bool:
    v = ctx.variant
    return hasattr(v, "ref") and hasattr(v, "alt") and not getattr(v, "kind", None)


async def preload(cases: List[CaseContext]) -> None:
    cases = [c for c in cases if _small(c)]
    if len(cases) < 2:
        return
    async with httpx.AsyncClient(timeout=TIMEOUT, transport=RetryTransport()) as http:
        for build, url in (("GRCh38", VEP_URL), ("GRCh37", GRCH37_VEP_URL)):
            group = [c for c in cases if c.variant.build == build]
            for i in range(0, len(group), VEP_CHUNK):
                await _vep(http, url, group[i:i + VEP_CHUNK], plugins=build == "GRCh38")
        group = [c for c in cases if c.variant.build == "GRCh38"]
        for i in range(0, len(group), GNOMAD_CHUNK):
            await _gnomad(http, group[i:i + GNOMAD_CHUNK])


async def _vep(http: httpx.AsyncClient, url: str, cases: List[CaseContext], plugins: bool) -> None:
    body = {**request_body(), "variants": [vep_input(c.variant) for c in cases]}
    headers = {"Content-Type": "application/json", "Accept": "application/json"}
    try:
        status = None
        if plugins:
            r = await http.post(url, json={**body, **PLUGINS}, headers=headers)
            status = r.status_code
        if status is None or status == 400 or status in SERVER_ERRORS:
            r = await http.post(url, json=body, headers=headers)
        r.raise_for_status()
        rows = r.json()
    except (httpx.HTTPError, ValueError) as exc:
        log.warning("VEP batch of %d failed, asking per variant: %s", len(cases), exc)
        return
    by_input = {row.get("input"): row for row in rows if isinstance(row, dict)}
    missing_plugins = plugins and status in SERVER_ERRORS
    for c in cases:
        row = by_input.get(vep_input(c.variant))
        if row is not None:
            c.preloaded["ensembl_vep"] = {"row": row, "plugins_status": status if missing_plugins else None}


async def _gnomad(http: httpx.AsyncClient, cases: List[CaseContext]) -> None:
    ids = [f"{c.variant.chrom}-{c.variant.pos}-{c.variant.ref}-{c.variant.alt}" for c in cases]
    query = "query {\n" + "\n".join(f'  v{i}: variant(variantId: "{vid}", dataset: gnomad_r4) {{ {VARIANT_FIELDS} }}'
                                   for i, vid in enumerate(ids)) + "\n}"
    try:
        r = await http.post(GNOMAD_API, json={"query": query})
        r.raise_for_status()
        payload = r.json()
    except (httpx.HTTPError, ValueError) as exc:
        log.warning("gnomAD batch of %d failed, asking per variant: %s", len(cases), exc)
        return
    data = payload.get("data")
    if not isinstance(data, dict):
        return  # the whole query was refused: per variant then
    errors: Dict[str, List[Dict[str, Any]]] = {}
    for e in payload.get("errors") or []:
        path = e.get("path") or []
        if path:
            errors.setdefault(str(path[0]), []).append(e)
    for i, c in enumerate(cases):
        alias = f"v{i}"
        if alias in data or alias in errors:
            c.preloaded["gnomad"] = {"data": {"variant": data.get(alias)}, "errors": errors.get(alias, [])}
