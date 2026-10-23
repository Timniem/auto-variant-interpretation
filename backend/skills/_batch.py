"""Ask the services that take many variants per request about all of a VCF's variants at once, before the
variants are interpreted one by one: Ensembl VEP (POST, up to 200 variants; sent in chunks of VEP_CHUNK)
and gnomAD (one GraphQL request with an aliased query per variant, GNOMAD_CHUNK at a time). Each
variant's answer goes into its CaseContext.preloaded, where the skill takes it instead of calling the
service again. Whatever fails here is simply not preloaded: the skill then asks for its variant alone.

VEP answers are also kept per variant: each variant's row goes into the HTTP cache (_polite.py) under the
request the skill would send for that variant alone, so a rerun, the toolbox or the next VCF with the same
variant finds it there, and variants already cached that way are left out of the batch. A chunk VEP refuses
(400, as for one line it cannot read) is asked again in halves, so only the variant at fault goes on alone.
When batches of VCF-style lines get server errors, VEP's own input format is tried; when that fails too,
no more batches are sent for the job, and the Steps get one line with Ensembl's error message (_VepRun).

ClinVar and LOVD are not batched: ClinVar is searched by each variant's own names and position window,
and LOVD's API answers one search per request.
"""

import asyncio
import json
import logging
from typing import Any, Dict, List, Optional, Tuple

import httpx

from request_log import describe_error

from .base import CaseContext
from .ensembl_vep import GRCH37_VEP_URL, HEADERS, SERVER_ERRORS, VEP_URL, vep_body, vep_input
from .gnomad import GNOMAD_API, VARIANT_FIELDS
from ._retry import RetryTransport
from . import _polite

log = logging.getLogger("variant_interpreter.batch")
VEP_CHUNK = 50  # with the predictor plugins (GRCh38) a smaller request answers in time
VEP_CHUNK_PLAIN = 200  # GRCh37 has no plugins: Ensembl's own limit
VEP_MIN_SPLIT = 10  # a slow or failing plugin request this small is not split further but asked without the plugins
GNOMAD_CHUNK = 20  # gnomAD refuses more than 25 variants in one query
TIMEOUT = 180.0


def _small(ctx: CaseContext) -> bool:
    v = ctx.variant
    return hasattr(v, "ref") and hasattr(v, "alt") and not getattr(v, "kind", None)


async def preload(cases: List[CaseContext]) -> List[str]:
    """Returns what went wrong, for the job's Steps (the variants concerned are then asked one by one)."""
    problems: List[str] = []
    cases = [c for c in cases if _small(c)]
    if len(cases) < 2:
        return problems
    async with httpx.AsyncClient(timeout=TIMEOUT, transport=RetryTransport()) as http:
        for build, url in (("GRCh38", VEP_URL), ("GRCh37", GRCH37_VEP_URL)):
            plugins = build == "GRCh38"
            group = [c for c in cases if c.variant.build == build and not _from_cache(url, c, plugins)]
            chunk = VEP_CHUNK if plugins else VEP_CHUNK_PLAIN
            run = _VepRun(http, url)
            for i in range(0, len(group), chunk):
                await run.ask(group[i:i + chunk], plugins)
            problems.extend(run.summary(group))
        group = [c for c in cases if c.variant.build == "GRCh38" and c.variant.chrom != "MT"]  # mtDNA: gnomad.py asks gnomAD v3.1
        for i in range(0, len(group), GNOMAD_CHUNK):
            await _gnomad(http, group[i:i + GNOMAD_CHUNK])
    return problems


def _single_key(url: str, ctx: CaseContext, plugins: bool) -> Optional[str]:
    """Cache key of the request the skill sends for this variant alone (None with the cache turned off)."""
    request = httpx.Request("POST", url, json=vep_body([ctx.variant], plugins), headers=HEADERS)
    return _polite.cache_key(request) if _polite.cacheable(request) else None


def _from_cache(url: str, ctx: CaseContext, plugins: bool) -> bool:
    """Preload a variant VEP was asked about recently (alone or in a batch); True when it was."""
    key = _single_key(url, ctx, plugins)
    hit = _polite.cache.get(key) if key else None
    try:
        rows = json.loads(hit[2]) if hit and hit[0] == 200 else None
    except ValueError:
        rows = None
    if not rows or not isinstance(rows[0], dict):
        return False
    ctx.preloaded["ensembl_vep"] = {"row": rows[0], "plugins_status": None}
    return True


def _keep(url: str, ctx: CaseContext, plugins: bool, row: Dict[str, Any]) -> None:
    """Cache one variant's row as the answer to its own single-variant request."""
    key = _single_key(url, ctx, plugins)
    if key:
        _polite.cache.put(key, 200, {"content-type": "application/json"}, json.dumps([row]).encode(), _polite.cache_hours())


def _why(response: Optional[httpx.Response], exc: Optional[BaseException] = None) -> str:
    """HTTP status with Ensembl's own error message ({"error": ...}), which says what went wrong on its side."""
    if response is None:
        return describe_error(exc) if exc else "no answer"
    try:
        message = str(response.json().get("error") or "").strip()
    except (ValueError, AttributeError):
        message = response.text.strip()
    message = " ".join(message.split())[:300]
    return f"HTTP {response.status_code}" + (f": {message}" if message else "")


def ensembl_line(v: Any) -> str:
    """The variant in VEP's own default format ("chrom start end ref/alt strand"), the one Ensembl's GET endpoint
    builds internally; the fallback when batches of VCF-style lines get server errors."""
    ref, alt, pos = v.ref, v.alt, v.pos
    while ref and alt and ref[0] == alt[0]:  # drop the VCF anchor base
        ref, alt, pos = ref[1:], alt[1:], pos + 1
    end = pos + len(ref) - 1  # an insertion: end = start - 1
    return f"{v.chrom} {pos} {end} {ref or '-'}/{alt or '-'} 1"


LINES = {"vcf": vep_input, "ensembl": ensembl_line}


class _VepRun:
    """Batches to one VEP server for one job. A failing request is split only where that can help: a plugin
    request that is too slow (5xx, timeout) in halves, a refused one (400, as for one line VEP cannot read)
    by halving down to the variant at fault. When a request without the plugins fails with a server error
    too, Ensembl is not answering batches at all: the rest of the job's variants are then asked one by one
    straight away instead of after dozens of doomed requests."""

    def __init__(self, http: httpx.AsyncClient, url: str):
        self.http, self.url = http, url
        self.broken: Optional[str] = None
        self.format = "vcf"
        self.failed: Dict[str, int] = {}  # reason -> variants left to the skill

    async def _post(self, cases: List[CaseContext], plugins: bool) -> Tuple[Optional[int], Optional[list], str]:
        body = {**vep_body([c.variant for c in cases], plugins), "variants": [LINES[self.format](c.variant) for c in cases]}
        try:
            r = await self.http.post(self.url, json=body, headers=HEADERS)
        except httpx.TimeoutException as exc:
            return 504, None, describe_error(exc)  # what Ensembl's own gateway answers when VEP takes too long
        except httpx.HTTPError as exc:
            return None, None, describe_error(exc)
        if r.status_code != 200:
            return r.status_code, None, _why(r)
        try:
            rows = r.json()
        except ValueError as exc:
            return 200, None, f"unreadable answer ({exc})"
        return 200, rows if isinstance(rows, list) else [], ""

    async def _plain(self, cases: List[CaseContext]) -> Tuple[Optional[int], Optional[list], str]:
        status, rows, why = await self._post(cases, False)
        if status in SERVER_ERRORS and self.format == "vcf" and len(cases) > 1:
            self.format = "ensembl"  # for the rest of the job, plugin requests included
            status, rows, also = await self._post(cases, False)
            if rows is not None:
                log.info("VEP batches with VCF-style lines failed (%s); sending VEP's own format instead", why)
            else:
                self.format = "vcf"  # no better that way
                why = f"{why}, also in VEP's own format" if also == why else f"{why}; in VEP's own format: {also}"
        return status, rows, why

    def _fail(self, cases: List[CaseContext], why: str) -> None:
        log.warning("VEP batch of %d failed, asking per variant: %s", len(cases), why)
        self.failed[why] = self.failed.get(why, 0) + len(cases)

    async def _halves(self, cases: List[CaseContext], plugins: bool, have_plain: bool = False) -> None:
        half = len(cases) // 2  # both at once: one after the other would double the wait for a slow server
        await asyncio.gather(self.ask(cases[:half], plugins, have_plain), self.ask(cases[half:], plugins, have_plain))

    async def ask(self, cases: List[CaseContext], plugins: bool, have_plain: bool = False) -> None:
        """have_plain: these variants already hold an answer without the plugins; only the plugins are missing."""
        if self.broken:
            if not have_plain:
                self._fail(cases, self.broken)
            return
        if plugins:
            status, rows, why = await self._post(cases, True)
            if rows is not None:
                self._use(cases, rows, plugins_ok=True)
                return
            if status in SERVER_ERRORS:  # plugins too slow, or Ensembl down: the plain request tells which
                if not have_plain:
                    tried = self.format
                    plain, rows, plain_why = await self._plain(cases)
                    if rows is not None and self.format != tried:  # the format was at fault, not the plugins
                        status, with_plugins, _ = await self._post(cases, True)
                        if with_plugins is not None:
                            self._use(cases, with_plugins, plugins_ok=True)
                            return
                    if rows is None:
                        if plain in SERVER_ERRORS:
                            self.broken = plain_why
                            self._fail(cases, plain_why)
                        elif plain == 400 and len(cases) > 1:
                            await self._halves(cases, plugins)
                        else:
                            self._fail(cases, plain_why)
                        return
                    self._use(cases, rows, plugins_status=status)
                if len(cases) > VEP_MIN_SPLIT:
                    await self._halves(cases, plugins, have_plain=True)  # smaller requests may keep the plugins
                return
            if status != 400:
                self._fail(cases, why)
                return
            # 400: the plugins refused, or a line VEP cannot read; the plain request tells which
        if have_plain:
            return
        status, rows, why = await self._plain(cases)
        if rows is not None:
            self._use(cases, rows)
        elif status == 400 and len(cases) > 1:  # one line VEP cannot read fails the whole request: find it by halving
            await self._halves(cases, plugins)
        else:
            if status in SERVER_ERRORS:
                self.broken = why
            self._fail(cases, why)

    def _use(self, cases: List[CaseContext], rows: list, plugins_ok: bool = False, plugins_status: Optional[int] = None) -> None:
        by_input = {row.get("input"): row for row in rows if isinstance(row, dict)}
        for c in cases:
            row = by_input.get(vep_input(c.variant)) or by_input.get(ensembl_line(c.variant))
            if row is None:
                continue  # VEP skipped it: the skill asks alone and reports why
            c.preloaded["ensembl_vep"] = {"row": row, "plugins_status": plugins_status}
            if plugins_status is None:  # cached as the answer the skill would get alone (plugins refused: the plain one)
                _keep(self.url, c, plugins_ok, row)

    def summary(self, group: List[CaseContext]) -> List[str]:
        """One line for the Steps, however many requests failed, and which route the batches took."""
        notes = []
        if self.format == "ensembl":
            notes.append("Batches of VCF-style lines got a server error from Ensembl, so they were sent in VEP's own "
                         "input format (chrom start end ref/alt) instead.")
        no_plugins = sum(1 for c in group if (c.preloaded.get("ensembl_vep") or {}).get("plugins_status"))
        if no_plugins:
            notes.append(f"{no_plugins} variant{'s' if no_plugins > 1 else ''} came back without CADD, REVEL, SpliceAI and "
                         "AlphaMissense (Ensembl's predictor plugins failed); rerun the tool on those cards to add them.")
        if not self.failed:
            return notes
        n = sum(self.failed.values())
        reasons = "; ".join(f"{why} ({k} variant{'s' if k > 1 else ''})" if len(self.failed) > 1 else why
                            for why, k in self.failed.items())
        stopped = " Ensembl answered a batch without the plugins with a server error too, so no more batches were sent." if self.broken else ""
        return notes + [f"Ensembl VEP could not answer {n} of {len(group)} variants in batches ({reasons}); they were asked one by one.{stopped}"]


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
