"""Data versions of the sources behind the criteria, looked up once and cached.

Shown next to each source with the date it was accessed, so a report says
which release the evidence came from. A lookup that fails gives None and the
skill's static description is used instead.
"""

import asyncio
import time
from typing import Any, Awaitable, Callable, Dict, Optional, Tuple

import httpx

from ._ncbi import eutil

TTL = 12 * 3600  # releases change at most monthly
LOOKUP_TIMEOUT = 5.0
ENSEMBL = {"GRCh38": "https://rest.ensembl.org", "GRCh37": "https://grch37.rest.ensembl.org"}

_cache: Dict[str, Tuple[float, Optional[str]]] = {}


async def _cached(key: str, fetch: Callable[[], Awaitable[Optional[str]]]) -> Optional[str]:
    hit = _cache.get(key)
    if hit and time.time() - hit[0] < TTL:
        return hit[1]
    try:
        value = await asyncio.wait_for(fetch(), LOOKUP_TIMEOUT)
    except Exception:
        return None  # not cached, so the next job tries again
    if value:
        _cache[key] = (time.time(), value)
    return value


async def ensembl_release(http: httpx.AsyncClient, build: str = "GRCh38") -> Optional[str]:
    """"Ensembl release 115 (GRCh38)" from /info/data."""
    server = ENSEMBL.get(build, ENSEMBL["GRCh38"])

    async def fetch() -> Optional[str]:
        response = await http.get(f"{server}/info/data", headers={"Accept": "application/json"})
        response.raise_for_status()
        releases = response.json().get("releases") or []
        return f"Ensembl release {releases[0]} ({build})" if releases else None

    return await _cached(f"ensembl:{build}", fetch)


async def clinvar_release(http: httpx.AsyncClient) -> Optional[str]:
    """"ClinVar, updated 2026-10-07" from E-utilities einfo."""

    async def fetch() -> Optional[str]:
        data: Dict[str, Any] = (await eutil(http, "einfo", db="clinvar", retmode="json")).json()
        info = (data.get("einforesult") or {}).get("dbinfo") or [{}]
        updated = str((info[0] if isinstance(info, list) else info).get("lastupdate") or "")
        return f"ClinVar, updated {updated[:10].replace('/', '-')}" if updated else None

    return await _cached("clinvar", fetch)
