"""Shared NCBI E-utilities helper (used by the ClinVar and literature skills)."""

from typing import Any, Dict

import httpx

import settings

EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"


def _params(extra: Dict[str, Any]) -> Dict[str, Any]:
    params = {"tool": "auto-variant-interpreter", **extra}
    if settings.get_secret("NCBI_API_KEY"):
        params["api_key"] = settings.get_secret("NCBI_API_KEY")
    if settings.get_secret("NCBI_EMAIL"):
        params["email"] = settings.get_secret("NCBI_EMAIL")
    return params


async def eutil(http: httpx.AsyncClient, endpoint: str, **params: Any) -> httpx.Response:
    """GET an E-utility (esearch, esummary, efetch). Raises on HTTP errors."""
    response = await http.get(f"{EUTILS}/{endpoint}.fcgi", params=_params(params))
    response.raise_for_status()
    return response
