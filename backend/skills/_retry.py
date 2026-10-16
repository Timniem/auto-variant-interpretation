"""An httpx transport that keeps to each service's terms (User-Agent, request rate, cached answers; see
_polite.py) and retries brief outages of public APIs (Ensembl, NCBI, gnomAD)."""

import asyncio
import time
from typing import List, Optional

import httpx

from request_log import _describe, log_attempt, log_call

from . import _polite

RETRY_STATUS = {429, 502, 503, 504}
DELAYS = (1.0, 3.0)  # two retries; the skill's own timeout still bounds the total


class RetryTransport(httpx.AsyncBaseTransport):
    def __init__(self, inner: Optional[httpx.AsyncBaseTransport] = None):
        self.inner = inner or httpx.AsyncHTTPTransport()

    async def handle_async_request(self, request: httpx.Request) -> httpx.Response:
        # One request-log line per call, with the outcome of every attempt when it was retried.
        start, url, attempts = time.monotonic(), str(request.url), []  # type: float, str, List[str]
        ms = lambda: (time.monotonic() - start) * 1000  # noqa: E731
        request.headers["User-Agent"] = _polite.user_agent()
        key = _polite.cache_key(request) if _polite.cacheable(request) else None
        hit = _polite.cache.get(key) if key else None
        if hit:
            log_call(request.method, url, hit[0], ms(), 0, attempts=["cached"])
            return httpx.Response(hit[0], headers=hit[1], content=hit[2], request=request)
        for n, delay in enumerate((*DELAYS, None)):
            wait = _polite.reserve(request.url.host)
            if wait > 0:
                _polite.record_wait(wait)
                await asyncio.sleep(wait)
            try:
                response = await self.inner.handle_async_request(request)
            except (httpx.ConnectError, httpx.RemoteProtocolError) as exc:
                attempts.append(type(exc).__name__)
                log_attempt(request.method, url, attempts[-1], n + 1)
                if delay is None:
                    log_call(request.method, url, None, ms(), n, _describe(exc), attempts=attempts)
                    raise
            except Exception as exc:  # timeouts and the like are not retried
                log_call(request.method, url, None, ms(), n, _describe(exc), attempts=attempts + [type(exc).__name__])
                raise
            else:
                attempts.append(str(response.status_code))
                if response.status_code not in RETRY_STATUS or delay is None:
                    log_call(request.method, url, response.status_code, ms(), n, attempts=attempts)
                    if key and response.status_code in _polite.CACHED_STATUS:
                        return await self._store(key, request, response)
                    return response
                log_attempt(request.method, url, attempts[-1], n + 1)
                retry_after = response.headers.get("Retry-After", "")
                if retry_after.replace(".", "", 1).isdigit():
                    delay = min(float(retry_after), 10.0)
                if response.status_code == 429:  # over the limit: the other requests to this host wait too
                    _polite.back_off(request.url.host, delay)
                await response.aclose()
            await asyncio.sleep(delay)
        raise AssertionError("unreachable")

    async def _store(self, key: str, request: httpx.Request, response: httpx.Response) -> httpx.Response:
        size = response.headers.get("Content-Length", "")
        if size.isdigit() and int(size) > _polite.MAX_CACHED_BYTES:
            return response
        body = await response.aread()
        headers = {k: v for k, v in response.headers.items() if k.lower() == "content-type"}
        if len(body) <= _polite.MAX_CACHED_BYTES:
            _polite.cache.put(key, response.status_code, headers, body, _polite.cache_hours())
        return httpx.Response(response.status_code, headers=headers, content=body, request=request)

    async def aclose(self) -> None:
        await self.inner.aclose()
