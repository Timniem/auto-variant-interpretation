"""An httpx transport that keeps to each service's terms (User-Agent, request rate, cached answers; see
_polite.py), retries brief outages of public APIs (Ensembl, NCBI, gnomAD), and skips a host that stopped
answering for a while (_polite.check_host) instead of waiting for its timeout on every variant."""

import asyncio
import time
from typing import List, Optional

import httpx

from request_log import _describe, log_attempt, log_call

from . import _polite

RETRY_STATUS = {429, 502, 503, 504}
# The host did not answer at all. A 4xx or 5xx is an answer, and a PoolTimeout is our own connection pool.
NO_CONNECTION = (httpx.ConnectError, httpx.ConnectTimeout, httpx.RemoteProtocolError)
# Connected but no reply in time: counts for a lookup (GET), not for a POST, which is a large query (a VEP batch)
# that may just be slow and is asked again in smaller parts.
NO_REPLY = (httpx.ReadTimeout, httpx.WriteTimeout)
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
        host = request.url.host
        try:
            _polite.check_host(host)
        except _polite.HostDown as exc:
            log_call(request.method, url, None, ms(), 0, str(exc), attempts=["skipped"])
            raise
        for n, delay in enumerate((*DELAYS, None)):
            wait = _polite.reserve(host)
            if wait > 0:
                _polite.record_wait(wait)
                await asyncio.sleep(wait)
            sent = time.monotonic()
            try:
                response = await self.inner.handle_async_request(request)
            except (httpx.ConnectError, httpx.RemoteProtocolError) as exc:
                attempts.append(type(exc).__name__)
                log_attempt(request.method, url, attempts[-1], n + 1)
                if delay is None:
                    log_call(request.method, url, None, ms(), n, _describe(exc), attempts=attempts)
                    _polite.mark_down(host, type(exc).__name__, sent)
                    raise
            except asyncio.CancelledError:
                box = _polite.timed_out.get()
                if (box and box[0] and request.method == "GET"  # the skill timed out on this lookup
                        and time.monotonic() - sent >= _polite.HANG_SECONDS):
                    _polite.mark_down(host, f"no answer in {time.monotonic() - sent:.0f}s", sent)
                raise
            except Exception as exc:  # timeouts and the like are not retried
                log_call(request.method, url, None, ms(), n, _describe(exc), attempts=attempts + [type(exc).__name__])
                if isinstance(exc, NO_CONNECTION) or (isinstance(exc, NO_REPLY) and request.method == "GET"):
                    _polite.mark_down(host, type(exc).__name__, sent)
                raise
            else:
                _polite.mark_up(host)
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
