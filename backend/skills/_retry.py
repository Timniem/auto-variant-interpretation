"""An httpx transport that retries brief outages of public APIs (Ensembl, NCBI, gnomAD)."""

import asyncio
import time
from typing import List, Optional

import httpx

from request_log import _describe, log_attempt, log_call

RETRY_STATUS = {429, 502, 503, 504}
DELAYS = (1.0, 3.0)  # two retries; the skill's own timeout still bounds the total


class RetryTransport(httpx.AsyncBaseTransport):
    def __init__(self, inner: Optional[httpx.AsyncBaseTransport] = None):
        self.inner = inner or httpx.AsyncHTTPTransport()

    async def handle_async_request(self, request: httpx.Request) -> httpx.Response:
        # One request-log line per call, with the outcome of every attempt when it was retried.
        start, url, attempts = time.monotonic(), str(request.url), []  # type: float, str, List[str]
        ms = lambda: (time.monotonic() - start) * 1000  # noqa: E731
        for n, delay in enumerate((*DELAYS, None)):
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
                    return response
                log_attempt(request.method, url, attempts[-1], n + 1)
                retry_after = response.headers.get("Retry-After", "")
                if retry_after.replace(".", "", 1).isdigit():
                    delay = min(float(retry_after), 10.0)
                await response.aclose()
            await asyncio.sleep(delay)
        raise AssertionError("unreachable")

    async def aclose(self) -> None:
        await self.inner.aclose()
