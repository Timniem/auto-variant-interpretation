"""A log of every outgoing request, for debugging flaky public APIs.

One line per call: service, method, URL, status, time taken, retries and the
error, if any. Lines go to the terminal and to backend/logs/requests.log
(rotated at 5 MB, three old files kept; VARIANT_INTERPRETER_LOG_DIR moves it).

The level comes from VARIANT_INTERPRETER_LOG_LEVEL or the "Request log" setting:
  DEBUG    every call, plus one line per retried attempt
  INFO     every call (the default)
  WARNING  only calls that failed or needed a retry
  OFF      nothing

API keys, tokens and passwords in URLs are replaced by ***.
"""

import logging
import os
import re
import sys
import time
import traceback
import urllib.parse
from contextlib import contextmanager
from logging.handlers import RotatingFileHandler
from pathlib import Path
from typing import Any, Iterator, List, Optional

import httpx
from appenv import env

LEVELS = ("DEBUG", "INFO", "WARNING", "OFF")
DEFAULT_LEVEL = "INFO"
LOG_DIR = Path(env("LOG_DIR", Path(__file__).resolve().parent / "logs"))
MAX_BYTES = 5 * 1024 * 1024
BACKUPS = 3

logger = logging.getLogger("variant_interpreter.requests")
logger.propagate = False

_SECRET_PARAM = re.compile(r"(key|token|secret|password|passwd|auth|signature)", re.I)
_SERVICES = [
    ("rest.ensembl.org", "ensembl"), ("grch37.rest.ensembl.org", "ensembl"),
    ("eutils.ncbi.nlm.nih.gov", "ncbi"), ("api.ncbi.nlm.nih.gov", "ncbi"), ("ncbi.nlm.nih.gov", "ncbi"),
    ("variantvalidator.org", "variantvalidator"), ("gnomad.broadinstitute.org", "gnomad"),
    ("genome.ucsc.edu", "ucsc"), ("ebi.ac.uk/gene2phenotype", "gene2phenotype"), ("ebi.ac.uk", "ebi"),
    ("alphafold", "alphafold"), ("uniprot.org", "uniprot"), ("mavedb.org", "mavedb"),
    ("clinicalgenome.org", "clingen"), ("monarchinitiative.org", "monarch"), ("biohub.ai", "biohub"),
    ("anthropic.com", "anthropic"), ("openai.com", "openai"), ("alphagenome", "alphagenome"),
    ("lovd", "lovd"),
]


def service_for(url: str) -> str:
    host = urllib.parse.urlsplit(url).netloc.lower()
    target = host + urllib.parse.urlsplit(url).path.lower()
    for needle, name in _SERVICES:
        if needle in target:
            return name
    return host or "unknown"


def redact(url: str) -> str:
    """The URL with secret-looking query values (api_key=, token=, ...) and userinfo replaced by ***."""
    parts = urllib.parse.urlsplit(url)
    netloc = parts.netloc
    if "@" in netloc:
        netloc = "***@" + netloc.rsplit("@", 1)[1]
    query = "&".join(
        f"{k}=***" if _SECRET_PARAM.search(k) else (f"{k}={v}" if sep else k)
        for k, sep, v in (pair.partition("=") for pair in parts.query.split("&") if pair)
    )
    return urllib.parse.urlunsplit((parts.scheme, netloc, parts.path, query, parts.fragment))


def level_name() -> str:
    from_env = env("LOG_LEVEL", "").upper()
    if from_env in LEVELS:
        return from_env
    try:
        import settings

        stored = str(settings.load().get("log_level") or "").upper()
    except Exception:
        stored = ""
    return stored if stored in LEVELS else DEFAULT_LEVEL


def configure(level: Optional[str] = None) -> None:
    """Attach the terminal and file handlers once, and (re)apply the level."""
    name = (level or level_name()).upper()
    if not logger.handlers:
        fmt = logging.Formatter("%(asctime)s %(levelname)-7s %(message)s", "%Y-%m-%d %H:%M:%S")
        stream = logging.StreamHandler(sys.stdout)
        stream.setFormatter(fmt)
        logger.addHandler(stream)
        try:
            LOG_DIR.mkdir(parents=True, exist_ok=True)
            file = RotatingFileHandler(LOG_DIR / "requests.log", maxBytes=MAX_BYTES, backupCount=BACKUPS, encoding="utf-8")
            file.setFormatter(fmt)
            logger.addHandler(file)
        except OSError as exc:  # read-only checkout: the terminal still gets the lines
            logger.warning("request log file unavailable: %s", exc)
    logger.disabled = name == "OFF"
    logger.setLevel(logging.CRITICAL if name == "OFF" else getattr(logging, name, logging.INFO))


def log_call(method: str, url: str, status: Optional[int], ms: float, retries: int = 0,
             error: Optional[str] = None, service: Optional[str] = None, attempts: Optional[List[str]] = None) -> None:
    failed = error is not None or status is None or status >= 400
    level = logging.WARNING if failed or retries else logging.INFO
    if not logger.isEnabledFor(level):
        return
    line = (f"{service or service_for(url):<16} {method.upper():<6} {status if status is not None else '-':<3} "
            f"{ms:7.0f} ms  retries={retries}")
    if attempts and (retries or attempts == ["cached"]):  # a cached answer was not sent to the service
        line += f" ({' > '.join(attempts)})"
    line += f"  {redact(url)}"
    if error:
        line += f"  error={error}"
    logger.log(level, line)


def log_attempt(method: str, url: str, outcome: str, attempt: int) -> None:
    logger.debug("%-16s %-6s attempt %d: %s  %s", service_for(url), method.upper(), attempt, outcome, redact(url))


def describe_error(exc: BaseException) -> str:
    """"Type: message", or for an exception without a message (a bare assert in a library) where it was raised."""
    text = str(exc).strip()
    if text:
        return f"{type(exc).__name__}: {text}"
    frames = traceback.extract_tb(exc.__traceback__) if exc.__traceback__ else []
    if not frames:
        return f"{type(exc).__name__} (no message)"
    last = frames[-1]
    where = "/".join(Path(last.filename).parts[-3:])
    return f"{type(exc).__name__} (no message) at {where}:{last.lineno}: {(last.line or '').strip()}"


def _describe(exc: BaseException) -> str:
    text = str(exc).strip().splitlines()[0] if str(exc).strip() else ""
    return f"{type(exc).__name__}: {text}"[:300] if text else type(exc).__name__


@contextmanager
def timed(method: str, url: str, service: Optional[str] = None) -> Iterator[dict]:
    """Log one call made by a client we cannot hook (urllib, the Biohub SDK).

    The caller may set rec["status"], rec["retries"] and rec["attempts"]; an exception is logged and re-raised.
    """
    rec: dict = {"status": None, "retries": 0, "attempts": []}
    start = time.monotonic()
    try:
        yield rec
    except BaseException as exc:
        status = rec["status"] or getattr(exc, "code", None) or getattr(exc, "error_code", None)
        log_call(method, url, status if isinstance(status, int) else None, (time.monotonic() - start) * 1000,
                 rec["retries"], _describe(exc), service, rec["attempts"])
        raise
    log_call(method, url, rec["status"] or 200, (time.monotonic() - start) * 1000, rec["retries"],
             rec.get("error"), service, rec["attempts"])


def sdk_http_client(sdk: Any) -> Any:
    """An HTTP client for the anthropic or openai SDK that writes each request to the log.

    It uses event hooks rather than a custom transport: the SDKs may ship their own httpx fork,
    whose requests the plain httpx transport rejects (a bare AssertionError). Calls that fail
    before any response are logged by `log_sdk_failure` in the caller.
    """
    factory = getattr(sdk, "DefaultAsyncHttpxClient", None)
    if factory is None:
        return None

    async def on_request(request: Any) -> None:
        try:
            request.extensions["vi_start"] = time.monotonic()
        except Exception:
            pass

    async def on_response(response: Any) -> None:
        try:
            request = response.request
            start = request.extensions.get("vi_start")
            ms = (time.monotonic() - start) * 1000 if start else 0.0
            log_call(request.method, str(request.url), response.status_code, ms)
        except Exception:
            pass  # never let logging break an LLM call

    return factory(event_hooks={"request": [on_request], "response": [on_response]})


def log_sdk_failure(exc: BaseException, url: str, start: float) -> None:
    """Log an SDK call that failed without an HTTP response (connection error, timeout)."""
    if getattr(exc, "response", None) is None:
        log_call("POST", url, None, (time.monotonic() - start) * 1000, error=_describe(exc))
