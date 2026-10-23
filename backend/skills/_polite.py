"""Keep to the terms of use of the public services the skills call.

- Every request names this app in its User-Agent, with a contact address when one is set
  (Settings > Public services, or VARIANT_INTERPRETER_CONTACT, else NCBI_EMAIL), as LOVD, NCBI and
  Ensembl ask.
- Requests to each host are spaced to that service's published limit (POLICIES), across all skills
  and jobs running in this process. A host not listed gets DEFAULT_RATE.
- Answers (found and not found) are kept on disk for 4 hours by default (Settings > Public services, or
  VARIANT_INTERPRETER_HTTP_CACHE_HOURS; 0 turns it off), so the same question is not asked again within hours. LOVD asks for this explicitly
  for entries that do not exist. Only public data services are cached (not paid or keyed APIs), the
  cache key is a hash (an API key in the URL is never written to disk), and failures are never cached.
- A host that does not answer (no connection, or no reply before the timeout) is remembered as unreachable for an
  hour by default (Settings > Public services, or VARIANT_INTERPRETER_HOST_DOWN_MINUTES; 0 turns it off). Calls to it
  in that hour fail at once with HostDown instead of each waiting for the timeout. After the hour one request tries
  again; when it gets any answer (also 4xx or 5xx) the host is back. Kept in memory, so a restart forgets it.
"""

import contextvars
import hashlib
import json
import os
import sqlite3
import threading
import time
from datetime import datetime
from collections import deque
from pathlib import Path
from typing import Any, Deque, Dict, List, Optional, Tuple
from urllib.parse import urlsplit

import httpx

from appenv import env

APP = "auto-variant-interpreter/0.1 (variant interpretation research tool; python-httpx)"

# host suffix: (requests, per seconds, reason). The longest matching suffix applies.
POLICIES: Dict[str, Tuple[int, float, str]] = {
    "lovd.nl": (5, 1.0, "LOVD terms of service: at most 5 requests per second per server"),
    "eutils.ncbi.nlm.nih.gov": (3, 1.0, "NCBI E-utilities: 3 requests per second without an API key, 10 with one"),
    "ncbi.nlm.nih.gov": (3, 1.0, "NCBI web services (LitVar, PubMed): 3 requests per second"),
    "rest.ensembl.org": (15, 1.0, "Ensembl REST: 55,000 requests per hour, 15 per second"),
    "gnomad.broadinstitute.org": (10, 60.0, "gnomAD API: about 10 requests per minute before it answers 429"),
    "genome.ucsc.edu": (1, 1.0, "UCSC REST API: at most one request per second"),
    "rest.uniprot.org": (5, 1.0, "UniProt: no fixed limit published; kept moderate"),
    "ebi.ac.uk": (5, 1.0, "EMBL-EBI services (AlphaFold DB): no fixed limit published; kept moderate"),
    "clinicalgenome.org": (5, 1.0, "ClinGen: no fixed limit published; kept moderate"),
    "reg.genome.network": (5, 1.0, "ClinGen Allele Registry: no fixed limit published; kept moderate"),
    "monarchinitiative.org": (5, 1.0, "Monarch: no fixed limit published; kept moderate"),
    "mavedb.org": (2, 1.0, "MaveDB: no fixed limit published, but it answers 429 when over it and sheds large CSV "
                           "downloads (503 + Retry-After); kept low"),
    "broadinstitute.org": (5, 1.0, "Broad services (TRExplorer): no fixed limit published; kept moderate"),
    "genenames.org": (10, 1.0, "HGNC REST: at most 10 requests per second"),
}
DEFAULT_RATE = (5, 1.0)
# Per-second limits are counted by the server when requests arrive, and network jitter bunches requests that left
# evenly. So requests are spread out (no bursts) with 15% to spare: 3 per second leave at least 0.38 s apart.
SPACING = 1.15
# After a 429, the whole host waits this long (or its Retry-After) before the next request, from any skill.
BACKOFF_SECONDS = 2.0
# Not cached: paid or keyed model APIs, and anything local.
NO_CACHE = ("biohub.ai", "esmatlas.com", "alphagenome", "googleapis.com",
            "localhost", "127.0.0.1", "cloudfunctions.net")
CACHED_STATUS = {200, 404}  # 404 is how LOVD, Ensembl and others say "does not exist"
MAX_CACHED_BYTES = 5 * 1024 * 1024
CACHE_PATH = Path(__file__).resolve().parent.parent / ".local" / "http_cache.sqlite"

_lock = threading.Lock()
_sent: Dict[str, Deque[float]] = {}
_blocked_until: Dict[str, float] = {}
# Seconds the running skill spent waiting for its turn; registry.run adds them to the skill's timeout, so
# keeping to a service's rate never makes a skill time out.
waited: contextvars.ContextVar[Optional[List[float]]] = contextvars.ContextVar("waited", default=None)
# Set by registry.run just before it cancels a skill that ran out of time, so a request still hanging then counts as
# the host not answering (the skill's timeout usually ends a hanging request before httpx's own does).
timed_out: contextvars.ContextVar[Optional[List[bool]]] = contextvars.ContextVar("timed_out", default=None)
# A request cut off by the skill's timeout counts only when it had been waiting at least this long itself.
HANG_SECONDS = 10.0
# While one request checks whether a host is back, the others keep skipping it, for at most this long.
PROBE_SECONDS = 120.0
_answered: Dict[str, float] = {}  # host: monotonic time of its last answer
_down: Dict[str, Dict[str, Any]] = {}  # host: {"until": monotonic, "since": wall time, "reason": str, "probe": monotonic}


def _setting(key: str) -> object:
    try:
        import settings
        return settings.load().get(key)
    except Exception:
        return None


def user_agent() -> str:
    contact = env("CONTACT") or _setting("contact_email") or os.environ.get("NCBI_EMAIL") or _ncbi_email()
    return APP + (f" contact: {contact}" if contact else "")


def _ncbi_email() -> Optional[str]:
    try:
        import settings
        return settings.get_secret("NCBI_EMAIL")
    except Exception:
        return None


def policy(host: str) -> Tuple[int, float]:
    host = host.lower()
    best = max((s for s in POLICIES if host == s or host.endswith("." + s)), key=len, default=None)
    if best == "eutils.ncbi.nlm.nih.gov" and _has_ncbi_key():
        return 10, 1.0
    return POLICIES[best][:2] if best else DEFAULT_RATE


def _has_ncbi_key() -> bool:
    try:
        import settings
        return bool(settings.get_secret("NCBI_API_KEY"))
    except Exception:
        return False


def reserve(host: str, now: Optional[float] = None) -> float:
    """Book the next free slot for this host; returns how many seconds to wait for it."""
    count, period = policy(host)
    now = time.monotonic() if now is None else now
    host = host.lower()
    with _lock:
        sent = _sent.setdefault(host, deque(maxlen=count))
        slot = max(now, _blocked_until.get(host, 0.0))
        if period <= 1.0:  # evenly spaced, with room to spare
            if sent:
                slot = max(slot, sent[-1] + period * SPACING / count)
        elif len(sent) >= count:  # a per-minute budget: bursts are fine, the window is what counts
            slot = max(slot, sent[0] + period * SPACING)
        sent.append(slot)
        return slot - now


def back_off(host: str, seconds: Optional[float] = None, now: Optional[float] = None) -> None:
    """The host answered 429: hold every request to it for a while, not just the one that is retried."""
    now = time.monotonic() if now is None else now
    with _lock:
        until = now + (BACKOFF_SECONDS if seconds is None else seconds)
        _blocked_until[host.lower()] = max(_blocked_until.get(host.lower(), 0.0), until)


class HostDown(httpx.TransportError):
    """The host did not answer recently, so it is skipped until its cooldown ends."""

    def __init__(self, host: str, since: float, until: float, reason: str):
        self.host, self.until = host, until
        super().__init__(f"{host} unreachable since {_clock(since)} ({reason}), skipped (retry after {_clock(until)})")


def _clock(wall: float) -> str:
    return datetime.fromtimestamp(wall).strftime("%H:%M")


def down_minutes() -> float:
    value = env("HOST_DOWN_MINUTES")
    if value is None:
        value = _setting("host_down_minutes")
    try:
        return max(0.0, float(60 if value is None else value))
    except (TypeError, ValueError):
        return 60.0


def check_host(host: str, now: Optional[float] = None) -> None:
    """Raise HostDown while the host is in its cooldown. Once it is over, let one request through to try again."""
    now = time.monotonic() if now is None else now
    host = host.lower()
    with _lock:
        state = _down.get(host)
        if state is None:
            return
        if now < state["until"] or now < state.get("probe", 0.0):
            raise HostDown(host, state["since"], time.time() + max(state["until"], state.get("probe", 0.0)) - now,
                           state["reason"])
        state["probe"] = now + PROBE_SECONDS  # this request tries; the others wait for its outcome


def mark_down(host: str, reason: str, sent: Optional[float] = None, now: Optional[float] = None) -> None:
    """The host did not answer a request sent at `sent`. Not when it answered another request meanwhile: then it is
    up and only this request is slow (a large query)."""
    minutes = down_minutes()
    if minutes <= 0:
        return
    now = time.monotonic() if now is None else now
    with _lock:
        if sent is not None and _answered.get(host.lower(), float("-inf")) >= sent:
            return
        _down[host.lower()] = {"until": now + minutes * 60, "since": time.time(), "reason": reason}


def mark_up(host: str, now: Optional[float] = None) -> None:
    host = host.lower()
    _answered[host] = time.monotonic() if now is None else now
    if _down:  # cheap when nothing is down, which is nearly always
        with _lock:
            _down.pop(host, None)


def down_hosts(now: Optional[float] = None) -> List[Dict[str, Any]]:
    """Hosts in their cooldown, for the settings page."""
    now = time.monotonic() if now is None else now
    with _lock:
        return [{"host": h, "since": datetime.fromtimestamp(s["since"]).isoformat(timespec="seconds"),
                 "retry_after": datetime.fromtimestamp(time.time() + s["until"] - now).isoformat(timespec="seconds"),
                 "reason": s["reason"]}
                for h, s in sorted(_down.items()) if now < s["until"]]


def reset_down(host: Optional[str] = None) -> None:
    """Try the host (or all hosts) again on the next call."""
    with _lock:
        if host:
            _down.pop(host.lower(), None)
        else:
            _down.clear()
            _answered.clear()


def record_wait(seconds: float) -> None:
    box = waited.get()
    if box is not None:
        box[0] += seconds


def cache_hours() -> float:
    value = env("HTTP_CACHE_HOURS")
    if value is None:
        value = _setting("http_cache_hours")
    try:
        return float(4 if value is None else value)
    except (TypeError, ValueError):
        return 4.0


def cacheable(request: httpx.Request) -> bool:
    host = request.url.host.lower()
    return (request.method in ("GET", "POST") and cache_hours() > 0 and not any(n in host for n in NO_CACHE)
            and "authorization" not in request.headers)


def cache_key(request: httpx.Request) -> str:
    h = hashlib.sha256()
    for part in (request.method.encode(), str(request.url).encode(), request.content or b""):
        h.update(part)
        h.update(b"\0")
    return h.hexdigest()


class Cache:
    """Responses on disk (sqlite), keyed by a hash of method, URL and body."""

    def __init__(self, path: Path = CACHE_PATH):
        self.path = path
        self._db: Optional[sqlite3.Connection] = None
        self._lock = threading.Lock()

    def _conn(self) -> Optional[sqlite3.Connection]:
        if self._db is None:
            try:
                self.path.parent.mkdir(parents=True, exist_ok=True)
                self._db = sqlite3.connect(str(self.path), check_same_thread=False, timeout=5)
                self._db.execute("CREATE TABLE IF NOT EXISTS responses (key TEXT PRIMARY KEY, expires REAL, "
                                 "status INTEGER, headers TEXT, body BLOB)")
            except sqlite3.Error:
                return None  # read-only checkout: no cache, requests still go out
        return self._db

    def get(self, key: str) -> Optional[Tuple[int, Dict[str, str], bytes]]:
        with self._lock:
            db = self._conn()
            if db is None:
                return None
            try:
                row = db.execute("SELECT expires, status, headers, body FROM responses WHERE key = ?", (key,)).fetchone()
            except sqlite3.Error:
                return None
        if not row or row[0] < time.time():
            return None
        return row[1], json.loads(row[2]), row[3]

    def put(self, key: str, status: int, headers: Dict[str, str], body: bytes, hours: float) -> None:
        with self._lock:
            db = self._conn()
            if db is None:
                return
            try:
                db.execute("INSERT OR REPLACE INTO responses VALUES (?, ?, ?, ?, ?)",
                           (key, time.time() + hours * 3600, status, json.dumps(headers), body))
                if hash(key) % 50 == 0:  # now and then, drop what has expired
                    db.execute("DELETE FROM responses WHERE expires < ?", (time.time(),))
                db.commit()
            except sqlite3.Error:
                pass


cache = Cache()
