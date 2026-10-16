"""Keep to the terms of use of the public services the skills call.

- Every request names this app in its User-Agent, with a contact address when one is set
  (Settings > Public services, or VARIANT_INTERPRETER_CONTACT, else NCBI_EMAIL), as LOVD, NCBI and
  Ensembl ask.
- Requests to each host are spaced to that service's published limit (POLICIES), across all skills
  and jobs running in this process. A host not listed gets DEFAULT_RATE.
- Answers (found and not found) are kept on disk for 4 hours by default (Settings > Public services, or
  VARIANT_INTERPRETER_HTTP_CACHE_HOURS; 0 turns it off), so the same question is not asked again within hours. LOVD asks for this explicitly
  for entries that do not exist. Only public data services are cached (not the LLM or paid APIs), the
  cache key is a hash (an API key in the URL is never written to disk), and failures are never cached.
"""

import contextvars
import hashlib
import json
import os
import sqlite3
import threading
import time
from collections import deque
from pathlib import Path
from typing import Deque, Dict, List, Optional, Tuple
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
}
DEFAULT_RATE = (5, 1.0)
# Per-second limits are counted by the server when requests arrive, and network jitter bunches requests that left
# evenly. So requests are spread out (no bursts) with 15% to spare: 3 per second leave at least 0.38 s apart.
SPACING = 1.15
# After a 429, the whole host waits this long (or its Retry-After) before the next request, from any skill.
BACKOFF_SECONDS = 2.0
# Not cached: LLMs, paid or keyed model APIs, and anything local.
NO_CACHE = ("anthropic.com", "openai.com", "biohub.ai", "esmatlas.com", "alphagenome", "googleapis.com",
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
