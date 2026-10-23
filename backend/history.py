"""Saved jobs: every finished job is written to disk so its results can be
reopened later, also after a restart (the sidebar history).

One file per job in backend/.local/history/ (VARIANT_INTERPRETER_HISTORY_DIR overrides),
next to the settings file and, like it, git-ignored. A job holds what was read
from the VCF (variants, genes, results), so each file is encrypted with the same
key as the API keys (settings.encrypt: VARIANT_INTERPRETER_SECRET_KEY, else .local/secret.key)
and written with mode 600. Files saved before encryption are encrypted at
startup (encrypt_stored). A file that cannot be decrypted (the key changed) is
skipped, with a warning in the backend log.

A VCF job is interpreted in rounds ("Classify next"), so the records it has not
read yet are kept beside it in <id>.rest: gzipped, then encrypted the same way.
"""

import base64
import gzip

import json
import logging
import os
import re
from pathlib import Path
from typing import Any, Dict, List, Optional

import settings
from settings import SETTINGS_PATH
from appenv import env

HISTORY_DIR = Path(env("HISTORY_DIR", SETTINGS_PATH.parent / "history"))
MAX_LISTED = 200
_ID = re.compile(r"^[0-9a-f]{12}$")
log = logging.getLogger("variant_interpreter.history")


def _path(job_id: str) -> Optional[Path]:
    return HISTORY_DIR / f"{job_id}.json" if _ID.match(job_id) else None


def save(record: Dict[str, Any]) -> None:
    path = _path(record["id"])
    if not path:
        return
    _write(path, json.dumps(record, default=str))


def _write(path: Path, text: str) -> None:
    HISTORY_DIR.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(path.name + ".tmp")
    fd = os.open(tmp, os.O_WRONLY | os.O_CREAT | os.O_TRUNC, 0o600)
    with os.fdopen(fd, "w") as f:
        f.write(settings.encrypt(text))
    tmp.replace(path)


def _read(path: Path) -> Optional[str]:
    """The JSON text of a saved job, decrypted; None when the key changed. Older plain files pass through."""
    raw = path.read_text()
    if not raw.startswith(settings.ENCRYPTED):
        return raw
    from cryptography.fernet import InvalidToken

    try:
        return settings._fernet().decrypt(raw[len(settings.ENCRYPTED):].encode()).decode()
    except InvalidToken:
        log.warning("saved job %s cannot be decrypted (VARIANT_INTERPRETER_SECRET_KEY or secret.key changed); skipped", path.stem)
        return None


def load(job_id: str) -> Optional[Dict[str, Any]]:
    path = _path(job_id)
    if not path or not path.exists():
        return None
    try:
        text = _read(path)
        return json.loads(text) if text is not None else None
    except (OSError, ValueError):
        return None


def _rest_path(job_id: str) -> Optional[Path]:
    return HISTORY_DIR / f"{job_id}.rest" if _ID.match(job_id) else None


def save_rest(job_id: str, records: List[str]) -> None:
    """The VCF records a job has not read yet; none left removes the file."""
    path = _rest_path(job_id)
    if not path:
        return
    if not records:
        path.unlink(missing_ok=True)
        return
    _write(path, base64.b64encode(gzip.compress("\n".join(records).encode())).decode())


def load_rest(job_id: str) -> List[str]:
    path = _rest_path(job_id)
    if not path or not path.exists():
        return []
    try:
        text = _read(path)
        return gzip.decompress(base64.b64decode(text)).decode().split("\n") if text else []
    except (OSError, ValueError):
        return []


def delete(job_id: str) -> bool:
    path = _path(job_id)
    if not path or not path.exists():
        return False
    path.unlink()
    rest = _rest_path(job_id)
    if rest:
        rest.unlink(missing_ok=True)
    return True


def entry(record: Dict[str, Any]) -> Dict[str, Any]:
    """What the sidebar shows for one saved job."""
    variants = []
    for r in record.get("results") or []:
        v, ann = r.get("variant") or {}, r.get("annotations") or {}
        variants.append({"variant_id": v.get("variant_id"), "build_variant_id": v.get("build_variant_id"),
                         "gene": ann.get("gene"), "hgvsp": ann.get("hgvsp"), "hgvsc": ann.get("hgvsc"),
                         "classification": (r.get("acmg") or {}).get("classification"),
                         "classifications": {fw: a.get("classification") for fw, a in (r.get("acmg_by_framework") or {}).items()}})
    return {"id": record["id"], "kind": record.get("kind"), "input": record.get("input"), "status": record.get("status"),
            "created_at": record.get("created_at"), "variants": variants, "shared": bool(record.get("shared"))}


def listing() -> List[Dict[str, Any]]:
    if not HISTORY_DIR.exists():
        return []
    files = sorted(HISTORY_DIR.glob("*.json"), key=lambda p: p.stat().st_mtime, reverse=True)[:MAX_LISTED]
    out = []
    for path in files:
        record = load(path.stem)
        if record:
            out.append(entry(record))
    return sorted(out, key=lambda e: e.get("created_at") or 0, reverse=True)


def encrypt_stored() -> int:
    """Encrypt saved jobs still in plain text (from before encryption). Returns how many."""
    if not HISTORY_DIR.exists():
        return 0
    count = 0
    for path in HISTORY_DIR.glob("*.json"):
        try:
            raw = path.read_text()
            if raw.startswith(settings.ENCRYPTED) or not _ID.match(path.stem):
                continue
            json.loads(raw)  # only valid jobs
            _write(path, raw)
            count += 1
        except (OSError, ValueError):
            continue
    return count
