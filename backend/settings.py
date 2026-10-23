"""Local settings: API keys for skills and a few options.

Values are read from environment variables (and a backend/.env file) first,
then from backend/.local/settings.json, which the Settings panel writes.
That file is git-ignored, and the API keys in it are encrypted (Fernet,
AES-128-CBC with HMAC-SHA256). The encryption key comes from VARIANT_INTERPRETER_SECRET_KEY
when set (any passphrase), else from backend/.local/secret.key, created on
first use and readable only by its owner. Keep that key out of backups of the
settings file: with both, the API keys can be read.
"""

import base64
import hashlib
import json
import logging
import os
import threading
from copy import deepcopy
from pathlib import Path
from typing import Any, Dict, Optional

from dotenv import load_dotenv
from appenv import env

BACKEND_DIR = Path(__file__).resolve().parent
load_dotenv(BACKEND_DIR / ".env")

SETTINGS_PATH = Path(env("SETTINGS_PATH", BACKEND_DIR / ".local" / "settings.json"))

DEFAULT_SETTINGS: Dict[str, Any] = {
    "secrets": {},
    "contact_email": "",  # sent in the User-Agent to public services (skills/_polite.py)
    "http_cache_hours": 4,  # how long a public service's answer is reused (0: off)
    "host_down_minutes": 60,  # a service that did not answer is skipped this long (skills/_polite.py; 0: off)
    "stale_after_days": 90,  # a stored variant older than this gets an exclamation mark (variant_db.py); 0: never
    "scoring_model": "",  # the metaclassifier model that scores variants in the app (metaclassifier_api.py); "": none
    "log_level": "INFO",  # request log: DEBUG, INFO, WARNING or OFF (VARIANT_INTERPRETER_LOG_LEVEL overrides)
}

_lock = threading.Lock()
ENCRYPTED = "enc:v1:"  # prefix of an encrypted secret in the settings file
KEY_PATH = SETTINGS_PATH.parent / "secret.key"
log = logging.getLogger("variant_interpreter.settings")
_fernet_cache: Dict[str, Any] = {}


def _fernet() -> Any:
    """The cipher for stored secrets: from VARIANT_INTERPRETER_SECRET_KEY, else the key file (created once, mode 600)."""
    from cryptography.fernet import Fernet

    passphrase = env("SECRET_KEY")
    if passphrase:
        key = base64.urlsafe_b64encode(hashlib.sha256(passphrase.encode()).digest())
    else:
        if not KEY_PATH.exists():
            KEY_PATH.parent.mkdir(parents=True, exist_ok=True)
            fd = os.open(KEY_PATH, os.O_WRONLY | os.O_CREAT | os.O_EXCL, 0o600)
            with os.fdopen(fd, "wb") as f:
                f.write(Fernet.generate_key())
        key = KEY_PATH.read_bytes().strip()
    if key not in _fernet_cache:
        _fernet_cache.clear()
        _fernet_cache[key] = Fernet(key)
    return _fernet_cache[key]


def encrypt(value: str) -> str:
    return ENCRYPTED + _fernet().encrypt(value.encode()).decode()


def decrypt(value: str) -> Optional[str]:
    """The plain secret; None when it cannot be decrypted (the key changed). Older plain values pass through."""
    if not isinstance(value, str) or not value.startswith(ENCRYPTED):
        return value
    from cryptography.fernet import InvalidToken

    try:
        return _fernet().decrypt(value[len(ENCRYPTED):].encode()).decode()
    except InvalidToken:
        log.warning("a stored API key cannot be decrypted (VARIANT_INTERPRETER_SECRET_KEY or secret.key changed); enter it again")
        return None


def encrypt_stored() -> int:
    """Encrypt any API keys still stored in plain text (from before encryption). Returns how many."""
    with _lock:
        stored = _read_file()
        plain = {k: v for k, v in (stored.get("secrets") or {}).items() if isinstance(v, str) and not v.startswith(ENCRYPTED)}
        if plain:
            stored["secrets"].update({k: encrypt(v) for k, v in plain.items()})
            _write_file(stored)
        return len(plain)


def _read_file() -> Dict[str, Any]:
    try:
        return json.loads(SETTINGS_PATH.read_text())
    except (FileNotFoundError, json.JSONDecodeError):
        return {}


def load() -> Dict[str, Any]:
    """Defaults, overlaid with the settings file, overlaid with env vars."""
    data = deepcopy(DEFAULT_SETTINGS)
    stored = _read_file()
    data["secrets"].update({k: v for k, v in ((k, decrypt(v)) for k, v in stored.get("secrets", {}).items()) if v})
    for key in ("log_level", "contact_email", "http_cache_hours", "host_down_minutes", "stale_after_days", "scoring_model"):
        if key in stored:
            data[key] = stored[key]

    return data


def save(update: Dict[str, Any]) -> None:
    """Merge an update into the settings file. A secret set to "" is removed."""
    with _lock:
        stored = _read_file()
        # Settings files from when a language model wrote a literature summary still hold its profiles.
        for old in ("llm_provider", "llm_profiles", "max_vcf_variants_for_agents"):
            stored.pop(old, None)
        secrets = stored.setdefault("secrets", {})
        for old in ("OPENAI_API_KEY", "LOCAL_LLM_API_KEY"):
            secrets.pop(old, None)
        for name, value in (update.get("secrets") or {}).items():
            if value:
                secrets[name] = encrypt(value)
            else:
                secrets.pop(name, None)
        if update.get("log_level"):
            stored["log_level"] = str(update["log_level"]).upper()
        if "contact_email" in update:
            stored["contact_email"] = str(update["contact_email"] or "").strip()
        if "http_cache_hours" in update:
            stored["http_cache_hours"] = max(0.0, float(update["http_cache_hours"]))
        if "host_down_minutes" in update:
            stored["host_down_minutes"] = max(0.0, float(update["host_down_minutes"]))
        if "stale_after_days" in update:
            stored["stale_after_days"] = max(0, int(update["stale_after_days"]))
        if "scoring_model" in update:
            stored["scoring_model"] = str(update["scoring_model"] or "")
        _write_file(stored)


def _write_file(stored: Dict[str, Any]) -> None:
    SETTINGS_PATH.parent.mkdir(parents=True, exist_ok=True)
    tmp = SETTINGS_PATH.with_suffix(".tmp")
    fd = os.open(tmp, os.O_WRONLY | os.O_CREAT | os.O_TRUNC, 0o600)
    with os.fdopen(fd, "w") as f:
        f.write(json.dumps(stored, indent=2))
    tmp.replace(SETTINGS_PATH)


def get_secret(name: Optional[str]) -> Optional[str]:
    if not name:
        return None
    return os.environ.get(name) or load()["secrets"].get(name) or None


def public_view() -> Dict[str, Any]:
    """Settings safe to send to the browser: secrets reduced to set/unset."""
    data = load()
    return {
        "secrets": {name: bool(get_secret(name)) for name in sorted(data["secrets"])},
        "log_level": data["log_level"],
        "log_level_env": env("LOG_LEVEL") or None,
        "contact_email": data["contact_email"],
        "http_cache_hours": data["http_cache_hours"],
        "host_down_minutes": data["host_down_minutes"],
        "stale_after_days": data["stale_after_days"],
        "scoring_model": data["scoring_model"] or None,
    }
