"""Local settings: API keys for skills and LLM connection profiles.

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

# Two LLM profiles, both spoken to with the OpenAI Chat Completions API:
#   openai: the OpenAI API (needs OPENAI_API_KEY)
#   local:  a local OpenAI-compatible server (Ollama, LM Studio, vLLM, llama.cpp) at base_url;
#           a key only when that server asks for one (LOCAL_LLM_API_KEY)
# "llm_provider" picks which one the chains get when they ask for the "default" profile.
LLM_PROVIDERS = ("openai", "local")
DEFAULT_SETTINGS: Dict[str, Any] = {
    "llm_provider": "openai",
    "llm_profiles": {
        "openai": {
            "provider": "openai",
            "model": "gpt-5",
            "base_url": None,
            "api_key_secret": "OPENAI_API_KEY",
            "json_mode": True,
        },
        "local": {
            "provider": "local",
            "model": "gemma4:e4b",
            "base_url": "http://localhost:11434/v1",
            "api_key_secret": "LOCAL_LLM_API_KEY",
            "json_mode": True,
        },
    },
    "secrets": {},
    "max_vcf_variants_for_agents": 5,
    "contact_email": "",  # sent in the User-Agent to public services (skills/_polite.py)
    "http_cache_hours": 4,  # how long a public service's answer is reused (0: off)
    "stale_after_days": 90,  # a stored variant older than this gets an exclamation mark (variant_db.py); 0: never
    "log_level": "INFO",  # request log: DEBUG, INFO, WARNING or OFF (VARIANT_INTERPRETER_LOG_LEVEL overrides)
}
# Fields the Settings panel may change; provider and api_key_secret stay fixed per profile.
_EDITABLE = {"model", "base_url", "json_mode", "max_tokens", "effort"}

# Environment overrides, handy for quick switching:
#   LLM_PROVIDER=local LLM_MODEL=gemma4:e4b LLM_BASE_URL=http://localhost:11434/v1
# LLM_MODEL and LLM_BASE_URL change the profile LLM_PROVIDER picks (or the one chosen in Settings).
_ENV_PROFILE_KEYS = {"LLM_MODEL": "model", "LLM_BASE_URL": "base_url"}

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


def _env_provider() -> Optional[str]:
    """LLM_PROVIDER as one of LLM_PROVIDERS; the older LLM_PROVIDER=openai with a LLM_BASE_URL means a local server."""
    value = (os.environ.get("LLM_PROVIDER") or "").strip().lower()
    if value == "openai" and os.environ.get("LLM_BASE_URL"):
        return "local"
    return value if value in LLM_PROVIDERS else None


def _migrate_default(stored: Dict[str, Any]) -> None:
    """Settings files from before the provider choice kept one "default" profile (OpenAI, local or Anthropic):
    carry its model and base URL over to the matching profile and pick that provider."""
    old = (stored.get("llm_profiles") or {}).get("default")
    if not isinstance(old, dict) or "llm_provider" in stored or old.get("provider") not in ("openai", "local"):
        return
    target = "local" if old.get("base_url") else "openai"
    stored["llm_provider"] = target
    stored["llm_profiles"].setdefault(target, {}).update({k: v for k, v in old.items() if k in _EDITABLE})


def load() -> Dict[str, Any]:
    """Defaults, overlaid with the settings file, overlaid with env vars."""
    data = deepcopy(DEFAULT_SETTINGS)
    stored = _read_file()
    _migrate_default(stored)
    for profile_name, profile in (stored.get("llm_profiles") or {}).items():
        if profile_name in LLM_PROVIDERS and isinstance(profile, dict):
            data["llm_profiles"][profile_name].update({k: v for k, v in profile.items() if k in _EDITABLE})
    if stored.get("llm_provider") in LLM_PROVIDERS:
        data["llm_provider"] = stored["llm_provider"]
    data["secrets"].update({k: v for k, v in ((k, decrypt(v)) for k, v in stored.get("secrets", {}).items()) if v})
    for key in ("max_vcf_variants_for_agents", "log_level", "contact_email", "http_cache_hours", "stale_after_days"):
        if key in stored:
            data[key] = stored[key]

    data["llm_provider_env"] = _env_provider()
    if data["llm_provider_env"]:
        data["llm_provider"] = data["llm_provider_env"]
    active = data["llm_profiles"][data["llm_provider"]]
    for env_key, field in _ENV_PROFILE_KEYS.items():
        if os.environ.get(env_key):
            active[field] = os.environ[env_key]
    if os.environ.get("LLM_API_KEY"):
        active["api_key_secret"] = "LLM_API_KEY"
    return data


def save(update: Dict[str, Any]) -> None:
    """Merge an update into the settings file. A secret set to "" is removed."""
    with _lock:
        stored = _read_file()
        _migrate_default(stored)
        if "llm_provider" in update:
            if update["llm_provider"] not in LLM_PROVIDERS:
                raise ValueError(f"llm_provider must be one of {', '.join(LLM_PROVIDERS)}")
            stored["llm_provider"] = update["llm_provider"]
        for profile_name, profile in (update.get("llm_profiles") or {}).items():
            if profile_name not in LLM_PROVIDERS:
                raise ValueError(f"unknown LLM profile '{profile_name}' (use {', '.join(LLM_PROVIDERS)})")
            clean = {k: v for k, v in profile.items() if k in _EDITABLE}
            if isinstance(clean.get("model"), str):
                clean["model"] = clean["model"].strip()
            if "base_url" in clean:
                clean["base_url"] = (clean["base_url"] or "").strip().rstrip("/") or None
            stored.setdefault("llm_profiles", {}).setdefault(profile_name, {}).update(clean)
        # Profiles from before the provider choice (a "default" or Anthropic one) are no longer read.
        stored["llm_profiles"] = {k: v for k, v in (stored.get("llm_profiles") or {}).items() if k in LLM_PROVIDERS}
        secrets = stored.setdefault("secrets", {})
        for name, value in (update.get("secrets") or {}).items():
            if value:
                secrets[name] = encrypt(value)
            else:
                secrets.pop(name, None)
        if "max_vcf_variants_for_agents" in update:
            stored["max_vcf_variants_for_agents"] = int(update["max_vcf_variants_for_agents"])
        if update.get("log_level"):
            stored["log_level"] = str(update["log_level"]).upper()
        if "contact_email" in update:
            stored["contact_email"] = str(update["contact_email"] or "").strip()
        if "http_cache_hours" in update:
            stored["http_cache_hours"] = max(0.0, float(update["http_cache_hours"]))
        if "stale_after_days" in update:
            stored["stale_after_days"] = max(0, int(update["stale_after_days"]))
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


def llm_profile(name: str) -> Dict[str, Any]:
    """A profile by name; "default" is the provider chosen in Settings (openai or local)."""
    data = load()
    profiles = data["llm_profiles"]
    resolved = data["llm_provider"] if name == "default" else name
    if resolved not in profiles:
        raise KeyError(f"Unknown LLM profile '{name}'. Known: default, {', '.join(profiles)}")
    profile = dict(profiles[resolved])
    profile["name"] = resolved
    profile["api_key"] = get_secret(profile.get("api_key_secret"))
    return profile


def public_view() -> Dict[str, Any]:
    """Settings safe to send to the browser: secrets reduced to set/unset."""
    data = load()
    names = set(data["secrets"]) | {
        p.get("api_key_secret") for p in data["llm_profiles"].values() if p.get("api_key_secret")
    }
    return {
        "llm_provider": data["llm_provider"],
        "llm_provider_env": data["llm_provider_env"],
        "llm_profiles": data["llm_profiles"],
        "secrets": {name: bool(get_secret(name)) for name in sorted(names)},
        "max_vcf_variants_for_agents": data["max_vcf_variants_for_agents"],
        "log_level": data["log_level"],
        "log_level_env": env("LOG_LEVEL") or None,
        "contact_email": data["contact_email"],
        "http_cache_hours": data["http_cache_hours"],
        "stale_after_days": data["stale_after_days"],
    }
