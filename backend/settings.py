"""Local settings: API keys for skills and LLM connection profiles.

Values are read from environment variables (and a backend/.env file) first,
then from backend/.local/settings.json, which the Settings panel writes.
That file holds secrets and is git-ignored.
"""

import json
import os
import threading
from copy import deepcopy
from pathlib import Path
from typing import Any, Dict, Optional

from dotenv import load_dotenv

BACKEND_DIR = Path(__file__).resolve().parent
load_dotenv(BACKEND_DIR / ".env")

SETTINGS_PATH = Path(os.environ.get("AVI_SETTINGS_PATH", BACKEND_DIR / ".local" / "settings.json"))

# An LLM profile says how to reach one model. Agents pick a profile by name.
#   provider: "anthropic" (Messages API) or "openai" (Chat Completions; also
#             Ollama, vLLM, llama.cpp server, LM Studio via base_url)
#   api_key_secret: name of the secret holding the key (local servers need none)
DEFAULT_SETTINGS: Dict[str, Any] = {
    "llm_profiles": {
        "default": {
            "provider": "anthropic",
            "model": "claude-opus-5-5",
            "base_url": None,
            "api_key_secret": "ANTHROPIC_API_KEY",
            "effort": "medium",
        },
        "local": {
            "provider": "openai",
            "model": "gemma4:e4b",
            "base_url": "http://localhost:11434/v1",
            "api_key_secret": None,
            "json_mode": True,
        },
    },
    "secrets": {},
    "max_vcf_variants_for_agents": 5,
}

# Environment overrides for the default profile, handy for quick switching:
#   LLM_PROVIDER=openai LLM_MODEL=gemma4:e4b LLM_BASE_URL=http://localhost:11434/v1
_ENV_PROFILE_KEYS = {"LLM_PROVIDER": "provider", "LLM_MODEL": "model", "LLM_BASE_URL": "base_url"}

_lock = threading.Lock()


def _read_file() -> Dict[str, Any]:
    try:
        return json.loads(SETTINGS_PATH.read_text())
    except (FileNotFoundError, json.JSONDecodeError):
        return {}


def load() -> Dict[str, Any]:
    """Defaults, overlaid with the settings file, overlaid with env vars."""
    data = deepcopy(DEFAULT_SETTINGS)
    stored = _read_file()
    for profile_name, profile in stored.get("llm_profiles", {}).items():
        data["llm_profiles"].setdefault(profile_name, {}).update(profile)
    data["secrets"].update(stored.get("secrets", {}))
    for key in ("max_vcf_variants_for_agents",):
        if key in stored:
            data[key] = stored[key]

    default = data["llm_profiles"]["default"]
    for env_key, field in _ENV_PROFILE_KEYS.items():
        if os.environ.get(env_key):
            default[field] = os.environ[env_key]
    if os.environ.get("LLM_API_KEY"):
        default["api_key_secret"] = "LLM_API_KEY"
    elif os.environ.get("LLM_PROVIDER") == "openai":
        default["api_key_secret"] = None if default.get("base_url") else "OPENAI_API_KEY"
    return data


def save(update: Dict[str, Any]) -> None:
    """Merge an update into the settings file. A secret set to "" is removed."""
    with _lock:
        stored = _read_file()
        for profile_name, profile in (update.get("llm_profiles") or {}).items():
            stored.setdefault("llm_profiles", {}).setdefault(profile_name, {}).update(profile)
        secrets = stored.setdefault("secrets", {})
        for name, value in (update.get("secrets") or {}).items():
            if value:
                secrets[name] = value
            else:
                secrets.pop(name, None)
        if "max_vcf_variants_for_agents" in update:
            stored["max_vcf_variants_for_agents"] = int(update["max_vcf_variants_for_agents"])
        SETTINGS_PATH.parent.mkdir(parents=True, exist_ok=True)
        SETTINGS_PATH.write_text(json.dumps(stored, indent=2))


def get_secret(name: Optional[str]) -> Optional[str]:
    if not name:
        return None
    return os.environ.get(name) or load()["secrets"].get(name) or None


def llm_profile(name: str) -> Dict[str, Any]:
    profiles = load()["llm_profiles"]
    if name not in profiles:
        raise KeyError(f"Unknown LLM profile '{name}'. Known: {', '.join(profiles)}")
    profile = dict(profiles[name])
    profile["name"] = name
    profile["api_key"] = get_secret(profile.get("api_key_secret"))
    return profile


def public_view() -> Dict[str, Any]:
    """Settings safe to send to the browser: secrets reduced to set/unset."""
    data = load()
    names = set(data["secrets"]) | {
        p.get("api_key_secret") for p in data["llm_profiles"].values() if p.get("api_key_secret")
    }
    return {
        "llm_profiles": data["llm_profiles"],
        "secrets": {name: bool(get_secret(name)) for name in sorted(names)},
        "max_vcf_variants_for_agents": data["max_vcf_variants_for_agents"],
    }
