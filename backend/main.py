"""Auto variant interpreter API.

Run from backend/:  uvicorn main:app --reload --port 8000
The Vite dev server proxies /api to this port.
"""

from typing import Any, Dict, List, Literal

from fastapi import FastAPI, HTTPException
from fastapi.middleware.cors import CORSMiddleware
from pydantic import BaseModel

import history
import jobs
import request_log
import settings
import variant_db
import variants
from agents.chain import list_chains
from agents.llm import check_connection, profile_problem
from normalization.api import router as normalization_router
from skills import registry

request_log.configure()  # every outgoing call -> terminal and logs/requests.log
settings.encrypt_stored()  # API keys saved before encryption existed
history.encrypt_stored()  # saved jobs (VCF contents) from before encryption
try:
    variant_db.import_history()  # once: variants interpreted before the variant database existed
    variant_db.merge_duplicates()  # rows keyed by an older spelling of the variant id (e.g. tandem repeats)
except Exception as exc:  # the app works without it
    variant_db.log.warning("saved jobs not imported into the variant database: %s", exc)

app = FastAPI(title="Auto variant interpreter")

app.add_middleware(
    CORSMiddleware,
    allow_origins=["http://localhost:5173", "http://127.0.0.1:5173", "http://localhost:3000"],
    allow_methods=["*"],
    allow_headers=["*"],
)

app.include_router(normalization_router)
app.include_router(jobs.router)
app.include_router(variants.router)


@app.get("/health")
def health() -> Dict[str, str]:
    return {"status": "ok"}


@app.get("/skills")
def get_skills() -> List[Dict[str, Any]]:
    return registry.describe()


@app.get("/chains")
def get_chains() -> List[Dict[str, str]]:
    return list_chains()


def _settings_view() -> Dict[str, Any]:
    """Settings for the browser, plus why each LLM profile cannot be used (None when it can)."""
    view = settings.public_view()
    view["llm_status"] = {name: profile_problem(settings.llm_profile(name)) for name in ("default", *view["llm_profiles"])}
    return view


@app.get("/settings")
def get_settings() -> Dict[str, Any]:
    return _settings_view()


class SettingsUpdate(BaseModel):
    llm_provider: Literal["openai", "local"] | None = None
    llm_profiles: Dict[str, Dict[str, Any]] = {}
    secrets: Dict[str, str] = {}
    max_vcf_variants_for_agents: int | None = None
    log_level: Literal["DEBUG", "INFO", "WARNING", "OFF"] | None = None
    contact_email: str | None = None
    http_cache_hours: float | None = None
    stale_after_days: int | None = None


@app.put("/settings")
def put_settings(update: SettingsUpdate) -> Dict[str, Any]:
    try:
        settings.save(update.model_dump(exclude_none=True))
    except ValueError as exc:
        raise HTTPException(422, str(exc))
    request_log.configure()
    return _settings_view()


class LlmTest(BaseModel):
    provider: Literal["openai", "local"]
    model: str | None = None
    base_url: str | None = None
    api_key: str | None = None  # a key typed in Settings but not saved yet


@app.post("/settings/llm-test")
async def test_llm(test: LlmTest) -> Dict[str, Any]:
    """Try the OpenAI or local profile, with any unsaved edits from the Settings panel, and list the server's models."""
    profile = settings.llm_profile(test.provider)
    if test.model is not None:
        profile["model"] = test.model.strip()
    if test.base_url is not None:
        profile["base_url"] = test.base_url.strip().rstrip("/") or None
    if test.api_key:
        profile["api_key"] = test.api_key
    return await check_connection(profile)
