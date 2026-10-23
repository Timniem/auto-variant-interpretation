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
import metaclassifier_api
import request_log
import settings
import variant_db
import variants
from agents.chain import list_chains
from normalization.api import router as normalization_router
from skills import _polite, registry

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
app.include_router(metaclassifier_api.router)


@app.get("/health")
def health() -> Dict[str, str]:
    return {"status": "ok"}


@app.get("/skills")
def get_skills() -> List[Dict[str, Any]]:
    return registry.describe()


@app.get("/chains")
def get_chains() -> List[Dict[str, str]]:
    return list_chains()


@app.get("/settings")
def get_settings() -> Dict[str, Any]:
    return _settings_view()


def _settings_view() -> Dict[str, Any]:
    """The settings, with the scoring model's name (None when it is gone)."""
    view = settings.public_view()
    view["scoring_model"] = metaclassifier_api.scoring_model_info(view.get("scoring_model"))
    return view


class SettingsUpdate(BaseModel):
    secrets: Dict[str, str] = {}
    log_level: Literal["DEBUG", "INFO", "WARNING", "OFF"] | None = None
    contact_email: str | None = None
    http_cache_hours: float | None = None
    host_down_minutes: float | None = None
    stale_after_days: int | None = None
    scoring_model: str | None = None  # a metaclassifier model id; "" for none


@app.put("/settings")
def put_settings(update: SettingsUpdate) -> Dict[str, Any]:
    try:
        if update.scoring_model:
            metaclassifier_api.use_for_scoring(update.scoring_model)  # saved, so the setting survives a restart
        settings.save(update.model_dump(exclude_none=True))
    except ValueError as exc:
        raise HTTPException(422, str(exc))
    request_log.configure()
    return _settings_view()



@app.get("/services/unreachable")
def get_unreachable() -> List[Dict[str, Any]]:
    """Services skipped because they did not answer recently (skills/_polite.py)."""
    return _polite.down_hosts()


@app.delete("/services/unreachable")
def reset_unreachable(host: str | None = None) -> List[Dict[str, Any]]:
    """Try the service (or all of them) again on the next call."""
    _polite.reset_down(host)
    return _polite.down_hosts()
