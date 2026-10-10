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
from agents.chain import list_chains
from normalization.api import router as normalization_router
from skills import registry

request_log.configure()  # every outgoing call -> terminal and logs/requests.log
settings.encrypt_stored()  # API keys saved before encryption existed
history.encrypt_stored()  # saved jobs (VCF contents) from before encryption

app = FastAPI(title="Auto variant interpreter")

app.add_middleware(
    CORSMiddleware,
    allow_origins=["http://localhost:5173", "http://127.0.0.1:5173", "http://localhost:3000"],
    allow_methods=["*"],
    allow_headers=["*"],
)

app.include_router(normalization_router)
app.include_router(jobs.router)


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
    return settings.public_view()


class SettingsUpdate(BaseModel):
    llm_profiles: Dict[str, Dict[str, Any]] = {}
    secrets: Dict[str, str] = {}
    max_vcf_variants_for_agents: int | None = None
    log_level: Literal["DEBUG", "INFO", "WARNING", "OFF"] | None = None


@app.put("/settings")
def put_settings(update: SettingsUpdate) -> Dict[str, Any]:
    try:
        settings.save(update.model_dump(exclude_none=True))
    except ValueError as exc:
        raise HTTPException(422, str(exc))
    request_log.configure()
    return settings.public_view()
