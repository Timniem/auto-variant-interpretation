"""Saved jobs: every finished job is written to disk so its results can be
reopened later, also after a restart (the sidebar history).

One JSON file per job in backend/.local/history/ (AVI_HISTORY_DIR overrides),
next to the settings file and, like it, git-ignored.
"""

import json
import os
import re
from pathlib import Path
from typing import Any, Dict, List, Optional

from settings import SETTINGS_PATH

HISTORY_DIR = Path(os.environ.get("AVI_HISTORY_DIR", SETTINGS_PATH.parent / "history"))
MAX_LISTED = 200
_ID = re.compile(r"^[0-9a-f]{12}$")


def _path(job_id: str) -> Optional[Path]:
    return HISTORY_DIR / f"{job_id}.json" if _ID.match(job_id) else None


def save(record: Dict[str, Any]) -> None:
    path = _path(record["id"])
    if not path:
        return
    HISTORY_DIR.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(".tmp")
    tmp.write_text(json.dumps(record, default=str))
    tmp.replace(path)


def load(job_id: str) -> Optional[Dict[str, Any]]:
    path = _path(job_id)
    if not path or not path.exists():
        return None
    try:
        return json.loads(path.read_text())
    except (OSError, ValueError):
        return None


def delete(job_id: str) -> bool:
    path = _path(job_id)
    if not path or not path.exists():
        return False
    path.unlink()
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
            "created_at": record.get("created_at"), "variants": variants}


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
