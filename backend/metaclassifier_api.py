"""The metaclassifier's API (services/metaclassifier.py): choose the features, train on the variant database, keep
models, and predict which way variants are likely to move with a SHAP breakdown.

Trained models stay in memory until saved; saved ones are kept in backend/.local/metaclassifier
(VARIANT_INTERPRETER_MODEL_DIR overrides) as <id>.avimodel
(encrypted with the instance's key, as a model file is a pickle) next to <id>.json (name, settings and metrics,
for the list without loading every model).
"""

import asyncio
import json
import os
import re
import time
from pathlib import Path
from typing import Any, Dict, List, Literal, Optional

import numpy as np
from fastapi import APIRouter, File, HTTPException, UploadFile
from fastapi.responses import Response
from pydantic import BaseModel, Field

import settings
import variant_db
from appenv import env
from services import metaclassifier as mc
from settings import SETTINGS_PATH

router = APIRouter(prefix="/metaclassifier", tags=["metaclassifier"])
MODEL_DIR = Path(env("MODEL_DIR", SETTINGS_PATH.parent / "metaclassifier"))  # VARIANT_INTERPRETER_MODEL_DIR overrides
_ID = re.compile(r"^[0-9a-f]{12}$")
MAX_UNSAVED = 10
MAX_UPLOAD = 200 * 1024 * 1024
_models: Dict[str, mc.Model] = {}  # trained or loaded this session


class Options(BaseModel):
    test_fraction: float = 0.25
    model: Literal["random_forest", "extra_trees", "gradient_boosting"] = "random_forest"
    n_estimators: int = 300
    max_depth: Optional[int] = None
    min_samples_leaf: int = 2
    max_features: Literal["sqrt", "log2", "all"] = "sqrt"
    learning_rate: float = 0.1
    class_weight: Literal["none", "balanced", "balanced_subsample"] = "balanced"
    random_state: int = 42
    cv_folds: int = 5
    missing: Literal["median", "mean", "zero"] = "median"
    missing_indicators: bool = False
    max_categories: int = 15
    threshold: float = 0.5
    unclear_margin: float = 0.1
    min_clinvar_stars: int = Field(1, ge=0, le=4)


class SetupRequest(BaseModel):
    rule_set: Optional[str] = None
    variant_types: Optional[List[str]] = list(mc.SMALL_TYPES)  # None: every type
    columns: Optional[List[str]] = None  # for the warnings; None: the default features
    options: Options = Options()
    exclude_benchmark: bool = True  # leave the benchmark set's variants out of training and of the test split


class TrainRequest(SetupRequest):
    name: str = ""


def _data(rule_set: Optional[str], variant_types: Optional[List[str]], min_stars: int, ids: Optional[List[str]] = None) -> mc.Dataset:
    return mc.dataset(variant_db.export_records(ids), rule_set, variant_types, min_stars)


def _defaults(groups: List[Dict[str, Any]]) -> List[str]:
    return [c["name"] for g in groups for c in g["columns"] if c["default"]]


@router.post("/setup")
async def setup(req: SetupRequest) -> Dict[str, Any]:
    """The feature columns to choose from (grouped as in the export, with defaults and leak flags), how many stored
    variants have a training label, and the warnings for these columns and settings."""
    data = await asyncio.to_thread(_data, req.rule_set, req.variant_types, req.options.min_clinvar_stars)
    bench = await asyncio.to_thread(_benchmark) if req.exclude_benchmark else None
    if bench:
        data = mc.hold_out(data, bench["variant_ids"])
    groups = mc.feature_groups(data.groups)
    columns = _defaults(groups) if req.columns is None else req.columns
    counts = data.counts()
    return {"groups": groups, "defaults": _defaults(groups), "counts": counts,
            "warnings": mc.warnings_for(counts, columns, data.groups, mc.Options(**req.options.model_dump())),
            "variant_types": sorted({r.get("variant_type") for r in data.rows if r.get("variant_type")})}


@router.post("/correlation")
async def correlation(req: SetupRequest) -> Dict[str, Any]:
    """Spearman correlation between the chosen features over the stored variants of these types (labelled or not),
    before training: strongly correlated features share their importance and SHAP values between them."""
    o = mc.Options(**req.options.model_dump())

    def run() -> Dict[str, Any]:
        data = _data(req.rule_set, req.variant_types, o.min_clinvar_stars)
        groups = mc.feature_groups(data.groups)
        offered = {c["name"] for g in groups for c in g["columns"]}
        columns = [c for c in (_defaults(groups) if req.columns is None else req.columns) if c in offered]
        enc = mc.Encoder.fit(data.rows, columns, o.missing, False, o.max_categories)
        raw = enc.transform(data.rows, raw=True)
        present = {f.name: int((~np.isnan(raw[:, j])).sum()) for j, f in enumerate(enc.features)}  # the best-covered features first
        return {**mc.correlation(enc, data.rows, sorted(present, key=lambda n: -present[n])), "dropped": enc.dropped}

    return await asyncio.to_thread(run)


def _remember(model: mc.Model) -> None:
    _models[model.id] = model
    unsaved = [m for m in _models.values() if not m.saved]
    for m in sorted(unsaved, key=lambda m: m.created_at)[:-MAX_UNSAVED]:
        _models.pop(m.id, None)


@router.post("/train")
async def train(req: TrainRequest) -> Dict[str, Any]:
    """Train on the stored variants with a label; the test split is held out for the metrics."""
    o = mc.Options(**req.options.model_dump())

    def run() -> mc.Model:
        data = _data(req.rule_set, req.variant_types, o.min_clinvar_stars)
        bench = _benchmark() if req.exclude_benchmark else None
        if bench:
            data = mc.hold_out(data, bench["variant_ids"])
        groups = mc.feature_groups(data.groups)
        columns = _defaults(groups) if req.columns is None else req.columns
        model = mc.train(data, columns, o, req.rule_set, req.variant_types, req.name)
        model.summary["benchmark"] = {"id": bench["id"], "name": bench["name"], "held_out": data.counts()["benchmark"]} if bench else None
        return model

    try:
        model = await asyncio.to_thread(run)
    except mc.TrainingError as exc:
        raise HTTPException(422, str(exc))
    _remember(model)
    return model.meta()


# ---- the benchmark set and head-to-head comparison -------------------------------------------------------------

def _benchmark() -> Optional[Dict[str, Any]]:
    path = MODEL_DIR / "benchmark.json"  # MODEL_DIR can be changed (tests)
    try:
        return json.loads(path.read_text()) if path.exists() else None
    except (OSError, ValueError):
        return None


def _benchmark_view(bench: Optional[Dict[str, Any]]) -> Dict[str, Any]:
    """The benchmark set with how its variants are labelled now (a label can change after the set was made)."""
    if not bench:
        return {"benchmark": None}
    data = _data(None, bench.get("variant_types"), bench.get("min_clinvar_stars", 1), bench["variant_ids"])
    return {"benchmark": {**{k: v for k, v in bench.items() if k != "variant_ids"}, "size": len(bench["variant_ids"]), "now": data.counts()}}


@router.get("/benchmark")
async def get_benchmark() -> Dict[str, Any]:
    return await asyncio.to_thread(lambda: _benchmark_view(_benchmark()))


class BenchmarkRequest(BaseModel):
    name: str = ""
    fraction: float = Field(0.2, ge=0.05, le=0.5)
    seed: int = 7
    variant_types: Optional[List[str]] = list(mc.SMALL_TYPES)
    min_clinvar_stars: int = Field(1, ge=0, le=4)


@router.post("/benchmark")
async def make_benchmark(req: BenchmarkRequest) -> Dict[str, Any]:
    """Set aside a stratified share of the labelled variants as the benchmark set (replacing an earlier one). Models
    trained from now on leave it out, so all of them can be compared on it. Models trained before may have learnt from
    some of its variants; a comparison leaves those variants out."""

    def run() -> Dict[str, Any]:
        data = _data(None, req.variant_types, req.min_clinvar_stars)
        ids = mc.benchmark_sample(data, req.fraction, req.seed)
        bench = {"id": mc._new_id(), "name": req.name.strip() or f"Benchmark {time.strftime('%Y-%m-%d %H:%M')}", "created_at": time.time(),
                 "fraction": req.fraction, "seed": req.seed, "variant_types": req.variant_types, "min_clinvar_stars": req.min_clinvar_stars,
                 "variant_ids": ids}
        MODEL_DIR.mkdir(parents=True, exist_ok=True)
        (MODEL_DIR / "benchmark.json").write_text(json.dumps(bench))
        return _benchmark_view(bench)

    try:
        return await asyncio.to_thread(run)
    except mc.TrainingError as exc:
        raise HTTPException(422, str(exc))


@router.delete("/benchmark")
async def delete_benchmark() -> Dict[str, Any]:
    path = MODEL_DIR / "benchmark.json"
    if path.exists():
        path.unlink()
    return {"benchmark": None}


class CompareRequest(BaseModel):
    model_ids: List[str] = Field(min_length=2, max_length=4)  # the first is the reference
    on: Literal["benchmark", "unseen"] = "benchmark"
    min_clinvar_stars: int = Field(1, ge=0, le=4)
    bootstrap: int = Field(1000, ge=100, le=5000)
    seed: int = 0


@router.post("/compare")
async def compare(req: CompareRequest) -> Dict[str, Any]:
    """The models on the same labelled variants that none of them trained on: the benchmark set's, or every such
    variant ("unseen": the overlap of their test splits plus variants labelled since). Labels as they are now, the same
    for every model; a paired bootstrap gives the intervals."""
    ids = list(dict.fromkeys(req.model_ids))
    if len(ids) < 2:
        raise HTTPException(422, "choose at least two models")
    models = await asyncio.to_thread(lambda: [_get(i) for i in ids])

    def run() -> Dict[str, Any]:
        typed = [set(m.variant_types) for m in models if m.variant_types]
        types = sorted(set.intersection(*typed)) if typed else None
        if typed and not types:
            raise mc.TrainingError("these models were trained on different variant types, so they share no variants")
        bench = _benchmark() if req.on == "benchmark" else None
        if req.on == "benchmark" and not bench:
            raise mc.TrainingError("there is no benchmark set; make one, or compare on the variants none of the models trained on")
        data = _data(None, types, req.min_clinvar_stars, bench["variant_ids"] if bench else None)
        trained = set().union(*(set(m.train_ids) for m in models))
        labels = {r["variant_id"]: int(s == mc.POSITIVE) for r, (s, _, _) in zip(data.rows, data.labels)
                  if s in (mc.POSITIVE, mc.NEGATIVE)}
        left_out = {v for v in labels if v in trained}
        labels = {v: y for v, y in labels.items() if v not in left_out}
        if not labels:
            raise mc.TrainingError("no labelled variant is left that none of these models trained on")
        probs = [mc.probabilities(m, _data(m.rule_set, types, req.min_clinvar_stars, list(labels))) for m in models]
        out = mc.compare(models, probs, labels, req.bootstrap, req.seed)
        test_overlap = set.intersection(*(set(m.test_ids) for m in models)) & set(out["variant_ids"])
        out.pop("variant_ids")
        return {**out, "on": req.on, "benchmark": {k: v for k, v in bench.items() if k != "variant_ids"} if bench else None,
                "left_out_trained": len(left_out), "in_all_test_splits": len(test_overlap), "variant_types": types}

    try:
        return await asyncio.to_thread(run)
    except mc.TrainingError as exc:
        raise HTTPException(422, str(exc))


# ---- the model that scores variants in the app (Settings) ----------------------------------------------------

def use_for_scoring(model_id: str) -> None:
    """Check a model can score variants app-wide, saving it if it is not yet. HTTPException 404 when it is unknown."""
    model = _get(model_id)
    if not model.saved:
        model.saved = True
        _write_saved(model)


def scoring_model_info(model_id: Optional[str]) -> Optional[Dict[str, Any]]:
    """{id, name, variant_types} of the scoring model, or None (none set, or deleted)."""
    if not model_id or not _ID.match(model_id):
        return None
    if model_id in _models:
        m = _models[model_id]
        return {"id": m.id, "name": m.name, "variant_types": m.variant_types}
    try:
        meta = json.loads(_meta_path(model_id).read_text())
    except (OSError, ValueError):
        return None
    return {"id": meta["id"], "name": meta.get("name") or meta["id"], "variant_types": meta.get("variant_types")} \
        if _blob_path(model_id).exists() else None


def _meta_path(model_id: str) -> Path:
    return MODEL_DIR / f"{model_id}.json"


def _blob_path(model_id: str) -> Path:
    return MODEL_DIR / f"{model_id}.avimodel"


def _saved() -> List[Dict[str, Any]]:
    if not MODEL_DIR.exists():
        return []
    out = []
    for path in MODEL_DIR.glob("*.json"):
        try:
            meta = json.loads(path.read_text())
        except (OSError, ValueError):
            continue
        if _ID.match(str(meta.get("id"))) and _blob_path(meta["id"]).exists():
            out.append({**meta, "saved": True})
    return out


def _get(model_id: str) -> mc.Model:
    if not _ID.match(model_id):
        raise HTTPException(404, "no such model")
    if model_id in _models:
        return _models[model_id]
    path = _blob_path(model_id)
    if not path.exists():
        raise HTTPException(404, "no such model (an unsaved model is gone once the backend restarts)")
    try:
        model = mc.loads(path.read_bytes())
    except mc.TrainingError as exc:
        raise HTTPException(409, str(exc))
    model.saved = True
    _models[model.id] = model
    return model


def _listed(meta: Dict[str, Any]) -> Dict[str, Any]:
    """What the model list shows: no feature-level importance or curves."""
    keep = ("id", "name", "created_at", "rule_set", "variant_types", "columns", "options", "saved", "counts", "train", "cv", "warnings",
            "benchmark")
    out = {k: meta.get(k) for k in keep}
    m = meta.get("metrics") or {}
    out["metrics"] = {k: m.get(k) for k in ("n", "roc_auc", "pr_auc", "balanced_accuracy", "sensitivity", "specificity")}
    return out


@router.get("/models")
async def list_models() -> List[Dict[str, Any]]:
    """Saved models and those trained since the backend started, newest first."""
    saved = await asyncio.to_thread(_saved)
    by_id = {m["id"]: m for m in saved}
    for m in _models.values():
        by_id[m.id] = m.meta()
    return sorted((_listed(m) for m in by_id.values()), key=lambda m: -(m.get("created_at") or 0))


@router.get("/models/{model_id}")
async def get_model(model_id: str) -> Dict[str, Any]:
    return (await asyncio.to_thread(_get, model_id)).meta()


def _write_saved(model: mc.Model) -> None:
    MODEL_DIR.mkdir(parents=True, exist_ok=True)
    blob = mc.dumps(model)
    for path, data in ((_blob_path(model.id), blob), (_meta_path(model.id), json.dumps(model.meta(), default=str).encode())):
        tmp = path.with_suffix(path.suffix + ".tmp")
        fd = os.open(tmp, os.O_WRONLY | os.O_CREAT | os.O_TRUNC, 0o600)
        with os.fdopen(fd, "wb") as f:
            f.write(data)
        tmp.replace(path)


class SaveRequest(BaseModel):
    name: Optional[str] = None


@router.post("/models/{model_id}/save")
async def save_model(model_id: str, req: SaveRequest) -> Dict[str, Any]:
    """Keep the model across restarts (and rename it)."""
    model = await asyncio.to_thread(_get, model_id)
    if req.name and req.name.strip():
        model.name = req.name.strip()[:120]
    model.saved = True
    await asyncio.to_thread(_write_saved, model)
    return model.meta()


@router.delete("/models/{model_id}")
async def delete_model(model_id: str) -> Dict[str, bool]:
    if not _ID.match(model_id):
        raise HTTPException(404, "no such model")
    found = _models.pop(model_id, None) is not None
    for path in (_blob_path(model_id), _meta_path(model_id)):
        if path.exists():
            path.unlink()
            found = True
    if not found:
        raise HTTPException(404, "no such model")
    if settings.load().get("scoring_model") == model_id:
        settings.save({"scoring_model": ""})  # no longer scores variants
    return {"deleted": True}


@router.get("/models/{model_id}/download")
async def download_model(model_id: str) -> Response:
    """The model file, to load again in this app (here or in an instance with the same secret key)."""
    model = await asyncio.to_thread(_get, model_id)
    blob = await asyncio.to_thread(mc.dumps, model)
    name = re.sub(r"[^A-Za-z0-9._-]+", "-", model.name).strip("-") or model.id
    return Response(blob, media_type="application/octet-stream",
                    headers={"Content-Disposition": f'attachment; filename="{name}.avimodel"'})


@router.post("/models/import")
async def import_model(file: UploadFile = File(...)) -> Dict[str, Any]:
    """Load a model file downloaded from this app; it is saved here."""
    blob = await file.read(MAX_UPLOAD + 1)
    if len(blob) > MAX_UPLOAD:
        raise HTTPException(413, "model file too large")
    try:
        model = await asyncio.to_thread(mc.loads, blob)
    except mc.TrainingError as exc:
        raise HTTPException(422, str(exc))
    except Exception:
        raise HTTPException(422, "the model file cannot be read")
    model.saved = True
    _models[model.id] = model
    await asyncio.to_thread(_write_saved, model)
    return model.meta()


class PredictRequest(BaseModel):
    variant_ids: Optional[List[str]] = None  # None: every stored variant of the model's types
    top: int = Field(5, ge=1, le=50)


@router.post("/models/{model_id}/predict")
async def predict(model_id: str, req: PredictRequest) -> Dict[str, Any]:
    """The probability that each variant is (likely) pathogenic and the direction it points, with its largest SHAP
    contributions. Variants the model was trained on are marked (split: train), as their probability is in-sample."""
    model = await asyncio.to_thread(_get, model_id)

    def run() -> Dict[str, Any]:
        data = _data(model.rule_set, model.variant_types, model.options.get("min_clinvar_stars", 1), req.variant_ids)
        out = mc.predict(model, data, req.top)
        bench = set((_benchmark() or {}).get("variant_ids") or [])
        for p in out["predictions"]:
            p["in_benchmark"] = p["variant_id"] in bench
        return out

    started = time.time()
    out = await asyncio.to_thread(run)
    return {**out, "model_id": model.id, "model_name": model.name, "variant_types": model.variant_types, "threshold": model.options["threshold"], "unclear_margin": model.options["unclear_margin"],
            "seconds": round(time.time() - started, 2)}


@router.get("/models/{model_id}/explain/{variant_id}")
async def explain(model_id: str, variant_id: str) -> Dict[str, Any]:
    """One variant's full SHAP breakdown: every column's contribution, from the base value to its prediction."""
    model = await asyncio.to_thread(_get, model_id)
    data = await asyncio.to_thread(_data, model.rule_set, None, model.options.get("min_clinvar_stars", 1), [variant_id])
    if not data.rows:
        raise HTTPException(404, "not in the variant database")
    kind = data.rows[0].get("variant_type")
    if model.variant_types and kind not in model.variant_types:
        raise HTTPException(422, f"this model was trained on {', '.join(model.variant_types)} variants, not {kind}")
    out = await asyncio.to_thread(mc.predict, model, data, 5, True)
    return {"base_value": out["base_value"], "units": out["units"], "threshold": model.options["threshold"], **out["predictions"][0]}
