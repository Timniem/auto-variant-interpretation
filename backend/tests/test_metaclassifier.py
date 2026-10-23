"""The metaclassifier (services/metaclassifier.py, metaclassifier_api.py): labels from manual classes over ClinVar,
VUS and conflicting calls left out, leak and too-few warnings, training with SHAP, and saving and loading models."""

import random

import pytest

import variant_db
from normalization import NormalizedVariant
from services import metaclassifier as mc
from skills import CaseContext


def _variant(i: int) -> NormalizedVariant:
    return NormalizedVariant(chrom="1", pos=1_000_000 + i * 10, ref="G", alt="A", build="GRCh38",
                             input=f"1-{1_000_000 + i * 10}-G-A", input_format="vcf", left_aligned=True)


def _result(v: NormalizedVariant, revel: float, af: float, clinvar: str | None, stars: int = 2,
            consequence: str = "missense_variant") -> dict:
    acmg = {"criteria": [{"code": "PP3", "strength": "supporting", "rationale": "", "source": "VEP"}] if revel > 0.6 else [],
            "classification": "Uncertain significance", "classified_by": "rules", "rules_classification": "Uncertain significance",
            "framework": "clingen", "points": 1 if revel > 0.6 else 0, "notes": [], "rationale": "", "lovd": [],
            "clinvar": {"classification": clinvar, "stars": stars, "review_status": "", "accession": "VCV1"} if clinvar else None}
    return {"variant": {**v.model_dump(), "variant_id": v.variant_id, "build_variant_id": v.build_variant_id},
            "annotations": {"gene": "GENE1", "hgvsc": f"NM_1.1:c.{v.pos}G>A", "consequence": [consequence]},
            "evidence": [], "failed_tools": [], "literature": [],
            "scores": [{"tool": "REVEL", "name": "missense score", "value": revel, "display": str(revel)},
                       {"tool": "gnomAD v4", "name": "allele frequency", "value": af, "display": str(af)},
                       {"tool": "ClinVar", "name": "classification", "value": clinvar, "display": str(clinvar)}],
            "acmg": acmg, "acmg_by_framework": {"clingen": acmg}}


def _store(v: NormalizedVariant, result: dict) -> None:
    variant_db.store(result, CaseContext(variant=v).model_dump(mode="json"), {}, "default", "0123456789ab")


def _fill(n_path: int = 40, n_benign: int = 40, n_vus: int = 10, seed: int = 1) -> list:
    """Pathogenic variants score high on REVEL and are rare; benign ones the opposite, with noise."""
    rng = random.Random(seed)
    ids, i = [], 0
    for kind, n in (("Pathogenic", n_path), ("Benign", n_benign), ("Uncertain significance", n_vus)):
        for _ in range(n):
            v = _variant(i)
            i += 1
            if kind == "Pathogenic":
                revel, af = rng.uniform(0.55, 1.0), rng.uniform(0, 1e-5)
            elif kind == "Benign":
                revel, af = rng.uniform(0.0, 0.5), rng.uniform(1e-3, 0.05)
            else:
                revel, af = rng.uniform(0, 1), rng.uniform(0, 1e-3)
            label = {"Pathogenic": rng.choice(["Pathogenic", "Likely pathogenic", "Pathogenic/Likely pathogenic"]),
                     "Benign": rng.choice(["Benign", "Likely benign", "Benign/Likely benign"])}.get(kind, kind)
            _store(v, _result(v, revel, af, label, consequence=rng.choice(["missense_variant", "missense_variant|splice_region_variant"])))
            ids.append(v.variant_id)
    return ids


def test_label_of():
    assert mc.label_of("Pathogenic/Likely pathogenic") == "pathogenic"
    assert mc.label_of("Likely benign") == "benign"
    assert mc.label_of("Conflicting classifications of pathogenicity") == "conflicting"
    assert mc.label_of("Uncertain significance") == "vus"
    assert mc.label_of("Uncertain significance/Likely benign") == "vus"
    assert mc.label_of("risk factor") == "other"
    assert mc.label_of(None) == "other"


def test_manual_class_overrules_clinvar():
    row = {"clinvar_classification": "Benign", "clinvar_stars": 2}
    assert mc.label(row, {"classification": "Likely pathogenic"}, 1) == ("pathogenic", "manual", "Likely pathogenic")
    assert mc.label(row, {"classification": "Uncertain significance"}, 1)[0] == "vus"  # not trained on, though ClinVar says benign
    assert mc.label(row, None, 1) == ("benign", "clinvar", "Benign")
    assert mc.label({**row, "clinvar_stars": 0}, None, 1)[0] == "unlabeled"  # too few stars
    assert mc.label({**row, "clinvar_stars": 0}, None, 0)[0] == "benign"
    assert mc.label({}, None, 1) == ("unlabeled", None, None)


def test_defaults_leave_out_leaking_columns():
    _fill(6, 6, 0)
    data = mc.dataset(variant_db.export_records())
    groups = {g["key"]: g for g in mc.feature_groups(data.groups)}
    cols = {c["name"]: c for g in groups.values() for c in g["columns"]}
    assert cols["revel"]["default"] and not cols["revel"]["leaky"]
    assert cols["clinvar_classification"]["leaky"] and not cols["clinvar_classification"]["default"]
    assert cols["class_auto"]["leaky"] and cols["acmg_points"]["leaky"] and cols["acmg_PP3"]["leaky"]
    assert cols["score_clinvar_classification"]["leaky"]  # ClinVar's call as a tool score
    assert "variant_id" not in cols and "hgvsc" not in cols and "notes" not in groups


def test_warnings():
    groups = [{"key": "classes", "columns": ["class_auto"]}, {"key": "predictors", "columns": ["revel"]}]
    o = mc.Options()
    few = mc.warnings_for({"pathogenic": 3, "benign": 40}, ["revel"], groups, o)
    assert [w["level"] for w in few] == ["error"]
    leak = mc.warnings_for({"pathogenic": 100, "benign": 100}, ["revel", "class_auto"], groups, o)
    assert [w["level"] for w in leak] == ["leak"]
    unbalanced = mc.warnings_for({"pathogenic": 40, "benign": 400}, ["revel"], groups, o)
    assert any("Unbalanced" in w["text"] for w in unbalanced)


def test_too_few_variants_is_refused():
    _fill(3, 10, 0)
    data = mc.dataset(variant_db.export_records())
    with pytest.raises(mc.TrainingError, match="Too few"):
        mc.train(data, ["revel", "gnomad_af"], mc.Options())


def test_train_predict_and_shap():
    _fill()
    data = mc.dataset(variant_db.export_records())
    assert data.counts()["pathogenic"] == 40 and data.counts()["vus"] == 10
    model = mc.train(data, ["revel", "gnomad_af", "consequence"], mc.Options(n_estimators=50, cv_folds=3))
    m = model.summary["metrics"]
    assert m["n"] == 20 and m["roc_auc"] > 0.9  # 25% of 80 labelled variants
    assert model.summary["cv"]["folds"] == 3
    assert set(model.encoder.names) >= {"revel", "gnomad_af", "consequence = missense_variant"}
    top = model.summary["importance"]["columns"][0]["column"]
    assert top in ("revel", "gnomad_af")
    out = mc.predict(model, data, full=True)
    assert len(out["predictions"]) == 90
    for p in out["predictions"][:5]:  # SHAP values add up from the base value to the probability (random forest)
        assert abs(out["base_value"] + p["shap_sum"] - p["probability"]) < 1e-6
    vus = [p for p in out["predictions"] if p["label"] == "vus"]
    assert len(vus) == 10 and all(p["split"] is None for p in vus)
    assert {p["split"] for p in out["predictions"] if p["label"] != "vus"} == {"train", "test"}


def test_gradient_boosting_explains_log_odds():
    _fill(20, 20, 2)
    data = mc.dataset(variant_db.export_records())
    model = mc.train(data, ["revel", "gnomad_af"], mc.Options(model="gradient_boosting", n_estimators=30, cv_folds=0))
    assert model.summary["importance"]["units"] == "log-odds"
    assert len(mc.predict(model, data)["predictions"]) == 42


def test_model_file_round_trip_and_foreign_file():
    _fill(10, 10, 0)
    model = mc.train(mc.dataset(variant_db.export_records()), ["revel"], mc.Options(n_estimators=20, cv_folds=0))
    again = mc.loads(mc.dumps(model))
    assert again.id == model.id and again.encoder.names == ["revel"]
    with pytest.raises(mc.TrainingError):
        mc.loads(b"avi-model:v1:not-ours")
    with pytest.raises(mc.TrainingError):
        mc.loads(b"\x80\x04pickle")


@pytest.fixture
def client(tmp_path, monkeypatch):
    from fastapi.testclient import TestClient

    import main
    import metaclassifier_api

    monkeypatch.setattr(metaclassifier_api, "MODEL_DIR", tmp_path / "models")
    metaclassifier_api._models.clear()
    with TestClient(main.app) as c:
        yield c


def test_api(client):
    import metaclassifier_api

    ids = _fill(30, 30, 5)
    variant_db.set_curation(ids[0], None, None, {"classification": "Benign", "reason": "segregation"})  # was ClinVar pathogenic
    setup = client.post("/metaclassifier/setup", json={}).json()
    assert setup["counts"]["pathogenic"] == 29 and setup["counts"]["benign"] == 31 and setup["counts"]["from_manual"] == 1
    assert "revel" in setup["defaults"] and "clinvar_classification" not in setup["defaults"]
    leak = client.post("/metaclassifier/setup", json={"columns": ["revel", "class_auto"]}).json()
    assert leak["warnings"][0]["level"] == "leak"

    trained = client.post("/metaclassifier/train", json={"columns": ["revel", "gnomad_af"], "name": "Test model",
                                                          "options": {"n_estimators": 40, "cv_folds": 3}})
    assert trained.status_code == 200, trained.text
    model = trained.json()
    assert model["name"] == "Test model" and not model["saved"] and model["metrics"]["roc_auc"] is not None

    pred = client.post(f"/metaclassifier/models/{model['id']}/predict", json={}).json()
    assert len(pred["predictions"]) == 65
    first = next(p for p in pred["predictions"] if p["variant_id"] == ids[0])
    assert first["label"] == "benign" and first["label_source"] == "manual"
    one = client.get(f"/metaclassifier/models/{model['id']}/explain/{ids[-1]}").json()
    assert one["label"] == "vus" and {c["column"] for c in one["contributions"]} == {"revel", "gnomad_af"}

    assert client.post(f"/metaclassifier/models/{model['id']}/save", json={"name": "Kept"}).json()["saved"]
    blob = client.get(f"/metaclassifier/models/{model['id']}/download").content
    metaclassifier_api._models.clear()  # as after a restart: loaded from disk
    listed = client.get("/metaclassifier/models").json()
    assert [m["name"] for m in listed] == ["Kept"]
    assert client.get(f"/metaclassifier/models/{model['id']}").json()["name"] == "Kept"

    assert client.delete(f"/metaclassifier/models/{model['id']}").json()["deleted"]
    assert client.get("/metaclassifier/models").json() == []
    imported = client.post("/metaclassifier/models/import", files={"file": ("m.avimodel", blob)}).json()
    assert imported["id"] == model["id"] and imported["saved"]
    bad = client.post("/metaclassifier/models/import", files={"file": ("m.avimodel", b"junk")})
    assert bad.status_code == 422

    refused = client.post("/metaclassifier/train", json={"columns": ["revel"], "variant_types": ["CNV"]})
    assert refused.status_code == 422 and "Too few" in refused.json()["detail"]


def test_correlation_and_out_of_fold_scores():
    _fill(20, 20, 3)
    data = mc.dataset(variant_db.export_records())
    model = mc.train(data, ["revel", "gnomad_af", "consequence"], mc.Options(n_estimators=30, cv_folds=3))
    corr = model.summary["correlation"]
    assert set(corr["features"]) >= {"revel", "gnomad_af"}
    i, j = corr["features"].index("revel"), corr["features"].index("gnomad_af")
    assert corr["matrix"][i][i] == 1.0 and corr["matrix"][i][j] < -0.3  # pathogenic: high REVEL and rare
    assert corr["matrix"][i][j] == corr["matrix"][j][i]
    out = mc.predict(model, data)["predictions"]
    trained = [p for p in out if p["split"] == "train"]
    assert trained and all(p["oof_probability"] is not None for p in trained)
    assert all(p["oof_probability"] is None for p in out if p["split"] != "train")


def test_correlation_ignores_missing_values():
    rows = [{"a": i, "b": (i * 2 if i % 3 else None), "c": 5} for i in range(20)]
    enc = mc.Encoder.fit(rows, ["a", "b"])
    corr = mc.correlation(enc, rows)
    assert corr["matrix"][0][1] == 1.0 and corr["n_pairs"][0][1] == 13


def test_api_scoring_marks_training_variants(client):
    ids = _fill(15, 15, 3)
    model = client.post("/metaclassifier/train", json={"columns": ["revel", "gnomad_af"], "options": {"n_estimators": 20, "cv_folds": 3}}).json()
    out = client.post(f"/metaclassifier/models/{model['id']}/predict", json={"variant_ids": ids}).json()
    split = {p["variant_id"]: p["split"] for p in out["predictions"]}
    assert out["model_name"] == model["name"] and len(split) == 33
    assert sum(1 for s in split.values() if s == "train") == model["train"]["n"]
    assert sum(1 for s in split.values() if s == "test") == model["metrics"]["n"]
    corr = client.post("/metaclassifier/correlation", json={"columns": ["revel", "gnomad_af"]}).json()
    assert corr["features"][:2] and corr["n"] == 33


def test_benchmark_set_and_head_to_head(client):
    _fill(40, 40, 4)
    bench = client.post("/metaclassifier/benchmark", json={"fraction": 0.25, "seed": 3}).json()["benchmark"]
    assert bench["size"] == 20 and bench["now"]["pathogenic"] == 10
    assert client.post("/metaclassifier/setup", json={}).json()["counts"]["benchmark"] == 20
    opts = {"n_estimators": 30, "cv_folds": 0}
    a = client.post("/metaclassifier/train", json={"columns": ["revel"], "options": opts, "name": "REVEL only"}).json()
    b = client.post("/metaclassifier/train", json={"columns": ["revel", "gnomad_af"], "options": {**opts, "random_state": 9}}).json()
    assert a["benchmark"]["held_out"] == 20 and a["train"]["n"] + a["metrics"]["n"] == 60  # 80 labelled, 20 kept out
    pred = client.post(f"/metaclassifier/models/{a['id']}/predict", json={}).json()["predictions"]
    assert sum(p["in_benchmark"] for p in pred) == 20 and not any(p["split"] for p in pred if p["in_benchmark"])

    out = client.post("/metaclassifier/compare", json={"model_ids": [a["id"], b["id"]], "bootstrap": 200}).json()
    assert out["n"] == 20 and out["left_out_trained"] == 0 and [m["name"] for m in out["models"]][0] == "REVEL only"
    lo, hi = out["models"][0]["roc_auc_ci"]
    assert lo <= out["models"][0]["metrics"]["roc_auc"] <= hi
    assert "vs_reference" in out["models"][1] and "vs_reference" not in out["models"][0]

    # On every variant neither trained on: the benchmark set and the overlap of their test splits.
    unseen = client.post("/metaclassifier/compare", json={"model_ids": [a["id"], b["id"]], "on": "unseen", "bootstrap": 200}).json()
    assert unseen["n"] >= 20 and unseen["n"] == 20 + unseen["in_all_test_splits"]

    # A model trained without the benchmark set learnt from some of it: those variants are left out of the comparison.
    c = client.post("/metaclassifier/train", json={"columns": ["revel"], "options": opts, "exclude_benchmark": False}).json()
    mixed = client.post("/metaclassifier/compare", json={"model_ids": [a["id"], c["id"]], "bootstrap": 200}).json()
    assert mixed["left_out_trained"] > 0 and mixed["n"] == 20 - mixed["left_out_trained"]
    assert client.post("/metaclassifier/compare", json={"model_ids": [a["id"]]}).status_code == 422
    client.delete("/metaclassifier/benchmark")
    assert client.post("/metaclassifier/compare", json={"model_ids": [a["id"], b["id"]]}).status_code == 422


def test_scoring_model_setting(client, tmp_path, monkeypatch):
    import settings

    monkeypatch.setattr(settings, "SETTINGS_PATH", tmp_path / "settings.json")
    _fill(10, 10, 0)
    m = client.post("/metaclassifier/train", json={"columns": ["revel"], "options": {"n_estimators": 20, "cv_folds": 0}}).json()
    assert client.get("/settings").json()["scoring_model"] is None
    view = client.put("/settings", json={"scoring_model": m["id"]}).json()
    assert view["scoring_model"]["id"] == m["id"] and view["scoring_model"]["name"] == m["name"]
    assert client.get(f"/metaclassifier/models/{m['id']}").json()["saved"]  # saved, so the setting survives a restart
    assert client.put("/settings", json={"scoring_model": "0123456789ab"}).status_code == 404
    assert client.put("/settings", json={"scoring_model": ""}).json()["scoring_model"] is None
    client.put("/settings", json={"scoring_model": m["id"]})
    client.delete(f"/metaclassifier/models/{m['id']}")
    assert client.get("/settings").json()["scoring_model"] is None
