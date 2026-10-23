"""A metaclassifier trained on the variant database: which way a variant is likely to move, (likely) pathogenic
or (likely) benign, from the scores the tools returned, with a SHAP breakdown per variant (metaclassifier_api.py).

Labels. A curator's manual class counts first; without one, ClinVar's classification of the exact variant (with at
least `min_clinvar_stars` stars). Pathogenic and likely pathogenic are 1, benign and likely benign 0. Variants of
uncertain significance, conflicting calls and anything else (risk factor, drug response, no call) are not trained
on: they are what the model is for. A manual VUS wins over a ClinVar call, so that variant is not trained on either.

Features are the columns of the Variants export (services/export.py), in the export dialog's groups. Numbers are
used as they are; text columns (consequence, SIFT and PolyPhen-2 predictions, variant type) become one 0/1 feature
per frequent value (a consequence like missense_variant|splice_region_variant counts for both). Missing values are
filled in from the training split only (median by default), optionally with a 0/1 "missing" feature per column.

Leakage. The ACMG criteria, points and classes are calculated from the same scores (and adopt a 3-4 star ClinVar
call), and ClinVar's and LOVD's own calls are the label or close to it, so they are left out by default and the
result warns when they are chosen.

Tree models only (random forest, extra trees, gradient boosting), so SHAP's TreeExplainer gives exact
contributions. Random forest and extra trees explain the probability itself (contributions add up from the
average training probability to this variant's); gradient boosting explains the log-odds.
"""

import io
import math
import re
import secrets
import time
from collections import Counter
from dataclasses import dataclass, field
from typing import Any, Dict, Iterable, List, Optional, Tuple

import numpy as np

from services import export

POSITIVE, NEGATIVE = "pathogenic", "benign"
BENCHMARK = "benchmark"  # a labelled variant kept out of training for the benchmark set
SMALL_TYPES = ("SNV", "Indel", "MNV")
# Columns that name or date a variant rather than describe it: never features.
NOT_FEATURES = {"variant_id", "build_variant_id", "pos", "ref", "alt", "end", "transcript", "hgvsc", "hgvsp", "mane_hgvsc",
                "clinvar_accession", "manual_class_reason", "rule_set", "annotated_at", "first_annotated_at", "failed_tools",
                "acmg_criteria", "curator_criteria", "comment", "curator_notes"}
SKIP_GROUPS = {"notes", "record"}
LEAKY_GROUPS = {"clinical", "criteria", "classes"}
LEAKY_NAME = re.compile(r"clinvar|lovd|acmg|class", re.I)
DEFAULT_GROUPS = {"predictors", "population", "constraint"}
DEFAULT_EXTRA = {"consequence", "variant_type"}
# Too few to train at all; and below which the result warns that the metrics are noisy.
MIN_PER_CLASS = 5
FEW_PER_CLASS = 30
FEW_TEST = 20
MODELS = ("random_forest", "extra_trees", "gradient_boosting")
MISSING = ("median", "mean", "zero")
FIVE_TIER = ("Pathogenic", "Likely pathogenic", "Uncertain significance", "Likely benign", "Benign")


class TrainingError(ValueError):
    """The data or the settings do not allow training; the message says why."""


# ---- labels ---------------------------------------------------------------------------------------------------

def label_of(text: Optional[str]) -> str:
    """pathogenic, benign, vus, conflicting or other, from a five-tier class or a ClinVar classification."""
    c = (text or "").lower()
    if not c:
        return "other"
    if "conflicting" in c:
        return "conflicting"
    if "uncertain" in c:
        return "vus"
    path, benign = "pathogenic" in c, "benign" in c
    if path and benign:
        return "conflicting"
    return POSITIVE if path else NEGATIVE if benign else "other"


def label(row: Dict[str, Any], override: Optional[Dict[str, Any]], min_stars: int) -> Tuple[str, Optional[str], Optional[str]]:
    """(status, source, the class it comes from) of one export row. status: pathogenic, benign, vus, conflicting,
    unlabeled; source: manual, clinvar or None."""
    if override and override.get("classification"):
        status = label_of(override["classification"])
        return (status if status != "other" else "unlabeled"), "manual", override["classification"]
    cv = row.get("clinvar_classification")
    if cv:
        status = label_of(cv)
        if status == "other":
            return "unlabeled", "clinvar", cv
        if status in (POSITIVE, NEGATIVE) and (row.get("clinvar_stars") or 0) < min_stars:
            return "unlabeled", "clinvar", cv  # too few stars to train on; still predicted
        return status, "clinvar", cv
    return "unlabeled", None, None


# ---- the data -------------------------------------------------------------------------------------------------

@dataclass
class Dataset:
    rows: List[Dict[str, Any]]
    groups: List[Dict[str, Any]]
    labels: List[Tuple[str, Optional[str], Optional[str]]]

    def counts(self) -> Dict[str, Any]:
        status = Counter(s for s, _, _ in self.labels)
        source = Counter(f"{src}_{s}" for s, src, _ in self.labels if src and s in (POSITIVE, NEGATIVE))
        return {"total": len(self.rows), "pathogenic": status[POSITIVE], "benign": status[NEGATIVE], "vus": status["vus"],
                "conflicting": status["conflicting"], "unlabeled": status["unlabeled"], "benchmark": status[BENCHMARK],
                "from_manual": source[f"manual_{POSITIVE}"] + source[f"manual_{NEGATIVE}"],
                "from_clinvar": source[f"clinvar_{POSITIVE}"] + source[f"clinvar_{NEGATIVE}"]}


def dataset(records: Iterable[Dict[str, Any]], rule_set: Optional[str] = None, variant_types: Optional[Iterable[str]] = None,
            min_stars: int = 1) -> Dataset:
    """The export rows of the stored variants of these types (None: all), with their labels."""
    records = list(records)
    wanted = set(variant_types) if variant_types else None
    if wanted is not None:
        records = [r for r in records if (r["entry"].get("variant_type") or "") in wanted]
    rows, groups = export._prepare(records, rule_set, False)
    labels = [label(row, (rec["entry"] or {}).get("override"), min_stars) for row, rec in zip(rows, records)]
    return Dataset(rows, groups, labels)


def hold_out(data: Dataset, ids: Iterable[str]) -> Dataset:
    """The dataset with the labelled variants among `ids` (the benchmark set) marked as not to be trained on."""
    keep = set(ids)
    labels = [(BENCHMARK, src, cls) if row["variant_id"] in keep and status in (POSITIVE, NEGATIVE) else (status, src, cls)
              for row, (status, src, cls) in zip(data.rows, data.labels)]
    return Dataset(data.rows, data.groups, labels)


def benchmark_sample(data: Dataset, fraction: float, seed: int) -> List[str]:
    """A stratified random share of the labelled variants, as a benchmark set that no model trains on."""
    from sklearn.model_selection import train_test_split

    idx = [i for i, (s, _, _) in enumerate(data.labels) if s in (POSITIVE, NEGATIVE)]
    y = [data.labels[i][0] for i in idx]
    if min(y.count(POSITIVE), y.count(NEGATIVE)) < 2:
        raise TrainingError("a benchmark set needs at least 2 (likely) pathogenic and 2 (likely) benign variants")
    _, picked = train_test_split(idx, test_size=fraction, stratify=y, random_state=seed)
    return sorted(data.rows[i]["variant_id"] for i in picked)


def leaky(column: str, group: str) -> bool:
    return group in LEAKY_GROUPS or bool(LEAKY_NAME.search(column))


def feature_groups(groups: List[Dict[str, Any]]) -> List[Dict[str, Any]]:
    """The export's column groups as features to choose from: each column with whether it is chosen by default
    and whether it leaks the label."""
    out = []
    for g in groups:
        if g["key"] in SKIP_GROUPS:
            continue
        cols = [{"name": c, "leaky": leaky(c, g["key"]),
                 "default": (g["key"] in DEFAULT_GROUPS or c in DEFAULT_EXTRA) and not leaky(c, g["key"])}
                for c in g["columns"] if c not in NOT_FEATURES]
        if cols:
            out.append({"key": g["key"], "label": g["label"], "description": g["description"], "leaky": g["key"] in LEAKY_GROUPS,
                        "columns": cols})
    return out


def _number(value: Any) -> Optional[float]:
    if value is None or value == "":
        return None
    if isinstance(value, bool):
        return float(value)
    if isinstance(value, (int, float)):
        return float(value) if math.isfinite(value) else None
    try:
        x = float(str(value).strip())
        return x if math.isfinite(x) else None
    except ValueError:
        return None


def _tokens(value: Any) -> List[str]:
    if value is None or value == "":
        return []
    if isinstance(value, bool):
        return ["yes" if value else "no"]
    return [t.strip() for t in str(value).split("|") if t.strip()]


@dataclass
class Feature:
    column: str
    kind: str  # numeric, category (token present) or missing (the column has no value)
    token: Optional[str] = None
    fill: float = 0.0  # numeric: the value a missing one gets

    @property
    def name(self) -> str:
        return {"numeric": self.column, "category": f"{self.column} = {self.token}", "missing": f"{self.column} missing"}[self.kind]


@dataclass
class Encoder:
    """Rows to a numeric matrix, fitted on the training split only, so the test split and new variants are encoded
    the way the model was trained."""
    features: List[Feature] = field(default_factory=list)
    dropped: Dict[str, str] = field(default_factory=dict)  # column -> why it could not be used

    @classmethod
    def fit(cls, rows: List[Dict[str, Any]], columns: List[str], missing: str = "median", indicators: bool = False,
            max_categories: int = 15) -> "Encoder":
        enc = cls()
        for col in columns:
            values = [r.get(col) for r in rows]
            present = [v for v in values if v is not None and v != ""]
            if not present:
                enc.dropped[col] = "no value in the training variants"
                continue
            numbers = [x for x in (_number(v) for v in present) if x is not None]
            if len(numbers) >= 0.8 * len(present):
                if len(set(numbers)) < 2 and len(present) == len(values):
                    enc.dropped[col] = "the same value for every training variant"
                    continue
                fill = 0.0 if missing == "zero" else float(np.mean(numbers) if missing == "mean" else np.median(numbers))
                enc.features.append(Feature(col, "numeric", fill=fill))
            else:
                counts = Counter(t for v in present for t in set(_tokens(v)))
                common = [t for t, n in counts.most_common(max_categories) if n >= 2]
                if not common:
                    enc.dropped[col] = "no value shared by two training variants"
                    continue
                if len(counts) > 0.5 * len(present) and len(counts) > max_categories:
                    enc.dropped[col] = "text that differs for nearly every variant"
                    continue
                enc.features += [Feature(col, "category", token=t) for t in common]
            if indicators and len(present) < len(values):
                enc.features.append(Feature(col, "missing"))
        return enc

    @property
    def names(self) -> List[str]:
        return [f.name for f in self.features]

    @property
    def columns(self) -> List[str]:
        return list(dict.fromkeys(f.column for f in self.features))

    def transform(self, rows: List[Dict[str, Any]], raw: bool = False) -> np.ndarray:
        """`raw`: a missing number stays NaN instead of being filled in (for correlations)."""
        X = np.zeros((len(rows), len(self.features)), dtype=float)
        for i, r in enumerate(rows):
            for j, f in enumerate(self.features):
                v = r.get(f.column)
                if f.kind == "numeric":
                    x = _number(v)
                    X[i, j] = (np.nan if raw else f.fill) if x is None else x
                elif f.kind == "category":
                    X[i, j] = 1.0 if f.token in _tokens(v) else 0.0
                else:
                    X[i, j] = 1.0 if v is None or v == "" else 0.0
        return X


def correlation(enc: Encoder, rows: List[Dict[str, Any]], order: Optional[List[str]] = None, limit: int = 30,
                min_pairs: int = 5) -> Dict[str, Any]:
    """Spearman correlation between the encoded features over these rows, each pair over the variants that have both
    values (missing numbers are not filled in, so filling does not make features look alike). `order`: feature names
    to show first (e.g. by importance); at most `limit` features. "missing" flags are left out."""
    from scipy.stats import rankdata

    names = [f.name for f in enc.features if f.kind != "missing"]
    if order:
        names = [n for n in order if n in names] + [n for n in names if n not in order]
    names = names[:limit]
    if not rows or not names:
        return {"features": [], "columns": [], "matrix": [], "pairs": [], "n": len(rows), "method": "spearman"}
    index = {f.name: j for j, f in enumerate(enc.features)}
    X = enc.transform(rows, raw=True)[:, [index[n] for n in names]]
    k = len(names)
    matrix: List[List[Optional[float]]] = [[None] * k for _ in range(k)]
    counts: List[List[int]] = [[0] * k for _ in range(k)]
    for a in range(k):
        for b in range(a, k):
            both = ~np.isnan(X[:, a]) & ~np.isnan(X[:, b])
            n = int(both.sum())
            counts[a][b] = counts[b][a] = n
            if n < min_pairs:
                continue
            x, y = rankdata(X[both, a]), rankdata(X[both, b])
            if x.std() == 0 or y.std() == 0:
                continue
            r = float(np.corrcoef(x, y)[0, 1])
            matrix[a][b] = matrix[b][a] = round(r, 3)
    pairs = sorted(({"a": names[a], "b": names[b], "r": matrix[a][b], "n": counts[a][b]}
                    for a in range(k) for b in range(a + 1, k) if matrix[a][b] is not None and abs(matrix[a][b]) >= 0.8),
                   key=lambda p: -abs(p["r"]))
    column_of = {f.name: f.column for f in enc.features}
    return {"features": names, "columns": [column_of[n] for n in names], "matrix": matrix, "n_pairs": counts, "pairs": pairs,
            "n": len(rows), "method": "spearman"}


# ---- training -------------------------------------------------------------------------------------------------

@dataclass
class Options:
    test_fraction: float = 0.25
    model: str = "random_forest"
    n_estimators: int = 300
    max_depth: Optional[int] = None
    min_samples_leaf: int = 2
    max_features: str = "sqrt"  # sqrt, log2 or all
    learning_rate: float = 0.1  # gradient boosting only
    class_weight: str = "balanced"  # none, balanced, balanced_subsample
    random_state: int = 42
    cv_folds: int = 5  # 0 or 1: no cross-validation
    missing: str = "median"
    missing_indicators: bool = False
    max_categories: int = 15
    threshold: float = 0.5  # the probability from which a variant is called pathogenic
    unclear_margin: float = 0.1  # within this of the threshold, no direction is called
    min_clinvar_stars: int = 1

    def check(self) -> None:
        if not 0.05 <= self.test_fraction <= 0.5:
            raise TrainingError("the test split must be between 5% and 50%")
        if self.model not in MODELS:
            raise TrainingError(f"unknown model {self.model!r}")
        if self.missing not in MISSING:
            raise TrainingError(f"missing values: one of {', '.join(MISSING)}")
        if not 10 <= self.n_estimators <= 2000:
            raise TrainingError("the number of trees must be between 10 and 2000")
        if self.max_depth is not None and not 1 <= self.max_depth <= 100:
            raise TrainingError("the maximum depth must be between 1 and 100 (or empty for no limit)")
        if not 1 <= self.min_samples_leaf <= 100:
            raise TrainingError("the minimum per leaf must be between 1 and 100")
        if self.max_features not in ("sqrt", "log2", "all"):
            raise TrainingError("features per split: sqrt, log2 or all")
        if self.class_weight not in ("none", "balanced", "balanced_subsample"):
            raise TrainingError("class weighting: none, balanced or balanced_subsample")
        if not 0.05 <= self.threshold <= 0.95 or not 0 <= self.unclear_margin < 0.5:
            raise TrainingError("the threshold must be between 0.05 and 0.95, the unclear margin below 0.5")
        if not 0 <= self.cv_folds <= 20:
            raise TrainingError("cross-validation folds: 0 to 20")
        if not 0.001 <= self.learning_rate <= 1:
            raise TrainingError("the learning rate must be between 0.001 and 1")


def _estimator(o: Options) -> Any:
    from sklearn.ensemble import ExtraTreesClassifier, GradientBoostingClassifier, RandomForestClassifier

    max_features = None if o.max_features == "all" else o.max_features
    if o.model == "gradient_boosting":
        return GradientBoostingClassifier(n_estimators=o.n_estimators, max_depth=o.max_depth or 3, learning_rate=o.learning_rate,
                                          min_samples_leaf=o.min_samples_leaf, max_features=max_features, random_state=o.random_state)
    cls = RandomForestClassifier if o.model == "random_forest" else ExtraTreesClassifier
    weight = None if o.class_weight == "none" else o.class_weight
    return cls(n_estimators=o.n_estimators, max_depth=o.max_depth, min_samples_leaf=o.min_samples_leaf, max_features=max_features,
               class_weight=weight, random_state=o.random_state, n_jobs=-1)


def _sample_weight(y: np.ndarray, o: Options) -> Optional[np.ndarray]:
    """Gradient boosting has no class_weight; balanced weights per sample do the same."""
    if o.model != "gradient_boosting" or o.class_weight == "none":
        return None
    from sklearn.utils.class_weight import compute_sample_weight

    return compute_sample_weight("balanced", y)


def _fit(rows: List[Dict[str, Any]], y: np.ndarray, columns: List[str], o: Options) -> Tuple[Encoder, Any]:
    enc = Encoder.fit(rows, columns, o.missing, o.missing_indicators, o.max_categories)
    if not enc.features:
        raise TrainingError("none of the chosen columns has values to train on: " + "; ".join(f"{c}: {w}" for c, w in enc.dropped.items()))
    model = _estimator(o)
    model.fit(enc.transform(rows), y, sample_weight=_sample_weight(y, o))
    return enc, model


def _metrics(y: np.ndarray, p: np.ndarray, threshold: float) -> Dict[str, Any]:
    from sklearn import metrics as m

    pred = (p >= threshold).astype(int)
    both = len(set(y.tolist())) == 2
    tn, fp, fn, tp = m.confusion_matrix(y, pred, labels=[0, 1]).ravel().tolist()
    out: Dict[str, Any] = {
        "n": int(len(y)), "pathogenic": int(y.sum()), "benign": int(len(y) - y.sum()),
        "roc_auc": float(m.roc_auc_score(y, p)) if both else None,
        "pr_auc": float(m.average_precision_score(y, p)) if both else None,
        "accuracy": float(m.accuracy_score(y, pred)),
        "balanced_accuracy": float(m.balanced_accuracy_score(y, pred)) if both else None,
        "sensitivity": tp / (tp + fn) if tp + fn else None,  # pathogenic called pathogenic
        "specificity": tn / (tn + fp) if tn + fp else None,  # benign called benign
        "precision": tp / (tp + fp) if tp + fp else None,
        "f1": float(m.f1_score(y, pred, zero_division=0)),
        "mcc": float(m.matthews_corrcoef(y, pred)) if both else None,
        "brier": float(m.brier_score_loss(y, p)),
        "confusion": {"tp": tp, "fp": fp, "tn": tn, "fn": fn},
        "threshold": threshold,
    }
    if both:
        fpr, tpr, _ = m.roc_curve(y, p)
        keep = np.unique(np.linspace(0, len(fpr) - 1, min(len(fpr), 101)).astype(int))
        out["roc_curve"] = [[round(float(fpr[i]), 4), round(float(tpr[i]), 4)] for i in keep]
    return out


def _cv(rows: List[Dict[str, Any]], y: np.ndarray, columns: List[str], o: Options) -> Optional[Dict[str, Any]]:
    """Stratified k-fold ROC AUC within the training split (each fold fits its own encoder), and each training
    variant's out-of-fold probability: from the fold model that did not see it, so an independent score for it."""
    from sklearn.metrics import roc_auc_score
    from sklearn.model_selection import StratifiedKFold

    k = min(o.cv_folds, int(min(y.sum(), len(y) - y.sum())))
    if k < 2:
        return None
    scores, oof = [], np.zeros(len(y))
    for train, test in StratifiedKFold(n_splits=k, shuffle=True, random_state=o.random_state).split(np.zeros(len(y)), y):
        enc, model = _fit([rows[i] for i in train], y[train], columns, o)
        p = model.predict_proba(enc.transform([rows[i] for i in test]))[:, 1]
        scores.append(float(roc_auc_score(y[test], p)))
        oof[test] = p
    return {"folds": k, "roc_auc_mean": float(np.mean(scores)), "roc_auc_sd": float(np.std(scores)), "roc_auc": scores,
            "oof": [float(x) for x in oof]}


def _shap(model: Any, X: np.ndarray) -> Tuple[np.ndarray, float]:
    """Per-variant, per-feature contributions to the pathogenic output, and the base value they add up from."""
    import shap

    explainer = shap.TreeExplainer(model)
    values = explainer.shap_values(X, check_additivity=False)
    if isinstance(values, list):
        values = values[1]
    values = np.asarray(values)
    if values.ndim == 3:
        values = values[:, :, 1]
    base = np.atleast_1d(np.asarray(explainer.expected_value, dtype=float))
    return values, float(base[1] if len(base) > 1 else base[0])


def warnings_for(counts: Dict[str, Any], columns: List[str], groups: List[Dict[str, Any]], o: Options) -> List[Dict[str, str]]:
    """What to know before trusting the model: leaking columns, too few or unbalanced training variants."""
    out = []
    group_of = {c: g["key"] for g in groups for c in g["columns"]}
    leaks = [c for c in columns if leaky(c, group_of.get(c, ""))]
    if leaks:
        out.append({"level": "leak", "text": f"{', '.join(leaks[:8])}{' …' if len(leaks) > 8 else ''}: these are the label or are calculated "
                    "from the same scores (ACMG criteria, points and classes adopt ClinVar's expert calls and use the predictors), so the "
                    "test metrics will look better than the model really is. Leave them out to see what the scores alone predict."})
    p, b = counts["pathogenic"], counts["benign"]
    if min(p, b) < MIN_PER_CLASS:
        out.append({"level": "error", "text": f"Too few training variants: {p} (likely) pathogenic and {b} (likely) benign. At least "
                    f"{MIN_PER_CLASS} of each are needed; interpret or curate more variants, or lower the ClinVar stars needed."})
    elif min(p, b) < FEW_PER_CLASS:
        out.append({"level": "warning", "text": f"Few training variants ({p} pathogenic, {b} benign): the model and its metrics will vary a "
                    f"lot with the split and the seed. {FEW_PER_CLASS}+ of each is a reasonable minimum; cross-validation helps judge it."})
    if min(p, b) >= MIN_PER_CLASS and max(p, b) > 4 * min(p, b):
        out.append({"level": "warning", "text": f"Unbalanced classes ({p} pathogenic, {b} benign): keep class weighting on and judge the "
                    "model on ROC AUC and balanced accuracy rather than accuracy."})
    test = round((p + b) * o.test_fraction)
    if min(p, b) >= MIN_PER_CLASS and test < FEW_TEST:
        out.append({"level": "warning", "text": f"The test split holds only about {test} variants, so the test metrics rest on very few calls."})
    return out


def _new_id() -> str:
    return secrets.token_hex(6)


@dataclass
class Model:
    """A trained metaclassifier: the encoder and model, what it was trained on and how well it did."""
    id: str
    name: str
    created_at: float
    rule_set: Optional[str]
    variant_types: Optional[List[str]]
    columns: List[str]
    options: Dict[str, Any]
    encoder: Encoder
    estimator: Any
    train_ids: List[str]
    test_ids: List[str]
    summary: Dict[str, Any]  # counts, metrics, cv, importance, correlation, warnings, dropped
    saved: bool = False
    oof: Dict[str, float] = field(default_factory=dict)  # training variant -> out-of-fold probability (with cross-validation)

    def meta(self) -> Dict[str, Any]:
        return {"id": self.id, "name": self.name, "created_at": self.created_at, "rule_set": self.rule_set,
                "variant_types": self.variant_types, "columns": self.columns, "options": self.options, "saved": self.saved,
                "features": self.encoder.names, "used_columns": self.encoder.columns, **self.summary}

    def direction(self, p: float) -> str:
        t, margin = self.options["threshold"], self.options["unclear_margin"]
        if abs(p - t) < margin:
            return "unclear"
        return POSITIVE if p >= t else NEGATIVE


def train(data: Dataset, columns: List[str], o: Options, rule_set: Optional[str] = None,
          variant_types: Optional[List[str]] = None, name: str = "") -> Model:
    from sklearn.model_selection import train_test_split

    o.check()
    offered = {c["name"] for g in feature_groups(data.groups) for c in g["columns"]}
    columns = [c for c in dict.fromkeys(columns) if c in offered]
    if not columns:
        raise TrainingError("choose at least one feature column")
    counts = data.counts()
    warnings = warnings_for(counts, columns, data.groups, o)
    errors = [w["text"] for w in warnings if w["level"] == "error"]
    if errors:
        raise TrainingError(" ".join(errors))
    idx = [i for i, (s, _, _) in enumerate(data.labels) if s in (POSITIVE, NEGATIVE)]
    y_all = np.array([1 if data.labels[i][0] == POSITIVE else 0 for i in idx])
    train_i, test_i = train_test_split(np.arange(len(idx)), test_size=o.test_fraction, stratify=y_all, random_state=o.random_state)
    rows_train = [data.rows[idx[i]] for i in train_i]
    rows_test = [data.rows[idx[i]] for i in test_i]
    y_train, y_test = y_all[train_i], y_all[test_i]

    enc, model = _fit(rows_train, y_train, columns, o)
    X_test = enc.transform(rows_test)
    p_test = model.predict_proba(X_test)[:, 1]
    cv = _cv(rows_train, y_train, columns, o) if o.cv_folds >= 2 else None
    oof = dict(zip((r["variant_id"] for r in rows_train), cv.pop("oof"))) if cv else {}
    values, _ = _shap(model, X_test)
    by_feature = np.abs(values).mean(axis=0)
    by_column: Dict[str, float] = {}
    for f, v in zip(enc.features, by_feature):
        by_column[f.column] = by_column.get(f.column, 0.0) + float(v)
    impurity = getattr(model, "feature_importances_", np.zeros(len(enc.features)))
    importance = {
        "columns": sorted(({"column": c, "mean_abs_shap": v} for c, v in by_column.items()), key=lambda d: -d["mean_abs_shap"]),
        "features": sorted(({"feature": f.name, "column": f.column, "mean_abs_shap": float(s), "impurity": float(i)}
                            for f, s, i in zip(enc.features, by_feature, impurity)), key=lambda d: -d["mean_abs_shap"]),
        "units": "log-odds" if o.model == "gradient_boosting" else "probability",
        "on": "test split",
    }
    summary = {
        "counts": counts, "train": {"n": int(len(y_train)), "pathogenic": int(y_train.sum()), "benign": int(len(y_train) - y_train.sum())},
        "metrics": _metrics(y_test, p_test, o.threshold), "train_metrics": _metrics(y_train, model.predict_proba(enc.transform(rows_train))[:, 1], o.threshold),
        "cv": cv, "importance": importance, "warnings": warnings, "dropped": enc.dropped,
        "correlation": correlation(enc, rows_train, [f["feature"] for f in importance["features"]]),
    }
    ids = lambda rows: [r["variant_id"] for r in rows]  # noqa: E731
    now = time.time()
    return Model(id=_new_id(), name=name.strip() or f"{o.model.replace('_', ' ')} {time.strftime('%Y-%m-%d %H:%M', time.localtime(now))}",
                 created_at=now, rule_set=rule_set, variant_types=variant_types, columns=columns, options=o.__dict__.copy(),
                 encoder=enc, estimator=model, train_ids=ids(rows_train), test_ids=ids(rows_test), summary=summary,
                 oof=oof)


# ---- predictions and SHAP breakdowns --------------------------------------------------------------------------

def _shown(value: Any) -> Any:
    if isinstance(value, float):
        return float(f"{value:.4g}")
    return value


def _contributions(model: Model, row: Dict[str, Any], values: np.ndarray) -> List[Dict[str, Any]]:
    """One variant's SHAP values per column (one-hot values and missing flags summed into their column), largest first."""
    by_col: Dict[str, Dict[str, Any]] = {}
    for f, v in zip(model.encoder.features, values):
        c = by_col.setdefault(f.column, {"column": f.column, "value": _shown(row.get(f.column)), "shap": 0.0, "parts": []})
        c["shap"] += float(v)
        if f.kind != "numeric":
            c["parts"].append({"feature": f.name, "shap": float(v)})
        elif row.get(f.column) is None or row.get(f.column) == "":
            c["filled"] = _shown(f.fill)  # missing: the model saw the training median (or mean, or 0)
    return sorted(by_col.values(), key=lambda c: -abs(c["shap"]))


def predict(model: Model, data: Dataset, top: int = 5, full: bool = False) -> Dict[str, Any]:
    """Every variant in `data` with the probability that it is (likely) pathogenic, the direction that gives, and its
    largest SHAP contributions (all of them with `full`)."""
    if not data.rows:
        return {"base_value": None, "units": model.summary["importance"]["units"], "predictions": []}
    X = model.encoder.transform(data.rows)
    p = model.estimator.predict_proba(X)[:, 1]
    values, base = _shap(model.estimator, X)
    train, test = set(model.train_ids), set(model.test_ids)
    used = model.encoder.columns
    out = []
    for row, (status, source, cls), prob, sv in zip(data.rows, data.labels, p, values):
        contrib = _contributions(model, row, sv)
        vid = row["variant_id"]
        out.append({
            "variant_id": vid, "build_variant_id": row.get("build_variant_id"), "gene": row.get("gene"),
            "hgvsc": row.get("hgvsc"), "hgvsp": row.get("hgvsp"), "variant_type": row.get("variant_type"),
            "class": row.get("class"), "label": status, "label_source": source, "label_class": cls,
            "split": "train" if vid in train else "test" if vid in test else None,
            "probability": float(prob), "direction": model.direction(float(prob)),
            # trained on: the model's own probability is in-sample; the cross-validation fold that left it out is not
            "oof_probability": getattr(model, "oof", {}).get(vid) if vid in train else None,
            "shap_sum": float(sv.sum()), "contributions": contrib if full else contrib[:top],
            "missing_columns": sum(1 for c in used if row.get(c) is None or row.get(c) == ""),
        })
    return {"base_value": base, "units": model.summary["importance"]["units"], "predictions": out}


# ---- head-to-head comparison ----------------------------------------------------------------------------------

def probabilities(model: Model, data: Dataset) -> Dict[str, float]:
    """variant_id -> P(pathogenic), without SHAP values."""
    if not data.rows:
        return {}
    p = model.estimator.predict_proba(model.encoder.transform(data.rows))[:, 1]
    return {r["variant_id"]: float(x) for r, x in zip(data.rows, p)}


def compare(models: List[Model], probs: List[Dict[str, float]], labels: Dict[str, int], bootstrap: int = 1000,
            seed: int = 0) -> Dict[str, Any]:
    """The models on the same variants (those in `labels`, which none of them trained on): each one's metrics with a
    bootstrap 95% interval for ROC AUC, and the paired difference in ROC AUC from the first model (the reference):
    every bootstrap sample resamples the same variants for all models, so the shared variance cancels out."""
    from sklearn.metrics import roc_auc_score

    ids = [v for v in labels if all(v in p for p in probs)]
    y = np.array([labels[v] for v in ids])
    if len(set(y.tolist())) < 2:
        raise TrainingError(f"the shared variants ({len(ids)}) hold only one class, so the models cannot be compared")
    P = np.array([[p[v] for v in ids] for p in probs])
    rng = np.random.default_rng(seed)
    boots = []
    for _ in range(bootstrap):
        i = rng.integers(0, len(ids), len(ids))
        if y[i].min() == y[i].max():
            continue
        boots.append([roc_auc_score(y[i], P[m, i]) for m in range(len(models))])
    B = np.array(boots) if boots else np.zeros((0, len(models)))
    out = []
    for m, model in enumerate(models):
        metrics = _metrics(y, P[m], model.options["threshold"])
        row: Dict[str, Any] = {"id": model.id, "name": model.name, "metrics": metrics,
                               "roc_auc_ci": [float(np.percentile(B[:, m], 2.5)), float(np.percentile(B[:, m], 97.5))] if len(B) else None}
        if m and len(B):
            d = B[:, m] - B[:, 0]
            row["vs_reference"] = {"roc_auc_diff": float(metrics["roc_auc"] - out[0]["metrics"]["roc_auc"]),
                                   "ci": [float(np.percentile(d, 2.5)), float(np.percentile(d, 97.5))],
                                   "p": float(min(1.0, 2 * min((d <= 0).mean(), (d >= 0).mean()))),
                                   "better_share": float((d > 0).mean())}
        out.append(row)
    warnings = []
    if min(int(y.sum()), int(len(y) - y.sum())) < 10:
        warnings.append(f"Only {int(y.sum())} pathogenic and {int(len(y) - y.sum())} benign shared variants: the intervals are wide and "
                        "a difference between the models is hard to show.")
    return {"n": len(ids), "pathogenic": int(y.sum()), "benign": int(len(y) - y.sum()), "bootstrap": len(B), "models": out,
            "warnings": warnings, "variant_ids": ids}


# ---- saving and loading ---------------------------------------------------------------------------------------

def dumps(model: Model) -> bytes:
    """The model as bytes, encrypted with this instance's key (settings.py): a model file is a pickle, and unpickling
    runs code, so only files this instance (or one with the same secret key) wrote can be loaded again."""
    import joblib

    import settings

    buffer = io.BytesIO()
    joblib.dump(model, buffer, compress=3)
    return b"avi-model:v1:" + settings._fernet().encrypt(buffer.getvalue())


def loads(blob: bytes) -> Model:
    import joblib
    from cryptography.fernet import InvalidToken

    import settings

    prefix = b"avi-model:v1:"
    if not blob.startswith(prefix):
        raise TrainingError("not a model file of this app")
    try:
        raw = settings._fernet().decrypt(blob[len(prefix):])
    except InvalidToken:
        raise TrainingError("this model file was saved by another instance (a different secret key), so it is not loaded")
    model = joblib.load(io.BytesIO(raw))
    if not isinstance(model, Model):
        raise TrainingError("not a model file of this app")
    return model
