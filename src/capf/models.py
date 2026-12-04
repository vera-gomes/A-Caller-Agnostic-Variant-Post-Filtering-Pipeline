"""Model families and feature sets.

Every model is an sklearn ``Pipeline`` so that imputation, missing-value
indicators and scaling are learned on the training partition only, inside
every cross-validation split and every transfer experiment.
"""

from __future__ import annotations

import logging
from typing import Dict, List, Optional, Sequence

import numpy as np
import pandas as pd
from sklearn.base import BaseEstimator, ClassifierMixin, clone
from sklearn.ensemble import RandomForestClassifier
from sklearn.impute import SimpleImputer
from sklearn.linear_model import LogisticRegression
from sklearn.mixture import BayesianGaussianMixture, GaussianMixture
from sklearn.model_selection import GroupKFold, RandomizedSearchCV
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler

from .bamfeatures import BAM_FEATURES
from .context import CONTEXT_FEATURES
from .harmonize import CALLER_SCORES, CANONICAL_FEATURES, EVIDENCE_FEATURES

log = logging.getLogger(__name__)

try:  # LightGBM is optional; models depending on it are skipped if absent.
    from lightgbm import LGBMClassifier

    HAVE_LGBM = True
except Exception:  # pragma: no cover
    LGBMClassifier = None
    HAVE_LGBM = False


# ---------------------------------------------------------------------------
# Feature sets
# ---------------------------------------------------------------------------


def feature_columns(table: pd.DataFrame, feature_set: str) -> List[str]:
    """Columns for a named feature set.

    native      every numeric tag the caller emits (caller-specific space)
    harmonized  canonical features computed identically for every caller
                from its VCF annotations
    bam         read-level features recomputed from the alignments
    context     reference, allele and stratification features
    agnostic_vcf  harmonized + context: caller-agnostic from the VCF alone
                (the only option when no BAM is available, e.g. genome-wide)
    agnostic    harmonized + bam (when present) + context: the full
                caller-agnostic model
    bam+context, native+context, all   for the ablation

    Variants that address calibration differences between callers:
    evidence_vcf / evidence   as agnostic_vcf / agnostic but without the
                caller's own confidence scores (QUAL, QD, GQ)
    agnostic_vcf_rank / agnostic_rank   as agnostic_vcf / agnostic with the
                confidence scores replaced by their within-caller,
                within-variant-type percentile ranks (label-free)
    """
    native = sorted(c for c in table.columns if c.startswith("N_"))
    harmonized = [c for c in CANONICAL_FEATURES if c in table.columns]
    evidence = [c for c in EVIDENCE_FEATURES if c in table.columns]
    ranks = [f"{c}_RANK" for c in CALLER_SCORES if f"{c}_RANK" in table.columns]
    bam = [c for c in BAM_FEATURES if c in table.columns]
    context = [c for c in CONTEXT_FEATURES if c in table.columns]
    context += sorted(c for c in table.columns if c.startswith("STRAT_"))
    sets = {
        "native": native,
        "harmonized": harmonized,
        "bam": bam,
        "context": context,
        "bam+context": bam + context,
        "agnostic_vcf": harmonized + context,
        "agnostic": harmonized + bam + context,
        "evidence_vcf": evidence + context,
        "evidence": evidence + bam + context,
        "agnostic_vcf_rank": evidence + ranks + context,
        "agnostic_rank": evidence + ranks + bam + context,
        "native+context": native + context,
        "all": native + harmonized + bam + context,
    }
    if feature_set not in sets:
        raise ValueError(f"Unknown feature set {feature_set!r}; choose from {sorted(sets)}")
    cols = [c for c in sets[feature_set] if table[c].notna().any()]
    if not cols:
        raise ValueError(f"Feature set {feature_set!r} is empty for this table")
    return cols


# ---------------------------------------------------------------------------
# Generative scoring: class-conditional mixtures (VQSR-like log-density ratio)
# ---------------------------------------------------------------------------


class ClassConditionalMixture(BaseEstimator, ClassifierMixin):
    """Score = log f(x | TP) - log f(x | FP), each density a Gaussian mixture."""

    def __init__(self, bayesian: bool = False, n_components: int = 5,
                 max_iter: int = 500, weight_concentration_prior: float = 1e-2,
                 reg_covar: float = 1e-4, random_state: int = 42):
        self.bayesian = bayesian
        self.n_components = n_components
        self.max_iter = max_iter
        self.weight_concentration_prior = weight_concentration_prior
        self.reg_covar = reg_covar
        self.random_state = random_state

    def _make(self, n_samples: int):
        k = max(1, min(self.n_components, n_samples // 10 or 1))
        if self.bayesian:
            return BayesianGaussianMixture(
                n_components=k, max_iter=self.max_iter, reg_covar=self.reg_covar,
                weight_concentration_prior=self.weight_concentration_prior,
                random_state=self.random_state,
            )
        return GaussianMixture(n_components=k, max_iter=self.max_iter,
                               reg_covar=self.reg_covar, random_state=self.random_state)

    def fit(self, X, y):
        X = np.asarray(X, dtype=float)
        y = np.asarray(y)
        self.classes_ = np.array([0, 1])
        self.good_ = self._make(int((y == 1).sum())).fit(X[y == 1])
        self.bad_ = self._make(int((y == 0).sum())).fit(X[y == 0])
        return self

    def decision_function(self, X):
        X = np.asarray(X, dtype=float)
        return self.good_.score_samples(X) - self.bad_.score_samples(X)

    def predict(self, X):
        return (self.decision_function(X) > 0).astype(int)


# ---------------------------------------------------------------------------
# Registry
# ---------------------------------------------------------------------------


def _impute_scale() -> List:
    return [
        ("impute", SimpleImputer(strategy="median", add_indicator=True, keep_empty_features=True)),
        ("scale", StandardScaler()),
    ]


def build_models(cfg: Optional[Dict] = None, random_state: int = 42) -> Dict[str, Pipeline]:
    cfg = cfg or {}
    rf = cfg.get("RF", {})
    lgb = cfg.get("LGB", {})
    mix = cfg.get("mixture", {})
    models: Dict[str, Pipeline] = {
        "GM": Pipeline(_impute_scale() + [("model", ClassConditionalMixture(
            bayesian=False, n_components=mix.get("n_components", 5),
            max_iter=mix.get("max_iter", 500), random_state=random_state))]),
        "BGM": Pipeline(_impute_scale() + [("model", ClassConditionalMixture(
            bayesian=True, n_components=mix.get("n_components", 5),
            max_iter=mix.get("bgm_max_iter", 1000),
            weight_concentration_prior=mix.get("weight_concentration_prior", 1e-2),
            random_state=random_state))]),
        "LR": Pipeline(_impute_scale() + [("model", LogisticRegression(
            max_iter=cfg.get("LR", {}).get("max_iter", 2000), random_state=random_state))]),
        "RF": Pipeline([
            ("impute", SimpleImputer(strategy="median", add_indicator=True, keep_empty_features=True)),
            ("model", RandomForestClassifier(
                n_estimators=rf.get("n_estimators", 300),
                max_depth=rf.get("max_depth", None),
                min_samples_leaf=rf.get("min_samples_leaf", 5),
                max_features="sqrt", n_jobs=-1, random_state=random_state)),
        ]),
    }
    if HAVE_LGBM:
        models["LGB"] = Pipeline([("model", LGBMClassifier(
            n_estimators=lgb.get("n_estimators", 300),
            learning_rate=lgb.get("learning_rate", 0.05),
            num_leaves=lgb.get("num_leaves", 31),
            min_child_samples=lgb.get("min_child_samples", 20),
            subsample=0.8, subsample_freq=1, colsample_bytree=0.8,
            random_state=random_state, n_jobs=-1, verbose=-1))])
        models["LGB_tuned"] = Pipeline([("model", TunedLGBM(
            n_iter=cfg.get("LGB_tuned", {}).get("n_iter", 20), random_state=random_state))])
    enabled = cfg.get("enabled")
    if enabled:
        models = {k: v for k, v in models.items() if k in enabled}
    return models


class TunedLGBM(BaseEstimator, ClassifierMixin):
    """LightGBM tuned by randomised search inside the training data.

    The inner search uses ``GroupKFold`` over chromosomes when ``groups`` are
    passed to ``fit``; it optimises average precision (PR-AUC), which is
    appropriate for the class imbalance of candidate call sets.
    """

    def __init__(self, n_iter: int = 20, inner_splits: int = 3, random_state: int = 42):
        self.n_iter = n_iter
        self.inner_splits = inner_splits
        self.random_state = random_state

    def fit(self, X, y, groups=None):
        if not HAVE_LGBM:  # pragma: no cover
            raise RuntimeError("lightgbm is not installed")
        space = {
            "n_estimators": [100, 200, 300, 500, 800],
            "learning_rate": list(np.geomspace(0.01, 0.2, 8)),
            "num_leaves": [15, 31, 63, 127],
            "min_child_samples": [10, 20, 50, 100],
            "subsample": [0.6, 0.8, 1.0],
            "colsample_bytree": [0.6, 0.8, 1.0],
            "reg_lambda": [0.0, 1.0, 5.0],
        }
        base = LGBMClassifier(subsample_freq=1, random_state=self.random_state, n_jobs=-1, verbose=-1)
        n_groups = len(np.unique(groups)) if groups is not None else 0
        cv = GroupKFold(n_splits=min(self.inner_splits, n_groups)) if n_groups >= 2 else self.inner_splits
        search = RandomizedSearchCV(base, space, n_iter=self.n_iter, scoring="average_precision",
                                    cv=cv, random_state=self.random_state, n_jobs=1, refit=True)
        search.fit(X, y, groups=groups if n_groups >= 2 else None)
        self.best_params_ = search.best_params_
        self.estimator_ = search.best_estimator_
        self.classes_ = self.estimator_.classes_
        return self

    def predict_proba(self, X):
        return self.estimator_.predict_proba(X)

    def predict(self, X):
        return self.estimator_.predict(X)


def fit_model(model: Pipeline, X: pd.DataFrame, y: np.ndarray, groups: Optional[np.ndarray] = None) -> Pipeline:
    model = clone(model)
    final = model.steps[-1][1]
    if isinstance(final, TunedLGBM) and groups is not None:
        model.fit(X, y, model__groups=groups)
    else:
        model.fit(X, y)
    return model


def score(model: Pipeline, X: pd.DataFrame) -> np.ndarray:
    """Continuous score, higher = more likely a true variant."""
    final = model.steps[-1][1]
    if isinstance(final, ClassConditionalMixture):
        return model.decision_function(X)
    return model.predict_proba(X)[:, 1]
