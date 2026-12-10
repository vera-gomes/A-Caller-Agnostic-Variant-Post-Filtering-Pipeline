"""Additional analyses: learning curves and feature importance.

Both reuse the leakage-controlled splits of ``evaluation.make_splits``:
models are always fitted on training partitions and assessed on held-out
genomic groups.
"""

from __future__ import annotations

import logging
from typing import Dict, List, Optional, Sequence

import numpy as np
import pandas as pd

from .bamfeatures import BAM_FEATURES
from .context import CONTEXT_FEATURES
from .evaluation import false_call_ap, make_splits
from .harmonize import CALLER_SCORES
from .models import feature_columns, fit_model, score

log = logging.getLogger(__name__)


def feature_family(col: str) -> str:
    """Family of a feature column, used for grouped permutation importance."""
    base = col[:-len("_RANK")] if col.endswith("_RANK") else col
    if base in CALLER_SCORES:
        return "caller_score"
    if col in BAM_FEATURES or col.startswith("BAM_"):
        return "read_evidence"
    if col.startswith("STRAT_"):
        return "giab_strata"
    if col in CONTEXT_FEATURES:
        return "sequence_context"
    if col.startswith("N_"):
        return "native"
    return "vcf_evidence"


def _stratified_fraction(idx: np.ndarray, y: np.ndarray, fraction: float, rng) -> np.ndarray:
    if fraction >= 1:
        return idx
    out = []
    for cls in (0, 1):
        members = idx[y[idx] == cls]
        k = max(1, int(round(fraction * len(members))))
        out.append(rng.choice(members, size=min(k, len(members)), replace=False))
    return np.sort(np.concatenate(out))


def learning_curve(
    table: pd.DataFrame,
    models: Dict,
    feature_sets: Sequence[str],
    fractions: Sequence[float] = (0.01, 0.05, 0.1, 0.25, 0.5, 1.0),
    repeats: int = 3,
    splits=None,
    seed: int = 123,
) -> pd.DataFrame:
    """Average precision for false calls as a function of training size.

    For each fraction, a stratified random subset of every training
    partition is used to fit the model; held-out partitions are complete.
    Out-of-fold scores are pooled over folds before computing the metric,
    as in the main evaluation. Fractions below 1 are repeated with
    different subsets.
    """
    splits = splits or make_splits(table)
    y = table["LABEL"].to_numpy().astype(int)
    caller = str(table["CALLER"].iloc[0])
    rows = []
    for fs in feature_sets:
        cols = feature_columns(table, fs)
        X = table[cols]
        for frac in fractions:
            for rep in range(1 if frac >= 1 else repeats):
                rng = np.random.default_rng(seed + rep)
                for name, model in models.items():
                    scores = np.full(len(table), np.nan)
                    n_train, n_false = [], []
                    for tr, te, _ in splits:
                        sub = _stratified_fraction(tr, y, frac, rng)
                        fitted = fit_model(model, X.iloc[sub], y[sub])
                        scores[te] = score(fitted, X.iloc[te])
                        n_train.append(len(sub))
                        n_false.append(int((y[sub] == 0).sum()))
                    held = ~np.isnan(scores)
                    rows.append({"CALLER": caller, "FEATURE_SET": fs, "MODEL": name,
                                 "FRACTION": frac, "REPEAT": rep,
                                 "N_TRAIN_MEAN": float(np.mean(n_train)),
                                 "N_FALSE_TRAIN_MEAN": float(np.mean(n_false)),
                                 "FALSE_CALL_AP": false_call_ap(y[held], scores[held]),
                                 "FALSE_FRACTION": float((y[held] == 0).mean())})
                    log.info("%s %s %s frac=%g rep=%d AP=%.3f", caller, fs, name, frac, rep,
                             rows[-1]["FALSE_CALL_AP"])
    return pd.DataFrame(rows)


def permutation_importance(
    table: pd.DataFrame,
    model,
    feature_set: str,
    repeats: int = 5,
    splits=None,
    seed: int = 123,
    max_test_rows: Optional[int] = 200_000,
) -> pd.DataFrame:
    """Drop in average precision for false calls when a feature, or a whole
    feature family, is permuted in the held-out partition.

    Families (caller scores, VCF evidence, read evidence, sequence context,
    GIAB strata) are permuted jointly, which avoids the underestimation of
    single-feature permutation for correlated features. The model is fitted
    once per fold on the training partition.
    """
    splits = splits or make_splits(table)
    cols = feature_columns(table, feature_set)
    families: Dict[str, List[str]] = {}
    for c in cols:
        families.setdefault(feature_family(c), []).append(c)
    units = [("feature", c, [c]) for c in cols] + [("family", f, m) for f, m in families.items()]
    y_all = table["LABEL"].to_numpy().astype(int)
    caller = str(table["CALLER"].iloc[0])
    rng = np.random.default_rng(seed)
    drops: Dict[tuple, List[float]] = {}
    base_aps = []
    for tr, te, fold in splits:
        if max_test_rows and len(te) > max_test_rows:
            te = np.sort(rng.choice(te, size=max_test_rows, replace=False))
        fitted = fit_model(model, table.iloc[tr][cols], y_all[tr])
        X_te = table.iloc[te][cols].reset_index(drop=True)
        y_te = y_all[te]
        base = false_call_ap(y_te, score(fitted, X_te))
        base_aps.append(base)
        for kind, name, members in units:
            for _ in range(repeats):
                Xp = X_te.copy()
                perm = rng.permutation(len(Xp))
                Xp[members] = Xp[members].to_numpy()[perm]
                drops.setdefault((kind, name), []).append(base - false_call_ap(y_te, score(fitted, Xp)))
        log.info("%s %s %s: base AP %.3f", caller, feature_set, fold, base)
    rows = []
    for (kind, name), d in drops.items():
        rows.append({"CALLER": caller, "FEATURE_SET": feature_set, "KIND": kind, "NAME": name,
                     "FAMILY": name if kind == "family" else feature_family(name),
                     "N_COLUMNS": len(families[name]) if kind == "family" else 1,
                     "AP_BASE": float(np.mean(base_aps)),
                     "AP_DROP_MEAN": float(np.mean(d)), "AP_DROP_SD": float(np.std(d, ddof=1)) if len(d) > 1 else 0.0})
    return pd.DataFrame(rows).sort_values(["KIND", "AP_DROP_MEAN"], ascending=[True, False])
