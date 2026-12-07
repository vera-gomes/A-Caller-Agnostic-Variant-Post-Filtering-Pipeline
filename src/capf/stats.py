"""Paired inference for model comparisons on the same variants.

All comparisons are paired: two models are always evaluated on the same
out-of-fold records, and resampling draws the same records for both. The
bootstrap resamples contiguous genomic blocks rather than single variants,
because nearby candidate calls share reads and sequence context and are not
independent.
"""

from __future__ import annotations

from itertools import combinations
from typing import Callable, Dict, List, Optional, Sequence, Tuple

import numpy as np
import pandas as pd
from scipy.stats import binom, norm
from sklearn.metrics import average_precision_score, roc_auc_score

from .evaluation import confusion_metrics


# ---------------------------------------------------------------------------
# Multiple-testing correction
# ---------------------------------------------------------------------------


def holm(pvalues: Sequence[float]) -> np.ndarray:
    p = np.asarray(pvalues, dtype=float)
    out = np.full_like(p, np.nan)
    ok = np.isfinite(p)
    if not ok.any():
        return out
    pv = p[ok]
    order = np.argsort(pv)
    m = len(pv)
    adj = np.empty(m)
    running = 0.0
    for rank, i in enumerate(order):
        running = max(running, (m - rank) * pv[i])
        adj[i] = min(running, 1.0)
    out[ok] = adj
    return out


# ---------------------------------------------------------------------------
# DeLong test for two correlated ROC AUCs
# ---------------------------------------------------------------------------


def _midrank(x: np.ndarray) -> np.ndarray:
    order = np.argsort(x, kind="mergesort")
    xs = x[order]
    n = len(x)
    ranks = np.zeros(n)
    i = 0
    while i < n:
        j = i
        while j < n and xs[j] == xs[i]:
            j += 1
        ranks[i:j] = 0.5 * (i + j - 1) + 1
        i = j
    out = np.empty(n)
    out[order] = ranks
    return out


def delong_paired(y: np.ndarray, s1: np.ndarray, s2: np.ndarray) -> Dict[str, float]:
    """DeLong et al. (1988) test of H0: AUC1 = AUC2 on the same samples,
    using the fast midrank algorithm of Sun & Xu (2014)."""
    y = np.asarray(y).astype(int)
    pos, neg = y == 1, y == 0
    m, n = int(pos.sum()), int(neg.sum())
    if m < 2 or n < 2:
        return {"AUC1": np.nan, "AUC2": np.nan, "DIFF": np.nan, "Z": np.nan, "P": np.nan}
    aucs, v01, v10 = [], [], []
    for s in (np.asarray(s1, float), np.asarray(s2, float)):
        x, z = s[pos], s[neg]
        tx, tz, txz = _midrank(x), _midrank(z), _midrank(np.concatenate([x, z]))
        auc = (txz[:m].sum() - m * (m + 1) / 2) / (m * n)
        aucs.append(auc)
        v01.append((txz[:m] - tx) / n)
        v10.append(1.0 - (txz[m:] - tz) / m)
    s01 = np.cov(np.vstack(v01))
    s10 = np.cov(np.vstack(v10))
    cov = s01 / m + s10 / n
    var = cov[0, 0] + cov[1, 1] - 2 * cov[0, 1]
    diff = aucs[0] - aucs[1]
    if var <= 0:
        return {"AUC1": aucs[0], "AUC2": aucs[1], "DIFF": diff, "Z": np.nan, "P": np.nan}
    z = diff / np.sqrt(var)
    return {"AUC1": aucs[0], "AUC2": aucs[1], "DIFF": diff, "Z": z, "P": float(2 * norm.sf(abs(z)))}


# ---------------------------------------------------------------------------
# McNemar test on paired keep/remove decisions
# ---------------------------------------------------------------------------


def mcnemar_exact(correct1: np.ndarray, correct2: np.ndarray) -> Dict[str, float]:
    """Exact (binomial) McNemar test on per-variant correctness."""
    c1 = np.asarray(correct1).astype(bool)
    c2 = np.asarray(correct2).astype(bool)
    b = int((c1 & ~c2).sum())
    c = int((~c1 & c2).sum())
    n = b + c
    p = 1.0 if n == 0 else float(min(1.0, 2 * binom.cdf(min(b, c), n, 0.5)))
    return {"ONLY_1_CORRECT": b, "ONLY_2_CORRECT": c, "P": p}


# ---------------------------------------------------------------------------
# Paired block bootstrap
# ---------------------------------------------------------------------------


def block_ids(chrom: Sequence, pos: Sequence, block_bp: int = 1_000_000) -> np.ndarray:
    keys = pd.Series([f"{c}:{int(p) // block_bp}" for c, p in zip(chrom, pos)])
    return keys.astype("category").cat.codes.to_numpy()


def _metric_fn(name: str, sensitivity_col: Optional[str]) -> Callable[[pd.DataFrame], float]:
    if name == "ARTEFACT_AP":
        from .evaluation import artefact_ap

        return lambda d: artefact_ap(d["LABEL"], d["SCORE"])
    if name == "PR_AUC":
        return lambda d: average_precision_score(d["LABEL"], d["SCORE"]) if d["LABEL"].nunique() == 2 else np.nan
    if name == "ROC_AUC":
        return lambda d: roc_auc_score(d["LABEL"], d["SCORE"]) if d["LABEL"].nunique() == 2 else np.nan
    if sensitivity_col is None:
        raise ValueError(f"{name} needs a KEEP_ column")
    return lambda d: confusion_metrics(d["LABEL"], d[sensitivity_col])[name]


def paired_bootstrap(
    wide: Dict[str, pd.DataFrame],
    metric: str = "PR_AUC",
    keep_col: Optional[str] = None,
    n_boot: int = 2000,
    block_bp: int = 1_000_000,
    seed: int = 123,
) -> pd.DataFrame:
    """Percentile CIs for each model and for every pairwise difference.

    ``wide`` maps model name to its out-of-fold frame; all frames must
    describe the same variants in the same order (checked).
    """
    names = list(wide)
    ref = wide[names[0]]
    for n in names[1:]:
        if not np.array_equal(wide[n]["VARIANT_ID"].to_numpy(), ref["VARIANT_ID"].to_numpy()):
            raise ValueError("paired bootstrap requires identical, identically ordered records")
    blocks = block_ids(ref["CHROM"], ref["POS"], block_bp)
    unique_blocks = np.unique(blocks)
    members = [np.flatnonzero(blocks == b) for b in unique_blocks]
    fn = _metric_fn(metric, keep_col)
    point = {n: float(fn(wide[n])) for n in names}
    rng = np.random.default_rng(seed)
    draws = {n: np.empty(n_boot) for n in names}
    for b in range(n_boot):
        chosen = rng.integers(0, len(members), size=len(members))
        idx = np.concatenate([members[i] for i in chosen])
        for n in names:
            draws[n][b] = fn(wide[n].iloc[idx])
    rows = []
    for n in names:
        lo, hi = np.nanpercentile(draws[n], [2.5, 97.5])
        rows.append({"METRIC": metric, "KEEP": keep_col, "MODEL_A": n, "MODEL_B": None,
                     "ESTIMATE": point[n], "CI_LO": lo, "CI_HI": hi, "P_BOOT": np.nan})
    for a, b in combinations(names, 2):
        d = draws[a] - draws[b]
        lo, hi = np.nanpercentile(d, [2.5, 97.5])
        # Two-sided p-value for H0: difference = 0 by the normal approximation
        # to the bootstrap distribution, z = estimate / SE_BOOT, with SE_BOOT
        # the SD of the bootstrap differences (P_NORMAL, used for Holm). The
        # empirical bootstrap p-value (P_BOOT, add-one corrected) cannot fall
        # below 2/(n_boot + 1) and is kept for reference only.
        from scipy.stats import norm as _norm
        est = point[a] - point[b]
        se = float(np.nanstd(d, ddof=1))
        p_norm = float(2 * _norm.sf(abs(est) / se)) if se > 0 else (0.0 if est != 0 else 1.0)
        n = np.isfinite(d).sum()
        p_emp = 2 * min((np.nansum(d <= 0) + 1) / (n + 1), (np.nansum(d >= 0) + 1) / (n + 1))
        rows.append({"METRIC": metric, "KEEP": keep_col, "MODEL_A": a, "MODEL_B": b,
                     "ESTIMATE": est, "CI_LO": lo, "CI_HI": hi, "SE_BOOT": se,
                     "P_NORMAL": min(p_norm, 1.0), "P_BOOT": float(min(p_emp, 1.0))})
    out = pd.DataFrame(rows)
    mask = out["MODEL_B"].notna()
    out.loc[mask, "P_HOLM"] = holm(out.loc[mask, "P_NORMAL"].to_numpy())
    return out


def wide_by_model(oof: pd.DataFrame, caller: str, models: Optional[Sequence[str]] = None,
                  feature_sets: Optional[Sequence[str]] = None) -> Dict[str, pd.DataFrame]:
    """Split pooled out-of-fold predictions into aligned per-model frames.

    Keys are ``<feature_set>/<model>`` so that feature-set ablations and
    model families can be compared in one call.
    """
    sub = oof[oof["CALLER"] == caller]
    if feature_sets is not None:
        sub = sub[sub["FEATURE_SET"].isin(feature_sets)]
    if models is not None:
        sub = sub[sub["MODEL"].isin(models)]
    out = {}
    for (fs, model), g in sub.groupby(["FEATURE_SET", "MODEL"], sort=False, observed=True):
        out[f"{fs}/{model}"] = g.sort_values("VARIANT_ID").reset_index(drop=True)
    return out


def pairwise_tests(wide: Dict[str, pd.DataFrame], keep_col: str) -> pd.DataFrame:
    """DeLong (ROC AUC) and McNemar (decisions at ``keep_col``) for all pairs."""
    rows = []
    for a, b in combinations(list(wide), 2):
        da, db = wide[a], wide[b]
        y = da["LABEL"].to_numpy()
        dl = delong_paired(y, da["SCORE"].to_numpy(), db["SCORE"].to_numpy())
        ca = da[keep_col].to_numpy() == y
        cb = db[keep_col].to_numpy() == y
        mc = mcnemar_exact(ca, cb)
        rows.append({"MODEL_A": a, "MODEL_B": b, "KEEP": keep_col,
                     "AUC_A": dl["AUC1"], "AUC_B": dl["AUC2"], "DELTA_AUC": dl["DIFF"],
                     "DELONG_Z": dl["Z"], "DELONG_P": dl["P"],
                     "MCNEMAR_ONLY_A": mc["ONLY_1_CORRECT"], "MCNEMAR_ONLY_B": mc["ONLY_2_CORRECT"],
                     "MCNEMAR_P": mc["P"]})
    out = pd.DataFrame(rows)
    if not out.empty:
        out["DELONG_P_HOLM"] = holm(out["DELONG_P"].to_numpy())
        out["MCNEMAR_P_HOLM"] = holm(out["MCNEMAR_P"].to_numpy())
    return out
