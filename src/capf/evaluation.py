"""Leakage-controlled evaluation.

Design choices (and the problem each one fixes in the previous version):

* Splits are by chromosome (or, when only one chromosome is analysed, by
  contiguous genomic blocks). Neighbouring candidate calls share reads and
  sequence context, so random variant-level folds leak information between
  training and test sets.
* Every per-variant output (scores, TP/FP/FN/TN status, uniquely-correct
  calls, tranche metrics) is computed on *out-of-fold* predictions. Nothing
  is evaluated on data the model was trained on.
* Operating thresholds (fixed-sensitivity tranches) are learned on the
  training partition only, from inner cross-validated scores, and then
  applied unchanged to the test partition. The sensitivity actually
  achieved on the test partition is reported next to the target.
* Metrics are computed on pooled out-of-fold predictions rather than by
  averaging fold-level summaries; uncertainty comes from the paired
  bootstrap in ``stats.py``.
* Recall is reported twice: *filter recall* (fraction of the caller's true
  calls the filter keeps) and *end-to-end recall* (fraction of all benchmark
  variants in the evaluated regions that survive calling and filtering).
"""

from __future__ import annotations

import logging
from typing import Dict, Iterable, List, Optional, Sequence, Tuple

import numpy as np
import pandas as pd
from sklearn.metrics import average_precision_score, roc_auc_score
from sklearn.model_selection import GroupKFold, StratifiedKFold

from .models import feature_columns, fit_model, score

log = logging.getLogger(__name__)

DEFAULT_SENSITIVITIES = (0.90, 0.99, 0.999)


# ---------------------------------------------------------------------------
# Splits
# ---------------------------------------------------------------------------


def genomic_groups(table: pd.DataFrame, n_splits: int, block_bp: int = 5_000_000) -> np.ndarray:
    """Group label per row: the chromosome when there are enough of them,
    otherwise a contiguous block of ``block_bp`` within each chromosome."""
    chroms = table["CHROM"].astype(str).to_numpy()
    if len(np.unique(chroms)) >= n_splits:
        return chroms
    blocks = (table["POS"].to_numpy() // block_bp).astype(int)
    return np.array([f"{c}:{b}" for c, b in zip(chroms, blocks)])


def make_splits(
    table: pd.DataFrame,
    strategy: str = "group_kfold",
    n_splits: int = 5,
    test_chroms: Optional[Sequence[str]] = None,
    block_bp: int = 5_000_000,
) -> List[Tuple[np.ndarray, np.ndarray, str]]:
    """Return ``[(train_idx, test_idx, name), ...]``.

    ``group_kfold``  GroupKFold over chromosomes (or genomic blocks).
    ``holdout``      train on all chromosomes not in ``test_chroms``.
    """
    idx = np.arange(len(table))
    if strategy == "holdout":
        if not test_chroms:
            raise ValueError("holdout strategy needs test_chroms")
        is_test = in_regions(table, test_chroms)
        if is_test.all() or not is_test.any():
            raise ValueError("holdout split leaves an empty partition")
        return [(idx[~is_test], idx[is_test], "holdout")]
    if strategy == "group_kfold":
        groups = genomic_groups(table, n_splits, block_bp)
        k = min(n_splits, len(np.unique(groups)))
        return [
            (tr, te, f"fold{i + 1}")
            for i, (tr, te) in enumerate(GroupKFold(n_splits=k).split(idx, groups=groups))
        ]
    raise ValueError(f"Unknown split strategy {strategy!r}")


def in_regions(table: pd.DataFrame, specs: Sequence[str]) -> np.ndarray:
    """Boolean mask of rows inside any region spec.

    A spec is a chromosome (``20`` or ``chr20``) or a 1-based inclusive range
    ``20:start-end``; either bound may be omitted (``20:32000000-``). This
    allows a single analysed chromosome to be split into a training and a
    held-out part.
    """
    chrom = table["CHROM"].astype(str).str.replace("chr", "", regex=False).to_numpy()
    pos = table["POS"].to_numpy()
    mask = np.zeros(len(table), dtype=bool)
    for spec in specs:
        spec = str(spec).replace("chr", "")
        c, _, rng = spec.partition(":")
        m = chrom == c
        if rng:
            lo, _, hi = rng.replace(",", "").partition("-")
            if lo:
                m &= pos >= int(lo)
            if hi:
                m &= pos <= int(hi)
        mask |= m
    return mask


def subsample_train(idx: np.ndarray, y: np.ndarray, max_rows: Optional[int], seed: int = 42) -> np.ndarray:
    """Stratified random subsample of training indices (genome-wide data).

    Keeps the class proportions of ``y[idx]``. Test partitions are never
    subsampled: every held-out call is scored.
    """
    if not max_rows or len(idx) <= max_rows:
        return idx
    rng = np.random.default_rng(seed)
    out = []
    labels = y[idx]
    for cls in np.unique(labels):
        members = idx[labels == cls]
        k = max(1, int(round(max_rows * len(members) / len(idx))))
        out.append(rng.choice(members, size=min(k, len(members)), replace=False))
    return np.sort(np.concatenate(out))


# ---------------------------------------------------------------------------
# Thresholds
# ---------------------------------------------------------------------------


def threshold_at_sensitivity(y: np.ndarray, scores: np.ndarray, sensitivity: float,
                             conformal: bool = False) -> float:
    """Largest threshold t such that a fraction >= ``sensitivity`` of the
    positives have score >= t.

    ``conformal=True`` uses the split-conformal order statistic: with n
    calibration positives, t is the ceil((n+1) * sensitivity)-th largest
    score. If calibration and test true calls are exchangeable and scored by
    the same fitted model, P(score >= t) >= sensitivity for a new true call
    (Vovk et al. 2005; Lei et al. 2018). When (n+1) * sensitivity > n no
    finite threshold has the guarantee and every call is kept.
    """
    pos = np.sort(np.asarray(scores)[np.asarray(y) == 1])[::-1]
    if len(pos) == 0:
        return float("nan")
    if conformal:
        k = int(np.ceil((len(pos) + 1) * sensitivity)) - 1
        if k >= len(pos):
            return float("-inf")
        return float(pos[k])
    k = max(int(np.ceil(sensitivity * len(pos))) - 1, 0)
    return float(pos[k])


def calibration_split(groups: np.ndarray, fraction: float = 0.2, seed: int = 42) -> np.ndarray:
    """Boolean mask of training rows held out for calibration.

    Whole genomic groups (chromosomes or blocks) are assigned to the
    calibration set, so that calibration and test calls are not neighbours
    of the calls the model was fitted on.
    """
    groups = np.asarray(groups).astype(str)
    uniq = np.unique(groups)
    if len(uniq) < 2:
        rng = np.random.default_rng(seed)
        return rng.random(len(groups)) < fraction
    rng = np.random.default_rng(seed)
    order = rng.permutation(uniq)
    sizes = pd.Series(groups).value_counts()
    chosen, total = [], 0
    for g in order:
        if total >= fraction * len(groups):
            break
        chosen.append(g)
        total += sizes[g]
    if len(chosen) == len(uniq):
        chosen = chosen[:-1]
    return np.isin(groups, chosen)


def _threshold_model(model, fitted):
    """Model refitted inside the inner CV that sets thresholds.

    For the tuned LightGBM the hyperparameters selected on the full training
    partition are reused instead of repeating the search in every inner
    fold; all other models are refitted unchanged.
    """
    if fitted is None:
        return model
    from sklearn.pipeline import Pipeline

    from .models import LGBMClassifier, TunedLGBM

    final = fitted.steps[-1][1]
    if isinstance(final, TunedLGBM):
        params = dict(final.best_params_)
        return Pipeline([("model", LGBMClassifier(subsample_freq=1, random_state=final.random_state,
                                                  n_jobs=-1, verbose=-1, **params))])
    return model


MIN_POSITIVES_PER_GROUP = 50


def decide(y_tr, ref_scores, groups_tr, test_scores, groups_te, sensitivity: float,
           by: Optional[str] = None, conformal: bool = False) -> Tuple[np.ndarray, Dict[str, float]]:
    """Keep/remove decisions on test records with thresholds learned on
    training records.

    ``by=None``: one threshold for all variants. ``by="VARTYPE"``: one
    threshold per variant type (as VQSR models SNPs and indels separately),
    so that each type reaches the target sensitivity on its own; a type with
    fewer than 50 training positives falls back to the global threshold.
    """
    y_tr = np.asarray(y_tr)
    test_scores = np.asarray(test_scores)
    global_t = threshold_at_sensitivity(y_tr, ref_scores, sensitivity, conformal)
    if by is None:
        return (test_scores >= global_t).astype(int), {"ALL": global_t}
    groups_tr = np.asarray(groups_tr).astype(str)
    groups_te = np.asarray(groups_te).astype(str)
    keep = np.zeros(len(test_scores), dtype=int)
    used: Dict[str, float] = {}
    for g in np.unique(groups_te):
        in_tr = groups_tr == g
        t = (threshold_at_sensitivity(y_tr[in_tr], np.asarray(ref_scores)[in_tr], sensitivity, conformal)
             if (y_tr[in_tr] == 1).sum() >= MIN_POSITIVES_PER_GROUP else global_t)
        sel = groups_te == g
        keep[sel] = (test_scores[sel] >= t).astype(int)
        used[g] = t
    return keep, used


def decide_quantile(y_tr, ref_scores, groups_tr, test_scores, groups_te, sensitivity: float,
                    by: Optional[str] = None) -> Tuple[np.ndarray, Dict[str, float]]:
    """Label-free transfer of an operating point to a new sample.

    The threshold learned on the training data at the target sensitivity
    removes a fraction r of *all* training calls (true and false). On the
    test sample, the same fraction r of calls with the lowest scores is
    removed, using only the test scores (no test labels). This is the
    within-sample rank transformation applied to the operating point: it is
    invariant to monotone shifts of the score distribution between samples
    and exact when the composition of true and false calls is the same.
    """
    y_tr = np.asarray(y_tr)
    ref_scores = np.asarray(ref_scores)
    test_scores = np.asarray(test_scores)
    gtr = np.asarray(groups_tr).astype(str) if by else np.full(len(y_tr), "ALL")
    gte = np.asarray(groups_te).astype(str) if by else np.full(len(test_scores), "ALL")
    keep = np.ones(len(test_scores), dtype=int)
    used: Dict[str, float] = {}
    for g in np.unique(gte):
        in_tr = gtr == g
        if (y_tr[in_tr] == 1).sum() < MIN_POSITIVES_PER_GROUP:
            in_tr = np.ones(len(y_tr), dtype=bool)
        t = threshold_at_sensitivity(y_tr[in_tr], ref_scores[in_tr], sensitivity)
        removed = float((ref_scores[in_tr] < t).mean())
        sel = gte == g
        if sel.sum() and removed > 0:
            cut = np.quantile(test_scores[sel], removed)
            keep[sel] = (test_scores[sel] > cut).astype(int)
        used[g] = removed
    return keep, used


def inner_scores(model, X: pd.DataFrame, y: np.ndarray, groups: np.ndarray, n_splits: int = 3,
                 random_state: int = 42, fitted=None) -> np.ndarray:
    """Cross-validated scores on the training partition, used only to set
    thresholds. Grouped by chromosome/block when possible."""
    model = _threshold_model(model, fitted)
    out = np.full(len(y), np.nan)
    n_groups = len(np.unique(groups))
    if n_groups >= 2:
        splitter = GroupKFold(n_splits=min(n_splits, n_groups)).split(X, y, groups)
    else:
        splitter = StratifiedKFold(n_splits=n_splits, shuffle=True,
                                   random_state=random_state).split(X, y)
    for tr, te in splitter:
        fitted = fit_model(model, X.iloc[tr], y[tr], groups[tr])
        out[te] = score(fitted, X.iloc[te])
    return out


# ---------------------------------------------------------------------------
# Cross-validation producing out-of-fold predictions
# ---------------------------------------------------------------------------


ID_COLS = ["VARIANT_ID", "CHROM", "POS", "REF", "ALT", "VARTYPE", "CALLER", "LABEL"]


def run_cv(
    table: pd.DataFrame,
    models: Dict,
    feature_set: str = "agnostic",
    splits: Optional[List[Tuple[np.ndarray, np.ndarray, str]]] = None,
    sensitivities: Sequence[float] = DEFAULT_SENSITIVITIES,
    threshold_source: str = "inner_cv",
    inner_splits: int = 3,
    block_bp: int = 5_000_000,
    random_state: int = 42,
    max_train_rows: Optional[int] = None,
    threshold_by: Optional[str] = None,
    calibration_fraction: float = 0.2,
) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """Out-of-fold scores and train-derived thresholds for every model.

    ``threshold_source``: ``inner_cv`` (thresholds from inner cross-validated
    scores; the final model is fitted on the whole training partition),
    ``train`` (in-sample scores; biased, for comparison only) or
    ``conformal`` (split conformal: the model is fitted on part of the
    training partition and thresholds come from the held-out calibration
    groups, scored by that same model, with the finite-sample correction).

    Returns ``(oof, thresholds)``. ``oof`` has one row per (variant, model)
    with the score, the fold and, for each target sensitivity ``s``, the
    binary decision ``keep_<s>`` made with the threshold learned on the
    training partition.
    """
    splits = splits or make_splits(table)
    cols = feature_columns(table, feature_set)
    X = table[cols]
    y = table["LABEL"].to_numpy().astype(int)
    groups_all = genomic_groups(table, inner_splits, block_bp)
    strat_cols = [c for c in table.columns if c.startswith("STRAT_")]

    frames: List[pd.DataFrame] = []
    thr_rows: List[Dict] = []
    for train_idx, test_idx, fold in splits:
        train_idx = subsample_train(train_idx, y, max_train_rows, random_state)
        for name, model in models.items():
            log.info("[%s] %s | %s | train=%d test=%d", feature_set, fold, name,
                     len(train_idx), len(test_idx))
            ref_idx = train_idx
            if threshold_source == "conformal":
                is_cal = calibration_split(groups_all[train_idx], calibration_fraction, random_state)
                fit_idx, ref_idx = train_idx[~is_cal], train_idx[is_cal]
                fitted = fit_model(model, X.iloc[fit_idx], y[fit_idx], groups_all[fit_idx])
                ref_scores = score(fitted, X.iloc[ref_idx])
            else:
                fitted = fit_model(model, X.iloc[train_idx], y[train_idx], groups_all[train_idx])
            test_scores = score(fitted, X.iloc[test_idx])
            if threshold_source == "inner_cv":
                ref_scores = inner_scores(model, X.iloc[train_idx], y[train_idx],
                                          groups_all[train_idx], inner_splits, random_state, fitted)
            elif threshold_source == "train":
                ref_scores = score(fitted, X.iloc[train_idx])
            elif threshold_source != "conformal":
                raise ValueError(threshold_source)
            frame = table.iloc[test_idx][ID_COLS + strat_cols].copy()
            frame["MODEL"] = name
            frame["FEATURE_SET"] = feature_set
            frame["FOLD"] = fold
            frame["SCORE"] = test_scores
            vt = table["VARTYPE"].astype(str).to_numpy()
            for s in sensitivities:
                keep, used = decide(y[ref_idx], ref_scores, vt[ref_idx], test_scores,
                                    vt[test_idx], s, threshold_by, threshold_source == "conformal")
                frame[f"KEEP_{s:g}"] = keep
                for g, t in used.items():
                    thr_rows.append({"MODEL": name, "FEATURE_SET": feature_set, "FOLD": fold,
                                     "TARGET_SENSITIVITY": s, "GROUP": g, "THRESHOLD": t})
            frames.append(frame)
    return pd.concat(frames, ignore_index=True), pd.DataFrame(thr_rows)


def baseline_oof(
    table: pd.DataFrame,
    splits: List[Tuple[np.ndarray, np.ndarray, str]],
    sensitivities: Sequence[float] = DEFAULT_SENSITIVITIES,
    threshold_by: Optional[str] = None,
) -> pd.DataFrame:
    """Out-of-fold predictions of untrained baselines on the same records.

    QUAL            ranking by the caller's own QUAL; thresholds learned on
                    the training partition exactly as for the models.
    CALLER_FILTER   the caller's own FILTER=PASS decision (one operating
                    point; KEEP columns are identical for all targets).
    HARD_FILTER     the GATK-recommended hard filter applied to the
                    harmonised features (QD, QUAL, FS, SOR, MQ), so that the
                    same rule is applied to every caller.
    """
    y = table["LABEL"].to_numpy().astype(int)
    strat_cols = [c for c in table.columns if c.startswith("STRAT_")]
    hard_keep = hard_filter_keep(table)
    frames = []
    for train_idx, test_idx, fold in splits:
        base = table.iloc[test_idx][ID_COLS + strat_cols].copy()
        base["FOLD"] = fold
        base["FEATURE_SET"] = "baseline"

        qual = table["QUAL"].fillna(0).to_numpy()
        f = base.copy()
        f["MODEL"] = "QUAL"
        f["SCORE"] = qual[test_idx]
        vt = table["VARTYPE"].astype(str).to_numpy()
        for s in sensitivities:
            f[f"KEEP_{s:g}"], _ = decide(y[train_idx], qual[train_idx], vt[train_idx],
                                         qual[test_idx], vt[test_idx], s, threshold_by)
        frames.append(f)

        # External filters' scores (VQSLOD, CNN, ...): untrained baselines with
        # thresholds learned on the training partition like QUAL. Calls the
        # external filter did not score get the lowest score.
        for col in [c for c in table.columns if c.startswith("XSCORE_")]:
            raw = table[col].to_numpy(dtype=float)
            if np.isnan(raw).all():
                continue
            xs = np.where(np.isnan(raw), np.nanmin(raw) - 1, raw)
            f = base.copy()
            f["MODEL"] = col[len("XSCORE_"):]
            f["SCORE"] = xs[test_idx]
            binary = set(np.unique(raw[~np.isnan(raw)])) <= {0.0, 1.0}
            for s in sensitivities:
                if binary:
                    # a filter decision (e.g. VQSR PASS): its own operating
                    # point, the same at every target sensitivity
                    f[f"KEEP_{s:g}"] = (xs[test_idx] >= 1).astype(int)
                else:
                    f[f"KEEP_{s:g}"], _ = decide(y[train_idx], xs[train_idx], vt[train_idx],
                                                 xs[test_idx], vt[test_idx], s, threshold_by)
            frames.append(f)

        for name, keep in (("CALLER_FILTER", table["FILTER_PASS"].to_numpy()), ("HARD_FILTER", hard_keep)):
            f = base.copy()
            f["MODEL"] = name
            f["SCORE"] = keep[test_idx].astype(float)
            for s in sensitivities:
                f[f"KEEP_{s:g}"] = keep[test_idx].astype(int)
            frames.append(f)
    return pd.concat(frames, ignore_index=True)


def hard_filter_keep(table: pd.DataFrame) -> np.ndarray:
    """GATK-recommended germline hard filter on harmonised features.

    SNPs fail if QD < 2, QUAL < 30, FS > 60, SOR > 3 or MQ < 40; indels and
    MNPs fail if QD < 2, QUAL < 30, FS > 200 or SOR > 10. A missing feature
    never causes a failure. The rank-sum criteria are omitted because they
    are not defined for every caller.
    """
    def col(name):
        return table[name].to_numpy(dtype=float) if name in table else np.full(len(table), np.nan)

    qd, qual, fs, sor, mq = (col(c) for c in ("QD", "QUAL", "FS", "SOR", "MQ"))
    is_snp = (table["VARTYPE"] == "SNP").to_numpy()
    with np.errstate(invalid="ignore"):
        fail = (qd < 2) | (qual < 30)
        fail |= is_snp & ((fs > 60) | (sor > 3) | (mq < 40))
        fail |= (~is_snp) & ((fs > 200) | (sor > 10))
    return (~fail).astype(int)


# ---------------------------------------------------------------------------
# Metrics on pooled out-of-fold predictions
# ---------------------------------------------------------------------------


def _safe_auc(y, s, fn):
    if len(np.unique(y)) < 2:
        return float("nan")
    return float(fn(y, s))


# Column and metric names used by earlier versions of the package, mapped to
# the current ones when result files are read (so archived results still load).
LEGACY_NAMES = {"ARTEFACT_AP": "FALSE_CALL_AP"}


def normalize_legacy(df: pd.DataFrame) -> pd.DataFrame:
    """Rename legacy columns, and legacy values of a METRIC column."""
    def rename(c: str) -> str:  # also suffixed forms, e.g. <name>_MEAN, <name>_SE
        for old, new in LEGACY_NAMES.items():
            if c == old or c.startswith(old + "_"):
                return new + c[len(old):]
        return c

    df = df.rename(columns=rename)
    if "METRIC" in df.columns:
        df["METRIC"] = df["METRIC"].replace(LEGACY_NAMES)
    return df


def false_call_ap(y, s) -> float:
    """Average precision for detecting false calls (label 0, low score).

    With few false calls among many true ones, the usual PR-AUC (true calls
    as the positive class) is close to 1 for any reasonable model and does
    not discriminate; the false-call AP is the informative summary.
    Its chance level is the fraction of false calls.
    """
    y = np.asarray(y).astype(int)
    if len(np.unique(y)) < 2:
        return float("nan")
    return float(average_precision_score(1 - y, -np.asarray(s, dtype=float)))


def confusion_metrics(y: np.ndarray, keep: np.ndarray, missed_by_caller: int = 0) -> Dict[str, float]:
    y = np.asarray(y).astype(int)
    keep = np.asarray(keep).astype(int)
    tp = int(((y == 1) & (keep == 1)).sum())
    fp = int(((y == 0) & (keep == 1)).sum())
    fn = int(((y == 1) & (keep == 0)).sum())
    tn = int(((y == 0) & (keep == 0)).sum())
    precision = tp / (tp + fp) if tp + fp else float("nan")
    recall = tp / (tp + fn) if tp + fn else float("nan")
    f1 = 2 * precision * recall / (precision + recall) if (tp and precision + recall) else 0.0
    e2e_den = tp + fn + missed_by_caller
    return {
        "TP": tp, "FP": fp, "FN": fn, "TN": tn,
        "PRECISION": precision, "FILTER_RECALL": recall, "F1": f1,
        "FDR": 1 - precision if np.isfinite(precision) else float("nan"),
        "FP_REMOVED": tn / (tn + fp) if tn + fp else float("nan"),
        "E2E_RECALL": tp / e2e_den if e2e_den else float("nan"),
    }


def summarize(
    oof: pd.DataFrame,
    missed_by_caller: Optional[Dict[str, Dict[str, int]]] = None,
    strata: Iterable[str] = ("VARTYPE",),
) -> pd.DataFrame:
    """Metrics per caller x feature set x model x stratum x target sensitivity.

    ``missed_by_caller[caller]`` holds per-chromosome counts of benchmark
    variants the caller never emitted (vcfeval BASE=FN); only chromosomes
    present in the evaluated predictions are counted.
    """
    keep_cols = [c for c in oof.columns if c.startswith("KEEP_")]
    rows = []
    group_keys = ["CALLER", "FEATURE_SET", "MODEL"]
    for keys, g in oof.groupby(group_keys, sort=False, observed=True):
        caller = keys[0]
        stratifications: List[Tuple[str, str, pd.DataFrame]] = [("ALL", "ALL", g)]
        for col in strata:
            if col not in g:
                continue
            for value, gg in g.groupby(col, observed=True):
                stratifications.append((col, str(value), gg))
        for col, value, gg in stratifications:
            y = gg["LABEL"].to_numpy()
            s = gg["SCORE"].to_numpy()
            missed = 0
            if missed_by_caller and col in ("ALL", "VARTYPE") and caller in missed_by_caller:
                from .table import missed_count

                missed = missed_count(missed_by_caller[caller], gg["CHROM"].astype(str).unique(),
                                      value if col == "VARTYPE" else "ALL")
            base = dict(zip(group_keys, keys))
            base.update({"STRATUM": col, "LEVEL": value, "N": len(gg),
                         "N_TRUE": int(y.sum()), "N_FALSE": int((y == 0).sum()),
                         "ROC_AUC": _safe_auc(y, s, roc_auc_score),
                         "PR_AUC": _safe_auc(y, s, average_precision_score),
                         "FALSE_CALL_AP": false_call_ap(y, s),
                         "FALSE_FRACTION": float((y == 0).mean()) if len(y) else float("nan")})
            for kc in keep_cols:
                row = dict(base)
                row["TARGET_SENSITIVITY"] = float(kc.split("_", 1)[1])
                row.update(confusion_metrics(y, gg[kc].to_numpy(), missed))
                rows.append(row)
    return pd.DataFrame(rows)


def precision_at_matched_recall(oof: pd.DataFrame, reference_model: str, caller: str) -> pd.DataFrame:
    """Precision of every scored model when its threshold is set to reproduce
    the filter recall of a one-point baseline (e.g. HARD_FILTER) on the same
    records. This uses test labels to place the threshold and is therefore a
    descriptive comparison of ranking quality, labelled as such in outputs.
    """
    sub = oof[oof["CALLER"] == caller]
    ref = sub[sub["MODEL"] == reference_model]
    keep_col = [c for c in ref.columns if c.startswith("KEEP_")][0]
    ref_metrics = confusion_metrics(ref["LABEL"], ref[keep_col])
    target = ref_metrics["FILTER_RECALL"]
    rows = [{"CALLER": caller, "MODEL": reference_model, "FEATURE_SET": "baseline",
             "MATCHED_TO": reference_model, **ref_metrics}]
    for (fs, model), g in sub.groupby(["FEATURE_SET", "MODEL"], observed=True):
        if model in ("CALLER_FILTER", "HARD_FILTER"):
            continue
        y = g["LABEL"].to_numpy()
        s = g["SCORE"].to_numpy()
        t = threshold_at_sensitivity(y, s, target)
        rows.append({"CALLER": caller, "MODEL": model, "FEATURE_SET": fs,
                     "MATCHED_TO": reference_model, **confusion_metrics(y, (s >= t).astype(int))})
    return pd.DataFrame(rows)


# ---------------------------------------------------------------------------
# Cross-caller transfer: the direct test of caller-agnosticism
# ---------------------------------------------------------------------------


def run_transfer(
    tables: Dict[str, pd.DataFrame],
    models: Dict,
    test_chroms: Sequence[str],
    feature_set: str = "agnostic",
    sensitivities: Sequence[float] = DEFAULT_SENSITIVITIES,
    inner_splits: int = 3,
    block_bp: int = 5_000_000,
    random_state: int = 42,
    max_train_rows: Optional[int] = None,
    threshold_by: Optional[str] = None,
    threshold_modes: Sequence[str] = ("inner_cv", "quantile"),
    sources: Optional[Sequence[str]] = None,
) -> pd.DataFrame:
    """Train on one caller (or all-but-one), test on another caller.

    ``sources`` restricts the training sources (caller names or
    ``ALL_BUT_<caller>``) and can add groups written ``a+b+c``, trained on
    those callers and tested on every caller outside the group (e.g. the
    four callers of the study tested on a caller never seen in training);
    by default every single caller and every leave-one-caller-out
    combination is used.

    Training uses only records outside the held-out regions ``test_chroms``
    (chromosomes or ranges, see ``in_regions``) and testing only records
    inside them, so the same genomic variant can never appear in
    both partitions even though callers share most true variants. The
    diagonal (train caller == test caller) is the within-caller reference.
    Thresholds come from inner cross-validation on the training caller.
    """
    callers = list(tables)
    # Features each caller actually reports (all-missing columns are dropped
    # by ``feature_columns``). The shared feature space is decided per
    # (training source, target) pair, so a caller with a sparse VCF does not
    # shrink the feature space of pairs it is not part of.
    avail = {c: feature_columns(t, feature_set) for c, t in tables.items()}

    def shared(names):
        common = set.intersection(*(set(avail[n]) for n in names))
        return [c for c in avail[names[0]] if c in common]

    def split(t):
        is_test = in_regions(t, test_chroms)
        return t[~is_test].reset_index(drop=True), t[is_test].reset_index(drop=True)

    parts = {c: split(t) for c, t in tables.items()}
    all_sources = [(c, [c]) for c in callers] + [(f"ALL_BUT_{c}", [o for o in callers if o != c]) for c in callers]
    # "a+b+c": train on that group of callers, test on every caller outside it
    groups = [(g, g.split("+")) for g in (sources or []) if "+" in g]
    for g, members in groups:
        unknown = [m for m in members if m not in tables]
        if unknown:
            raise ValueError(f"unknown callers in source {g!r}: {unknown}")
    sources = [x for x in all_sources if not sources or x[0] in sources] + groups
    frames = []
    for source_name, source_callers in sources:
        train = pd.concat([parts[c][0] for c in source_callers], ignore_index=True)
        keep = subsample_train(np.arange(len(train)), train["LABEL"].to_numpy().astype(int),
                               max_train_rows, random_state)
        train = train.iloc[keep].reset_index(drop=True)
        y_tr = train["LABEL"].to_numpy().astype(int)
        groups = genomic_groups(train, inner_splits, block_bp)
        vt_tr = train["VARTYPE"].astype(str).to_numpy()
        if source_name.startswith("ALL_BUT_"):
            targets = [source_name[len("ALL_BUT_"):]]
        elif "+" in source_name:
            targets = [c for c in callers if c not in source_callers]
        else:
            targets = callers
        # One fit per distinct feature space among the targets.
        by_space: Dict[tuple, List[str]] = {}
        for target in targets:
            by_space.setdefault(tuple(shared(source_callers + [target])), []).append(target)
        for order, space_targets in by_space.items():
            order = list(order)
            X_tr = train[order]
            for name, model in models.items():
                fitted = fit_model(model, X_tr, y_tr, groups)
                ref = inner_scores(model, X_tr, y_tr, groups, inner_splits, random_state, fitted)
                for target in space_targets:
                    test = parts[target][1]
                    s_test = score(fitted, test[order])
                    vt_te = test["VARTYPE"].astype(str).to_numpy()
                    # inner_cv: score threshold carried over from the source;
                    # quantile: the source's removed fraction applied to the
                    # target's own scores (label-free).
                    for mode, rule in (("inner_cv", decide), ("quantile", decide_quantile)):
                        if mode not in threshold_modes:
                            continue
                        frame = test[ID_COLS].copy()
                        frame["TRAIN_ON"] = source_name
                        frame["MODEL"] = name
                        frame["FEATURE_SET"] = feature_set
                        frame["N_FEATURES"] = len(order)
                        frame["THRESHOLD"] = mode
                        frame["SCORE"] = s_test
                        for s in sensitivities:
                            frame[f"KEEP_{s:g}"], _ = rule(y_tr, ref, vt_tr, s_test, vt_te, s, threshold_by)
                        frames.append(frame)
    return pd.concat(frames, ignore_index=True)


PRED_DTYPES = {"TRAIN_ON": "category", "CALLER": "category", "FEATURE_SET": "category",
               "MODEL": "category", "VARTYPE": "category", "LABEL": "int8", "SCORE": "float32",
               "N_FEATURES": "int16", "THRESHOLD": "category"}


def read_predictions(path) -> pd.DataFrame:
    """Read a large prediction table with only the columns needed for
    metrics, in compact types (identifiers such as VARIANT_ID are skipped;
    43 million rows fit in about 1 GB)."""
    header = pd.read_csv(path, sep="\t", nrows=0).columns
    keep = [c for c in header if c in PRED_DTYPES or c.startswith("KEEP_")]
    dtypes = {c: PRED_DTYPES.get(c, "int8") for c in keep}
    return pd.read_csv(path, sep="\t", usecols=keep, dtype=dtypes)


def summarize_transfer(pred: pd.DataFrame) -> pd.DataFrame:
    keep_cols = [c for c in pred.columns if c.startswith("KEEP_")]
    rows = []
    if "THRESHOLD" not in pred.columns:
        pred = pred.assign(THRESHOLD="inner_cv")
    for (train_on, target, fs, model, thr), g in pred.groupby(
            ["TRAIN_ON", "CALLER", "FEATURE_SET", "MODEL", "THRESHOLD"], observed=True):
        y, s = g["LABEL"].to_numpy(), g["SCORE"].to_numpy()
        for vt, gg in [("ALL", g)] + list(g.groupby("VARTYPE", observed=True)):
            yy, ss = gg["LABEL"].to_numpy(), gg["SCORE"].to_numpy()
            base = {"TRAIN_ON": train_on, "TEST_ON": target, "FEATURE_SET": fs, "MODEL": model,
                    "THRESHOLD": thr, "VARTYPE": vt, "N": len(gg),
                    "N_FEATURES": int(g["N_FEATURES"].iloc[0]) if "N_FEATURES" in g else None,
                    "ROC_AUC": _safe_auc(yy, ss, roc_auc_score),
                    "PR_AUC": _safe_auc(yy, ss, average_precision_score),
                    "FALSE_CALL_AP": false_call_ap(yy, ss),
                    "FALSE_FRACTION": float((yy == 0).mean()) if len(yy) else float("nan")}
            for kc in keep_cols:
                rows.append({**base, "TARGET_SENSITIVITY": float(kc.split("_", 1)[1]),
                             **confusion_metrics(yy, gg[kc].to_numpy())})
    return pd.DataFrame(rows)
